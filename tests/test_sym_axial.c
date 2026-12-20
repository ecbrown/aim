/*
 * test_sym_axial.c -- continuous linear molecular orbital and CI representations
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_sym_axial.h"
#include "aim_sym_det_action.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define REQUIRE(c) do { if (!(c)) { fprintf(stderr, "line %d failed: %s\n", __LINE__, #c); return 1; } } while (0)

static int near(double x, double y) { return fabs(x - y) < 3e-10; }

static int identities(const aim_axial_orbitals *p)
{
    char fp[AIM_SYM_REP_FINGERPRINT_CAP], token[AIM_SYM_REP_IDENTITY_CAP];
    char sigma[AIM_SYM_REP_IDENTITY_CAP], key[AIM_SYM_REP_FINGERPRINT_CAP];
    int32_t l, g, f, d, dim;
    const int32_t inv = p->frame.centrosymmetric;
    REQUIRE(aim_axial_identity(p,2,-inv,0,fp,sizeof(fp),token,sizeof(token),&dim) == AIM_OK && dim == 2);
    for (int32_t row = -1; row < 2; ++row) {
        REQUIRE(aim_axial_resolve_identity(p,fp,token,0,row,&l,&g,&f,&d) == AIM_OK);
        REQUIRE(d == 2 && l == 2 && g == -inv && f == (row < 0 ? 0 : row == 0 ? 1 : -1));
    }
    REQUIRE(aim_axial_resolve_identity(p,fp,token,1,0,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_axial_resolve_identity(p,fp,token,2,2,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_axial_identity(p,0,inv,-1,key,sizeof(key),sigma,sizeof(sigma),&dim) == AIM_OK);
    REQUIRE(dim == 1 && !strcmp(fp,key) && strcmp(token,sigma));
    REQUIRE(aim_axial_resolve_identity(p,key,sigma,1,0,&l,&g,&f,&d) == AIM_OK);
    REQUIRE(l == 0 && g == inv && f == -1 && d == 1);
    REQUIRE(aim_axial_resolve_identity(p,key,sigma,0,1,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_axial_identity(p,0,inv,0,key,sizeof(key),sigma,sizeof(sigma),&dim) == AIM_ERR_ARG);
    REQUIRE(aim_axial_identity(p,1,inv,1,key,sizeof(key),sigma,sizeof(sigma),&dim) == AIM_ERR_ARG);
    REQUIRE(aim_axial_identity(p,1,1-inv,0,key,sizeof(key),sigma,sizeof(sigma),&dim) == AIM_ERR_ARG);
    aim_axial_orbitals other = *p;
    other.frame.mirror[0] += 1e-13;
    REQUIRE(aim_axial_resolve_identity(&other,fp,token,2,0,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    other = *p;
    other.basis_hash[0] ^= UINT64_C(1);
    REQUIRE(aim_axial_resolve_identity(&other,fp,token,2,0,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    key[0] = 'x';
    REQUIRE(aim_axial_resolve_identity(p,key,token,2,0,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    token[0] = 'X';
    REQUIRE(aim_axial_resolve_identity(p,fp,token,2,0,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_axial_resolve_identity(p,fp,"bad:L2147483648",2,0,&l,&g,&f,&d) == AIM_ERR_UNSUPPORTED);
    return 0;
}

/* A general orientation and two full s,p,d centres. Compare with two
 * independent routes: angular-momentum Gaussian integrals and a finite
 * polynomial rotation at angles unrelated to the sampled point group. */
static int shells(int cart, int homonuclear)
{
    enum { MAX_N = 20, MAX_NN = MAX_N * MAX_N };
    const double Z[2] = {1, homonuclear ? 1 : 2};
    const double xyz[6] = {-0.1, -0.6, 0.2, 0.7, 0.9, 1.4};
    const int32_t at[6] = {0,0,0,1,1,1}, l[6] = {0,1,2,0,1,2}, np[6] = {1,1,1,1,1,1};
    const double expn[6] = {1.3,0.8,0.5,1.3,0.8,0.5}, co[6] = {1,1,1,1,1,1};
    const int32_t n = cart ? 20 : 18;
    const int32_t nn = n * n;
    double S[MAX_NN], h[MAX_NN], T[MAX_NN], V[MAX_NN], ev[MAX_N], C[MAX_NN] = {0}, occ[MAX_N] = {0};
    for (int i = 0; i < n; ++i) C[i*n+i] = occ[i] = 1.0;
    aim_wfn *w = aim_wfn_create_gto(2, Z, xyz, 6, at, l, np, expn, co, cart, 0, n, occ, C);
    REQUIRE(w && w->nao == n);
    REQUIRE(aim_md_int1e(w, S, T, h) == AIM_OK);
    for (int i = 0; i < nn; ++i) h[i] += T[i];
    REQUIRE(aim_dsyev(n, S, ev, V) == AIM_OK && ev[0] > 1e-6);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) C[i*n+j] = V[j*n+i] / sqrt(ev[i]);
    aim_axial_orbitals *p = NULL;
    REQUIRE(aim_axial_orbitals_create(w, S, h, n, C, NULL, 1e-9, &p) == AIM_OK);
    REQUIRE(p && p->defect < 1e-9 && p->frame.centrosymmetric == homonuclear);
    REQUIRE(identities(p) == 0);
    int count[3] = {0}, even[3] = {0};
    for (int i = 0; i < n; ++i) {
        const int m = p->lambda[i], j = p->partner[i];
        REQUIRE(m >= 0 && m <= 2 && j >= 0 && j < n);
        REQUIRE(p->partner[j] == i && p->lambda[j] == m);
        REQUIRE((m == 0 && j == i && p->reflection[i] == 1) || (m && p->reflection[j] == -p->reflection[i]));
        REQUIRE(abs(p->parity[i]) == homonuclear && p->parity[i] == p->parity[j]);
        ++count[m];
        if (p->parity[i] == 1) ++even[m];
    }
    REQUIRE(count[0] == 6 + 2*cart && count[1] == 8 && count[2] == 4);
    if (homonuclear) for (int m = 0; m < 3; ++m) REQUIRE(even[m] * 2 == count[m]);
    double ang[3 * MAX_NN], A[MAX_NN], U[MAX_NN], tmp[MAX_NN];
    REQUIRE(aim_md_int1e_momentum(w, p->frame.pivot, NULL, ang) == AIM_OK);
    const double *u = p->frame.axis;
    for (int k = 0; k < nn; ++k)
        A[k] = -(u[0]*ang[k] + u[1]*ang[nn+k] + u[2]*ang[2*nn+k]);
    REQUIRE(aim_dgemm(0,0,n,n,n,1,C,A,0,tmp) == AIM_OK);
    REQUIRE(aim_dgemm(0,1,n,n,n,1,tmp,C,0,V) == AIM_OK);
    for (int k = 0; k < nn; ++k) REQUIRE(near(V[k], p->generator[k]));
    const double theta[2] = {0.39127, -2.18117};
    for (int t = 0; t < 2; ++t) {
        const double c = cos(theta[t]), s = sin(theta[t]);
        const double K[9] = {0,-u[2],u[1], u[2],0,-u[0], -u[1],u[0],0};
        double R[9], closure;
        for (int i = 0; i < 9; ++i) R[i] = (i%4 == 0 ? c : 0) + (1-c)*u[i/3]*u[i%3] + s*K[i];
        REQUIRE(aim_sym_axial_ao_matrix(w, R, p->frame.pivot, NULL, p->frame.match_tol, T, &closure) == AIM_OK);
        REQUIRE(closure < 1e-10);
        REQUIRE(aim_dgemm(0,0,n,n,n,1,S,T,0,A) == AIM_OK);
        REQUIRE(aim_dgemm(0,0,n,n,n,1,C,A,0,tmp) == AIM_OK);
        REQUIRE(aim_dgemm(0,1,n,n,n,1,tmp,C,0,V) == AIM_OK);
        REQUIRE(aim_axial_orbitals_rotate(p, theta[t], U) == AIM_OK);
        for (int k = 0; k < nn; ++k) REQUIRE(near(V[k], U[k]));
    }

    for (int k = 0; k < nn; ++k) A[k] = sin((double)(k+1));
    REQUIRE(aim_axial_orbitals_project(p, A) == AIM_OK);
    memcpy(V, A, (size_t)nn * sizeof(double));
    REQUIRE(aim_axial_orbitals_project(p, V) == AIM_OK);
    for (int k = 0; k < nn; ++k) REQUIRE(near(A[k], V[k]));
    const double *rep[3] = {U, p->mirror_mo, p->inversion_mo};
    for (int k = 0; k < 2 + homonuclear; ++k) {
        REQUIRE(aim_dgemm(0,0,n,n,n,1,A,rep[k],0,tmp) == AIM_OK);
        REQUIRE(aim_dgemm(0,0,n,n,n,1,rep[k],A,0,T) == AIM_OK);
        for (int j = 0; j < nn; ++j) REQUIRE(near(tmp[j], T[j]));
    }

    /* One-electron projection must resolve both g and u on homonuclear
     * centres. Use the complete p pair on one parity and project twice. */
    int32_t use = -1;
    for (int i = 0; i < n; ++i)
        if (p->lambda[i] == 1 && p->reflection[i] == 1 && p->parity[i] == -homonuclear) use = i;
    REQUIRE(use >= 0);
    memcpy(V, C, (size_t)nn * sizeof(double));
    memset(C, 0, 2u * (size_t)n * sizeof(double));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            C[i] += p->Q[j*n+use] * V[j*n+i];
            C[n+i] += p->Q[j*n+p->partner[use]] * V[j*n+i];
        }
    aim_axial_orbitals_destroy(p);
    REQUIRE(aim_axial_orbitals_create(w, S, h, 2, C, NULL, 1e-9, &p) == AIM_OK);
    const uint32_t a[2] = {1,2}, b[2] = {0,0};
    aim_axial_ci *ci = NULL;
    REQUIRE(aim_axial_ci_create(p,0,2,2,a,b,1,0,1,1,-homonuclear,1,&ci) == AIM_OK);
    REQUIRE(aim_axial_ci_rank(ci) == 1);
    const double seed[2] = {1,2};
    double r[2];
    REQUIRE(aim_axial_ci_apply(ci,2,1,seed,r) == AIM_OK && near(r[0],1) && near(r[1],0));
    REQUIRE(aim_axial_ci_partner(ci,2,1,seed,r) == AIM_OK && near(r[0],0) && near(r[1],1));
    aim_axial_ci_destroy(ci);
    if (homonuclear)
        REQUIRE(aim_axial_ci_create(p,0,2,2,a,b,1,0,1,1,1,1,&ci) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_axial_ci_create(p,0,2,1,a+1,b+1,1,0,1,1,-homonuclear,1,&ci) == AIM_ERR_UNSUPPORTED);
    aim_axial_orbitals_destroy(p);
    const int32_t split[2] = {2,4};
    REQUIRE(aim_axial_orbitals_create(w,S,h,2,C,split,1e-9,&p) == AIM_ERR_UNSUPPORTED && !p);
    REQUIRE(aim_axial_orbitals_create(w,S,h,1,C,NULL,1e-9,&p) == AIM_ERR_UNSUPPORTED && !p);
    w->terms[0].center[0] += 1e-8;
    REQUIRE(aim_axial_orbitals_create(w,S,h,2,C,NULL,1e-9,&p) == AIM_ERR_UNSUPPORTED && !p);
    aim_wfn_destroy(w);
    return 0;
}

/* Two equivalent transverse p orbitals. For exponent a the normalized
 * density transforms are (1-k_x^2/(4a)) exp(-k^2/(8a)) and
 * -k_x k_y/(4a) exp(-k^2/(8a)). Angular and radial moments give
 * (xx|xx),(xx|yy),(xy|xy) = (49,43,3) * 2 sqrt(a/pi) / 60. */
static int pi_squared(void)
{
    const double Z[2] = {2,1}, xyz[6] = {0,0,-0.8, 0,0,0.8};
    const int32_t at = 0, l = 1, np = 1;
    const double exponent = 0.73, coef = 1.0, occ[3] = {1,1,0};
    const double eye[9] = {1,0,0, 0,1,0, 0,0,1};
    aim_wfn *w = aim_wfn_create_gto(2,Z,xyz,1,&at,&l,&np,&exponent,&coef,1,0,3,occ,eye);
    REQUIRE(w && w->nao == 3);
    double S[9], h[9], T[9], eri[81];
    REQUIRE(aim_md_int1e(w,S,T,h) == AIM_OK);
    for (int k = 0; k < 9; ++k) h[k] += T[k];
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    REQUIRE(ctx && aim_md_int2e_full(ctx,w,eri) == AIM_OK);
    aim_ctx_destroy(ctx);
    int ao[3] = {-1,-1,-1};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            if (w->terms[w->ao_term_off[i]].exp_xyz[k] == 1) ao[k] = i;
    REQUIRE(ao[0] >= 0 && ao[1] >= 0 && ao[2] >= 0);
    double C[6] = {0};
    for (int i = 0; i < 2; ++i) C[3*i+ao[i]] = 1.0/sqrt(S[4*ao[i]]);
    aim_axial_orbitals *p = NULL;
    REQUIRE(aim_axial_orbitals_create(w,S,h,2,C,NULL,1e-10,&p) == AIM_OK);
    REQUIRE(!p->frame.centrosymmetric && near(p->generator[2],1) && near(p->generator[1],-1));
    double H[16];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            const int a = ao[i/2], b = ao[i%2], c = ao[j/2], d = ao[j%2];
            H[4*i+j] = eri[((a*3+c)*3+b)*3+d] / sqrt(S[4*a]*S[4*b]*S[4*c]*S[4*d]);
        }
    const double unit = 2.0*sqrt(exponent/AIM_PI)/60.0;
    REQUIRE(near(H[0],49*unit) && near(H[5],43*unit) && near(H[3],3*unit));
    const uint32_t a[4] = {1,1,2,2}, b[4] = {1,2,1,2};
    const int spin[4] = {0,2,0,0}, lambda[4] = {0,0,2,2}, sign[4] = {1,-1,1,-1};
    const double rows[4][4] = {{1,0,0,1},{0,1,-1,0},{1,0,0,-1},{0,1,1,0}};
    const double energy[4] = {52,40,46,46};
    double id[16] = {0}, sum[16] = {0}, P[16], v[4];
    for (int i = 0; i < 4; ++i) id[5*i] = 1;
    aim_axial_ci *ci = NULL;
    for (int k = 0; k < 4; ++k) {
        REQUIRE(aim_axial_ci_create(p,0,2,4,a,b,1,1,spin[k],lambda[k],0,sign[k],&ci) == AIM_OK);
        REQUIRE(aim_axial_ci_rank(ci) == 1);
        REQUIRE(aim_axial_ci_apply(ci,4,4,id,P) == AIM_OK);
        for (int i = 0; i < 4; ++i) {
            double y = 0.0;
            for (int j = 0; j < 4; ++j) {
                REQUIRE(near(P[4*i+j],0.5*rows[k][i]*rows[k][j]));
                sum[4*i+j] += P[4*i+j];
                y += H[4*i+j]*rows[k][j];
            }
            REQUIRE(near(y,energy[k]*unit*rows[k][i]));
        }
        if (k == 2) {
            REQUIRE(aim_axial_ci_partner(ci,4,1,rows[2],v) == AIM_OK);
            for (int i = 0; i < 4; ++i) REQUIRE(near(v[i],rows[3][i]));
        }
        aim_axial_ci_destroy(ci);
    }
    for (int i = 0; i < 16; ++i) REQUIRE(near(sum[i],id[i]));
    REQUIRE(aim_axial_ci_create(p,0,2,4,a,b,1,1,0,0,0,-1,&ci) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_axial_ci_create(p,0,2,4,a,b,1,1,0,2,0,0,&ci) == AIM_OK);
    REQUIRE(aim_axial_ci_rank(ci) == 2);
    double roots[8], energy_pair[2] = {46*unit,46*unit}, weights[2] = {0.25,0.25}, defect = 0.0;
    double avg1[4] = {1,0,0,1}, avg2[16];
    for (int i = 0; i < 4; ++i) {
        roots[i] = sqrt(0.5)*rows[2][i];
        roots[i+4] = -sqrt(0.5)*rows[3][i];
        for (int j = 0; j < 4; ++j)
            avg2[4*i+j] = 0.5*(rows[2][i]*rows[2][j]+rows[3][i]*rows[3][j]);
    }
    REQUIRE(aim_axial_ci_multiplet_check(ci,2,roots,energy_pair,weights,1e-9,&defect) == AIM_OK);
    REQUIRE(defect < 1e-10);
    REQUIRE(aim_axial_ci_multiplet_check(ci,1,roots,energy_pair,weights,1e-9,NULL) == AIM_ERR_UNSUPPORTED);
    weights[0] = 0.0;
    REQUIRE(aim_axial_ci_multiplet_check(ci,2,roots,energy_pair,weights,1e-9,NULL) == AIM_ERR_PRECISION);
    weights[1] = 0.0;
    REQUIRE(aim_axial_ci_multiplet_check(ci,2,roots,energy_pair,weights,1e-9,NULL) == AIM_OK);
    energy_pair[1] += 1e-4;
    REQUIRE(aim_axial_ci_multiplet_check(ci,2,roots,energy_pair,weights,1e-9,NULL) == AIM_ERR_PRECISION);
    energy_pair[1] = energy_pair[0];
    roots[6] = -roots[6];
    REQUIRE(aim_axial_ci_multiplet_check(ci,2,roots,energy_pair,weights,1e-9,NULL) == AIM_ERR_PRECISION);
    REQUIRE(aim_axial_rdm_check(p,0,2,avg1,avg2,1e-9,&defect) == AIM_OK && defect < 1e-10);
    avg2[0] += 1e-4;
    REQUIRE(aim_axial_rdm_check(p,0,2,avg1,avg2,1e-9,NULL) == AIM_ERR_PRECISION);
    avg2[0] -= 1e-4;
    avg1[0] -= 0.01;
    REQUIRE(aim_axial_rdm_check(p,0,2,avg1,avg2,1e-9,NULL) == AIM_ERR_PRECISION);
    REQUIRE(aim_axial_ci_partner(ci,4,1,rows[2],v) == AIM_OK);
    REQUIRE(aim_axial_ci_partner(ci,4,1,v,v) == AIM_OK);
    for (int i = 0; i < 4; ++i) REQUIRE(near(v[i],-rows[2][i]));
    aim_axial_ci_destroy(ci);
    double U[4];
    const double angle = 0.26819;
    aim_sym_det_action_plan *action = NULL;
    REQUIRE(aim_axial_orbitals_rotate(p, angle, U) == AIM_OK);
    REQUIRE(aim_sym_det_action_plan_create(2,4,a,b,NULL,U,1e-10,&action) == AIM_OK);
    REQUIRE(aim_sym_det_action_plan_apply(action,1,rows[2],v) == AIM_OK);
    for (int i = 0; i < 4; ++i)
        REQUIRE(near(v[i],cos(2*angle)*rows[2][i] + sin(2*angle)*rows[3][i]));
    aim_sym_det_action_plan_destroy(action);
    aim_axial_orbitals_destroy(p);
    w->ext_bfield[2] = 0.01;
    REQUIRE(aim_axial_orbitals_create(w,S,h,2,C,NULL,1e-10,&p) == AIM_ERR_UNSUPPORTED);
    w->ext_bfield[2] = 0.0;
    h[4*ao[0]] += 1e-4;
    REQUIRE(aim_axial_orbitals_create(w,S,h,2,C,NULL,1e-10,&p) == AIM_ERR_UNSUPPORTED);
    aim_wfn_destroy(w);
    return 0;
}

static int nonadjacent_pair(void)
{
    const uint32_t a[3] = {3,6,5}, b[3] = {0,0,0};
    const double eye[9] = {1,0,0, 0,1,0, 0,0,1};
    double re[3] = {1,2,3}, im[3] = {0,0,0};
    aim_sym_det_action_plan *p = NULL;
    REQUIRE(aim_sym_det_action_plan_create(3,3,a,b,NULL,eye,1e-10,&p) == AIM_OK);
    REQUIRE(aim_sym_det_action_check_pair(p,0,2) == AIM_OK);
    REQUIRE(aim_sym_det_action_circular_pair(p,0,2,0,1,re,im) == AIM_OK);
    REQUIRE(near(re[0],sqrt(0.5)) && near(im[0],sqrt(2.0)));
    REQUIRE(near(re[1],-sqrt(0.5)) && near(im[1],sqrt(2.0)));
    REQUIRE(near(re[2],0) && near(im[2],3));
    REQUIRE(aim_sym_det_action_circular_pair(p,0,2,1,1,re,im) == AIM_OK);
    for (int i = 0; i < 3; ++i) REQUIRE(near(re[i],1+i) && near(im[i],0));
    aim_sym_det_action_plan_destroy(p);
    return 0;
}

/* A normalized four-component spinor span on the midpoint of two
 * identical nuclei. The s pair has an imaginary small p_z component
 * with opposite spin signs. The four large transverse p spinors are
 * Cartesian, so J_z requires a genuinely complex orbital change. */
static int spinors(void)
{
    double xyz[6] = {0,0,-1, 0,0,1}, Z[2] = {1,1};
    const double a = 0.84, c = pow(2.0*a/AIM_PI,0.75);
    aim_prim_term terms[4] = {0};
    for (int i = 0; i < 4; ++i) {
        terms[i].alpha = a;
        terms[i].weight = i ? 2.0*sqrt(a)*c : c;
        if (i) terms[i].exp_xyz[i-1] = 1;
    }
    size_t off[9] = {0,1,2,3,4,5,6,7,8};
    uint8_t base[4] = {0,0,0,2};
    int32_t ai[8] = {0,1,2,3,4,5,0,1};
    double re[8] = {0.8,0.8,1,1,1,1,0,0}, im[8] = {0,0,0,0,0,0,0.6,-0.6};
    aim_wfx_4c_density d = {0};
    d.n_atoms = 2; d.atom_xyz = xyz; d.atomic_Z = Z;
    d.terms = terms; d.n_prims = 4; d.n_prim_l = 3; d.n_prim_s = 1;
    d.prim_comp_base = base; d.n_active_spinors = d.n_spinors = 6;
    d.nz_c_off = off; d.nz_c_ai = ai; d.nz_c_re = re; d.nz_c_im = im;
    const int32_t space[6] = {0,0,1,1,1,1}, split[6] = {0,0,1,1,2,2};
    aim_axial_spinors *p = NULL;
    REQUIRE(aim_axial_spinors_create(&d,split,1e-10,&p) == AIM_ERR_UNSUPPORTED && !p);
    REQUIRE(aim_axial_spinors_create(&d,space,1e-10,&p) == AIM_OK);
    REQUIRE(p->frame.centrosymmetric && p->n == 6 && p->defect < 1e-10);
    const int32_t two[6] = {1,-1,1,-1,3,-3};
    for (int i = 0; i < 6; ++i) {
        REQUIRE(p->two_omega[i] == two[i] && p->space[i] == space[i]);
        REQUIRE(p->parity[i] == (i < 2 ? 1 : -1));
    }
    const double angle[2] = {0.71835,2.0*AIM_PI};
    for (int t = 0; t < 2; ++t) {
        const double x = angle[t];
        double Ur[36], Ui[36];
        REQUIRE(aim_axial_spinors_rotate(p,x,Ur,Ui) == AIM_OK);
        for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) {
                const double rot = i < 2 || j < 2 ? (i == j ? 1.0 : 0.0) :
                                   i%2 != j%2 ? 0.0 : i == j ? cos(x) : i < j ? -sin(x) : sin(x);
                REQUIRE(near(Ur[6*i+j],rot*cos(0.5*x)));
                REQUIRE(near(Ui[6*i+j],rot*sin(0.5*x)*(j%2 ? 1 : -1)));
            }
        }
    }
    const uint64_t one[6] = {1,2,4,8,16,32}, pair[4] = {3,6,9,12};
    double r[6] = {1,2,3,4,5,6}, z[6] = {0,0,0,0,-2,0};
    int32_t rank = -1;
    REQUIRE(aim_axial_spinor_ci_project(p,6,one,3,-1,1,1,r,z,r,z,&rank) == AIM_OK);
    REQUIRE(rank == 1 && near(r[5],5) && near(z[5],-2) && near(r[4],0));
    REQUIRE(aim_axial_spinor_ci_project(p,6,one,3,-1,-1,1,r,z,r,z,&rank) == AIM_OK);
    REQUIRE(rank == 1 && near(r[4],-5) && near(z[4],2) && near(r[5],0));
    REQUIRE(aim_axial_spinor_ci_project(p,5,one,3,-1,1,0,r,z,r,z,&rank) == AIM_ERR_UNSUPPORTED);
    r[1] = 2; r[2] = 4;
    REQUIRE(aim_axial_spinor_ci_project(p,4,pair,0,-1,1,0,r,z,r,z,&rank) == AIM_OK);
    REQUIRE(rank == 1 && near(r[1],-1) && near(r[2],1));
    REQUIRE(aim_axial_spinor_ci_project(p,4,pair,0,1,1,0,r,z,r,z,&rank) == AIM_OK && rank == 2);
    aim_axial_spinors_destroy(p);
    im[7] = im[6]; /* reversed relative parity under the vertical mirror */
    REQUIRE(aim_axial_spinors_create(&d,space,1e-10,&p) == AIM_ERR_UNSUPPORTED && !p);
    return 0;
}

int main(void)
{
    REQUIRE(shells(0, 1) == 0);
    REQUIRE(shells(1, 0) == 0);
    REQUIRE(pi_squared() == 0);
    REQUIRE(nonadjacent_pair() == 0);
    REQUIRE(spinors() == 0);
    puts("continuous Gaussian axial symmetry and spin-resolved CI projectors");
    return 0;
}
