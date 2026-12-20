/*
 * test_sym_polyhedral.c -- complete Ih (C20) and Td (CH4) partner spaces
 *
 * Exact ideal geometries, one native Gaussian shell per vertex. Methane
 * also has a carbon s and real spherical d shell. The two-electron
 * high-spin models test the representation and reduced integral path.
 * They do not represent the neutral all-electron molecules.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(x) do { if (!(x)) { fprintf(stderr, "%s:%d failed: %s\n", __FILE__, __LINE__, #x); return 1; } } while (0)

enum { N = 20, NN = N*N, ORDER = 120, MAX_DIM = 5, ACTIVE = MAX_DIM+1, A2 = ACTIVE*ACTIVE };
typedef struct cage {
    int ih, n, ng;
    double xyz[3*N], R[9*ORDER], U[NN*ORDER];
    double C[NN], S[NN], h[NN], f[NN], energy[10];
    int32_t mul[ORDER*ORDER];
    aim_wfn *w;
    aim_ints *in;
    aim_ints_sym *sy;
    aim_sym_group group;
    aim_sym_rep *rep;
} cage;

static int close_value(double x, double y) { return fabs(x-y) < 2e-9; }

static int geometry(cage *p, int rotated)
{
    const int na = p->ih ? 20 : 5, ns = p->ih ? 20 : 6;
    double Z[N], a[N], co[N], seed[N] = {0}, occ = 1;
    int32_t at[N], l[N] = {0}, np[N];
    if (p->ih) {
        /* (±1,±1,±1) and cyclic permutations of (0,±1/phi,±phi).
         * Set the edge to 2.70 bohr for this model. */
        const double phi = 0.5*(1.0+sqrt(5.0)), scale = 1.35*phi;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 3; ++j) p->xyz[3*i+j] = (i & (1<<j)) ? scale : -scale;
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 4; ++k) {
                double *x = p->xyz + 3*(8+4*j+k);
                x[(j+1)%3] = (k&1 ? scale : -scale)/phi;
                x[(j+2)%3] = (k&2 ? scale : -scale)*phi;
            }
    } else {
        /* Same C-H distance and tetrahedral orientation as test_scf_sym. */
        const double r = 2.05/sqrt(3.0);
        for (int k = 0; k < 4; ++k) {
            double *x = p->xyz + 3*(k+1);
            x[0] = (k&2) ? -r : r;
            x[1] = (k&1) ? -r : r;
            x[2] = x[0]*x[1]/r;
        }
    }
    if (rotated) {
        /* Proper rational rotation (quaternion proportional to 1,2,3,4)
         * and a translation. The lab frame has no distinguished axis. */
        const double Q[9] = {-20,4,22, 20,-10,20, 10,28,4};
        for (int i = 0; i < na; ++i) {
            double *x = p->xyz + 3*i;
            const double y[3] = {x[0],x[1],x[2]};
            for (int j = 0; j < 3; ++j)
                x[j] = 0.17*(j+1) + (Q[3*j]*y[0]+Q[3*j+1]*y[1]+Q[3*j+2]*y[2])/30.0;
        }
    }
    for (int i = 0; i < na; ++i) Z[i] = p->ih || !i ? 6 : 1;
    for (int i = 0; i < ns; ++i) {
        at[i] = p->ih || !i ? i : i-1;
        np[i] = 1;
        a[i] = p->ih ? 0.6 : i == 0 ? 1.2 : i == 1 ? 0.8 : 0.5;
        co[i] = 1;
    }
    if (!p->ih) l[1] = 2;
    seed[0] = 1;
    if (p->ih) {
        /* The normalized totally symmetric s sum, independent of the
         * irrep construction. Overlap is exp(-alpha R^2/2). */
        double norm2 = 0.0;
        for (int i = 0; i < na; ++i)
            for (int j = 0; j < na; ++j) {
                double r2 = 0.0;
                for (int k = 0; k < 3; ++k) {
                    const double dx = p->xyz[3*i+k]-p->xyz[3*j+k];
                    r2 += dx*dx;
                }
                norm2 += exp(-0.5*a[0]*r2);
            }
        for (int i = 0; i < na; ++i) seed[i] = 1.0/sqrt(norm2);
    }
    p->w = aim_wfn_create_gto(na,Z,p->xyz,ns,at,l,np,a,co,0,1,1,&occ,seed);
    CHECK(p->w && p->w->nao == (p->ih ? 20 : 10));
    CHECK(aim_sym_detect_atoms(Z,NULL,NULL,NULL,na,p->xyz,1e-8,1e-10,&p->group) == AIM_OK);
    CHECK(!p->group.is_linear && !p->group.is_axial_exact && p->group.is_centrosym == p->ih);
    CHECK(p->group.n_ops == p->ng && !strcmp(p->group.schoenflies,p->ih ? "Ih" : "Td"));
    return 0;
}

/* C20 uses the full s span. The C s,d subspace of the CH4 basis
 * contains A1 + E + T2 exactly once. All H shells and nuclei enter
 * integral certification. C consists of S-orthonormal rows. */
static int actions(cage *p)
{
    const int n = p->n, na = p->w->nao;
    double T[NN], A[NN], V[NN], ev[N], SC[NN], B[NN];
    CHECK(aim_md_int1e(p->w,p->S,T,p->h) == AIM_OK);
    for (int k = 0; k < na*na; ++k) p->h[k] += T[k];
    p->in = aim_ints_create(p->w);
    CHECK(p->in);
    aim_scf_sym_report report = {0};
    CHECK(aim_ints_sym_create(p->in,&p->group,p->xyz,p->S,p->h,1e-10,&p->sy,&report) == AIM_OK);
    CHECK(p->sy && !strcmp(report.label,p->group.schoenflies));
    CHECK(report.n_found == p->ng && report.n_basis == p->ng && report.n_verified == p->ng);
    CHECK(aim_ints_sym_n_ops(p->sy) == p->ng && aim_ints_sym_n_perm(p->sy,NULL) == p->ng);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) A[i*n+j] = p->S[i*na+j];
    CHECK(aim_dsyev(n,A,ev,V) == AIM_OK && ev[0] > 1e-7);
    /* Symmetric S^(-1/2) preserves the original vertex labelling. */
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) p->C[i*na+j] += V[i*n+k]*V[j*n+k]/sqrt(ev[k]);
    CHECK(aim_dgemm(0,0,n,na,na,1,p->C,p->S,0,SC) == AIM_OK);
    int proper = 0;
    for (int g = 0; g < p->ng; ++g) {
        CHECK(aim_ints_sym_op_matrix(p->sy,g,p->R+9*g) == AIM_OK);
        for (int k = 0; k < 9; ++k) CHECK(close_value(p->R[9*g+k],p->group.ops[g].R[k]));
        if (p->group.ops[g].det > 0) ++proper;
        for (int j = 0; j < p->ng; ++j) p->mul[g*p->ng+j] = aim_ints_sym_mul(p->sy,g,j);
        CHECK(aim_ints_sym_ao_image(p->sy,g,n,p->C,B) == AIM_OK);
        double *U = p->U + g*n*n;
        CHECK(aim_dgemm(0,1,n,n,na,1,SC,B,0,U) == AIM_OK);
        CHECK(aim_dgemm(1,0,n,na,n,-1,U,p->C,1,B) == AIM_OK);
        for (int k = 0; k < n*na; ++k) CHECK(close_value(B[k],0));
        if (p->ih)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) CHECK(close_value(U[i*n+j],p->group.ops[g].atom_perm[j] == i));
    }
    CHECK(proper * 2 == p->ng);
    CHECK(aim_sym_rep_create(p->ng,p->mul,p->R,1e-10,&p->rep) == AIM_OK);
    CHECK(aim_sym_rep_n_irrep(p->rep) == (p->ih ? 10 : 5));
    return 0;
}

/* Independent character identities. Ih is I times inversion. On I,
 * T1 is the vector, T2 exchanges the two fivefold characters and
 * H = Sym^2(T1) - A. On Td the polar vector is T2 and H = E + T2. */
static double character(const cage *p, int label, int g)
{
    const double *R = p->R+9*g;
    const double tr = R[0]+R[4]+R[8];
    const int det = p->group.ops[g].det < 0 ? -1 : 1;
    const double t = det*tr, h = t*t-t-1.0;
    if (!p->ih) {
        const double td[5] = {1,det,h-tr,t,tr}; /* A1,A2,E,T1,T2 */
        return td[label];
    }
    const int five = !close_value(t,3) && !close_value(t,-1) && !close_value(t,0);
    const double ir[5] = {1,t,five ? 1-t : t,five ? -1 : close_value(t,3) ? 4 : close_value(t,0),h};
    return ir[label%5]*(label < 5 ? 1 : det); /* A,T1,T2,G,H first g then u */
}

static int identify(const cage *p, int ir)
{
    for (int label = 0; label < aim_sym_rep_n_irrep(p->rep); ++label) {
        int g = 0;
        for (; g < p->ng; ++g) {
            double chi = 0;
            if (aim_sym_rep_character(p->rep,ir,g,&chi) != AIM_OK ||
                !close_value(chi,character(p,label,g))) break;
        }
        if (g == p->ng) return label;
    }
    return -1;
}

/* For an irrep of multiplicity one, use P_a0 = d/|G| sum_g Gamma_a0(g) U(g)
 * to obtain partners in exactly the generated component convention.
 * Check the matrix units against the independent central projector. */
static int partners(const cage *p, int ir, int d, double *rows)
{
    const int n = p->n;
    double gamma[MAX_DIM*MAX_DIM], diag[N] = {0}, x[N], y[N];
    for (int g = 0; g < p->ng; ++g) {
        CHECK(aim_sym_rep_irrep_matrix(p->rep,ir,g,gamma) == AIM_OK);
        for (int i = 0; i < n; ++i) diag[i] += d*gamma[0]*p->U[g*n*n+i*n+i]/p->ng;
    }
    int seed = 0;
    for (int i = 1; i < n; ++i) if (diag[i] > diag[seed]) seed = i;
    CHECK(diag[seed] > 0.01);
    memset(rows,0,(size_t)n*(size_t)d*sizeof(double));
    for (int g = 0; g < p->ng; ++g) {
        CHECK(aim_sym_rep_irrep_matrix(p->rep,ir,g,gamma) == AIM_OK);
        for (int a = 0; a < d; ++a)
            for (int i = 0; i < n; ++i)
                rows[a*n+i] += d*gamma[a*d]*p->U[g*n*n+i*n+seed]/(p->ng*sqrt(diag[seed]));
    }
    for (int i = 0; i < n; ++i) x[i] = cos(0.37*i);
    CHECK(aim_sym_rep_project(p->rep,ir,n,p->U,x,y) == AIM_OK);
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int a = 0; a < d; ++a)
            for (int j = 0; j < n; ++j) sum += rows[a*n+i]*rows[a*n+j]*x[j];
        CHECK(close_value(sum,y[i]));
    }
    for (int g = 0; g < p->ng; ++g) {
        CHECK(aim_sym_rep_irrep_matrix(p->rep,ir,g,gamma) == AIM_OK);
        for (int a = 0; a < d; ++a)
            for (int i = 0; i < n; ++i) {
                double left = 0, right = 0;
                for (int j = 0; j < n; ++j) left += p->U[g*n*n+i*n+j]*rows[a*n+j];
                for (int b = 0; b < d; ++b) right += rows[b*n+i]*gamma[b*d+a];
                CHECK(close_value(left,right));
            }
    }
    return 0;
}

/* One alpha electron occupies the totally symmetric orbital u. The
 * second alpha electron spans the selected partner space. The exact
 * restricted electronic Hamiltonian is h_uu + h + J[u] - K[u]. */
static int reduced_hamiltonian(cage *p, aim_ctx *ctx, const double *u)
{
    const int na = p->w->nao, n = p->n;
    double D[NN], J[NN], K[NN], tmp[NN], v[N] = {0}, huu = 0;
    for (int i = 0; i < na; ++i)
        for (int j = 0; j < n; ++j) v[i] += u[j]*p->C[j*na+i];
    for (int i = 0; i < na; ++i)
        for (int j = 0; j < na; ++j) {
            D[i*na+j] = v[i]*v[j];
            CHECK(close_value(D[i*na+j],p->w->no_C[i]*p->w->no_C[j]));
            huu += D[i*na+j]*p->h[i*na+j];
        }
    uint8_t keep[ORDER];
    double defect = 0;
    CHECK(aim_ints_sym_select(p->sy,1,D,1e-10,keep,&defect) == p->ng && defect <= 1e-10);
    aim_ints_sym_counts cnt = {0};
    CHECK(aim_ints_jk_sym(ctx,p->in,p->sy,keep,1,D,0.0,J,K,&cnt) == AIM_OK);
    CHECK(cnt.n_computed > 0 && cnt.n_equivalent > cnt.n_computed && cnt.n_images > 0);
    const int64_t ns = aim_ints_nshells(p->in), pairs = ns*(ns+1)/2;
    CHECK(cnt.n_equivalent == pairs*(pairs+1)/2 && cnt.n_images+cnt.n_computed == cnt.n_equivalent);
    double block_error = 0.0;
    CHECK(aim_ints_sym_check_blocks(p->in,1,D,J,K,&block_error) == AIM_OK && block_error < 1e-9);
    for (int i = 0; i < na*na; ++i) J[i] += p->h[i]-K[i];
    CHECK(aim_dgemm(0,0,n,na,na,1,p->C,J,0,tmp) == AIM_OK);
    CHECK(aim_dgemm(0,1,n,n,na,1,tmp,p->C,0,p->f) == AIM_OK);
    for (int i = 0; i < n; ++i) p->f[i*n+i] += huu;
    printf("%s verified %d operations, %lld representative shell quartets for %lld equivalent\n",
           p->group.schoenflies,p->ng,(long long)cnt.n_computed,(long long)cnt.n_equivalent);
    return 0;
}

/* Measure the action on the actual orbitals [u,v_1,...,v_d]. The
 * spin-polarized determinants u wedge v_j form one complete multiplet.
 * Construct their 1- and 2-RDMs before averaging and test both. */
static int multiplet(cage *p, int ir, int label, int d, const double *u, const double *rows)
{
    const int n = p->n, m = d+1, m2 = m*m;
    double W[ORDER*A2], basis[ACTIVE*N], tmp[ACTIVE*N], ci[MAX_DIM*MAX_DIM] = {0};
    double energy[MAX_DIM], weight[MAX_DIM], dm1[MAX_DIM*A2] = {0}, dm2[MAX_DIM*A2*A2];
    int32_t family[MAX_DIM] = {0}, irrep[MAX_DIM], member[MAX_DIM], space[ACTIVE] = {0};
    uint32_t alpha[MAX_DIM], beta[MAX_DIM] = {0};
    memcpy(basis,u,(size_t)n*sizeof(double));
    memcpy(basis+n,rows,(size_t)(n*d)*sizeof(double));
    for (int g = 0; g < p->ng; ++g) {
        CHECK(aim_dgemm(0,0,m,n,n,1,basis,p->U+g*n*n,0,tmp) == AIM_OK);
        CHECK(aim_dgemm(0,1,m,m,n,1,tmp,basis,0,W+g*m2) == AIM_OK);
    }
    for (int a = 0; a < d; ++a) {
        space[a+1] = 1;
        alpha[a] = UINT32_C(1) | (UINT32_C(2)<<a);
        irrep[a] = ir;
        member[a] = a;
        ci[a*d+a] = 1;
        energy[a] = 0;
        weight[a] = 1.0/d;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) energy[a] += rows[a*n+i]*p->f[i*n+j]*rows[a*n+j];
        CHECK(isfinite(energy[a]) && close_value(energy[a],energy[0]));
        for (int i = 0; i < n; ++i) {
            double y = 0;
            for (int j = 0; j < n; ++j) y += p->f[i*n+j]*rows[a*n+j];
            CHECK(close_value(y,energy[a]*rows[a*n+i]));
        }
        double *D = dm1+a*m2;
        D[0] = D[(a+1)*(m+1)] = 1;
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j)
                for (int k = 0; k < m; ++k)
                    for (int l = 0; l < m; ++l)
                        dm2[a*m2*m2+(i*m+j)*m2+k*m+l] = D[i*m+j]*D[k*m+l]-D[i*m+l]*D[k*m+j];
    }
    p->energy[label] = energy[0];
    double defect;
    CHECK(aim_sym_rep_ci_multiplet_check(p->rep,m,d,alpha,beta,space,W,d,family,irrep,member,
                                          ci,1e-9,&defect) == AIM_OK && defect < 1e-9);
    CHECK(aim_sym_rep_multiplet_check(p->rep,m,W,d,family,irrep,member,energy,weight,dm1,dm2,
                                      1e-9,&defect) == AIM_OK && defect < 1e-9);
    for (int a = 0; a < d; ++a) {
        aim_sym_rep_ci_projector_plan *plan = NULL;
        double result[MAX_DIM*MAX_DIM];
        CHECK(aim_sym_rep_ci_component_projector_plan_create(p->rep,ir,a,m,d,alpha,beta,
                                                              space,W,&plan) == AIM_OK);
        CHECK(aim_sym_rep_ci_projector_plan_apply(plan,d,ci,result) == AIM_OK);
        aim_sym_rep_ci_projector_plan_destroy(plan);
        for (int k = 0; k < d*d; ++k) CHECK(close_value(result[k],k == a*(d+1)));
    }
    CHECK(aim_sym_rep_ci_multiplet_check(p->rep,m,d,alpha,beta,space,W,d-1,family,irrep,member,
                                          ci,1e-9,NULL) == AIM_ERR_PRECISION);
    weight[0] += 0.01; weight[1] -= 0.01;
    CHECK(aim_sym_rep_multiplet_check(p->rep,m,W,d,family,irrep,member,energy,weight,dm1,dm2,
                                      1e-9,NULL) == AIM_ERR_PRECISION);
    static const char *const ih[10] = {"Ag","T1g","T2g","Gg","Hg","Au","T1u","T2u","Gu","Hu"};
    static const char *const td[5] = {"A1","A2","E","T1","T2"};
    printf("  %s  %d members  restricted two-electron energy %.12f Ha (electronic)\n",
           p->ih ? ih[label] : td[label],d,energy[0]);
    return 0;
}

static int graph_check(const cage *p, int label, int d, const double *rows)
{
    /* The dodecahedral adjacency spectrum, ordered by vertex irreps.
     * Ag: 3, Gg: -2, Hg: 1, T1u: sqrt(5), T2u: -sqrt(5), Gu: 0. */
    const double lambda[10] = {3,0,0,-2,1,0,sqrt(5.0),-sqrt(5.0),0,0};
    for (int i = 0; i < N; ++i) {
        int degree = 0;
        double y[MAX_DIM] = {0};
        for (int j = 0; j < N; ++j) {
            double r2 = 0;
            for (int k = 0; k < 3; ++k) {
                const double dx = p->xyz[3*i+k]-p->xyz[3*j+k];
                r2 += dx*dx;
            }
            if (!close_value(r2,2.70*2.70)) continue;
            ++degree;
            for (int a = 0; a < d; ++a) y[a] += rows[a*N+j];
        }
        CHECK(degree == 3);
        for (int a = 0; a < d; ++a) CHECK(close_value(y[a],lambda[label]*rows[a*N+i]));
    }
    return 0;
}

static int decompose(cage *p, aim_ctx *ctx)
{
    const int n = p->n, nr = aim_sym_rep_n_irrep(p->rep);
    const int ih_mult[10] = {1,0,0,1,1,0,1,1,1,0}, td_mult[5] = {1,0,1,0,1};
    int by_label[10], sum_dim2 = 0;
    double resolution[NN] = {0}, u[N] = {0};
    for (int k = 0; k < nr; ++k) by_label[k] = -1;
    for (int ir = 0; ir < nr; ++ir) {
        const int label = identify(p,ir), d = aim_sym_rep_irrep_dim(p->rep,ir);
        CHECK(label >= 0 && by_label[label] == -1 && d >= 1 && d <= MAX_DIM);
        CHECK(aim_sym_rep_irrep_schur_dim(p->rep,ir) == 1);
        by_label[label] = ir;
        sum_dim2 += d*d;
    }
    CHECK(sum_dim2 == p->ng);
    for (int label = 0; label < nr; ++label) {
        const int ir = by_label[label], d = aim_sym_rep_irrep_dim(p->rep,ir);
        const int expected = p->ih ? ih_mult[label] : td_mult[label];
        double mult = 0;
        for (int g = 0; g < p->ng; ++g)
            for (int i = 0; i < n; ++i) mult += character(p,label,g)*p->U[g*n*n+i*n+i]/p->ng;
        CHECK(close_value(mult,expected));
        if (!expected) continue;
        double rows[N*MAX_DIM];
        CHECK(partners(p,ir,d,rows) == 0);
        if (p->ih) CHECK(graph_check(p,label,d,rows) == 0);
        for (int a = 0; a < d; ++a)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) resolution[i*n+j] += rows[a*n+i]*rows[a*n+j];
        if (!label) {
            memcpy(u,rows,(size_t)n*sizeof(double));
            CHECK(reduced_hamiltonian(p,ctx,u) == 0);
        } else {
            CHECK(d > 1 && multiplet(p,ir,label,d,u,rows) == 0);
        }
    }
    for (int k = 0; k < n*n; ++k) CHECK(close_value(resolution[k],k%(n+1) == 0));
    return 0;
}

int main(int argc, char **argv)
{
    CHECK(argc == 2 && (!strcmp(argv[1],"C20") || !strcmp(argv[1],"CH4")));
    const int ih = !strcmp(argv[1],"C20");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD,AIM_TEST_THREAD_COUNT);
    CHECK(ctx);
    double reference[10] = {0};
    for (int rotated = 0; rotated < 2; ++rotated) {
        cage *p = (cage *)calloc(1u,sizeof(*p));
        CHECK(p);
        p->ih = ih; p->n = ih ? 20 : 6; p->ng = ih ? 120 : 24;
        const int fail = geometry(p,rotated) || actions(p) || decompose(p,ctx);
        int mismatch = 0;
        if (!rotated) memcpy(reference,p->energy,sizeof(reference));
        else for (int k = 0; k < 10 && !fail; ++k) {
            if (!close_value(reference[k],p->energy[k])) {
                fprintf(stderr,"sector %d at original and rotated orientations %.15g %.15g\n",k,reference[k],p->energy[k]);
                mismatch = 1;
            }
        }
        aim_sym_rep_destroy(p->rep);
        aim_ints_sym_destroy(p->sy);
        aim_ints_destroy(p->in);
        aim_sym_group_free(&p->group);
        aim_wfn_destroy(p->w);
        free(p);
        if (fail || mismatch) { aim_ctx_destroy(ctx); return 1; }
    }
    aim_ctx_destroy(ctx);
    printf("%s full angular partners, CI and RDM covariance in both orientations\n",argv[1]);
    return 0;
}
