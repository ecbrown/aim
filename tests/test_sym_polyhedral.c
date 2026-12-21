/*
 * test_sym_polyhedral.c -- complete Ih (C20) and Td (CH4) partner spaces
 *
 * Exact ideal geometries, one native Gaussian shell per vertex. Methane
 * also has a carbon s and real spherical d shell. The two-electron
 * singlet and triplet models test representation and reduced integral paths.
 * They do not represent the neutral all-electron molecules.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_threads.h"
#include "aim_gasscf_multiroot.h"
#include "aim_gasscf_spin_projector.h"
#include "aim/gasscf_ensemble.h"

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

enum { TD_CI_ORB = 4, TD_CI_DET = 6 };

typedef struct td_ci_solver_context {
    aim_sym_rep_ci_projector_plan *projector;
    uint32_t det_a[TD_CI_DET];
    double h_det[TD_CI_DET * TD_CI_DET];
} td_ci_solver_context;

static int td_ci_det_index(const td_ci_solver_context *model, uint32_t mask)
{
    for (int i = 0; i < TD_CI_DET; ++i) if (model->det_a[i] == mask) return i;
    return -1;
}

static int td_ci_lower_count(uint32_t mask, int orbital)
{
    int count = 0;
    for (int i = 0; i < orbital; ++i) if (mask & (UINT32_C(1) << i)) ++count;
    return count;
}

static int td_ci_annihilate(uint32_t *mask, int orbital, int *sign)
{
    const uint32_t bit = UINT32_C(1) << orbital;
    if (!(*mask & bit)) return 0;
    if (td_ci_lower_count(*mask, orbital) & 1) *sign = -*sign;
    *mask &= ~bit;
    return 1;
}

static int td_ci_create(uint32_t *mask, int orbital, int *sign)
{
    const uint32_t bit = UINT32_C(1) << orbital;
    if (*mask & bit) return 0;
    if (td_ci_lower_count(*mask, orbital) & 1) *sign = -*sign;
    *mask |= bit;
    return 1;
}

static int td_ci_apply_one(uint32_t source, int p, int q, uint32_t *target, int *sign)
{
    int phase = 1;
    if (!td_ci_annihilate(&source, q, &phase) || !td_ci_create(&source, p, &phase)) return 0;
    *target = source;
    *sign = phase;
    return 1;
}

static int td_ci_apply_two(uint32_t source, int p, int q, int r, int s, uint32_t *target, int *sign)
{
    int phase = 1;
    if (!td_ci_annihilate(&source, q, &phase) || !td_ci_annihilate(&source, s, &phase) ||
        !td_ci_create(&source, r, &phase) || !td_ci_create(&source, p, &phase)) return 0;
    *target = source;
    *sign = phase;
    return 1;
}

static int32_t td_ci_h_apply(void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    const td_ci_solver_context *model = (const td_ci_solver_context *)context;
    if (!model || n_det != TD_CI_DET || n_vec < 1 || !in || !out) return AIM_ERR_ARG;
    for (int32_t root = 0; root < n_vec; ++root) {
        double x[TD_CI_DET];
        memcpy(x, in + (size_t)root * TD_CI_DET, sizeof(x));
        for (int32_t i = 0; i < TD_CI_DET; ++i) {
            double value = 0.0;
            for (int32_t j = 0; j < TD_CI_DET; ++j)
                value += model->h_det[(size_t)i * TD_CI_DET + (size_t)j] * x[j];
            out[(size_t)root * TD_CI_DET + (size_t)i] = value;
        }
    }
    return AIM_OK;
}

static int32_t td_ci_project(void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    td_ci_solver_context *model = (td_ci_solver_context *)context;
    if (!model || !model->projector) return AIM_ERR_ARG;
    return aim_sym_rep_ci_projector_callback(model->projector, n_det, n_vec, in, out);
}

static int td_ci_rdms(const td_ci_solver_context *model, int32_t n_state, const double *ci,
                      double *rdm1, double *rdm2)
{
    const size_t m2 = (size_t)TD_CI_ORB * TD_CI_ORB;
    memset(rdm1, 0, (size_t)n_state * m2 * sizeof(double));
    memset(rdm2, 0, (size_t)n_state * m2 * m2 * sizeof(double));
    for (int32_t state = 0; state < n_state; ++state) {
        const double *c = ci + (size_t)state * TD_CI_DET;
        double *g1 = rdm1 + (size_t)state * m2;
        double *g2 = rdm2 + (size_t)state * m2 * m2;
        for (int p = 0; p < TD_CI_ORB; ++p)
            for (int q = 0; q < TD_CI_ORB; ++q)
                for (int source = 0; source < TD_CI_DET; ++source) {
                    uint32_t target_mask = 0;
                    int sign = 1;
                    if (!td_ci_apply_one(model->det_a[source], p, q, &target_mask, &sign)) continue;
                    const int target = td_ci_det_index(model, target_mask);
                    if (target < 0) return 1;
                    g1[(size_t)p * TD_CI_ORB + (size_t)q] += sign * c[source] * c[target];
                }
        for (int p = 0; p < TD_CI_ORB; ++p)
            for (int q = 0; q < TD_CI_ORB; ++q)
                for (int r = 0; r < TD_CI_ORB; ++r)
                    for (int s = 0; s < TD_CI_ORB; ++s) {
                        const size_t index = ((size_t)p * TD_CI_ORB + (size_t)q) * m2 +
                                             (size_t)r * TD_CI_ORB + (size_t)s;
                        for (int source = 0; source < TD_CI_DET; ++source) {
                            uint32_t target_mask = 0;
                            int sign = 1;
                            if (!td_ci_apply_two(model->det_a[source], p, q, r, s, &target_mask, &sign)) continue;
                            const int target = td_ci_det_index(model, target_mask);
                            if (target < 0) return 1;
                            g2[index] += sign * c[source] * c[target];
                        }
                    }
    }
    return 0;
}

/* Exercise the actual multi-root CI callback solver on the Td T2 sector. The
 * effective one-electron matrix is the same reduced Coulomb/exchange operator
 * used above; the constant removes the frozen A1 orbital contribution. This
 * isolates exact sector membership without claiming a coupled GASSCF solve. */
static int td_solver_membership(const cage *p, int ir, const double *basis, const double *W,
                                const int32_t *space, const double *reference_energy,
                                const double *reference_rdm1, const double *reference_rdm2)
{
    td_ci_solver_context model;
    memset(&model, 0, sizeof(model));
    int32_t n_det = 0;
    for (int i = 0; i < TD_CI_ORB; ++i)
        for (int j = i + 1; j < TD_CI_ORB; ++j)
            model.det_a[n_det++] = (UINT32_C(1) << i) | (UINT32_C(1) << j);
    CHECK(n_det == TD_CI_DET);

    double h1[TD_CI_ORB * TD_CI_ORB] = {0};
    double frozen = 0.0;
    for (int i = 0; i < p->n; ++i)
        for (int j = 0; j < p->n; ++j) frozen += basis[i] * p->f[i * p->n + j] * basis[j];
    for (int a = 0; a < TD_CI_ORB; ++a)
        for (int b = 0; b < TD_CI_ORB; ++b)
            for (int i = 0; i < p->n; ++i)
                for (int j = 0; j < p->n; ++j)
                    h1[a * TD_CI_ORB + b] += basis[a * p->n + i] * p->f[i * p->n + j] *
                                                basis[b * p->n + j];
    for (int source = 0; source < TD_CI_DET; ++source) {
        model.h_det[(size_t)source * TD_CI_DET + (size_t)source] -= frozen;
        for (int q = 0; q < TD_CI_ORB; ++q)
            for (int r = 0; r < TD_CI_ORB; ++r) {
                uint32_t target_mask = 0;
                int sign = 1;
                if (!td_ci_apply_one(model.det_a[source], r, q, &target_mask, &sign)) continue;
                const int target = td_ci_det_index(&model, target_mask);
                CHECK(target >= 0);
                model.h_det[(size_t)target * TD_CI_DET + (size_t)source] +=
                    sign * h1[r * TD_CI_ORB + q];
            }
    }

    uint32_t beta[TD_CI_DET] = {0};
    double ci[MAX_DIM * TD_CI_DET] = {0}, solver_ci[3 * TD_CI_DET];
    double energy[MAX_DIM], weight[MAX_DIM];
    double solver_energy[3], solver_residual[3];
    int32_t family[MAX_DIM] = {0}, irrep[MAX_DIM], partner[MAX_DIM], labels[3] = {0, 1, 2};
    int32_t ordinals[3], root_labels[3], space4[TD_CI_ORB];
    double rdm1[MAX_DIM * TD_CI_ORB * TD_CI_ORB];
    double rdm2[MAX_DIM * TD_CI_ORB * TD_CI_ORB * TD_CI_ORB * TD_CI_ORB];
    double initial[3 * TD_CI_DET] = {0}, overlaps[3];
    memcpy(space4, space, sizeof(space4));
    for (int component = 0; component < 3; ++component) initial[(size_t)component * TD_CI_DET + (size_t)component] = 1.0;
    aim_sym_rep_ci_projector_plan *central = NULL;
    CHECK(aim_sym_rep_ci_projector_plan_create(p->rep, ir, TD_CI_ORB, TD_CI_DET, model.det_a, beta,
          space4, W, &central) == AIM_OK);
    model.projector = central;
    aim_gas_ci_multiroot_options options;
    memset(&options, 0, sizeof(options));
    options.n_roots = 3;
    options.n_initial_vectors = 3;
    options.initial_vectors = initial;
    options.initial_labels = labels;
    options.residual_tolerance = 1e-11;
    options.projector_tolerance = 1e-10;
    options.dense_limit = TD_CI_DET;
    aim_gas_ci_multiroot_report report;
    const int32_t solve_rc = aim_gas_ci_multiroot_solve(TD_CI_DET, td_ci_h_apply, td_ci_project, &model,
        &options, solver_energy, solver_ci, solver_residual, ordinals, root_labels, overlaps, &report);
    aim_sym_rep_ci_projector_plan_destroy(central);
    model.projector = NULL;
    CHECK(solve_rc == AIM_OK && report.used_dense && report.sector_dimension == 3 &&
          report.converged_roots == 3 && report.max_residual <= options.residual_tolerance);
    uint8_t seen_label[3] = {0}, seen_ordinal[3] = {0};
    for (int root = 0; root < 3; ++root) {
        const int component = root_labels[root];
        CHECK(component >= 0 && component < 3 && !seen_label[component]);
        CHECK(ordinals[root] >= 0 && ordinals[root] < 3 && !seen_ordinal[ordinals[root]]);
        CHECK(fabs(solver_energy[root] - reference_energy[0]) < 2e-9 && overlaps[root] > 1.0 - 1e-9);
        CHECK(isfinite(solver_residual[root]) && solver_residual[root] <= options.residual_tolerance);
        seen_label[component] = 1;
        seen_ordinal[ordinals[root]] = 1;
        energy[component] = solver_energy[root];
        memcpy(ci + (size_t)component * TD_CI_DET, solver_ci + (size_t)root * TD_CI_DET,
               TD_CI_DET * sizeof(double));
    }
    for (int component = 0; component < 3; ++component) {
        weight[component] = 1.0 / 3.0;
        family[component] = 0;
        irrep[component] = ir;
        partner[component] = component;
        aim_sym_rep_ci_projector_plan *component_plan = NULL;
        CHECK(aim_sym_rep_ci_component_projector_plan_create(p->rep, ir, component, TD_CI_ORB, TD_CI_DET,
              model.det_a, beta, space4, W, &component_plan) == AIM_OK);
        double projected[3 * TD_CI_DET];
        CHECK(aim_sym_rep_ci_projector_plan_apply(component_plan, 3, ci, projected) == AIM_OK);
        aim_sym_rep_ci_projector_plan_destroy(component_plan);
        for (int root = 0; root < 3; ++root)
            for (int k = 0; k < TD_CI_DET; ++k) {
                const double expected = root == component ? ci[(size_t)root * TD_CI_DET + (size_t)k] : 0.0;
                CHECK(fabs(projected[(size_t)root * TD_CI_DET + (size_t)k] - expected) < 1e-8);
            }
    }
    CHECK(td_ci_rdms(&model, 3, ci, rdm1, rdm2) == 0);
    for (int state = 0; state < 3; ++state) {
        double trace1 = 0.0, trace2 = 0.0;
        for (int p_orb = 0; p_orb < TD_CI_ORB; ++p_orb) {
            trace1 += rdm1[(size_t)state * TD_CI_ORB * TD_CI_ORB +
                           (size_t)p_orb * TD_CI_ORB + (size_t)p_orb];
            for (int r_orb = 0; r_orb < TD_CI_ORB; ++r_orb) {
                const size_t index = ((size_t)state * TD_CI_ORB * TD_CI_ORB +
                                      (size_t)p_orb * TD_CI_ORB + (size_t)p_orb) *
                                     TD_CI_ORB * TD_CI_ORB + (size_t)r_orb * TD_CI_ORB + (size_t)r_orb;
                trace2 += rdm2[index];
            }
        }
        CHECK(fabs(trace1 - 2.0) < 1e-10 && fabs(trace2 - 2.0) < 1e-10);
    }
    for (int i = 0; i < 3 * TD_CI_ORB * TD_CI_ORB; ++i)
        CHECK(fabs(rdm1[i] - reference_rdm1[i]) < 1e-9);
    for (int i = 0; i < 3 * TD_CI_ORB * TD_CI_ORB * TD_CI_ORB * TD_CI_ORB; ++i)
        CHECK(fabs(rdm2[i] - reference_rdm2[i]) < 1e-9);
    double defect = INFINITY;
    CHECK(aim_sym_rep_ci_multiplet_check(p->rep, TD_CI_ORB, TD_CI_DET, model.det_a, beta, space4, W,
          3, family, irrep, partner, ci, 1e-8, &defect) == AIM_OK && defect < 1e-8);
    CHECK(aim_sym_rep_multiplet_check(p->rep, TD_CI_ORB, W, 3, family, irrep, partner, energy, weight,
          rdm1, rdm2, 1e-8, &defect) == AIM_OK && defect < 1e-8);
    printf("  Td T2 solver membership: 3 components, 6 determinants, residual %.3e\n",
           report.max_residual);
    return 0;
}

/* Exact spin and Td projection ranks for the singlet A1 member of the mixed
 * ensemble. The six active orbitals transform as A1+E+T2, so their symmetric
 * square contains three A1 copies and leaves two CI tangent directions after
 * one normalized root is selected. */
static int td_singlet_a1_rank(const aim_sym_rep *rep, int ir_a1,
                              const int32_t orb_space[6], const double *U,
                              double *rank_out)
{
    enum { N_ORB = 6, N_DET = N_ORB * N_ORB };
    if (!rep || ir_a1 < 0 || !orb_space || !U || !rank_out) return 0;
    uint32_t det_a[N_DET], det_b[N_DET];
    int32_t count = 0;
    for (int32_t a = 0; a < N_ORB; ++a) for (int32_t b = 0; b < N_ORB; ++b) {
        det_a[count] = UINT32_C(1) << a;
        det_b[count] = UINT32_C(1) << b;
        ++count;
    }
    if (count != N_DET) return 0;
    aim_gas_spin_projector *spin = NULL;
    aim_sym_rep_ci_projector_plan *spatial = NULL;
    double identity[N_DET * N_DET] = {0};
    double spin_projected[N_DET * N_DET];
    double combined_projected[N_DET * N_DET];
    int ok = 0;
    int32_t rc = aim_gas_spin_projector_create(N_ORB, N_DET, det_a, det_b,
        1, 1, 0, 0.0, &spin);
    if (rc == AIM_OK && aim_gas_spin_projector_rank(spin) != 21) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) rc = aim_sym_rep_ci_projector_plan_create(rep, ir_a1, N_ORB, N_DET,
        det_a, det_b, orb_space, U, &spatial);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < N_DET; ++i) identity[(size_t)i * N_DET + (size_t)i] = 1.0;
        rc = aim_gas_spin_projector_apply(spin, N_DET, N_DET, identity, spin_projected);
    }
    if (rc == AIM_OK) rc = aim_sym_rep_ci_projector_plan_apply(
        spatial, N_DET, spin_projected, combined_projected);
    if (rc == AIM_OK) {
        double rank = 0.0;
        for (int32_t i = 0; i < N_DET; ++i)
            rank += combined_projected[(size_t)i * N_DET + (size_t)i];
        *rank_out = rank;
        ok = isfinite(rank) && fabs(rank - 3.0) < 1e-8;
    }
    aim_sym_rep_ci_projector_plan_destroy(spatial);
    aim_gas_spin_projector_destroy(spin);
    return ok;
}

/* The Td-adapted active A1 and secondary A1 copies must leave at least one
 * nonzero symmetry-invariant interspace orbital generator. */
static int td_has_invariant_interspace_rotation(
    aim_gas_sym *sym, const double *S, const double C[100])
{
    enum { N_MO = 10, N_ACTIVE = 6 };
    const int32_t orb_space[N_MO] = {0, 0, 0, 0, 0, 0, 1, 1, 1, 1};
    double adapted_C[N_MO * N_MO];
    memcpy(adapted_C, C, sizeof(adapted_C));
    if (aim_gas_sym_adapt(sym, S, N_MO, 0, N_ACTIVE, orb_space, adapted_C) != AIM_OK) return 0;
    double gamma1[N_ACTIVE * N_ACTIVE] = {0};
    double K[N_MO * N_MO] = {0};
    for (int32_t p = 0; p < N_ACTIVE; ++p) gamma1[(size_t)p * N_ACTIVE + (size_t)p] = 1.0;
    double defect = INFINITY;
    const int32_t n_projected_ops = aim_gas_sym_proj_prepare(
        sym, S, N_MO, 0, N_ACTIVE, orb_space, adapted_C, gamma1, &defect);
    if (n_projected_ops <= 1 || !isfinite(defect) || defect > 1e-8) return 0;
    for (int32_t p = 0; p < N_ACTIVE; ++p) for (int32_t q = N_ACTIVE; q < N_MO; ++q) {
        memset(K, 0, sizeof(K));
        K[(size_t)p * N_MO + (size_t)q] = 1.0;
        K[(size_t)q * N_MO + (size_t)p] = -1.0;
        if (aim_gas_sym_proj_apply(sym, K) != AIM_OK) return 0;
        double norm2 = 0.0;
        for (size_t i = 0u; i < N_MO * N_MO; ++i) norm2 += K[i] * K[i];
        if (norm2 > 1e-12) return 1;
    }
    return 0;
}

static int td_state_rdm_traces(const aim_wfn *wfn, int32_t two_spin_S)
{
    if (!wfn || !wfn->has_spin_1rdm || wfn->spin_two_S != two_spin_S) return 0;
    aim_rdm_archive *archive = NULL;
    if (aim_wfn_rdm_archive_copy(wfn, &archive) != AIM_OK || !archive) return 0;
    int have_one = 0, have_two = 0, ok = 1;
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive) && ok; ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) { ok = 0; break; }
        if (strcmp(record.density_kind, "state_expectation") != 0) continue;
        if (record.rank == 1) {
            have_one = record.trace_verified && record.has_trace && record.has_expected_trace &&
                fabs(record.trace_real - 2.0) < 1e-8 && fabs(record.expected_trace_real - 2.0) < 1e-8;
        } else if (record.rank == 2) {
            have_two = record.trace_verified && record.has_trace && record.has_expected_trace &&
                fabs(record.trace_real - 2.0) < 1e-8 && fabs(record.expected_trace_real - 2.0) < 1e-8;
        }
    }
    aim_rdm_archive_destroy(archive);
    return ok && have_one && have_two;
}

static int td_aggregate_rdm_traces(const aim_wfn *wfn)
{
    if (!wfn) return 0;
    aim_rdm_archive *archive = NULL;
    if (aim_wfn_rdm_archive_copy(wfn, &archive) != AIM_OK || !archive) return 0;
    int have_one = 0, have_two = 0, ok = 1;
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive) && ok; ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) { ok = 0; break; }
        if (strcmp(record.density_kind, "ensemble_average") != 0) continue;
        if (record.rank == 1)
            have_one = record.trace_verified && record.has_trace && fabs(record.trace_real - 2.0) < 1e-8;
        else if (record.rank == 2)
            have_two = record.trace_verified && record.has_trace && fabs(record.trace_real - 2.0) < 1e-8;
    }
    aim_rdm_archive_destroy(archive);
    return ok && have_one && have_two;
}

static int td_mixed_spin_hvp_equivalence(
    aim_ctx *ctx, aim_wfn *seed,
    const aim_gasscf_ensemble_symmetry_identity *a1_identity,
    const aim_gasscf_ensemble_symmetry_identity *t2_identity,
    const aim_gasscf_spec *common)
{
    if (!ctx || !seed || !a1_identity || !t2_identity || !common) return 1;
    aim_gasscf_state_request requests[4];
    memset(requests, 0, sizeof(requests));
    requests[0] = (aim_gasscf_state_request){
        .has_state_id = 1, .state_id = 699,
        .has_multiplicity = 1, .multiplicity = 1,
        .symmetry_group = a1_identity->symmetry_group,
        .symmetry_fingerprint = a1_identity->symmetry_fingerprint,
        .irrep = a1_identity->irrep,
        .irrep_dimension = a1_identity->irrep_dimension, .irrep_component = 0,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
        .raw_weight = 2.0, .selected = 0
    };
    for (int32_t component = 0; component < 3; ++component) {
        requests[component + 1] = (aim_gasscf_state_request){
            .has_state_id = 1, .state_id = 700 + component,
            .has_multiplicity = 1, .multiplicity = 3,
            .symmetry_group = t2_identity->symmetry_group,
            .symmetry_fingerprint = t2_identity->symmetry_fingerprint,
            .irrep = t2_identity->irrep,
            .irrep_dimension = t2_identity->irrep_dimension, .irrep_component = component,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
            .raw_weight = 1.0, .selected = component == 0
        };
    }
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 1};
    aim_gasscf_ensemble_spec *spec = NULL;
    const int32_t spec_rc = aim_gasscf_ensemble_spec_create(common, 4u, requests, &options, &spec);
    if (spec_rc != AIM_OK || !spec) {
        fprintf(stderr, "Td mixed singlet/triplet HVP equivalence spec failed\n");
        aim_gasscf_ensemble_spec_destroy(spec);
        return 1;
    }
    aim_gasscf_ensemble_report report = {0};
    aim_gasscf_ensemble_result *result = NULL;
    int64_t comparisons = 0;
    double maximum_defect = INFINITY;
    int32_t saw_orbital = 0, saw_ci = 0;
    int64_t explicit_calls = 0;
    double explicit_maximum_defect = INFINITY;
    double explicit_masked_effect = 0.0;
    int32_t explicit_saw_subgroup = 0, explicit_saw_parent_mixing = 0;
    int64_t symmetry_checks = 0;
    double symmetry_maximum_defect = INFINITY;
    aim_gasscf_test_hvp_reference_verify_begin(ctx);
    result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
    const int32_t verify_rc = aim_gasscf_test_hvp_reference_verify_end(
        ctx, &comparisons, &maximum_defect, &saw_orbital, &saw_ci,
        &explicit_calls, &explicit_maximum_defect, &explicit_masked_effect,
        &explicit_saw_subgroup, &explicit_saw_parent_mixing,
        &symmetry_checks, &symmetry_maximum_defect);
    if (verify_rc != AIM_OK || !result || !report.converged || !report.symmetry_restored ||
        report.n_states != 4u || report.n_active_electrons != 2 ||
        !report.has_orbital_grad_max || report.orbital_grad_max > common->grad_tol ||
        !aim_gasscf_ensemble_result_aggregate_wfn(result) ||
        comparisons < 1 || !saw_orbital || !saw_ci || maximum_defect > 2e-10 ||
        symmetry_checks < 1 || symmetry_maximum_defect > 2e-8) {
        fprintf(stderr,
            "Td mixed-spin fused/reference HVP failed: status=%d result=%d restored=%d roots=%zu "
            "calls=%lld orb=%d ci=%d defect=%.3e symmetric=%lld/%.3e subgroup-oracle=%lld/%d/%d/%.3e mask-effect=%.3e detail=%s\n",
            (int)verify_rc, result != NULL, report.symmetry_restored, report.n_states,
            (long long)comparisons, (int)saw_orbital, (int)saw_ci, maximum_defect,
            (long long)symmetry_checks, symmetry_maximum_defect,
            (long long)explicit_calls, (int)explicit_saw_subgroup,
            (int)explicit_saw_parent_mixing, explicit_maximum_defect, explicit_masked_effect, report.detail);
        aim_gasscf_ensemble_result_destroy(result);
        aim_gasscf_ensemble_spec_destroy(spec);
        return 1;
    }
    double triplet_energy = 0.0;
    for (size_t i = 0; i < 4u; ++i) {
        aim_gasscf_ensemble_state_info info;
        if (aim_gasscf_ensemble_result_state_info(result, i, &info) != AIM_OK ||
            !info.solved || !info.converged || info.status != AIM_OK ||
            !info.has_physical_energy || !info.has_s2_expectation ||
            !info.has_resolved_sector_ordinal || info.resolved_sector_ordinal != 0) {
            fprintf(stderr, "Td mixed-spin HVP state %zu lost its converged root identity\n", i);
            aim_gasscf_ensemble_result_destroy(result);
            aim_gasscf_ensemble_spec_destroy(spec);
            return 1;
        }
        const double expected_weight = i == 0u ? 0.4 : 0.2;
        const double expected_s2 = i == 0u ? 0.0 : 2.0;
        const aim_gasscf_ensemble_symmetry_identity *expected_identity = i == 0u ? a1_identity : t2_identity;
        const char *expected_irrep = expected_identity->irrep;
        if (!info.resolved_irrep || strcmp(info.resolved_irrep, expected_irrep) != 0 ||
            !info.resolved_symmetry_group || strcmp(info.resolved_symmetry_group, "Td") != 0 ||
            !info.resolved_symmetry_fingerprint ||
            strcmp(info.resolved_symmetry_fingerprint, expected_identity->symmetry_fingerprint) != 0 ||
            info.state_id != (i == 0u ? 699 : 699 + (int64_t)i) ||
            !info.has_multiplicity || info.multiplicity != (i == 0u ? 1 : 3) ||
            fabs(info.raw_weight - (i == 0u ? 2.0 : 1.0)) > 1e-14 ||
            fabs(info.normalized_weight - expected_weight) > 2e-14 ||
            fabs(info.s2_expectation - expected_s2) > 1e-8 ||
            (i == 0u ? info.irrep_dimension != 1 || info.irrep_component != 0
                     : info.irrep_dimension != 3 || info.irrep_component != (int32_t)(i - 1u))) {
            fprintf(stderr, "Td mixed-spin HVP state %zu changed its exact spin/irrep/weight identity\n", i);
            aim_gasscf_ensemble_result_destroy(result);
            aim_gasscf_ensemble_spec_destroy(spec);
            return 1;
        }
        if (i == 1u) triplet_energy = info.physical_energy_hartree;
        if (i > 1u && fabs(info.physical_energy_hartree - triplet_energy) > 2e-8) {
            fprintf(stderr, "Td mixed-spin complete T2 partner energies split\n");
            aim_gasscf_ensemble_result_destroy(result);
            aim_gasscf_ensemble_spec_destroy(spec);
            return 1;
        }
    }
    if (explicit_calls < 1 || !explicit_saw_subgroup ||
        !explicit_saw_parent_mixing || explicit_maximum_defect > 2e-10 || explicit_masked_effect <= 1e-10) {
        fprintf(stderr,
            "Td subgroup full-contraction oracle missing: calls=%lld proper=%d parent-mixing=%d defect=%.3e mask-effect=%.3e\n",
            (long long)explicit_calls, (int)explicit_saw_subgroup,
            (int)explicit_saw_parent_mixing, explicit_maximum_defect, explicit_masked_effect);
        aim_gasscf_ensemble_result_destroy(result);
        aim_gasscf_ensemble_spec_destroy(spec);
        return 1;
    }
    printf("  Td mixed singlet A1 + equal-weight triplet T2: %lld fused/reference HVP comparisons, max defect %.3e",
           (long long)comparisons, maximum_defect);
    printf("; %lld projected-HVP bilinear checks, max defect %.3e",
           (long long)symmetry_checks, symmetry_maximum_defect);
    printf("; %lld explicit subgroup frame/derivative contractions, max defect %.3e, masked effect %.3e",
        (long long)explicit_calls, explicit_maximum_defect, explicit_masked_effect);
    putchar('\n');
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    return 0;
}


/* Run the production joint orbital/CI ensemble solver on a formal CH4^(8+)
 * CASSCF(2,6) finite-basis model. The active orbital span is the carbon-centred s+d
 * block, A1 + E + T2; the orthogonal complement is the four hydrogen s
 * functions, A1 + T2. A two-electron triplet in the six active orbitals has
 * 15 determinants and two independent T2 copies, so each selected component
 * has a nonzero CI tangent. Its mixed-spin companion adds a singlet A1 root
 * with three exact spin-and-spatial CI copies. These are symmetry/Newton
 * controls, not neutral methane energy calculations. */
static int td_joint_gasscf(aim_ctx *ctx, const cage *p)
{
    enum { TD_NAO = 10, TD_ACTIVE = 6, TD_DET = 15 };
    const double Z[5] = {6, 1, 1, 1, 1};
    const int32_t shell_atom[6] = {0, 0, 1, 2, 3, 4};
    const int32_t shell_l[6] = {0, 2, 0, 0, 0, 0};
    const int32_t shell_nprim[6] = {1, 1, 1, 1, 1, 1};
    const double exponent[6] = {1.2, 0.8, 0.5, 0.5, 0.5, 0.5};
    const double contraction[6] = {1, 1, 1, 1, 1, 1};
    double occupations[TD_NAO] = {1, 1};
    double C[TD_NAO * TD_NAO] = {0};
    double SC[TD_NAO * TD_NAO] = {0};
    double S[TD_NAO * TD_NAO] = {0};
    double T[TD_NAO * TD_NAO] = {0};
    double V[TD_NAO * TD_NAO] = {0};
    double h[TD_NAO * TD_NAO] = {0};
    double vector[TD_NAO], Svector[TD_NAO];
    for (int32_t i = 0; i < TD_ACTIVE; ++i)
        memcpy(C + (size_t)i * TD_NAO, p->C + (size_t)i * TD_NAO,
               TD_NAO * sizeof(double));
    for (int32_t i = 0; i < TD_ACTIVE; ++i)
        for (int32_t nu = 0; nu < TD_NAO; ++nu)
            for (int32_t k = 0; k < TD_NAO; ++k)
                SC[(size_t)i * TD_NAO + (size_t)nu] +=
                    p->S[(size_t)nu * TD_NAO + (size_t)k] * C[(size_t)i * TD_NAO + (size_t)k];

    int32_t row = TD_ACTIVE;
    for (int32_t mu = TD_ACTIVE; mu < TD_NAO; ++mu, ++row) {
        memset(vector, 0, sizeof(vector));
        vector[mu] = 1.0;
        for (int32_t nu = 0; nu < TD_NAO; ++nu)
            Svector[nu] = p->S[(size_t)nu * TD_NAO + (size_t)mu];
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t j = 0; j < row; ++j) {
                double dot = 0.0;
                for (int32_t nu = 0; nu < TD_NAO; ++nu)
                    dot += C[(size_t)j * TD_NAO + (size_t)nu] * Svector[nu];
                for (int32_t nu = 0; nu < TD_NAO; ++nu) {
                    vector[nu] -= dot * C[(size_t)j * TD_NAO + (size_t)nu];
                    Svector[nu] -= dot * SC[(size_t)j * TD_NAO + (size_t)nu];
                }
            }
        }
        double norm2 = 0.0;
        for (int32_t nu = 0; nu < TD_NAO; ++nu) norm2 += vector[nu] * Svector[nu];
        if (!(norm2 > 1e-10) || !isfinite(norm2)) {
            fprintf(stderr, "Td formal seed could not complete the hydrogen orbital complement\n");
            return 1;
        }
        const double inv_norm = 1.0 / sqrt(norm2);
        for (int32_t nu = 0; nu < TD_NAO; ++nu) {
            C[(size_t)row * TD_NAO + (size_t)nu] = inv_norm * vector[nu];
            SC[(size_t)row * TD_NAO + (size_t)nu] = inv_norm * Svector[nu];
        }
    }

    for (int32_t i = 0; i < TD_NAO; ++i) for (int32_t j = 0; j < TD_NAO; ++j) {
        double overlap = 0.0;
        for (int32_t nu = 0; nu < TD_NAO; ++nu)
            overlap += C[(size_t)i * TD_NAO + (size_t)nu] * SC[(size_t)j * TD_NAO + (size_t)nu];
        if (fabs(overlap - (i == j ? 1.0 : 0.0)) > 2e-9) {
            fprintf(stderr, "Td formal seed overlap defect %.3e at %d,%d\n", overlap - (i == j ? 1.0 : 0.0), i, j);
            return 1;
        }
    }

    aim_wfn *seed = aim_wfn_create_gto(5, Z, p->xyz, 6, shell_atom, shell_l, shell_nprim,
                                       exponent, contraction, 0, 1, TD_NAO, occupations, C);
    aim_ints *ints = NULL;
    aim_gas_sym *sym = NULL;
    aim_sym_rep *rep = NULL;
    double *U = NULL;
    aim_sym_rep_ci_projector_plan *component_plan = NULL;
    aim_gasscf_ensemble_symmetry_catalog *identity_catalog = NULL;
    aim_gasscf_ensemble_spec *spec = NULL;
    aim_gasscf_ensemble_result *result = NULL;
    aim_gasscf_ensemble_spec *mixed_spec = NULL;
    aim_gasscf_ensemble_result *mixed_result = NULL;
    int status = 1;
    if (!seed || seed->nao != TD_NAO || fabs(seed->nelec - 2.0) > 1e-12) {
        fprintf(stderr, "Td formal two-electron seed creation failed\n");
        goto done;
    }
    if (aim_md_int1e(seed, S, T, V) != AIM_OK) {
        fprintf(stderr, "Td formal seed one-electron integral construction failed: %s\n", aim_last_error_detail());
        goto done;
    }
    double overlap_defect = 0.0;
    for (int32_t k = 0; k < TD_NAO * TD_NAO; ++k)
        overlap_defect = fmax(overlap_defect, fabs(S[k] - p->S[k]));
    if (overlap_defect > 1e-11) {
        fprintf(stderr, "Td formal seed overlap changed from the verified methane basis: %.3e\n", overlap_defect);
        goto done;
    }
    for (int32_t k = 0; k < TD_NAO * TD_NAO; ++k) h[k] = T[k] + V[k];
    ints = aim_ints_create(seed);
    if (!ints) {
        fprintf(stderr, "Td formal seed integral-plan construction failed\n");
        goto done;
    }
    sym = aim_gas_sym_create(ctx, seed, ints, S, h);
    const aim_gasscf_sym_report *sym_report = aim_gas_sym_report_get(sym);
    if (!sym || !sym_report || strcmp(sym_report->label, "Td") != 0 ||
        sym_report->n_found != 24 || sym_report->n_basis != 24 || sym_report->n_verified != 24) {
        fprintf(stderr, "Td production integral group not certified (label=%s found/basis/verified=%d/%d/%d)\n",
                sym_report ? sym_report->label : "none", sym_report ? sym_report->n_found : 0,
                sym_report ? sym_report->n_basis : 0, sym_report ? sym_report->n_verified : 0);
        goto done;
    }
    int32_t n_ops = 0;
    if (aim_gas_sym_active_rep_actions(sym, TD_ACTIVE, TD_NAO, S, C, &U, &n_ops) != AIM_OK || n_ops != 24 ||
        aim_gas_sym_rep_create(sym, &rep) != AIM_OK || !rep) {
        fprintf(stderr, "Td production orbital action rejected the closed A1+E+T2 active span\n");
        goto done;
    }

    int ref_a1 = -1, ref_e = -1, ref_t2 = -1;
    for (int ir = 0; ir < aim_sym_rep_n_irrep(p->rep); ++ir) {
        const int label = identify(p, ir);
        if (label == 0) ref_a1 = ir;
        else if (label == 2) ref_e = ir;
        else if (label == 4) ref_t2 = ir;
    }
    int ir_a1 = -1, ir_e = -1, ir_t2 = -1;
    const int n_irrep = aim_sym_rep_n_irrep(rep);
    for (int ir = 0; ir < n_irrep; ++ir) {
        const int dim = aim_sym_rep_irrep_dim(rep, ir);
        const int refs[3] = {ref_a1, ref_e, ref_t2};
        int *found[3] = {&ir_a1, &ir_e, &ir_t2};
        const int dims[3] = {1, 2, 3};
        for (int t = 0; t < 3; ++t) {
            if (dim != dims[t] || refs[t] < 0) continue;
            int same = 1;
            for (int op = 0; op < 24 && same; ++op) {
                double a = 0.0, b = 0.0;
                if (aim_sym_rep_character(rep, ir, op, &a) != AIM_OK ||
                    aim_sym_rep_character(p->rep, refs[t], op, &b) != AIM_OK || fabs(a - b) > 1e-9) same = 0;
            }
            if (same) *found[t] = ir;
        }
    }
    if (ir_a1 < 0 || ir_e < 0 || ir_t2 < 0) {
        fprintf(stderr, "Td production representation did not resolve A1, E, and T2\n");
        goto done;
    }
    int irrep_count[10] = {0};
    for (int ir = 0; ir < n_irrep; ++ir) {
        double multiplicity = 0.0;
        for (int op = 0; op < 24; ++op) {
            double chi = 0.0, trace = 0.0;
            if (aim_sym_rep_character(rep, ir, op, &chi) != AIM_OK) goto done;
            for (int i = 0; i < TD_ACTIVE; ++i)
                trace += U[(size_t)op * TD_ACTIVE * TD_ACTIVE + (size_t)i * TD_ACTIVE + (size_t)i];
            multiplicity += chi * trace / 24.0;
        }
        const long rounded = lround(multiplicity);
        if (rounded < 0 || rounded > 9 || fabs(multiplicity - (double)rounded) > 1e-8) {
            fprintf(stderr, "Td active character is not a complete finite-group representation\n");
            goto done;
        }
        irrep_count[ir] = (int)rounded;
    }
    for (int ir = 0; ir < n_irrep; ++ir) {
        const int expected = ir == ir_a1 || ir == ir_e || ir == ir_t2 ? 1 : 0;
        if (irrep_count[ir] != expected) {
            fprintf(stderr, "Td active span is not A1+E+T2 (irrep %d multiplicity %d, expected %d)\n",
                    ir, irrep_count[ir], expected);
            goto done;
        }
    }

    uint32_t det_a[TD_DET], det_b[TD_DET] = {0};
    int32_t orb_space[TD_ACTIVE] = {0};
    int32_t nd = 0;
    for (int32_t a = 0; a < TD_ACTIVE; ++a) for (int32_t b = a + 1; b < TD_ACTIVE; ++b)
        det_a[nd++] = (UINT32_C(1) << a) | (UINT32_C(1) << b);
    if (nd != TD_DET) {
        fprintf(stderr, "Td formal triplet determinant count is not 15\n");
        goto done;
    }
    double identity[TD_DET * TD_DET] = {0}, projected[TD_DET * TD_DET];
    for (int32_t i = 0; i < TD_DET; ++i) identity[(size_t)i * TD_DET + (size_t)i] = 1.0;
    for (int component = 0; component < 3; ++component) {
        int32_t rc = aim_sym_rep_ci_component_projector_plan_create(rep, ir_t2, component,
            TD_ACTIVE, TD_DET, det_a, det_b, orb_space, U, &component_plan);
        if (rc == AIM_OK) rc = aim_sym_rep_ci_projector_plan_apply(component_plan, TD_DET, identity, projected);
        aim_sym_rep_ci_projector_plan_destroy(component_plan);
        component_plan = NULL;
        double rank = 0.0;
        if (rc == AIM_OK) for (int32_t i = 0; i < TD_DET; ++i)
            rank += projected[(size_t)i * TD_DET + (size_t)i];
        if (rc != AIM_OK || fabs(rank - 2.0) > 1e-8) {
            fprintf(stderr, "Td T2 component %d projector rank %.8g, expected 2\n", component, rank);
            goto done;
        }
    }

    char expected_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    char expected_token[AIM_SYM_REP_IDENTITY_CAP];
    int32_t expected_dimension = 0, expected_partner_count = 0;
    if (aim_sym_rep_identity(rep, ir_t2, expected_fingerprint, sizeof(expected_fingerprint), expected_token,
        sizeof(expected_token), &expected_dimension, &expected_partner_count) != AIM_OK ||
        expected_dimension != 3 || expected_partner_count != expected_dimension ||
        aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &identity_catalog) != AIM_OK || !identity_catalog ||
        aim_gasscf_ensemble_symmetry_catalog_operation_count(identity_catalog) != 24 ||
        aim_gasscf_ensemble_symmetry_catalog_irrep_count(identity_catalog) != (size_t)n_irrep) {
        fprintf(stderr, "Td public production identity catalog could not be resolved\n");
        goto done;
    }
    aim_gasscf_ensemble_symmetry_identity t2_identity;
    memset(&t2_identity, 0, sizeof(t2_identity));
    int have_t2_identity = 0;
    aim_gasscf_ensemble_symmetry_identity public_identity;
    for (int32_t ir = 0; ir < n_irrep; ++ir) {
        if (aim_gasscf_ensemble_symmetry_catalog_identity(identity_catalog, (size_t)ir, &public_identity) != AIM_OK ||
            !public_identity.symmetry_group || !public_identity.symmetry_fingerprint || !public_identity.irrep) {
            fprintf(stderr, "Td public production identity catalog returned an invalid entry\n");
            goto done;
        }
        if (strcmp(public_identity.irrep, expected_token) == 0) {
            t2_identity = public_identity;
            have_t2_identity = 1;
        }
    }
    if (!have_t2_identity || strcmp(t2_identity.symmetry_group, "Td") != 0 ||
        strcmp(t2_identity.symmetry_fingerprint, expected_fingerprint) != 0 ||
        t2_identity.irrep_dimension != 3 || t2_identity.partner_count != 3 ||
        t2_identity.component_count != 3) {
        fprintf(stderr, "Td public T2 identity differs from the production representation used by the solver\n");
        goto done;
    }
    aim_gasscf_state_request requests[3];
    memset(requests, 0, sizeof(requests));
    for (int32_t component = 0; component < 3; ++component) {
        requests[component] = (aim_gasscf_state_request){
            .has_state_id = 1, .state_id = 700 + component,
            .has_multiplicity = 1, .multiplicity = 3,
            .symmetry_group = t2_identity.symmetry_group,
            .symmetry_fingerprint = t2_identity.symmetry_fingerprint,
            .irrep = t2_identity.irrep,
            .irrep_dimension = t2_identity.irrep_dimension, .irrep_component = component,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
            .raw_weight = 1.0, .selected = component == 0
        };
    }
    const aim_gasscf_spec common = {
        .multiplicity = 0, .n_inactive = 0, .n_gas = 1,
        .gas_norb = {TD_ACTIVE}, .cum_min = {2}, .cum_max = {2},
        .max_iterations = 80, .grad_tol = 1e-5
    };
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 1};
    if (aim_gasscf_ensemble_spec_create(&common, 3u, requests, &options, &spec) != AIM_OK) {
        fprintf(stderr, "Td formal state-averaged request construction failed\n");
        goto done;
    }
    aim_gasscf_ensemble_report report = {0};
    result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
    if (!result) {
        fprintf(stderr, "Td formal coupled ensemble failed: %s (%s)\n",
                report.detail, aim_last_error_detail());
        goto done;
    }
    if (!report.converged || !report.symmetry_restored || report.iterations < 1 || report.n_states != 3u ||
        report.n_inactive != 0 ||
        report.n_active_orbitals != TD_ACTIVE || report.n_active_electrons != 2 ||
        !report.has_orbital_grad_max || report.orbital_grad_max > common.grad_tol ||
        !aim_gasscf_ensemble_result_aggregate_wfn(result)) {
        fprintf(stderr, "Td formal coupled ensemble report failed: converged=%d restored=%d it=%d Nact=%d grad=%.3e\n",
                report.converged, report.symmetry_restored, report.iterations,
                report.n_active_electrons, report.orbital_grad_max);
        goto done;
    }
    double energy[3] = {0};
    for (size_t component = 0; component < 3u; ++component) {
        aim_gasscf_ensemble_state_info info;
        if (aim_gasscf_ensemble_result_state_info(result, component, &info) != AIM_OK ||
            !info.solved || !info.converged || info.status != AIM_OK ||
            !info.has_physical_energy || !info.has_s2_expectation || fabs(info.s2_expectation - 2.0) > 1e-8 ||
            !info.has_root_follow_overlap || info.root_follow_overlap < 0.5 ||
            !info.has_resolved_sector_ordinal || info.resolved_sector_ordinal != 0 ||
            !info.resolved_irrep || strcmp(info.resolved_irrep, t2_identity.irrep) != 0 ||
            info.irrep_dimension != 3 || info.irrep_component != (int32_t)component) {
            fprintf(stderr, "Td formal component %zu did not retain its exact T2/spin/root identity\n", component);
            goto done;
        }
        energy[component] = info.physical_energy_hartree;
    }
    if (fabs(energy[0] - energy[1]) > 2e-8 || fabs(energy[0] - energy[2]) > 2e-8) {
        fprintf(stderr, "Td formal T2 component energies split: %.12f %.12f %.12f\n",
                energy[0], energy[1], energy[2]);
        goto done;
    }

    /* The second production solve combines a scalar singlet with the complete
     * equal-weight triplet partner family. Both exact spin sectors share the
     * same Td-closed orbitals and nonzero interspace rotation space. */
    char singlet_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    char singlet_irrep[AIM_SYM_REP_IDENTITY_CAP];
    int32_t singlet_dimension = 0, singlet_partners = 0;
    double singlet_rank = 0.0;
    aim_gasscf_ensemble_symmetry_identity singlet_identity;
    memset(&singlet_identity, 0, sizeof(singlet_identity));
    const int singlet_identity_ok =
        aim_sym_rep_identity(rep, ir_a1, singlet_fingerprint, sizeof(singlet_fingerprint),
            singlet_irrep, sizeof(singlet_irrep), &singlet_dimension, &singlet_partners) == AIM_OK &&
        singlet_dimension == 1 && singlet_partners == 1;
    const int singlet_rank_ok = singlet_identity_ok &&
        td_singlet_a1_rank(rep, ir_a1, orb_space, U, &singlet_rank);
    const int orbital_rotation_ok = td_has_invariant_interspace_rotation(sym, S, C);
    if (!singlet_rank_ok || !orbital_rotation_ok) {
        fprintf(stderr, "Td mixed-spin preflight failed (singlet rank=%.8g, rank_ok=%d, invariant orbital rotation=%d)\n",
                singlet_rank, singlet_rank_ok, orbital_rotation_ok);
        goto done;
    }
    int have_singlet_identity = 0;
    for (int32_t ir = 0; ir < n_irrep; ++ir) {
        aim_gasscf_ensemble_symmetry_identity identity;
        if (aim_gasscf_ensemble_symmetry_catalog_identity(identity_catalog, (size_t)ir, &identity) != AIM_OK ||
            !identity.symmetry_group || !identity.symmetry_fingerprint || !identity.irrep) {
            fprintf(stderr, "Td public catalog failed while resolving its singlet A1 identity\n");
            goto done;
        }
        if (strcmp(identity.irrep, singlet_irrep) == 0) {
            singlet_identity = identity;
            have_singlet_identity = 1;
        }
    }
    if (!have_singlet_identity || strcmp(singlet_identity.symmetry_group, "Td") != 0 ||
        strcmp(singlet_identity.symmetry_fingerprint, singlet_fingerprint) != 0 ||
        singlet_identity.irrep_dimension != 1 || singlet_identity.partner_count != 1 ||
        singlet_identity.component_count != 1) {
        fprintf(stderr, "Td public singlet A1 identity differs from the production representation\n");
        goto done;
    }
    aim_gasscf_state_request mixed_requests[4];
    memset(mixed_requests, 0, sizeof(mixed_requests));
    mixed_requests[0] = (aim_gasscf_state_request){
        .has_state_id = 1, .state_id = 800,
        .has_multiplicity = 1, .multiplicity = 1,
        .symmetry_group = singlet_identity.symmetry_group,
        .symmetry_fingerprint = singlet_identity.symmetry_fingerprint, .irrep = singlet_identity.irrep,
        .irrep_dimension = 1, .irrep_component = 0,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
        .raw_weight = 2.0, .selected = 1
    };
    for (int32_t component = 0; component < 3; ++component) {
        mixed_requests[component + 1] = requests[component];
        mixed_requests[component + 1].state_id = 810 + component;
        mixed_requests[component + 1].raw_weight = 1.0;
        mixed_requests[component + 1].selected = 0;
    }
    aim_gasscf_ensemble_spec *incomplete_spec = NULL;
    const int32_t incomplete_rc = aim_gasscf_ensemble_spec_create(
        &common, 3u, mixed_requests, &options, &incomplete_spec);
    if (incomplete_rc != AIM_ERR_UNSUPPORTED || incomplete_spec) {
        fprintf(stderr, "Td mixed-spin request accepted an incomplete T2 partner family (status %d)\n",
                (int)incomplete_rc);
        aim_gasscf_ensemble_spec_destroy(incomplete_spec);
        goto done;
    }
    if (aim_gasscf_ensemble_spec_create(&common, 4u, mixed_requests, &options, &mixed_spec) != AIM_OK) {
        fprintf(stderr, "Td mixed-spin exact sector request construction failed\n");
        goto done;
    }
    aim_gasscf_ensemble_report mixed_report = {0};
    mixed_result = aim_wfn_run_gasscf_ensemble(ctx, seed, mixed_spec, &mixed_report);
    if (!mixed_result) {
        fprintf(stderr, "Td mixed-spin coupled ensemble failed: %s (%s)\n",
                mixed_report.detail, aim_last_error_detail());
        goto done;
    }
    if (!mixed_report.converged || !mixed_report.symmetry_restored || mixed_report.iterations < 1 ||
        mixed_report.n_states != 4u || !mixed_report.has_aggregate_energy ||
        !mixed_report.has_orbital_grad_max ||
        mixed_report.orbital_grad_max > common.grad_tol ||
        !td_aggregate_rdm_traces(aim_gasscf_ensemble_result_aggregate_wfn(mixed_result))) {
        fprintf(stderr, "Td mixed-spin report failed: converged=%d restored=%d it=%d grad=%.3e\n",
                mixed_report.converged, mixed_report.symmetry_restored,
                mixed_report.iterations, mixed_report.orbital_grad_max);
        goto done;
    }
    double expected_aggregate_energy = 0.0;
    double mixed_triplet_energy[3] = {0.0, 0.0, 0.0};
    for (size_t state = 0u; state < 4u; ++state) {
        aim_gasscf_ensemble_state_info info;
        if (aim_gasscf_ensemble_result_state_info(mixed_result, state, &info) != AIM_OK ||
            !info.solved || !info.converged || info.status != AIM_OK ||
            !info.has_multiplicity || !info.has_physical_energy || !info.has_s2_expectation ||
            !info.has_resolved_sector_ordinal || info.resolved_sector_ordinal != 0 ||
            !info.has_root_follow_overlap || info.root_follow_overlap < 0.5 ||
            info.selected != (state == 0u) || !info.resolved_irrep ||
            !info.resolved_symmetry_group || !info.resolved_symmetry_fingerprint ||
            strcmp(info.resolved_symmetry_group, "Td") != 0) {
            fprintf(stderr, "Td mixed-spin state %zu lost its converged root/identity metadata\n", state);
            goto done;
        }
        if (state == 0u) {
            if (info.state_id != 800 || info.multiplicity != 1 ||
                strcmp(info.resolved_irrep, singlet_identity.irrep) != 0 ||
                strcmp(info.resolved_symmetry_fingerprint, singlet_identity.symmetry_fingerprint) != 0 ||
                info.irrep_dimension != 1 ||
                info.irrep_component != 0 || fabs(info.s2_expectation) > 1e-8 ||
                fabs(info.normalized_weight - 0.4) > 1e-12) {
                fprintf(stderr, "Td singlet A1 identity or weight was not retained\n");
                goto done;
            }
        } else {
            const size_t component = state - 1u;
            if (info.state_id != 810 + (int64_t)component || info.multiplicity != 3 ||
                strcmp(info.resolved_irrep, t2_identity.irrep) != 0 ||
                strcmp(info.resolved_symmetry_fingerprint, t2_identity.symmetry_fingerprint) != 0 ||
                info.irrep_dimension != 3 ||
                info.irrep_component != (int32_t)component || fabs(info.s2_expectation - 2.0) > 1e-8 ||
                fabs(info.normalized_weight - 0.2) > 1e-12) {
                fprintf(stderr, "Td triplet T2 component %zu identity or weight was not retained\n", component);
                goto done;
            }
            mixed_triplet_energy[component] = info.physical_energy_hartree;
        }
        expected_aggregate_energy += info.normalized_weight * info.physical_energy_hartree;
        if (!td_state_rdm_traces(aim_gasscf_ensemble_result_state_wfn(mixed_result, state),
                                 state == 0u ? 0 : 2)) {
            fprintf(stderr, "Td mixed-spin state %zu RDM trace or exact-spin check failed\n", state);
            goto done;
        }
    }
    if (fabs(mixed_triplet_energy[0] - mixed_triplet_energy[1]) > 2e-8 ||
        fabs(mixed_triplet_energy[0] - mixed_triplet_energy[2]) > 2e-8 ||
        fabs(expected_aggregate_energy - mixed_report.aggregate_energy_hartree) > 2e-8) {
        fprintf(stderr, "Td mixed-spin weighted aggregate or T2 degeneracy check failed\n");
        goto done;
    }
    printf("  Td coupled formal ensemble: A1+E+T2 active, 15 det, T2 component rank 2, iterations %d, energy %.12f\n",
           report.iterations, energy[0]);
    printf("  Td mixed-spin joint ensemble: singlet A1 rank %.0f/3, triplet T2 ranks 2/component, "
           "4 states, iterations %d, orbital gradient %.3e, aggregate energy %.12f\n",
           singlet_rank, mixed_report.iterations, mixed_report.orbital_grad_max,
           mixed_report.aggregate_energy_hartree);
    if (td_mixed_spin_hvp_equivalence(ctx, seed, &singlet_identity, &t2_identity, &common) != 0) goto done;
    status = 0;

done:
    aim_sym_rep_ci_projector_plan_destroy(component_plan);
    aim_gasscf_ensemble_symmetry_catalog_destroy(identity_catalog);
    aim_gasscf_ensemble_result_destroy(mixed_result);
    aim_gasscf_ensemble_spec_destroy(mixed_spec);
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_sym_rep_destroy(rep);
    aim_gas_sym_destroy(sym);
    aim_ints_destroy(ints);
    aim_wfn_destroy(seed);
    free(U);
    return status;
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
    if (!p->ih && label == 4)
        CHECK(td_solver_membership(p,ir,basis,W,space,energy,dm1,dm2) == 0);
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
        const int joint_fail = !fail && !ih && !rotated ? td_joint_gasscf(ctx,p) : 0;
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
        if (fail || joint_fail || mismatch) { aim_ctx_destroy(ctx); return 1; }
    }
    aim_ctx_destroy(ctx);
    printf("%s full angular partners, CI and RDM covariance in both orientations\n",argv[1]);
    return 0;
}
