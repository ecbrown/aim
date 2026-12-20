/*
 * Sparse Gaussian Coulomb tree against direct native ERIs and closed forms.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#define REQUIRE(c) do { if (!(c)) { \
    fprintf(stderr, "sparse Coulomb failed at %s:%d (%s)\n", __FILE__, __LINE__, #c); \
    return 1; \
} } while (0)

static int within(double x, double y, double bound)
{
    return isfinite(x) && isfinite(y) && isfinite(bound) && bound >= 0 &&
           fabs(x-y) <= bound + 4e-12*(1.0+fabs(y));
}

static double contract(int n, const int32_t *mu, const int32_t *nu, const double *a, const double *b)
{
    double sum = 0.0;
    for (int i = 0; i < n; ++i) sum += (mu[i] == nu[i] ? 1.0 : 2.0)*a[i]*b[i];
    return sum;
}

static int native_pairs(void)
{
    /* Two nontrivial clusters. Products contain monopoles, dipoles and
     * quadrupoles, noncoincident Gaussian product centres, and signs. */
    enum { N = 16, N2 = N*N, K = 72 };
    const double z[4] = {1.0, 2.0, 1.5, 1.0}, zeta[4] = {0.0, 4.0, 3.0, 0.0};
    const double xyz[12] = {0,0,0, 0.6,0.2,0.1, 40,3,2, 40.5,3.3,2.2};
    int32_t atom[8], l[8], np[8], mu[K], nu[K];
    double a[12], c[12], seed[N] = {1.0}, occ = 1.0;
    for (int i = 0; i < 4; ++i) {
        atom[2*i] = atom[2*i+1] = i;
        l[2*i] = 0; l[2*i+1] = 1;
        np[2*i] = 2; np[2*i+1] = 1;
        a[3*i] = 1.7; a[3*i+1] = 0.45; a[3*i+2] = 0.69;
        c[3*i] = 0.85; c[3*i+1] = -0.12; c[3*i+2] = 1.0;
    }
    aim_wfn *wf = aim_wfn_create_gto(4, z, xyz, 8, atom, l, np, a, c, 0, 1, 1, &occ, seed);
    REQUIRE(wf && wf->nao == N);
    REQUIRE(aim_wfn_set_nuclear_gaussian_exponents(wf, zeta) == AIM_OK);
    aim_ints *ints = aim_ints_create(wf);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    double *eri = (double *)calloc(N2*N2, sizeof(double));
    double v[N2];
    REQUIRE(ctx && ints && eri);
    REQUIRE(aim_ints_int1e(ints, NULL, NULL, v) == AIM_OK);
    REQUIRE(aim_ints_eri_dense(ctx, ints, 0.0, eri, NULL) == AIM_OK);
    const aim_sparse_coulomb_basis b = {N, 4, wf->ao_term_off, wf->terms, z, xyz, zeta};
    int k = 0;
    double D[K], E[K], sum[K], target[K] = {0.0}, yref[K] = {0.0}, vn[K];
    for (int i = 0; i < N; ++i)
        for (int j = (i/8)*8; j <= i; ++j) {
            mu[k] = i;
            nu[k] = j;
            D[k] = i == j ? 0.75 : 0.03*sin(1.0+k);
            E[k] = 0.3*cos(2.0+k);
            sum[k] = D[k] + E[k];
            vn[k] = v[i*N+j];
            ++k;
        }
    REQUIRE(k == K);
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j) {
            const double element = (mu[j] == nu[j] ? 1.0 : 2.0)*
                eri[(mu[i]*N+nu[i])*N2 + mu[j]*N+nu[j]];
            target[i] += element*D[j];
            yref[i] += element*E[j];
        }
    double nn = 0.0, extra = 0.0;
    REQUIRE(aim_center_repulsion(4, z, xyz, NULL, &nn, &extra, NULL) == AIM_OK);
    aim_sparse_coulomb_plan *plan[2] = {NULL, NULL};
    REQUIRE(aim_sparse_coulomb_build(&b, K, mu, nu, 5, 0.0, &plan[0]) == AIM_OK);
    REQUIRE(aim_sparse_coulomb_build(&b, K, mu, nu, 5, 1e-5, &plan[1]) == AIM_OK);
    aim_ints_destroy(ints);
    aim_wfn_destroy(wf);
    aim_ctx_destroy(ctx);
    free(eri);
    for (int mode = 0; mode <= 1; ++mode) {
        double J[K], V[K], jerr[K], verr[K], JE[K], JS[K];
        aim_sparse_coulomb_report r, re, rs;
        REQUIRE(aim_sparse_coulomb_apply(plan[mode], D, J, V, jerr, verr, &r) == AIM_OK);
        REQUIRE(aim_sparse_coulomb_apply(plan[mode], E, JE, NULL, NULL, NULL, &re) == AIM_OK);
        REQUIRE(aim_sparse_coulomb_apply(plan[mode], sum, JS, NULL, NULL, NULL, &rs) == AIM_OK);
        REQUIRE(r.n_far == re.n_far && r.n_visits == rs.n_visits && re.n_near == rs.n_near);
        REQUIRE(r.n_near > 0 && (mode ? r.n_far > 0 && r.max_taylor > 0.0 : r.n_far == 0));
        if (!mode) REQUIRE(!r.ee_error && !r.en_error && !r.nn_error);
        if (mode) REQUIRE(r.far_ee > 0.0 && r.far_en < 0.0 && r.far_nn > 0.0);
        for (int i = 0; i < K; ++i) {
            REQUIRE(within(J[i], target[i], jerr[i]) && within(V[i], vn[i], verr[i]));
            REQUIRE(within(J[i]+JE[i], JS[i], 0.0));
        }
        REQUIRE(within(r.ee, 0.5*contract(K, mu, nu, D, target), r.ee_error));
        REQUIRE(within(r.en, contract(K, mu, nu, D, vn), r.en_error));
        REQUIRE(within(r.nn, nn, r.nn_error));
        REQUIRE(within(r.ee, 0.5*contract(K, mu, nu, D, J), 0.0));
        REQUIRE(within(r.en, contract(K, mu, nu, D, V), 0.0));
        REQUIRE(within(r.en_reciprocal, r.en, 0.0));
        /* Exact quadratic polarization on a single immutable operator.
         * J(E) is the analytic action on the density perturbation E. */
        const double de = contract(K, mu, nu, E, J);
        REQUIRE(within(de, contract(K, mu, nu, D, JE), 0.0));
        REQUIRE(within(rs.ee, r.ee + de + re.ee, 0.0));
        REQUIRE(within(rs.en, r.en + re.en, 0.0) && rs.nn == r.nn);
        /* Mixed variation D_x = D+E, D_y = E, D_xy = D. The nonzero
         * curvature contributes through both J and the nuclear potential. */
        aim_sparse_coulomb_variation dv;
        REQUIRE(aim_sparse_coulomb_response(plan[mode], D, sum, E, D, JS, &dv) == AIM_OK);
        for (int i = 0; i < K; ++i) REQUIRE(JS[i] == JE[i]);
        const double g = contract(K, mu, nu, sum, target) + contract(K, mu, nu, sum, vn);
        const double h = contract(K, mu, nu, sum, yref) + contract(K, mu, nu, D, target) +
                         contract(K, mu, nu, D, vn);
        REQUIRE(within(dv.d_ee + dv.d_en, g, dv.d_error));
        REQUIRE(within(dv.d2_ee + dv.d2_en, h, dv.d2_error));
        REQUIRE(within(dv.d2_en, r.en, 0.0));
        REQUIRE(aim_sparse_coulomb_response(plan[mode], D, sum, E, NULL, JS, &dv) == AIM_ERR_ARG);
        aim_sparse_coulomb_destroy(plan[mode]);
    }
    return 0;
}

static int underflow_and_rejections(void)
{
    const double norm = pow(2.0/AIM_PI, 0.75), D[2] = {1.0, 0.0};
    aim_prim_term t[2] = {{{0,0,0}, 1.0, norm, {0,0,0}}, {{18,0,0}, 1.0, norm, {0,0,0}}};
    const int32_t off[3] = {0,1,2}, mu[2] = {0,1}, nu[2] = {0,0};
    const double z[2] = {1.0, -0.5}, xyz[6] = {0,0,0, 0,0,0};
    aim_sparse_coulomb_basis b = {2, 1, off, t, z, xyz, NULL};
    aim_sparse_coulomb_plan *p = NULL;
    aim_sparse_coulomb_report r;
    double j[2], v[2];
    REQUIRE(aim_sparse_coulomb_build(&b, 2, nu, nu, 4, 1e-6, &p) == AIM_ERR_ARG && !p);
    REQUIRE(aim_sparse_coulomb_build(&b, 2, nu, mu, 4, 1e-6, &p) == AIM_ERR_ARG && !p);
    REQUIRE(aim_sparse_coulomb_build(&b, 2, mu, nu, 4, 1e-6, &p) == AIM_OK);
    REQUIRE(aim_sparse_coulomb_apply(p, D, j, v, NULL, NULL, &r) == AIM_OK);
    /* This overlap is smaller than exp(-120) but representable. */
    REQUIRE(fabs(v[1]/(-exp(-162.0)/9.0) - 1.0) < 1e-12);
    REQUIRE(!r.max_primitive_loss);
    aim_sparse_coulomb_destroy(p);
    t[1].center[0] = 42.0;
    REQUIRE(aim_sparse_coulomb_build(&b, 2, mu, nu, 4, 1e-6, &p) == AIM_OK);
    REQUIRE(aim_sparse_coulomb_apply(p, D, j, v, NULL, NULL, &r) == AIM_OK);
    REQUIRE(r.max_primitive_loss > 0.0 && r.max_j_error > 0.0 && r.max_vne_error > 0.0);
    aim_sparse_coulomb_destroy(p);
    b.n_atoms = 2;
    REQUIRE(aim_sparse_coulomb_build(&b, 2, mu, nu, 4, 1e-6, &p) == AIM_OK);
    REQUIRE(aim_sparse_coulomb_apply(p, D, j, v, NULL, NULL, &r) == AIM_ERR_RANGE);
    aim_sparse_coulomb_destroy(p);
    return 0;
}

/* Zero displacement within each cluster isolates the Gaussian correction
 * from the Taylor remainder. At sqrt(lambda) R=3 the penetration error
 * is measurable. Tightening the budget must recover the full Gaussian. */
static int penetration(void)
{
    enum { N = 10 };
    aim_prim_term t[N] = {0};
    int32_t off[N+1], row[N];
    double D[N] = {1.0}, J[N], bound[N];
    for (int i = 0; i < N; ++i) {
        t[i].center[0] = i < N/2 ? 0.0 : 30.0;
        t[i].alpha = 0.01;
        t[i].weight = pow(0.02/AIM_PI, 0.75);
        off[i] = row[i] = i;
    }
    off[N] = N;
    const aim_sparse_coulomb_basis b = {N, 0, off, t, NULL, NULL, NULL};
    for (int mode = 0; mode < 2; ++mode) {
        aim_sparse_coulomb_plan *p = NULL;
        aim_sparse_coulomb_report r;
        REQUIRE(aim_sparse_coulomb_build(&b, N, row, row, 0, mode ? 1e-7 : 3e-5, &p) == AIM_OK);
        REQUIRE(aim_sparse_coulomb_apply(p, D, J, NULL, bound, NULL, &r) == AIM_OK);
        REQUIRE(within(J[N-1], erf(3.0)/30.0, bound[N-1]));
        if (!mode) {
            REQUIRE(r.n_far == 1 && r.max_taylor == 0.0 && r.max_penetration > 0.0);
            REQUIRE(fabs(J[N-1] - 1.0/30.0) < 2e-15);
            REQUIRE(fabs(bound[N-1] - erfc(3.0)/30.0) < 2e-16);
        } else REQUIRE(!r.n_far && !bound[N-1]);
        aim_sparse_coulomb_destroy(p);
    }
    return 0;
}

/* Operation counts on a fixed-density chain. Only this small oracle uses
 * an explicit all-centre sum. It includes signed charges and a nonuniform
 * signed density. Counters are structural controls, not wall-time claims. */
static int chain(int n, aim_sparse_coulomb_report *report)
{
    enum { N = 512 };
    aim_prim_term t[N] = {0};
    int32_t off[N+1], row[N];
    double D[N], J[N], V[N], jb[N], vb[N], Z[N], xyz[3*N] = {0};
    const double alpha = 0.9, step = 3.0;
    for (int i = 0; i < n; ++i) {
        Z[i] = i%7 ? 1.0 : -0.25;
        xyz[3*i] = t[i].center[0] = i*step;
        t[i].alpha = alpha;
        t[i].weight = pow(2.0*alpha/AIM_PI, 0.75);
        off[i] = row[i] = i;
        D[i] = 0.2 + 0.4*cos(0.3*i);
    }
    off[n] = n;
    const aim_sparse_coulomb_basis b = {n, n, off, t, Z, xyz, NULL};
    aim_sparse_coulomb_plan *p = NULL;
    REQUIRE(aim_sparse_coulomb_build(&b, n, row, row, 5, 2e-4, &p) == AIM_OK);
    REQUIRE(aim_sparse_coulomb_apply(p, D, J, V, jb, vb, report) == AIM_OK);
    aim_sparse_coulomb_destroy(p);
    double ee = 0.0, en = 0.0, nn = 0.0;
    for (int i = 0; i < n; ++i) {
        double j0 = 2.0*sqrt(alpha/AIM_PI)*D[i];
        double v0 = -2.0*sqrt(2.0*alpha/AIM_PI)*Z[i];
        for (int k = 0; k < n; ++k) {
            if (k == i) continue;
            const double R = abs(i-k)*step;
            j0 += D[k]*erf(sqrt(alpha)*R)/R;
            v0 -= Z[k]*erf(sqrt(2.0*alpha)*R)/R;
            if (k > i) nn += Z[i]*Z[k]/R;
        }
        REQUIRE(within(J[i], j0, jb[i]) && within(V[i], v0, vb[i]));
        ee += 0.5*D[i]*j0;
        en += D[i]*v0;
    }
    REQUIRE(within(report->ee, ee, report->ee_error));
    REQUIRE(within(report->en, en, report->en_error));
    REQUIRE(within(report->nn, nn, report->nn_error));
    REQUIRE(within(report->en_reciprocal, report->en, 0.0));
    REQUIRE(report->n_sources == 2u*(uint64_t)n && report->n_nodes < 2u*report->n_sources);
    REQUIRE(report->n_far && report->n_near < report->n_sources*report->n_sources/8u);
    REQUIRE(report->max_taylor > 0.0 && report->max_j_error < 1e-3);
    return 0;
}

int main(void)
{
    REQUIRE(!native_pairs());
    REQUIRE(!penetration());
    REQUIRE(!underflow_and_rejections());
    aim_sparse_coulomb_report small, large;
    REQUIRE(!chain(256, &small));
    REQUIRE(!chain(512, &large));
    REQUIRE(large.n_near < 3u*small.n_near && large.n_visits < 3u*small.n_visits);
    printf("Sparse Coulomb chain 256 to 512, primitive pairs %llu to %llu, cell visits %llu to %llu\n",
           (unsigned long long)small.n_near, (unsigned long long)large.n_near,
           (unsigned long long)small.n_visits, (unsigned long long)large.n_visits);
    return 0;
}
