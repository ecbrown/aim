/*
 * test_gasscf_ci_manifold.c — Analytic multi-root CI manifold controls
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_ci_manifold.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CI_TEST_LARGE_HESSIAN_N = 129 };

static int ci_test_close(double actual, double expected, double tolerance);

typedef struct ci_test_large_hessian {
    double diagonal[CI_TEST_LARGE_HESSIAN_N];
    double coupling_01;
    double coupling_10;
    int32_t calls;
} ci_test_large_hessian;

typedef struct ci_test_projected_hessian {
    int32_t calls;
} ci_test_projected_hessian;

static int32_t ci_test_projected_hessian_project(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != CI_TEST_LARGE_HESSIAN_N + 1 || n_vec != 1 || !input || !output || input == output)
        return AIM_ERR_ARG;
    memcpy(output, input, (size_t)n * sizeof(double));
    output[CI_TEST_LARGE_HESSIAN_N] = 0.0;
    return AIM_OK;
}

static int32_t ci_test_projected_hessian_hvp(
    void *context, int32_t n, const double *input, double *output)
{
    ci_test_projected_hessian *model = (ci_test_projected_hessian *)context;
    if (!model || n != CI_TEST_LARGE_HESSIAN_N + 1 || !input || !output) return AIM_ERR_ARG;
    ++model->calls;
    for (int32_t i = 0; i < CI_TEST_LARGE_HESSIAN_N; ++i) output[i] = 2.0 * input[i];
    output[CI_TEST_LARGE_HESSIAN_N] = -100.0 * input[CI_TEST_LARGE_HESSIAN_N];
    return AIM_OK;
}

static int32_t ci_test_large_hessian_hvp(
    void *context, int32_t n, const double *input, double *output)
{
    ci_test_large_hessian *model = (ci_test_large_hessian *)context;
    if (!model || n != CI_TEST_LARGE_HESSIAN_N || !input || !output) return AIM_ERR_ARG;
    ++model->calls;
    for (int32_t i = 0; i < n; ++i) output[i] = model->diagonal[i] * input[i];
    output[0] += model->coupling_01 * input[1];
    output[1] += model->coupling_10 * input[0];
    return AIM_OK;
}

static int ci_test_complete_projected_hessian_certificate(void)
{
    ci_test_projected_hessian projected_model = {0};
    aim_gasscf_projected_hessian_report report;
    const size_t workspace_limit = (size_t)64u * 1024u * 1024u;
    int32_t rc = aim_gasscf_projected_hessian_certify_minimum(CI_TEST_LARGE_HESSIAN_N + 1,
        ci_test_projected_hessian_project, NULL, ci_test_projected_hessian_hvp, &projected_model,
        1e-10, 512, workspace_limit, 1e-7, 1e-8, &report);
    if (rc != AIM_OK || report.rank != CI_TEST_LARGE_HESSIAN_N ||
        report.hvp_applications != CI_TEST_LARGE_HESSIAN_N ||
        projected_model.calls != CI_TEST_LARGE_HESSIAN_N ||
        !ci_test_close(report.minimum_eigenvalue, 2.0, 2e-12) ||
        !ci_test_close(report.maximum_eigenvalue, 2.0, 2e-12)) {
        fprintf(stderr, "nonidentity projected Hessian certificate failed to exclude the negative normal mode (status %d, rank %d, minimum %.3e)\n",
            (int)rc, (int)report.rank, report.minimum_eigenvalue);
        return 0;
    }

    ci_test_large_hessian model;
    memset(&model, 0, sizeof(model));
    for (int32_t i = 0; i < CI_TEST_LARGE_HESSIAN_N; ++i) model.diagonal[i] = 1.0;
    rc = aim_gasscf_projected_hessian_certify_minimum(CI_TEST_LARGE_HESSIAN_N,
        NULL, NULL, ci_test_large_hessian_hvp, &model, 1e-10, 512, workspace_limit,
        1e-7, 1e-8, &report);
    if (rc != AIM_OK || report.rank != CI_TEST_LARGE_HESSIAN_N ||
        report.hvp_applications != CI_TEST_LARGE_HESSIAN_N || model.calls != CI_TEST_LARGE_HESSIAN_N ||
        !ci_test_close(report.minimum_eigenvalue, 1.0, 2e-12) ||
        !ci_test_close(report.maximum_eigenvalue, 1.0, 2e-12) ||
        report.workspace_bytes == 0u || report.workspace_bytes > workspace_limit) {
        fprintf(stderr, "full projected Hessian certificate failed above rank 128 (status %d, rank %d, HVP %d, bytes %zu)\n",
            (int)rc, (int)report.rank, (int)report.hvp_applications, report.workspace_bytes);
        return 0;
    }

    model.calls = 0;
    model.coupling_01 = 1.0;
    rc = aim_gasscf_projected_hessian_certify_minimum(CI_TEST_LARGE_HESSIAN_N,
        NULL, NULL, ci_test_large_hessian_hvp, &model, 1e-10, 512, workspace_limit,
        1e-7, 1e-8, &report);
    if (rc != AIM_ERR_PRECISION || report.rank != CI_TEST_LARGE_HESSIAN_N ||
        report.hvp_applications != CI_TEST_LARGE_HESSIAN_N || model.calls != CI_TEST_LARGE_HESSIAN_N ||
        !ci_test_close(report.symmetry_defect, 1.0, 2e-12) || !report.failure_stage ||
        strcmp(report.failure_stage, "projected joint Hessian symmetry certificate") != 0) {
        fprintf(stderr, "projected Hessian symmetry defect was not refused (status %d, defect %.3e)\n",
            (int)rc, report.symmetry_defect);
        return 0;
    }

    /* Every Hessian diagonal is positive, but the symmetric off-diagonal block has eigenvalue -1.
     * A diagonal-only test cannot certify the ground-root stability condition. */
    model.calls = 0;
    model.coupling_01 = 2.0;
    model.coupling_10 = 2.0;
    rc = aim_gasscf_projected_hessian_certify_minimum(CI_TEST_LARGE_HESSIAN_N,
        NULL, NULL, ci_test_large_hessian_hvp, &model, 1e-10, 512, workspace_limit,
        1e-7, 1e-8, &report);
    if (rc != AIM_ERR_CONVERGE || report.rank != CI_TEST_LARGE_HESSIAN_N ||
        report.hvp_applications != CI_TEST_LARGE_HESSIAN_N || model.calls != CI_TEST_LARGE_HESSIAN_N ||
        !ci_test_close(report.minimum_eigenvalue, -1.0, 2e-12) ||
        !ci_test_close(report.maximum_eigenvalue, 3.0, 2e-12) ||
        !report.failure_stage || strcmp(report.failure_stage, "negative projected joint-Hessian eigenvalue") != 0) {
        fprintf(stderr, "complete projected Hessian failed to refuse its negative off-diagonal mode (status %d, min %.3e)\n",
            (int)rc, report.minimum_eigenvalue);
        return 0;
    }

    model.calls = 0;
    rc = aim_gasscf_projected_hessian_certify_minimum(CI_TEST_LARGE_HESSIAN_N,
        NULL, NULL, ci_test_large_hessian_hvp, &model, 1e-10, 128, workspace_limit,
        1e-7, 1e-8, &report);
    if (rc != AIM_ERR_CONVERGE || report.rank != CI_TEST_LARGE_HESSIAN_N ||
        report.hvp_applications != 0 || model.calls != 0 || !report.failure_stage) {
        fprintf(stderr, "projected Hessian rank cap did not refuse before HVP construction\n");
        return 0;
    }

    model.calls = 0;
    rc = aim_gasscf_projected_hessian_certify_minimum(CI_TEST_LARGE_HESSIAN_N,
        NULL, NULL, ci_test_large_hessian_hvp, &model, 1e-10, 512, 1u,
        1e-7, 1e-8, &report);
    if (rc != AIM_ERR_CONVERGE || report.hvp_applications != 0 || model.calls != 0 ||
        report.workspace_bytes <= 1u || !report.failure_stage ||
        strcmp(report.failure_stage, "dense projected-Hessian workspace bound") != 0) {
        fprintf(stderr, "projected Hessian workspace bound did not refuse before allocation/HVP\n");
        return 0;
    }
    model.calls = 0;
    rc = aim_gasscf_projected_hessian_certify_minimum(100000,
        NULL, NULL, ci_test_large_hessian_hvp, &model, 1e-10, 512, workspace_limit,
        1e-7, 1e-8, &report);
    if (rc != AIM_ERR_CONVERGE || model.calls != 0 || report.workspace_bytes <= workspace_limit ||
        !report.failure_stage || strcmp(report.failure_stage, "dense projected-Hessian workspace bound") != 0) {
        fprintf(stderr, "large projected Hessian scratch did not refuse before allocation/HVP\n");
        return 0;
    }
    puts("complete projected Hessian certificate: nonidentity rank-129 restriction, positive spectrum, negative off-diagonal mode, rank/resource refusals");
    return 1;
}

/* The supported range of the dense minimum certificate (AIM_GASSCF_MINIMUM_CERTIFICATE_MAX_RANK, raised from 512 to 1024): a
 * diagonal Hessian on the first `keep` coordinates of an ambient space of `n`, whose exact projected rank is `keep`. */
typedef struct ci_test_range_model {
    int32_t n;
    int32_t keep;
    int32_t calls;
} ci_test_range_model;

static int32_t ci_test_range_project(void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    const ci_test_range_model *model = (const ci_test_range_model *)context;
    if (!model || n != model->n || n_vec != 1 || !input || !output) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) output[i] = i < model->keep ? input[i] : 0.0;
    return AIM_OK;
}

static int32_t ci_test_range_hvp(void *context, int32_t n, const double *input, double *output)
{
    ci_test_range_model *model = (ci_test_range_model *)context;
    if (!model || n != model->n || !input || !output) return AIM_ERR_ARG;
    ++model->calls;
    for (int32_t i = 0; i < n; ++i) output[i] = (i < model->keep ? 2.0 * (1.0 + 0.001 * (double)(i % 7)) : 0.0) * input[i];
    return AIM_OK;
}

static int ci_test_certificate_range(void)
{
    const size_t limit = AIM_GASSCF_MINIMUM_CERTIFICATE_SCRATCH_BYTES;
    const int32_t cap = AIM_GASSCF_MINIMUM_CERTIFICATE_MAX_RANK;
    aim_gasscf_projected_hessian_report report;
    /* rank 700: above the bound of 1.1.0 (512), within the supported range; a non-identity projector, so the basis is built */
    ci_test_range_model m = {701, 700, 0};
    int32_t rc = aim_gasscf_projected_hessian_certify_minimum(m.n, ci_test_range_project, &m, ci_test_range_hvp, &m,
        1e-10, cap, limit, 1e-7, 1e-8, &report);
    if (cap < 1024 || rc != AIM_OK || report.rank != 700 || report.hvp_applications != 700 || m.calls != 700 ||
        !ci_test_close(report.minimum_eigenvalue, 2.0, 1e-12) || !ci_test_close(report.maximum_eigenvalue, 2.012, 1e-12) ||
        report.workspace_bytes == 0u || report.workspace_bytes > limit) {
        fprintf(stderr, "a projected rank of 700 was not certified (status %d, rank %d, HVP %d, min %.3e, scratch %zu)\n",
            (int)rc, (int)report.rank, (int)report.hvp_applications, report.minimum_eigenvalue, report.workspace_bytes);
        return 0;
    }
    /* the rank equal to the bound is certified, the next one is refused by name before any product */
    m = (ci_test_range_model){cap, cap, 0};
    rc = aim_gasscf_projected_hessian_certify_minimum(m.n, NULL, NULL, ci_test_range_hvp, &m,
        1e-10, cap, limit, 1e-7, 1e-8, &report);
    if (rc != AIM_OK || report.rank != cap || m.calls != cap || report.workspace_bytes > limit) {
        fprintf(stderr, "a projected rank equal to the bound %d was not certified (status %d, rank %d)\n",
            (int)cap, (int)rc, (int)report.rank);
        return 0;
    }
    m = (ci_test_range_model){cap + 1, cap + 1, 0};
    rc = aim_gasscf_projected_hessian_certify_minimum(m.n, NULL, NULL, ci_test_range_hvp, &m,
        1e-10, cap, limit, 1e-7, 1e-8, &report);
    if (rc != AIM_ERR_CONVERGE || report.rank != cap + 1 || report.hvp_applications != 0 || m.calls != 0 ||
        !report.failure_stage || strcmp(report.failure_stage, "projected tangent rank exceeds dense certificate bound") != 0) {
        fprintf(stderr, "a projected rank above the bound %d was not refused by name (status %d, rank %d)\n",
            (int)cap, (int)rc, (int)report.rank);
        return 0;
    }
    /* a rank within the bound whose scratch is not within the limit: refused by the scratch, with the scratch that it needs */
    m = (ci_test_range_model){1000, 1000, 0};
    const size_t small_limit = (size_t)30u * 1024u * 1024u;
    rc = aim_gasscf_projected_hessian_certify_minimum(m.n, NULL, NULL, ci_test_range_hvp, &m,
        1e-10, cap, small_limit, 1e-7, 1e-8, &report);
    if (rc != AIM_ERR_CONVERGE || report.rank != 1000 || report.hvp_applications != 0 || m.calls != 0 ||
        report.workspace_bytes <= small_limit || !report.failure_stage ||
        strcmp(report.failure_stage, "dense projected-Hessian workspace bound") != 0) {
        fprintf(stderr, "a rank of 1000 was not refused by its scratch (status %d, rank %d, scratch %zu)\n",
            (int)rc, (int)report.rank, report.workspace_bytes);
        return 0;
    }
    /* a small rank in a large ambient space: certified. An estimate of the scratch at the new bound alone (1024 columns of 4110
     * coordinates and the dense matrices, 68 MB) would have refused what the bound of 512 certified (34 MB) */
    m = (ci_test_range_model){4110, 4, 0};
    rc = aim_gasscf_projected_hessian_certify_minimum(m.n, ci_test_range_project, &m, ci_test_range_hvp, &m,
        1e-10, cap, limit, 1e-7, 1e-8, &report);
    if (rc != AIM_OK || report.rank != 4 || m.calls != 4 || !ci_test_close(report.minimum_eigenvalue, 2.0, 1e-12)) {
        fprintf(stderr, "a rank of 4 in an ambient space of 4110 was not certified (status %d, rank %d, scratch %zu)\n",
            (int)rc, (int)report.rank, report.workspace_bytes);
        return 0;
    }
    /* the count of the rank alone: the trace, one application per coordinate, no basis */
    m = (ci_test_range_model){701, 700, 0};
    int32_t counted = -1;
    if (aim_gasscf_projected_rank_count(m.n, ci_test_range_project, &m, 1e-10, &counted) != AIM_OK || counted != 700 ||
        aim_gasscf_projected_rank_count(m.n, NULL, NULL, 1e-10, &counted) != AIM_OK || counted != 701) {
        fprintf(stderr, "the rank count of a projector is %d\n", (int)counted);
        return 0;
    }
    puts("minimum certificate range: rank 700 and the bound certified, the next rank refused by name, scratch refusal, rank 4 in 4110 coordinates, rank count");
    return 1;
}

/* The cache of the Stiefel constraint normals: a call with a cache returns the bits of the call without one, for the vectors that
 * follow the first at the same roots (hits), after the roots change (misses), and when the two last sets of roots alternate. */
static int32_t ci_test_identity_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output);
static int32_t ci_test_one_root_tangent_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output);

static int32_t ci_test_drop_last_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n_det < 2 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    if (input != output) memcpy(output, input, (size_t)n_det * (size_t)n_vec * sizeof(double));
    for (int32_t r = 0; r < n_vec; ++r) output[(size_t)r * (size_t)n_det + (size_t)n_det - 1u] = 0.0;
    return AIM_OK;
}

static void ci_test_cache_vector(int32_t count, int32_t k, double *v)
{
    for (int32_t i = 0; i < count; ++i)
        v[i] = sin(0.37 * (double)(i + 1) * (double)(k + 1)) + 0.2 * cos(0.11 * (double)(i + 3) * (double)(k + 2)) + 0.05 * (double)k;
}

static int ci_test_stiefel_cache(void)
{
    enum { ND = 5 };
    /* two positive roots; the base projector drops the last determinant, so the normals are not the roots themselves */
    const double roots_a[2 * ND] = {1, 0, 0, 0, 0,  0, 1, 0, 0, 0};
    const double roots_b[2 * ND] = {1, 0, 0, 0, 0,  0, 0, 1, 0, 0};
    const double roots_c[2 * ND] = {0, 1, 0, 0, 0,  0, 0, 1, 0, 0};
    const double *sets[5] = {roots_a, roots_a, roots_b, roots_a, roots_c}; /* a miss, a hit, a miss, a hit (two entries), a miss */
    const int expect_hit[5] = {0, 1, 0, 1, 0};
    aim_gasscf_stiefel_cache *cache = aim_gasscf_stiefel_cache_create();
    if (!cache) return 0;
    aim_gasscf_stiefel_cache_set_verify(cache, 1);
    int64_t hits = 0, misses = 0, verified = 0, mismatches = 0, expected_hits = 0, expected_misses = 0;
    for (int call = 0; call < 5; ++call) {
        for (int k = 0; k < 3; ++k) {
            double u[2 * ND], cached[2 * ND], plain[2 * ND];
            double cached_defect = -1.0, plain_defect = -2.0;
            ci_test_cache_vector(2 * ND, 3 * call + k, u);
            const int32_t rc_plain = aim_gasscf_ci_positive_stiefel_intersection_project(ND, 2, sets[call], u,
                ci_test_drop_last_project, NULL, 1e-12, plain, &plain_defect);
            const int32_t rc_cached = aim_gasscf_ci_positive_stiefel_intersection_project_cached(ND, 2, sets[call], u,
                ci_test_drop_last_project, NULL, 1e-12, cached, &cached_defect, cache);
            if (rc_plain != AIM_OK || rc_cached != AIM_OK || memcmp(plain, cached, sizeof(plain)) != 0 ||
                memcmp(&plain_defect, &cached_defect, sizeof(double)) != 0) {
                fprintf(stderr, "cached Stiefel intersection projection differs from the uncached one (call %d, vector %d, status %d/%d)\n",
                    call, k, (int)rc_plain, (int)rc_cached);
                aim_gasscf_stiefel_cache_destroy(cache);
                return 0;
            }
        }
    }
    aim_gasscf_stiefel_cache_counters(cache, &hits, &misses, &verified, &mismatches);
    /* a call at new roots misses once and its next two vectors hit; a call at roots of the last two sets hits for all three */
    expected_hits = 0; expected_misses = 0;
    for (int call = 0; call < 5; ++call) { if (expect_hit[call]) expected_hits += 3; else { expected_misses += 1; expected_hits += 2; } }
    if (hits != expected_hits || misses != expected_misses || verified != hits || mismatches != 0) {
        fprintf(stderr, "Stiefel intersection cache counters: hits %lld (expected %lld), misses %lld (expected %lld), verified %lld, mismatches %lld\n",
            (long long)hits, (long long)expected_hits, (long long)misses, (long long)expected_misses,
            (long long)verified, (long long)mismatches);
        aim_gasscf_stiefel_cache_destroy(cache);
        return 0;
    }
    aim_gasscf_stiefel_cache_destroy(cache);

    /* two positive and two zero-weight roots (ten constraints) with identity projectors, and the one-plus-one fixture whose projector
     * reads its context */
    const double positive_roots[2 * ND] = {1, 0, 0, 0, 0,  0, 1, 0, 0, 0};
    const double zero_roots[2 * ND] = {0, 0, 1, 0, 0,  0, 0, 0, 1, 0};
    const double other_zero[2 * ND] = {0, 0, 1, 0, 0,  0, 0, 0, 0, 1};
    const double *zero_sets[4] = {zero_roots, zero_roots, other_zero, zero_roots}; /* a miss, a hit, a miss, a hit */
    const int zero_expect_hit[4] = {0, 1, 0, 1};
    cache = aim_gasscf_stiefel_cache_create();
    if (!cache) return 0;
    aim_gasscf_stiefel_cache_set_verify(cache, 1);
    for (int call = 0; call < 4; ++call) {
        for (int k = 0; k < 2; ++k) {
            double up[2 * ND], uz[2 * ND], cp[2 * ND], cz[2 * ND], pp[2 * ND], pz[2 * ND];
            double cached_defect = -1.0, plain_defect = -2.0;
            ci_test_cache_vector(2 * ND, 2 * call + k, up);
            ci_test_cache_vector(2 * ND, 2 * call + k + 7, uz);
            const int32_t rc_plain = aim_gasscf_ci_positive_zero_stiefel_project(ND, 2, 2, positive_roots, zero_sets[call],
                up, uz, ci_test_drop_last_project, NULL, ci_test_identity_project, NULL, 1e-12, pp, pz, &plain_defect);
            const int32_t rc_cached = aim_gasscf_ci_positive_zero_stiefel_project_cached(ND, 2, 2, positive_roots, zero_sets[call],
                up, uz, ci_test_drop_last_project, NULL, ci_test_identity_project, NULL, 1e-12, cp, cz, &cached_defect, cache);
            if (rc_plain != AIM_OK || rc_cached != AIM_OK || memcmp(pp, cp, sizeof(pp)) != 0 || memcmp(pz, cz, sizeof(pz)) != 0 ||
                memcmp(&plain_defect, &cached_defect, sizeof(double)) != 0) {
                fprintf(stderr, "cached zero-weight Stiefel projection differs from the uncached one (call %d, vector %d, status %d/%d)\n",
                    call, k, (int)rc_plain, (int)rc_cached);
                aim_gasscf_stiefel_cache_destroy(cache);
                return 0;
            }
        }
    }
    aim_gasscf_stiefel_cache_counters(cache, &hits, &misses, &verified, &mismatches);
    expected_hits = 0; expected_misses = 0;
    for (int call = 0; call < 4; ++call) { if (zero_expect_hit[call]) expected_hits += 2; else { expected_misses += 1; expected_hits += 1; } }
    if (hits != expected_hits || misses != expected_misses || verified != hits || mismatches != 0) {
        fprintf(stderr, "zero-weight Stiefel cache counters: hits %lld (expected %lld), misses %lld (expected %lld), verified %lld, mismatches %lld\n",
            (long long)hits, (long long)expected_hits, (long long)misses, (long long)expected_misses,
            (long long)verified, (long long)mismatches);
        aim_gasscf_stiefel_cache_destroy(cache);
        return 0;
    }
    aim_gasscf_stiefel_cache_destroy(cache);

    const double positive_root[3] = {1.0, 0.0, 0.0}, zero_root[3] = {0.0, 1.0, 0.0};
    cache = aim_gasscf_stiefel_cache_create();
    if (!cache) return 0;
    aim_gasscf_stiefel_cache_set_verify(cache, 1);
    for (int k = 0; k < 3; ++k) {
        const double up[3] = {0.0 + 0.3 * k, 1.0, -0.5 * k}, uz[3] = {2.0, 0.1 * k, 1.0};
        double cp[3], cz[3], pp[3], pz[3], cached_defect = -1.0, plain_defect = -2.0;
        const int32_t rc_plain = aim_gasscf_ci_positive_zero_stiefel_project(3, 1, 1, positive_root, zero_root, up, uz,
            ci_test_one_root_tangent_project, (void *)positive_root, ci_test_identity_project, NULL, 1e-12, pp, pz, &plain_defect);
        const int32_t rc_cached = aim_gasscf_ci_positive_zero_stiefel_project_cached(3, 1, 1, positive_root, zero_root, up, uz,
            ci_test_one_root_tangent_project, (void *)positive_root, ci_test_identity_project, NULL, 1e-12, cp, cz, &cached_defect, cache);
        if (rc_plain != AIM_OK || rc_cached != AIM_OK || memcmp(pp, cp, sizeof(pp)) != 0 || memcmp(pz, cz, sizeof(pz)) != 0 ||
            memcmp(&plain_defect, &cached_defect, sizeof(double)) != 0) {
            fprintf(stderr, "cached one-plus-one zero-weight projection differs from the uncached one (vector %d)\n", k);
            aim_gasscf_stiefel_cache_destroy(cache);
            return 0;
        }
    }
    aim_gasscf_stiefel_cache_counters(cache, &hits, &misses, &verified, &mismatches);
    aim_gasscf_stiefel_cache_destroy(cache);
    if (hits != 2 || misses != 1 || verified != 2 || mismatches != 0) {
        fprintf(stderr, "one-plus-one Stiefel cache counters: hits %lld, misses %lld, verified %lld, mismatches %lld\n",
            (long long)hits, (long long)misses, (long long)verified, (long long)mismatches);
        return 0;
    }
    puts("Stiefel normal cache: the cached projections return the bits of the uncached ones at hits, misses and alternating roots");
    return 1;
}

typedef struct ci_test_operator {
    double h[9];
} ci_test_operator;

static int32_t ci_test_h_apply(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    const ci_test_operator *op = (const ci_test_operator *)context;
    if (n_det != 3 || !op) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) for (int32_t i = 0; i < n_det; ++i) {
        double value = 0.0;
        for (int32_t j = 0; j < n_det; ++j)
            value += op->h[(size_t)i * 3u + (size_t)j] * input[(size_t)r * 3u + (size_t)j];
        output[(size_t)r * 3u + (size_t)i] = value;
    }
    return AIM_OK;
}

static int32_t ci_test_sector_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n_det != 3) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) {
        output[(size_t)r * 3u] = input[(size_t)r * 3u];
        output[(size_t)r * 3u + 1u] = input[(size_t)r * 3u + 1u];
        output[(size_t)r * 3u + 2u] = 0.0;
    }
    return AIM_OK;
}

static int32_t ci_test_projector4(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n_det != 4 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) {
        const double *x = input + (size_t)r * 4u;
        double *y = output + (size_t)r * 4u;
        y[0] = y[1] = 0.5 * (x[0] + x[1]);
        y[2] = y[3] = 0.5 * (x[2] + x[3]);
    }
    return AIM_OK;
}

static int32_t ci_test_c2v_projector(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != 4 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    const double operations[4][4] = {
        {1.0, 1.0, 1.0, 1.0},
        {1.0, -1.0, -1.0, 1.0},
        {1.0, 1.0, -1.0, -1.0},
        {1.0, -1.0, 1.0, -1.0}
    };
    for (int32_t r = 0; r < n_vec; ++r) {
        const double *x = input + (size_t)r * 4u;
        double *y = output + (size_t)r * 4u;
        for (int32_t p = 0; p < 4; ++p) {
            y[p] = 0.0;
            for (int32_t g = 0; g < 4; ++g) y[p] += operations[g][p] * x[p] * 0.25;
        }
    }
    return AIM_OK;
}

static int32_t ci_test_c3v_projector(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != 3 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    const double h = sqrt(3.0) * 0.5;
    const double operations[6][4] = {
        {1.0, 0.0, 0.0, 1.0},
        {-0.5, -h, h, -0.5},
        {-0.5, h, -h, -0.5},
        {1.0, 0.0, 0.0, -1.0},
        {-0.5, -h, -h, 0.5},
        {-0.5, h, h, 0.5}
    };
    for (int32_t r = 0; r < n_vec; ++r) {
        const double *x = input + (size_t)r * 3u;
        double *y = output + (size_t)r * 3u;
        y[0] = 0.0;
        y[1] = 0.0;
        y[2] = 0.0;
        for (int32_t g = 0; g < 6; ++g) {
            const double *m = operations[g];
            y[0] += x[0];
            y[1] += m[0] * x[1] + m[1] * x[2];
            y[2] += m[2] * x[1] + m[3] * x[2];
        }
        y[0] /= 6.0;
        y[1] /= 6.0;
        y[2] /= 6.0;
    }
    return AIM_OK;
}

static int32_t ci_test_c3v_two_copy_action(
    void *context, int32_t operation, int32_t n_det, int32_t n_roots,
    const double *input, double *output)
{
    (void)context;
    if (operation < 0 || operation >= 6 || n_det != 4 || n_roots < 1 || !input || !output)
        return AIM_ERR_ARG;
    const double h = sqrt(3.0) * 0.5;
    const double operations[6][4] = {
        {1.0, 0.0, 0.0, 1.0},
        {-0.5, -h, h, -0.5},
        {-0.5, h, -h, -0.5},
        {1.0, 0.0, 0.0, -1.0},
        {-0.5, -h, -h, 0.5},
        {-0.5, h, h, 0.5}
    };
    const double *m = operations[operation];
    for (int32_t r = 0; r < n_roots; ++r) {
        const double *x = input + (size_t)r * 4u;
        double *y = output + (size_t)r * 4u;
        y[0] = m[0] * x[0] + m[1] * x[1];
        y[1] = m[2] * x[0] + m[3] * x[1];
        y[2] = m[0] * x[2] + m[1] * x[3];
        y[3] = m[2] * x[2] + m[3] * x[3];
    }
    return AIM_OK;
}

static int32_t ci_test_c3v_a1_two_e_action(
    void *context, int32_t operation, int32_t n_det, int32_t n_roots,
    const double *input, double *output)
{
    (void)context;
    if (operation < 0 || operation >= 6 || n_det != 5 || n_roots < 1 || !input || !output)
        return AIM_ERR_ARG;
    const double h = sqrt(3.0) * 0.5;
    const double operations[6][4] = {
        {1.0, 0.0, 0.0, 1.0},
        {-0.5, -h, h, -0.5},
        {-0.5, h, -h, -0.5},
        {1.0, 0.0, 0.0, -1.0},
        {-0.5, -h, -h, 0.5},
        {-0.5, h, h, 0.5}
    };
    const double *m = operations[operation];
    for (int32_t r = 0; r < n_roots; ++r) {
        const double *x = input + (size_t)r * 5u;
        double *y = output + (size_t)r * 5u;
        y[0] = x[0];
        y[1] = m[0] * x[1] + m[1] * x[2];
        y[2] = m[2] * x[1] + m[3] * x[2];
        y[3] = m[0] * x[3] + m[1] * x[4];
        y[4] = m[2] * x[3] + m[3] * x[4];
    }
    return AIM_OK;
}

static int32_t ci_test_kernel_c2_action(
    void *context, int32_t operation, int32_t n_det, int32_t n_roots,
    const double *input, double *output)
{
    (void)context;
    if (operation < 0 || operation >= 4 || n_det != 3 || n_roots < 1 || !input || !output)
        return AIM_ERR_ARG;
    const int reflect = operation == 1 || operation == 3;
    for (int32_t r = 0; r < n_roots; ++r) {
        const double *x = input + (size_t)r * 3u;
        double *y = output + (size_t)r * 3u;
        if (reflect) {
            y[0] = x[2];
            y[1] = x[1];
            y[2] = x[0];
        } else {
            memcpy(y, x, 3u * sizeof(double));
        }
    }
    return AIM_OK;
}

static int32_t ci_test_identity_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n_det < 1 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    if (input != output) memcpy(output, input, (size_t)n_det * (size_t)n_vec * sizeof(double));
    return AIM_OK;
}

static int32_t ci_test_one_root_tangent_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    const double *root = (const double *)context;
    if (!root || n_det != 3 || n_vec != 1 || !input || !output) return AIM_ERR_ARG;
    const double overlap = root[0] * input[0] + root[1] * input[1] + root[2] * input[2];
    if (input != output) memcpy(output, input, 3u * sizeof(double));
    for (int32_t i = 0; i < 3; ++i) output[i] -= overlap * root[i];
    return AIM_OK;
}

static int32_t ci_test_component_block_apply(
    void *context, int32_t n_det, int32_t output_root, int32_t input_root,
    int32_t n_component, const double *component_operator,
    const double *input, double *output)
{
    (void)context;
    (void)output_root;
    (void)input_root;
    if (n_det != 2 || n_component != 2 || !component_operator ||
        !input || !output || input == output) return AIM_ERR_ARG;
    memset(output, 0, (size_t)n_det * sizeof(double));
    for (int32_t mu = 0; mu < n_component; ++mu)
        for (int32_t nu = 0; nu < n_component; ++nu)
            output[mu] += component_operator[(size_t)mu * (size_t)n_component + (size_t)nu] * input[nu];
    return AIM_OK;
}

static int32_t ci_test_oblique_projector2(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != 2 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) {
        output[(size_t)r * 2u] = input[(size_t)r * 2u] + input[(size_t)r * 2u + 1u];
        output[(size_t)r * 2u + 1u] = 0.0;
    }
    return AIM_OK;
}

/* The projector onto the third coordinate with a symmetric coupling of 1e-9 between the first two: idempotent to 1e-9, inside the
 * check tolerance of 2e-9 of the tolerance 1e-10, and the columns of the first two coordinates are noise of norm 1e-9, above the
 * Gram-Schmidt threshold of 4e-10. Taken for basis vectors they are two directions of a range whose trace is one. */
static int32_t ci_test_noisy_projector3(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != 3 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    const double noise = 1e-9;
    for (int32_t r = 0; r < n_vec; ++r) {
        const double *x = input + (size_t)r * 3u;
        double *y = output + (size_t)r * 3u;
        y[0] = noise * x[1];
        y[1] = noise * x[0];
        y[2] = x[2];
    }
    return AIM_OK;
}

static int32_t ci_test_hvp4(void *context, const double *input, double *output)
{
    const double *h = (const double *)context;
    if (!h || !input || !output) return AIM_ERR_ARG;
    for (int32_t i = 0; i < 4; ++i) {
        output[i] = 0.0;
        for (int32_t j = 0; j < 4; ++j) output[i] += h[(size_t)i * 4u + (size_t)j] * input[j];
    }
    return AIM_OK;
}

/* An operator with an absolute certificate on a linear quantity, the kind that the tangent projections carry: it doubles its
 * argument in place and refuses (as a projection failure) if the overlap of the argument with a fixed direction that is
 * null only to 1e-10 exceeds 1e-8. */
typedef struct ci_test_scale_probe {
    int32_t calls;
    double largest_seen;
} ci_test_scale_probe;

static int32_t ci_test_absolute_certificate(void *context, int32_t n, double *vector)
{
    ci_test_scale_probe *probe = (ci_test_scale_probe *)context;
    if (!probe || !vector || n != 4) return AIM_ERR_ARG;
    ++probe->calls;
    double overlap = 0.0, largest = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        overlap += 1e-10 * vector[i];
        largest = fmax(largest, fabs(vector[i]));
    }
    probe->largest_seen = largest;
    if (fabs(overlap) > 1e-8) return AIM_ERR_PRECISION;
    for (int32_t i = 0; i < n; ++i) vector[i] *= 2.0;
    return AIM_OK;
}

static int ci_test_unit_scale_application(void)
{
    ci_test_scale_probe probe = {0, 0.0};
    const double unit[4] = {0.3, -0.4, 0.5, 0.25};
    double direct[4];
    memcpy(direct, unit, sizeof(direct));
    if (ci_test_absolute_certificate(&probe, 4, direct) != AIM_OK) {
        fprintf(stderr, "unit-scale control: the certificate refused a vector of unit size\n");
        return 0;
    }
    /* a vector of at most unit norm is passed as it is, bit for bit */
    double small[4];
    memcpy(small, unit, sizeof(small));
    probe.calls = 0;
    if (aim_gasscf_apply_at_unit_scale(4, small, ci_test_absolute_certificate, &probe) != AIM_OK ||
        probe.calls != 1 || memcmp(small, direct, sizeof(small)) != 0 || probe.largest_seen != 0.5) {
        fprintf(stderr, "unit-scale control: a vector of norm below one was changed on its way to the operator\n");
        return 0;
    }
    /* the same direction a thousand and a billion times larger: the absolute certificate refuses it applied directly,
     * and the call at unit scale returns the result of the direction, scaled back exactly */
    const double factors[3] = {1e3, 1e6, 1.0e9};
    for (int k = 0; k < 3; ++k) {
        double big[4], expected[4];
        for (int i = 0; i < 4; ++i) { big[i] = unit[i] * factors[k]; expected[i] = direct[i] * factors[k]; }
        double refused[4];
        memcpy(refused, big, sizeof(refused));
        if (ci_test_absolute_certificate(&probe, 4, refused) != AIM_ERR_PRECISION) {
            fprintf(stderr, "unit-scale control: the absolute certificate accepted a direction of scale %.0e\n", factors[k]);
            return 0;
        }
        probe.calls = 0;
        const int32_t rc = aim_gasscf_apply_at_unit_scale(4, big, ci_test_absolute_certificate, &probe);
        if (rc != AIM_OK || probe.calls != 1 || probe.largest_seen >= 1.0 || probe.largest_seen < 0.0625) {
            fprintf(stderr, "unit-scale control: the operator saw a vector of size %.3e at scale %.0e (status %d)\n",
                probe.largest_seen, factors[k], (int)rc);
            return 0;
        }
        for (int i = 0; i < 4; ++i) {
            /* the scaling is by a power of two, so the scaled-back result is the unit result times the factor to a rounding */
            if (fabs(big[i] - expected[i]) > 4.0 * DBL_EPSILON * fabs(expected[i])) {
                fprintf(stderr, "unit-scale control: element %d of the scaled-back result is %.17g, expected %.17g\n",
                    i, big[i], expected[i]);
                return 0;
            }
        }
    }
    /* a power-of-two scaling is exact: a direction that is itself a power of two times a unit one is returned exactly */
    double exact[4] = {0.3 * 1024.0, -0.4 * 1024.0, 0.5 * 1024.0, 0.25 * 1024.0};
    if (aim_gasscf_apply_at_unit_scale(4, exact, ci_test_absolute_certificate, &probe) != AIM_OK) {
        fprintf(stderr, "unit-scale control: a power-of-two multiple was refused\n");
        return 0;
    }
    for (int i = 0; i < 4; ++i)
        if (exact[i] != direct[i] * 1024.0) {
            fprintf(stderr, "unit-scale control: a power-of-two multiple was not returned exactly\n");
            return 0;
        }
    /* a vector that is not finite is passed to the operator, which refuses it; the empty and malformed calls are arguments errors */
    double bad[4] = {1.0, INFINITY, 0.0, 0.0};
    probe.calls = 0;
    (void)aim_gasscf_apply_at_unit_scale(4, bad, ci_test_absolute_certificate, &probe);
    if (probe.calls != 1 || aim_gasscf_apply_at_unit_scale(4, NULL, ci_test_absolute_certificate, &probe) != AIM_ERR_ARG ||
        aim_gasscf_apply_at_unit_scale(4, small, NULL, &probe) != AIM_ERR_ARG) {
        fprintf(stderr, "unit-scale control: a non-finite or malformed call was not handled as an argument error\n");
        return 0;
    }
    puts("unit-scale application: a direction of any norm reaches the absolute certificate at unit size and returns scaled back exactly");
    return 1;
}

static int ci_test_close(double actual, double expected, double tolerance)
{
    return isfinite(actual) && fabs(actual - expected) <= tolerance;
}

static int ci_test_vector(const char *name, const double *actual, const double *expected, size_t n)
{
    for (size_t i = 0u; i < n; ++i) {
        if (!ci_test_close(actual[i], expected[i], 2e-12)) {
            fprintf(stderr, "%s[%zu]: got %.17g, expected %.17g\n", name, i, actual[i], expected[i]);
            return 0;
        }
    }
    return 1;
}

static void ci_test_set_h(ci_test_operator *op, double h00, double h01, double h11)
{
    memset(op, 0, sizeof(*op));
    op->h[0] = h00;
    op->h[1] = h01;
    op->h[3] = h01;
    op->h[4] = h11;
    op->h[8] = 7.0;
}

int main(void)
{
    if (!ci_test_complete_projected_hessian_certificate()) return 1;
    if (!ci_test_unit_scale_application()) return 1;
    if (!ci_test_certificate_range()) return 1;
    if (!ci_test_stiefel_cache()) return 1;
    aim_gasscf_projected_basis *basis = NULL;
    int32_t basis_rank = -1;
    if (aim_gasscf_projected_basis_create_bounded(4, ci_test_projector4, NULL, 1e-12,
            8, &basis, &basis_rank) != AIM_OK || !basis || basis_rank != 2 ||
        aim_gasscf_projected_basis_rank(basis) != 2 ||
        aim_gasscf_projected_basis_is_identity(basis)) {
        fprintf(stderr, "exact projector range basis was not constructed with rank two\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    aim_gasscf_projected_basis *bounded_basis = NULL;
    int32_t bounded_rank = -1;
    if (aim_gasscf_projected_basis_create_bounded(4, ci_test_projector4, NULL, 1e-12,
            1, &bounded_basis, &bounded_rank) != AIM_ERR_CONVERGE || bounded_basis || bounded_rank != 2) {
        fprintf(stderr, "projected basis rank bound did not refuse and report the exact rank\n");
        aim_gasscf_projected_basis_destroy(bounded_basis);
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    double idempotence = 0.0, orthogonality = 0.0, completeness = 0.0, trace_defect = 0.0;
    if (aim_gasscf_projected_basis_defects(basis, &idempotence, &orthogonality,
            &completeness, &trace_defect) != AIM_OK || idempotence > 1e-12 ||
        orthogonality > 1e-12 || completeness > 1e-12 || trace_defect > 1e-12) {
        fprintf(stderr, "projected basis certification defects exceed tolerance\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    const double reduced[2] = {0.6, -0.8};
    const double expected_lift[4] = {0.6 / sqrt(2.0), 0.6 / sqrt(2.0),
                                     -0.8 / sqrt(2.0), -0.8 / sqrt(2.0)};
    double lifted[4], restricted[2];
    if (aim_gasscf_projected_basis_lift(basis, 1, reduced, lifted) != AIM_OK ||
        !ci_test_vector("orthonormal range lift", lifted, expected_lift, 4u) ||
        aim_gasscf_projected_basis_restrict(basis, 1, lifted, restricted) != AIM_OK ||
        !ci_test_vector("orthonormal range restrict", restricted, reduced, 2u)) {
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    double h4[16] = {
        1.0, 0.0, 0.4, 0.0,
        0.0, 3.0, 0.0, 0.2,
        0.4, 0.0, 2.0, 0.0,
        0.0, 0.2, 0.0, 4.0
    };
    double full_hvp[4], projected_hvp[4], reduced_hvp[2];
    if (ci_test_hvp4(h4, lifted, full_hvp) != AIM_OK ||
        ci_test_projector4(NULL, 4, 1, full_hvp, projected_hvp) != AIM_OK ||
        aim_gasscf_projected_basis_restrict(basis, 1, projected_hvp, reduced_hvp) != AIM_OK ||
        !ci_test_close(reduced_hvp[0], 0.96, 2e-12) ||
        !ci_test_close(reduced_hvp[1], -2.22, 2e-12)) {
        fprintf(stderr, "full and reduced projected HVPs disagree\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    aim_gasscf_projected_basis_destroy(basis);

    const struct {
        int32_t dimension;
        aim_gas_ci_batch_op_fn projector;
        const char *name;
    } finite_groups[] = {
        {4, ci_test_c2v_projector, "C2v Abelian orbital range"},
        {3, ci_test_c3v_projector, "C3v non-Abelian orbital range"}
    };
    for (size_t g = 0u; g < sizeof(finite_groups) / sizeof(finite_groups[0]); ++g) {
        basis = NULL;
        basis_rank = -1;
        if (aim_gasscf_projected_basis_create_bounded(finite_groups[g].dimension,
                finite_groups[g].projector, NULL, 1e-12, 4, &basis, &basis_rank) != AIM_OK ||
            !basis || basis_rank != 1 || aim_gasscf_projected_basis_rank(basis) != 1) {
            fprintf(stderr, "%s projector did not expose its exact invariant range\n", finite_groups[g].name);
            aim_gasscf_projected_basis_destroy(basis);
            return 1;
        }
        double p2 = 0.0, q = 0.0, complete = 0.0, trace = 0.0;
        if (aim_gasscf_projected_basis_defects(basis, &p2, &q, &complete, &trace) != AIM_OK ||
            p2 > 2e-11 || q > 2e-11 || complete > 2e-11 || trace > 2e-11) {
            fprintf(stderr, "%s projector range failed exactness checks\n", finite_groups[g].name);
            aim_gasscf_projected_basis_destroy(basis);
            return 1;
        }
        const double unit_range[1] = {1.0};
        const double expected_range[4] = {1.0, 0.0, 0.0, 0.0};
        double actual_range[4] = {0.0, 0.0, 0.0, 0.0};
        if (aim_gasscf_projected_basis_lift(basis, 1, unit_range, actual_range) != AIM_OK ||
            !ci_test_vector(finite_groups[g].name, actual_range, expected_range,
                (size_t)finite_groups[g].dimension)) {
            aim_gasscf_projected_basis_destroy(basis);
            return 1;
        }
        aim_gasscf_projected_basis_destroy(basis);
    }
    basis = NULL;
    if (aim_gasscf_projected_basis_create(2, ci_test_oblique_projector2, NULL, 1e-12, &basis) !=
            AIM_ERR_PRECISION || basis != NULL) {
        fprintf(stderr, "non-orthogonal idempotent projector was accepted as a range projector\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    {
        /* noise of the projector at its check tolerance must not make spurious basis vectors: the range has the rank of its
         * trace, and its basis is found from the large columns (the pivoted Cholesky), not from the noise columns */
        const double unit_range[1] = {1.0};
        const double expected_range[3] = {0.0, 0.0, 1.0};
        double actual_range[3] = {0.0, 0.0, 0.0};
        basis = NULL;
        basis_rank = -1;
        if (aim_gasscf_projected_basis_create_bounded(3, ci_test_noisy_projector3, NULL, 1e-10, 3,
                &basis, &basis_rank) != AIM_OK || !basis || basis_rank != 1 ||
            aim_gasscf_projected_basis_rank(basis) != 1 ||
            aim_gasscf_projected_basis_lift(basis, 1, unit_range, actual_range) != AIM_OK ||
            fabs(actual_range[0]) > 2e-9 || fabs(actual_range[1]) > 2e-9 || fabs(actual_range[2] - expected_range[2]) > 2e-9) {
            fprintf(stderr, "a projector with noise at its check tolerance did not expose its rank-one range\n");
            aim_gasscf_projected_basis_destroy(basis);
            return 1;
        }
        aim_gasscf_projected_basis_destroy(basis);
        printf("noisy rank-one projector: range from the pivoted Cholesky, no spurious Gram-Schmidt vector\n");
    }

    {
        /* The symmetry group is selected by positive-weight support. A
         * zero-weight unpaired E component must not reduce a positive A1 or
         * complete A1+E weighted density. */
        const double positive_a1[5] = {1.0, 0.0, 0.0, 0.0, 0.0};
        const double a1_weight[1] = {1.0};
        const double a1_with_zero_e[10] = {
            1.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 1.0, 0.0
        };
        const double a1_zero_weights[2] = {1.0, 0.0};
        double R_a1[6], defect_a1[6], R_a1_zero[24], defect_a1_zero[6];
        if (aim_gasscf_ci_root_representation(5, 1, 6, positive_a1, a1_weight,
                ci_test_c3v_a1_two_e_action, NULL, R_a1, defect_a1) != AIM_OK ||
            aim_gasscf_ci_root_representation(5, 2, 6, a1_with_zero_e, a1_zero_weights,
                ci_test_c3v_a1_two_e_action, NULL, R_a1_zero, defect_a1_zero) != AIM_OK) {
            fprintf(stderr, "C3v positive-support root representation control failed\n");
            return 1;
        }
        double a1_support_defect = 0.0, a1_zero_inclusion_defect = 0.0;
        for (int32_t g = 0; g < 6; ++g) {
            a1_support_defect = fmax(a1_support_defect, defect_a1[g]);
            a1_zero_inclusion_defect = fmax(a1_zero_inclusion_defect, defect_a1_zero[g]);
        }
        const double positive_a1_e[15] = {
            1.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 1.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 1.0, 0.0, 0.0
        };
        const double positive_a1_e_weights[3] = {0.2, 0.4, 0.4};
        const double positive_a1_e_zero[20] = {
            1.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 1.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 1.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 1.0, 0.0
        };
        const double positive_a1_e_zero_weights[4] = {0.2, 0.4, 0.4, 0.0};
        double R_a1_e[54], defect_a1_e[6], R_a1_e_zero[96], defect_a1_e_zero[6];
        if (aim_gasscf_ci_root_representation(5, 3, 6, positive_a1_e,
                positive_a1_e_weights, ci_test_c3v_a1_two_e_action, NULL,
                R_a1_e, defect_a1_e) != AIM_OK ||
            aim_gasscf_ci_root_representation(5, 4, 6, positive_a1_e_zero,
                positive_a1_e_zero_weights, ci_test_c3v_a1_two_e_action, NULL,
                R_a1_e_zero, defect_a1_e_zero) != AIM_OK) {
            fprintf(stderr, "C3v complete positive A1+E root representation control failed\n");
            return 1;
        }
        double positive_defect = 0.0, extra_zero_defect = 0.0;
        for (int32_t g = 0; g < 6; ++g) {
            positive_defect = fmax(positive_defect, defect_a1_e[g]);
            extra_zero_defect = fmax(extra_zero_defect, defect_a1_e_zero[g]);
        }
        if (a1_support_defect > 2e-12 || a1_zero_inclusion_defect < 0.1 ||
            positive_defect > 2e-12 || extra_zero_defect < 0.1) {
            fprintf(stderr, "zero-weight CI roots changed positive symmetry support (A1 %.3e/%.3e, A1+E %.3e/%.3e)\n",
                a1_support_defect, a1_zero_inclusion_defect, positive_defect, extra_zero_defect);
            return 1;
        }
        printf("positive-weight symmetry support: A1 and complete A1+E retain C3v; unpaired zero E would produce %.2e / %.2e closure defects\n",
            a1_zero_inclusion_defect, extra_zero_defect);
    }

    {
        /* Two equal-weight unlabelled roots have a parent action that leaks
         * out of their span, while the certified two-element kernel subgroup
         * acts as identity. Their skew root rotation is therefore a true H
         * gauge even though it is not a parent-G gauge. */
        const double roots[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
        const double weights[2] = {0.5, 0.5};
        const int32_t selected_h[2] = {0, 2};
        const int32_t pair_i[1] = {0}, pair_j[1] = {1};
        const double inverse_sqrt_two = 1.0 / sqrt(2.0);
        const double gauge[6] = {0.0, -inverse_sqrt_two, 0.0,
                                 inverse_sqrt_two, 0.0, 0.0};
        double R_all[16], operation_defect[4];
        if (aim_gasscf_ci_root_representation(3, 2, 4, roots, weights,
                ci_test_kernel_c2_action, NULL, R_all, operation_defect) != AIM_OK) {
            fprintf(stderr, "proper-subgroup gauge root representation setup failed\n");
            return 1;
        }
        double h_projected_gauge[6], parent_transformed[6], parent_represented[6];
        if (aim_gasscf_ci_intertwiner_project(3, 2, 4, selected_h, 2, R_all,
                ci_test_kernel_c2_action, NULL, gauge, h_projected_gauge) != AIM_OK ||
            ci_test_kernel_c2_action(NULL, 1, 3, 2, gauge, parent_transformed) != AIM_OK) {
            fprintf(stderr, "proper-subgroup gauge intertwiner setup failed\n");
            return 1;
        }
        const double *parent_R = R_all + 4;
        for (int32_t root = 0; root < 2; ++root) for (int32_t d = 0; d < 3; ++d) {
            parent_represented[(size_t)root * 3u + (size_t)d] = 0.0;
            for (int32_t source = 0; source < 2; ++source)
                parent_represented[(size_t)root * 3u + (size_t)d] +=
                    gauge[(size_t)source * 3u + (size_t)d] *
                    parent_R[(size_t)root * 2u + (size_t)source];
        }
        double parent_defect = 0.0, h_gauge_defect = 0.0;
        for (int32_t i = 0; i < 6; ++i) {
            parent_defect = fmax(parent_defect, fabs(parent_transformed[i] - parent_represented[i]));
            h_gauge_defect = fmax(h_gauge_defect, fabs(h_projected_gauge[i] - gauge[i]));
        }
        const double x[6] = {0.3, -0.8, 1.1, 0.4, 0.2, -0.5};
        const double y[6] = {-0.6, 0.7, 0.1, 0.9, -0.4, 0.8};
        double px[6], py[6], ppx[6];
        double dx = INFINITY, dy = INFINITY, dxx = INFINITY;
        memcpy(px, x, sizeof(px));
        memcpy(py, y, sizeof(py));
        if (aim_gasscf_ci_equal_weight_gauge_project(3, 2, roots, 4, selected_h, 2,
                R_all, 1, pair_i, pair_j, 1e-12, px, &dx) != AIM_OK ||
            aim_gasscf_ci_equal_weight_gauge_project(3, 2, roots, 4, selected_h, 2,
                R_all, 1, pair_i, pair_j, 1e-12, py, &dy) != AIM_OK) {
            fprintf(stderr, "proper-subgroup gauge projection repeat failed\n");
            return 1;
        }
        memcpy(ppx, px, sizeof(ppx));
        if (aim_gasscf_ci_equal_weight_gauge_project(3, 2, roots, 4, selected_h, 2,
                R_all, 1, pair_i, pair_j, 1e-12, ppx, &dxx) != AIM_OK) {
            fprintf(stderr, "proper-subgroup gauge projection idempotence check failed\n");
            return 1;
        }
        double left = 0.0, right = 0.0, idempotence = 0.0, remaining_gauge = 0.0;
        for (int32_t i = 0; i < 6; ++i) {
            left += x[i] * py[i];
            right += px[i] * y[i];
            idempotence = fmax(idempotence, fabs(px[i] - ppx[i]));
            remaining_gauge += gauge[i] * px[i];
        }
        if (parent_defect < 0.5 || h_gauge_defect > 2e-12 ||
            fabs(left - right) > 2e-12 || idempotence > 2e-12 ||
            fabs(remaining_gauge) > 2e-12 || dx > 2e-12 || dy > 2e-12 || dxx > 2e-12) {
            fprintf(stderr, "proper-subgroup gauge quotient failed (parent %.3e H %.3e sym %.3e idem %.3e residual %.3e)\n",
                parent_defect, h_gauge_defect, fabs(left - right), idempotence, fabs(remaining_gauge));
            return 1;
        }
        double pgauge[6];
        memcpy(pgauge, gauge, sizeof(pgauge));
        double gauge_defect = INFINITY;
        if (aim_gasscf_ci_equal_weight_gauge_project(3, 2, roots, 4, selected_h, 2,
                R_all, 1, pair_i, pair_j, 1e-12, pgauge, &gauge_defect) != AIM_OK) {
            fprintf(stderr, "proper-subgroup gauge direction was not removed\n");
            return 1;
        }
        double removed_norm = 0.0;
        for (int32_t i = 0; i < 6; ++i) removed_norm = fmax(removed_norm, fabs(pgauge[i]));
        if (removed_norm > 2e-12) {
            fprintf(stderr, "proper-subgroup equal-weight gauge remained (%.3e)\n", removed_norm);
            return 1;
        }
        printf("proper-subgroup equal-weight gauge: H removes root rotation, parent defect %.2e, projector symmetry %.2e\n",
            parent_defect, fabs(left - right));
    }

    {
        /* A scalar A1 positive root and one tracked zero-weight A1 root share
         * an exact sector. Their cross-root Stiefel constraint must be
         * projected orthogonally so the reduced Hessian remains symmetric. */
        const double positive_root[3] = {1.0, 0.0, 0.0};
        const double zero_root[3] = {0.0, 1.0, 0.0};
        const double u_positive[3] = {0.0, 1.0, 0.0};
        const double u_zero[3] = {2.0, 0.0, 1.0};
        const double v_positive[3] = {0.0, 3.0, 1.0};
        const double v_zero[3] = {4.0, 0.0, -2.0};
        double pu_positive[3], pu_zero[3], pv_positive[3], pv_zero[3];
        double ppu_positive[3], ppu_zero[3], defect_u = INFINITY, defect_v = INFINITY;
        if (aim_gasscf_ci_positive_zero_stiefel_project(3, 1, 1,
                positive_root, zero_root, u_positive, u_zero,
                ci_test_one_root_tangent_project, (void *)positive_root,
                ci_test_identity_project, NULL, 1e-12,
                pu_positive, pu_zero, &defect_u) != AIM_OK ||
            aim_gasscf_ci_positive_zero_stiefel_project(3, 1, 1,
                positive_root, zero_root, v_positive, v_zero,
                ci_test_one_root_tangent_project, (void *)positive_root,
                ci_test_identity_project, NULL, 1e-12,
                pv_positive, pv_zero, &defect_v) != AIM_OK ||
            aim_gasscf_ci_positive_zero_stiefel_project(3, 1, 1,
                positive_root, zero_root, pu_positive, pu_zero,
                ci_test_one_root_tangent_project, (void *)positive_root,
                ci_test_identity_project, NULL, 1e-12,
                ppu_positive, ppu_zero, &defect_u) != AIM_OK) {
            fprintf(stderr, "A1 positive/zero orthogonal tangent projection failed\n");
            return 1;
        }
        double lhs = 0.0, rhs = 0.0, idempotence = 0.0;
        for (int32_t i = 0; i < 3; ++i) {
            lhs += u_positive[i] * pv_positive[i] + u_zero[i] * pv_zero[i];
            rhs += pu_positive[i] * v_positive[i] + pu_zero[i] * v_zero[i];
            idempotence = fmax(idempotence, fabs(pu_positive[i] - ppu_positive[i]));
            idempotence = fmax(idempotence, fabs(pu_zero[i] - ppu_zero[i]));
        }
        const double tangent_u = positive_root[0] * pu_zero[0] +
            pu_positive[0] * zero_root[0] + positive_root[1] * pu_zero[1] +
            pu_positive[1] * zero_root[1] + positive_root[2] * pu_zero[2] +
            pu_positive[2] * zero_root[2];
        if (fabs(lhs - rhs) > 2e-12 || idempotence > 2e-12 || fabs(tangent_u) > 2e-12 ||
            defect_u > 2e-12 || defect_v > 2e-12) {
            fprintf(stderr, "A1 positive/zero projector is not orthogonal/idempotent/tangent (sym %.3e idem %.3e tangent %.3e)\n",
                fabs(lhs - rhs), idempotence, fabs(tangent_u));
            return 1;
        }
        printf("A1 positive/zero Stiefel projection: self-adjoint %.2e, idempotent %.2e, tangent %.2e\n",
            fabs(lhs - rhs), idempotence, fabs(tangent_u));
    }

    {
        /* A C2 reflection whose root-space axis is not aligned with the
         * parent component axis makes S and Q noncommute. The small
         * eigenvalue-one projector is lifted with exact matrix units. */
        const int32_t coordinate_root[3] = {0, 1, 0};
        const int32_t coordinate_component[3] = {0, 0, 1};
        const double small_projector[9] = {
            0.8, 0.4, 0.0,
            0.4, 0.2, 0.0,
            0.0, 0.0, 0.0
        };
        const double empty_projector[9] = {0.0};
        const double x[4] = {0.7, -0.2, 0.4, 1.1};
        const double y[4] = {-0.5, 0.8, 1.3, 0.2};
        double px[4], py[4], ppx[4], empty[4];
        double dx = INFINITY, dy = INFINITY, dxx = INFINITY;
        if (aim_gasscf_ci_component_block_lift_project(2, 2, 3, 2,
                coordinate_root, coordinate_component, small_projector,
                ci_test_component_block_apply, NULL,
                x, 1e-12, px, &dx) != AIM_OK ||
            aim_gasscf_ci_component_block_lift_project(2, 2, 3, 2,
                coordinate_root, coordinate_component, small_projector,
                ci_test_component_block_apply, NULL,
                y, 1e-12, py, &dy) != AIM_OK ||
            aim_gasscf_ci_component_block_lift_project(2, 2, 3, 2,
                coordinate_root, coordinate_component, small_projector,
                ci_test_component_block_apply, NULL,
                px, 1e-12, ppx, &dxx) != AIM_OK ||
            aim_gasscf_ci_component_block_lift_project(2, 2, 3, 2,
                coordinate_root, coordinate_component, empty_projector,
                NULL, NULL,
                x, 1e-12, empty, &dx) != AIM_OK) {
            fprintf(stderr, "C2 noncommuting component/Reynolds intersection projection failed\n");
            return 1;
        }
        const double expected0 = 0.8 * x[0] + 0.4 * x[2];
        const double expected1 = 0.4 * x[0] + 0.2 * x[2];
        double self_adjoint_left = 0.0, self_adjoint_right = 0.0, idempotence = 0.0;
        for (int32_t i = 0; i < 4; ++i) {
            self_adjoint_left += x[i] * py[i];
            self_adjoint_right += px[i] * y[i];
            idempotence = fmax(idempotence, fabs(px[i] - ppx[i]));
        }
        double empty_norm = 0.0;
        for (int32_t i = 0; i < 4; ++i) empty_norm = fmax(empty_norm, fabs(empty[i]));
        if (fabs(px[0] - expected0) > 2e-12 || fabs(px[1]) > 2e-12 ||
            fabs(px[2] - expected1) > 2e-12 || fabs(px[3]) > 2e-12 ||
            fabs(self_adjoint_left - self_adjoint_right) > 2e-12 ||
            idempotence > 2e-12 || empty_norm > 0.0 || dx > 2e-12 || dy > 2e-12 || dxx > 2e-12) {
            fprintf(stderr, "C2 component/subgroup intersection is not orthogonal/idempotent (sym %.3e idem %.3e defect %.3e)\n",
                fabs(self_adjoint_left - self_adjoint_right), idempotence, fmax(dx, fmax(dy, dxx)));
            return 1;
        }
        printf("C2 noncommuting component/subgroup intersection: self-adjoint %.2e, idempotent %.2e, empty %.2e\n",
            fabs(self_adjoint_left - self_adjoint_right), idempotence, empty_norm);
    }

    {
        const double roots[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
        const double u[6] = {0.4, 0.6, 0.8, -0.2, 0.9, 0.5};
        const double v[6] = {-0.7, 0.1, 0.3, 0.5, -0.4, 0.2};
        double pu[6], pv[6], ppu[6];
        double defect_u = INFINITY, defect_v = INFINITY, defect_uu = INFINITY;
        if (aim_gasscf_ci_positive_stiefel_intersection_project(3, 2, roots, u,
                ci_test_identity_project, NULL, 1e-12, pu, &defect_u) != AIM_OK ||
            aim_gasscf_ci_positive_stiefel_intersection_project(3, 2, roots, v,
                ci_test_identity_project, NULL, 1e-12, pv, &defect_v) != AIM_OK ||
            aim_gasscf_ci_positive_stiefel_intersection_project(3, 2, roots, pu,
                ci_test_identity_project, NULL, 1e-12, ppu, &defect_uu) != AIM_OK) {
            fprintf(stderr, "two-root Stiefel tangent intersection projection failed\n");
            return 1;
        }
        double left = 0.0, right = 0.0, idempotence = 0.0;
        for (int32_t i = 0; i < 6; ++i) {
            left += u[i] * pv[i];
            right += pu[i] * v[i];
            idempotence = fmax(idempotence, fabs(pu[i] - ppu[i]));
        }
        const double tangent00 = pu[0];
        const double tangent11 = pu[4];
        const double tangent01 = pu[1] + pu[3];
        if (fabs(left - right) > 2e-12 || idempotence > 2e-12 ||
            fabs(tangent00) > 2e-12 || fabs(tangent11) > 2e-12 ||
            fabs(tangent01) > 2e-12 || defect_u > 2e-12 || defect_v > 2e-12 || defect_uu > 2e-12) {
            fprintf(stderr, "two-root Stiefel projector lacks orthogonality/idempotence/tangent (sym %.3e idem %.3e tangent %.3e)\n",
                fabs(left - right), idempotence, fabs(tangent01));
            return 1;
        }
        printf("two-root Stiefel projector: self-adjoint %.2e, idempotent %.2e, tangent %.2e\n",
            fabs(left - right), idempotence, fmax(fabs(tangent00), fmax(fabs(tangent11), fabs(tangent01))));
    }

    {
        const double roots_c3v[8] = {1.0, 0.0, 0.0, 0.0,
                                     0.0, 1.0, 0.0, 0.0};
        const double weights_c3v[2] = {0.5, 0.5};
        const double unequal_c3v[2] = {0.4, 0.6};
        double R_c3v[24], defects_c3v[6];
        if (aim_gasscf_ci_root_representation(4, 2, 6, roots_c3v, weights_c3v,
                ci_test_c3v_two_copy_action, NULL, R_c3v, defects_c3v) != AIM_OK) {
            fprintf(stderr, "complete equal-weight C3v root representation was not constructed\n");
            return 1;
        }
        for (int32_t g = 0; g < 6; ++g) if (defects_c3v[g] > 2e-12) {
            fprintf(stderr, "C3v root representation operation %d defect %.3e\n", (int)g, defects_c3v[g]);
            return 1;
        }
        double unequal_R[24], unequal_defect[6];
        if (aim_gasscf_ci_root_representation(4, 2, 6, roots_c3v, unequal_c3v,
                ci_test_c3v_two_copy_action, NULL, unequal_R, unequal_defect) != AIM_OK) return 1;
        double unequal_max = 0.0;
        for (int32_t g = 0; g < 6; ++g) unequal_max = fmax(unequal_max, unequal_defect[g]);
        if (unequal_max < 0.05) {
            fprintf(stderr, "unequal weights were falsely accepted for a non-Abelian root block\n");
            return 1;
        }
        const double candidate_c3v[8] = {1.0, 0.0, 0.25, 0.0,
                                         0.0, 1.0, 0.0, 0.25};
        const int32_t ops_c3v[6] = {0, 1, 2, 3, 4, 5};
        double retracted_c3v[8], retract_defect = 0.0;
        if (aim_gasscf_ci_equivariant_polar_retract(4, 2, 6, ops_c3v, 6, R_c3v,
                ci_test_c3v_two_copy_action, NULL, candidate_c3v, 1e-11,
                retracted_c3v, &retract_defect) != AIM_OK || retract_defect > 2e-11) {
            fprintf(stderr, "C3v equivariant polar retraction failed (defect %.3e)\n", retract_defect);
            return 1;
        }
        double step_norm = 0.0;
        for (size_t i = 0u; i < 8u; ++i)
            step_norm = fmax(step_norm, fabs(retracted_c3v[i] - roots_c3v[i]));
        if (step_norm < 0.05) {
            fprintf(stderr, "C3v invariant trial retraction did not retain its nonzero proposed step\n");
            return 1;
        }
        double D[4][4], rho[4][4] = {{0.0}}, rdm_defect = 0.0;
        for (int32_t col = 0; col < 4; ++col) {
            double input[4] = {0.0, 0.0, 0.0, 0.0}, output[4];
            input[col] = 1.0;
            if (ci_test_c3v_two_copy_action(NULL, 1, 4, 1, input, output) != AIM_OK) return 1;
            for (int32_t row = 0; row < 4; ++row) D[row][col] = output[row];
        }
        for (int32_t i = 0; i < 4; ++i) for (int32_t j = 0; j < 4; ++j)
            for (int32_t r = 0; r < 2; ++r)
                rho[i][j] += weights_c3v[r] * retracted_c3v[(size_t)r * 4u + (size_t)i] *
                             retracted_c3v[(size_t)r * 4u + (size_t)j];
        for (int32_t p = 0; p < 4; ++p) for (int32_t q = 0; q < 4; ++q) {
            double transformed = 0.0;
            for (int32_t i = 0; i < 4; ++i) for (int32_t j = 0; j < 4; ++j)
                transformed += D[p][i] * rho[i][j] * D[q][j];
            rdm_defect = fmax(rdm_defect, fabs(transformed - rho[p][q]));
        }
        if (rdm_defect > 2e-11) {
            fprintf(stderr, "nonzero C3v trial weighted determinant density lost covariance %.3e\n", rdm_defect);
            return 1;
        }
        printf("equivariant CI retraction: C3v equal-weight root block, nonzero step %.2e, weighted density defect %.2e, unequal-weight refusal witness %.2e\n",
            step_norm, rdm_defect, unequal_max);
    }

    {
        /* A second copy of the real C3v irrep gives a nonzero physical
         * symmetry-preserving CI tangent after quotienting the equal-weight
         * root-frame gauge. This checks the root intertwiner and Stiefel
         * projections together, rather than only checking the polar map. */
        const double roots[8] = {1.0, 0.0, 0.0, 0.0,
                                 0.0, 1.0, 0.0, 0.0};
        const double weights[2] = {0.5, 0.5};
        const double ambient[8] = {0.2, -0.4, 0.6, 0.1,
                                   0.7, 0.3, -0.2, 0.5};
        const int32_t ops[6] = {0, 1, 2, 3, 4, 5};
        double R[24], defects[6], invariant[8], tangent[8], transformed[8];
        if (aim_gasscf_ci_root_representation(4, 2, 6, roots, weights,
                ci_test_c3v_two_copy_action, NULL, R, defects) != AIM_OK ||
            aim_gasscf_ci_intertwiner_project(4, 2, 6, ops, 6, R,
                ci_test_c3v_two_copy_action, NULL, ambient, invariant) != AIM_OK ||
            aim_gasscf_ci_stiefel_project(4, 2, roots, weights, invariant,
                AIM_GASSCF_CI_TANGENT_PROJECTIVE, ci_test_identity_project, NULL,
                1e-11, tangent) != AIM_OK) {
            fprintf(stderr, "C3v weighted root-block tangent projection failed\n");
            return 1;
        }
        double tangent_norm = 0.0, stiefel_defect = 0.0, intertwiner_defect = 0.0;
        for (size_t i = 0u; i < 8u; ++i) tangent_norm += tangent[i] * tangent[i];
        for (int32_t i = 0; i < 2; ++i) for (int32_t j = 0; j < 2; ++j) {
            double cy = 0.0, yc = 0.0;
            for (int32_t k = 0; k < 4; ++k) {
                cy += roots[(size_t)i * 4u + (size_t)k] * tangent[(size_t)j * 4u + (size_t)k];
                yc += tangent[(size_t)i * 4u + (size_t)k] * roots[(size_t)j * 4u + (size_t)k];
            }
            stiefel_defect = fmax(stiefel_defect, fabs(cy + yc));
        }
        for (int32_t g = 0; g < 6; ++g) {
            if (ci_test_c3v_two_copy_action(NULL, g, 4, 2, tangent, transformed) != AIM_OK) return 1;
            for (int32_t r = 0; r < 2; ++r) for (int32_t k = 0; k < 4; ++k) {
                double represented = 0.0;
                for (int32_t s = 0; s < 2; ++s)
                    represented += tangent[(size_t)s * 4u + (size_t)k] *
                                   R[(size_t)g * 4u + (size_t)s * 2u + (size_t)r];
                intertwiner_defect = fmax(intertwiner_defect,
                    fabs(transformed[(size_t)r * 4u + (size_t)k] - represented));
            }
        }
        if (!(tangent_norm > 1e-3) || stiefel_defect > 2e-11 || intertwiner_defect > 2e-11) {
            fprintf(stderr, "C3v joint root tangent lost nonzero/invariant tangent (norm %.3e, Stiefel %.3e, intertwiner %.3e)\n",
                sqrt(tangent_norm), stiefel_defect, intertwiner_defect);
            return 1;
        }
        printf("equivariant CI tangent: C3v equal-weight two-copy block, norm %.2e, Stiefel %.2e, intertwiner %.2e\n",
            sqrt(tangent_norm), stiefel_defect, intertwiner_defect);
    }

    const double roots[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    const double unequal[2] = {0.75, 0.25};
    const double equal[2] = {0.5, 0.5};
    const double zero_weight[2] = {1.0, 0.0};
    ci_test_operator op;
    ci_test_set_h(&op, 1.0, 0.2, 3.0);

    if (aim_gasscf_ci_manifold_validate(3, 2, roots, unequal, ci_test_sector_project,
                                        NULL, 1e-12) != AIM_OK) {
        fprintf(stderr, "valid orthonormal exact-sector roots were rejected\n");
        return 1;
    }
    const double nonclosed[6] = {1.0, 0.0, 0.0, 0.0, 0.7071067811865475, 0.7071067811865475};
    if (aim_gasscf_ci_manifold_validate(3, 2, nonclosed, unequal, ci_test_sector_project,
                                        NULL, 1e-12) != AIM_ERR_PRECISION) {
        fprintf(stderr, "nonclosed root block was accepted\n");
        return 1;
    }

    const double ambient[6] = {2.0, 3.0, 4.0, 5.0, 7.0, 6.0};
    double tangent[6];
    const double expected_stiefel[6] = {0.0, -1.0, 0.0, 1.0, 0.0, 0.0};
    const double expected_projective[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (aim_gasscf_ci_stiefel_project(3, 2, roots, unequal, ambient,
            AIM_GASSCF_CI_TANGENT_STIEFEL, ci_test_sector_project, NULL, 1e-12, tangent) != AIM_OK ||
        !ci_test_vector("unequal-weight Stiefel tangent", tangent, expected_stiefel, 6u)) return 1;
    if (aim_gasscf_ci_stiefel_project(3, 2, roots, equal, ambient,
            AIM_GASSCF_CI_TANGENT_PROJECTIVE, ci_test_sector_project, NULL, 1e-12, tangent) != AIM_OK ||
        !ci_test_vector("equal-weight projective tangent", tangent, expected_projective, 6u)) return 1;
    if (aim_gasscf_ci_stiefel_project(3, 2, roots, unequal, ambient,
            AIM_GASSCF_CI_TANGENT_PROJECTIVE, ci_test_sector_project, NULL, 1e-12, tangent) != AIM_OK ||
        !ci_test_vector("unequal-weight physical rotation", tangent, expected_stiefel, 6u)) return 1;

    double objective = 0.0;
    double gradient[6];
    const double expected_gradient[6] = {0.0, 0.1, 0.0, -0.1, 0.0, 0.0};
    if (aim_gasscf_ci_weighted_gradient(3, 2, roots, unequal, ci_test_h_apply,
            ci_test_sector_project, &op, 1e-12, &objective, gradient) != AIM_OK ||
        !ci_test_close(objective, 1.5, 2e-12) ||
        !ci_test_vector("unequal-weight Riemannian gradient", gradient, expected_gradient, 6u)) {
        fprintf(stderr, "weighted gradient/objective control failed (E=%.17g)\n", objective);
        return 1;
    }

    const double rotation[6] = {0.0, 1.0, 0.0, -1.0, 0.0, 0.0};
    const double zero_dH[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double hvp[6];
    if (aim_gasscf_ci_weighted_hvp(3, 2, roots, unequal, rotation, zero_dH,
            AIM_GASSCF_CI_TANGENT_STIEFEL, ci_test_h_apply, ci_test_sector_project,
            &op, 1e-12, hvp) != AIM_OK ||
        !ci_test_vector("normalization-curved weighted HVP", hvp, rotation, 6u)) return 1;

    ci_test_set_h(&op, 1.0, 0.0, 2.0);
    const double targets[2] = {1.0, 2.0};
    const double zero[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double zero_objective = 0.0;
    double zero_gradient[6];
    if (aim_gasscf_ci_weighted_gradient(3, 2, roots, zero_weight, ci_test_h_apply,
            ci_test_sector_project, &op, 1e-12, &zero_objective, zero_gradient) != AIM_OK ||
        !ci_test_close(zero_objective, 1.0, 2e-12) ||
        !ci_test_vector("zero-weight excluded from objective", zero_gradient, zero, 6u)) {
        fprintf(stderr, "zero-weight root changed the weighted objective (E=%.17g)\n", zero_objective);
        return 1;
    }
    double residual[6];
    if (aim_gasscf_ci_zero_weight_residual(3, 2, roots, zero_weight, targets,
            ci_test_h_apply, ci_test_sector_project, &op, 1e-12, residual) != AIM_OK ||
        !ci_test_vector("zero-weight eigenvector residual", residual, zero, 6u)) return 1;
    double response[6];
    const double expected_response[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    if (aim_gasscf_ci_zero_weight_response_jvp(3, 2, roots, zero_weight, targets,
            rotation, zero_dH, ci_test_h_apply, ci_test_sector_project, &op,
            1e-12, response) != AIM_OK ||
        !ci_test_vector("zero-weight exact response Jacobian", response, expected_response, 6u)) return 1;
    const double dH_offdiag[6] = {0.0, 0.0, 0.0, 0.5, 0.0, 0.0};
    const double zero_direction[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const double expected_mixed_response[6] = {0.0, 0.0, 0.0, 0.5, 0.0, 0.0};
    if (aim_gasscf_ci_zero_weight_response_jvp(3, 2, roots, zero_weight, targets,
            zero_direction, dH_offdiag, ci_test_h_apply, ci_test_sector_project, &op,
            1e-12, response) != AIM_OK ||
        !ci_test_vector("zero-weight H-prime response", response, expected_mixed_response, 6u)) return 1;

    puts("GASSCF CI manifold controls: exact sector, Stiefel/projective gauge, weighted gradient/HVP, and zero-weight response");
    return 0;
}
