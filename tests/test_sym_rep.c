/*
 * test_sym_rep.c -- generated non-Abelian point-group irreps, partner spaces and induced CI action
 *
 * A D3 group is supplied only as its exact multiplication table and faithful 3D vector action. The test checks the
 * generated complete real irrep set, its multidimensional E partner space, two equivalent orbital partner copies,
 * central CI projector idempotence and the group law of the streamed signed-minor determinant action. A synthetic
 * equal-weight E ensemble also exercises covariance of both averaged 1- and 2-RDMs.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_sym_det_action.h"
#include "aim/gasscf_ensemble.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

typedef int32_t (*sym_ci_batch_op_fn)(void *, int32_t, int32_t, const double *, double *);

static void d3_group(int32_t mul[36], double R[54], double E[24])
{
    const double c120 = -0.5;
    const double s120 = 0.86602540378443864676372317075294;
    for (int32_t f = 0; f < 2; ++f) {
        for (int32_t k = 0; k < 3; ++k) {
            const int32_t g = 3 * f + k;
            const double c = k == 0 ? 1.0 : (k == 1 ? c120 : c120);
            const double s = k == 0 ? 0.0 : (k == 1 ? s120 : -s120);
            double *G = E + (size_t)g * 4u;
            if (!f) {
                G[0] = c; G[1] = -s; G[2] = s; G[3] = c;
            } else {
                G[0] = c; G[1] = s; G[2] = s; G[3] = -c;
            }
            double *Q = R + (size_t)g * 9u;
            memset(Q, 0, 9u * sizeof(double));
            Q[0] = G[0]; Q[1] = G[1]; Q[3] = G[2]; Q[4] = G[3]; Q[8] = 1.0;
        }
    }
    for (int32_t g = 0; g < 6; ++g) {
        const int32_t k = g % 3, f = g / 3;
        for (int32_t h = 0; h < 6; ++h) {
            const int32_t l = h % 3, hf = h / 3;
            int32_t kp = (k + (f ? -l : l)) % 3;
            if (kp < 0) kp += 3;
            mul[6 * g + h] = 3 * (f ^ hf) + kp;
        }
    }
}

static double max_error(const double *a, const double *b, size_t n)
{
    double e = 0.0;
    for (size_t i = 0; i < n; ++i) e = fmax(e, fabs(a[i] - b[i]));
    return e;
}

int main(void)
{
    const int32_t c1_mul[1] = {0};
    const double c1_R[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    aim_sym_rep *c1_rep = NULL;
    CHECK(aim_sym_rep_create(1, c1_mul, c1_R, 1e-10, &c1_rep) == AIM_OK,
          "generate the complete C1 representation");
    CHECK(aim_sym_rep_n_irrep(c1_rep) == 1 && aim_sym_rep_irrep_dim(c1_rep, 0) == 1,
          "C1 has one trivial irrep");
    aim_sym_rep_destroy(c1_rep);

    /* C2v is the water point group. Its Cartesian representation contains A1,
     * B1 and B2; tensor products then complete A2, and duplicate candidates
     * must remain acceptable once all four irreps are present. */
    const int32_t c2v_mul[16] = {
        0, 1, 2, 3,
        1, 0, 3, 2,
        2, 3, 0, 1,
        3, 2, 1, 0
    };
    const double c2v_R[36] = {
        1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
       -1.0, 0.0, 0.0, 0.0,-1.0, 0.0, 0.0, 0.0, 1.0,
        1.0, 0.0, 0.0, 0.0,-1.0, 0.0, 0.0, 0.0, 1.0,
       -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0
    };
    aim_sym_rep *c2v_rep = NULL;
    CHECK(aim_sym_rep_create(4, c2v_mul, c2v_R, 1e-10, &c2v_rep) == AIM_OK,
          "generate the complete C2v representation");
    CHECK(aim_sym_rep_n_irrep(c2v_rep) == 4,
          "C2v has four irreps, got %d", (int)aim_sym_rep_n_irrep(c2v_rep));
    aim_sym_rep_destroy(c2v_rep);

    int32_t mul[36];
    double R[54], E[24];
    d3_group(mul, R, E);
    aim_sym_rep *rep = NULL;
    CHECK(aim_sym_rep_create(6, mul, R, 1e-10, &rep) == AIM_OK, "generate complete D3 real irreps");
    CHECK(aim_sym_rep_n_irrep(rep) == 3, "D3 has three real irreps, got %d", (int)aim_sym_rep_n_irrep(rep));
    int32_t e_irrep = -1, a1_irrep = -1, a2_irrep = -1;
    double dims2 = 0.0;
    for (int32_t ir = 0; ir < aim_sym_rep_n_irrep(rep); ++ir) {
        const int32_t d = aim_sym_rep_irrep_dim(rep, ir);
        double chi = 0.0;
        CHECK(aim_sym_rep_character(rep, ir, 3, &chi) == AIM_OK, "read D3 character");
        dims2 += (double)d * (double)d / (double)aim_sym_rep_irrep_schur_dim(rep, ir);
        if (d == 2) e_irrep = ir;
        else if (chi > 0.5) a1_irrep = ir;
        else a2_irrep = ir;
    }
    CHECK(e_irrep >= 0 && a1_irrep >= 0 && a2_irrep >= 0 && dims2 == 6.0, "D3 dimensions and completeness");
    CHECK(aim_sym_rep_irrep_schur_dim(rep, e_irrep) == 1, "D3 E is a real two-dimensional irrep");

    char group_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    char irrep_identity[3][AIM_SYM_REP_IDENTITY_CAP];
    for (int32_t ir = 0; ir < aim_sym_rep_n_irrep(rep); ++ir) {
        char fp[AIM_SYM_REP_FINGERPRINT_CAP];
        int32_t dimension = 0, partner_count = 0, resolved = -1;
        CHECK(aim_sym_rep_identity(rep, ir, fp, sizeof(fp), irrep_identity[ir], sizeof(irrep_identity[ir]),
                                   &dimension, &partner_count) == AIM_OK,
              "format exact generated irrep identity");
        if (ir == 0) memcpy(group_fingerprint, fp, sizeof(group_fingerprint));
        else CHECK(strcmp(group_fingerprint, fp) == 0, "all irreps carry the same exact group fingerprint");
        CHECK(dimension == aim_sym_rep_irrep_dim(rep, ir) && partner_count == dimension,
              "identity records the exact partner dimension");
        CHECK(aim_sym_rep_resolve_identity(rep, fp, irrep_identity[ir], dimension, partner_count, &resolved) == AIM_OK &&
              resolved == ir, "canonical identity resolves to the generated irrep index");
        for (int32_t prior = 0; prior < ir; ++prior)
            CHECK(strcmp(irrep_identity[prior], irrep_identity[ir]) != 0, "generated irrep identities are unique");
    }
    int32_t unresolved = 0;
    CHECK(aim_sym_rep_resolve_identity(rep, group_fingerprint, "E", 2, 2, &unresolved) == AIM_ERR_UNSUPPORTED &&
          unresolved == -1, "traditional irrep labels are never guessed");
    CHECK(aim_sym_rep_resolve_identity(rep, "not-this-group", irrep_identity[e_irrep], 2, 2, &unresolved) == AIM_ERR_UNSUPPORTED,
          "identity with a different group fingerprint is refused");
    CHECK(aim_sym_rep_resolve_identity(rep, group_fingerprint, irrep_identity[e_irrep], 1, 2, &unresolved) == AIM_ERR_UNSUPPORTED,
          "identity with a wrong dimension is refused");
    CHECK(aim_sym_rep_resolve_identity(rep, group_fingerprint, irrep_identity[e_irrep], 0, 0, &unresolved) == AIM_OK &&
          unresolved == e_irrep, "zero dimension and partner count infer from the exact identity token");
    CHECK(aim_sym_rep_resolve_identity(rep, group_fingerprint, irrep_identity[e_irrep], 2, 0, &unresolved) == AIM_OK &&
          unresolved == e_irrep, "unknown partner count is inferred when dimension is explicit");
    CHECK(aim_sym_rep_resolve_identity(rep, group_fingerprint, irrep_identity[e_irrep], 0, 2, &unresolved) == AIM_OK &&
          unresolved == e_irrep, "unknown dimension is inferred when partner count is explicit");
    CHECK(aim_sym_rep_resolve_identity(rep, group_fingerprint, irrep_identity[e_irrep], -1, 0, &unresolved) == AIM_ERR_ARG &&
          unresolved == -1, "negative requested dimension is invalid");
    aim_sym_rep *rep_again = NULL;
    CHECK(aim_sym_rep_create(6, mul, R, 1e-10, &rep_again) == AIM_OK, "regenerate the same exact D3 table");
    for (int32_t ir = 0; ir < aim_sym_rep_n_irrep(rep); ++ir) {
        char fp[AIM_SYM_REP_FINGERPRINT_CAP], token[AIM_SYM_REP_IDENTITY_CAP];
        int32_t dimension = 0, partner_count = 0;
        CHECK(aim_sym_rep_identity(rep_again, ir, fp, sizeof(fp), token, sizeof(token), &dimension, &partner_count) == AIM_OK &&
              strcmp(fp, group_fingerprint) == 0 && strcmp(token, irrep_identity[ir]) == 0,
              "same exact group table regenerates the same irrep identity");
    }
    aim_sym_rep_destroy(rep_again);

    /* Two independent E partner copies inside A1 + A2 + E + E. */
    double U6[6 * 6 * 6];
    memset(U6, 0, sizeof(U6));
    for (int32_t g = 0; g < 6; ++g) {
        double chi_a2 = 0.0;
        (void)aim_sym_rep_character(rep, a2_irrep, g, &chi_a2);
        double *Ug = U6 + (size_t)g * 36u;
        Ug[0] = 1.0; Ug[7] = chi_a2;
        for (int32_t i = 0; i < 2; ++i)
            for (int32_t j = 0; j < 2; ++j) {
                Ug[(size_t)(2 + i) * 6u + (size_t)(2 + j)] = E[(size_t)g * 4u + (size_t)i * 2u + (size_t)j];
                Ug[(size_t)(4 + i) * 6u + (size_t)(4 + j)] = E[(size_t)g * 4u + (size_t)i * 2u + (size_t)j];
            }
    }
    double partner[2 * 2 * 6], defect = 0.0;
    int32_t n_copy = 0;
    CHECK(aim_sym_rep_partner_bases(rep, e_irrep, 6, U6, 2, partner, &n_copy, &defect) == AIM_OK,
          "extract full E partner copies");
    CHECK(n_copy == 2 && defect < 1e-8, "two complete E copies, count=%d defect=%.3e", (int)n_copy, defect);
    double x[6] = {0.0, 1.0, 0.0, 0.0, 0.0, 0.0}, y[6] = {0.0};
    CHECK(aim_sym_rep_project(rep, a2_irrep, 6, U6, x, y) == AIM_OK, "project onto A2");
    CHECK(max_error(y, x, 6) < 1e-10, "central A2 projector preserves the A2 vector");

    /* D3 acts on two spin channels through exact alpha/beta minors. */
    const uint32_t det_a[4] = {1u, 1u, 2u, 2u};
    const uint32_t det_b[4] = {1u, 2u, 1u, 2u};
    double c0[4] = {0.2, -0.3, 0.4, 0.5}, c1[4], c2[4], c3[4];
    for (int32_t g = 0; g < 6; ++g) {
        aim_sym_det_action_plan *plan = NULL;
        double fast[4];
        CHECK(aim_sym_det_action_plan_create(2, 4, det_a, det_b, NULL, E + (size_t)g * 4u, 1e-10, &plan) == AIM_OK,
              "prepare matrix-free determinant action");
        CHECK(aim_sym_det_action_plan_apply(plan, 1, c0, fast) == AIM_OK, "apply matrix-free determinant action");
        CHECK(aim_sym_rep_ci_action(2, 4, det_a, det_b, E + (size_t)g * 4u, c0, c1) == AIM_OK,
              "apply signed-minor reference action");
        CHECK(max_error(fast, c1, 4) < 2e-12, "Givens and signed-minor actions agree for operation %d", (int)g);
        aim_sym_det_action_plan_destroy(plan);
        for (int32_t h = 0; h < 6; ++h) {
            CHECK(aim_sym_rep_ci_action(2, 4, det_a, det_b, E + (size_t)h * 4u, c0, c1) == AIM_OK,
                  "apply first determinant action");
            CHECK(aim_sym_rep_ci_action(2, 4, det_a, det_b, E + (size_t)g * 4u, c1, c2) == AIM_OK,
                  "apply second determinant action");
            const int32_t gh = mul[6 * g + h];
            CHECK(aim_sym_rep_ci_action(2, 4, det_a, det_b, E + (size_t)gh * 4u, c0, c3) == AIM_OK,
                  "apply product determinant action");
            CHECK(max_error(c2, c3, 4) < 2e-12, "determinant action closure at %d,%d", (int)g, (int)h);
        }
    }
    double projected[4], projected_twice[4];
    CHECK(aim_sym_rep_ci_project_batch(rep, e_irrep, 2, 4, det_a, det_b, NULL, 1, E, c0, projected) == AIM_OK,
          "stream central E projector over determinant actions");
    CHECK(aim_sym_rep_ci_project_batch(rep, e_irrep, 2, 4, det_a, det_b, NULL, 1, E, projected, projected_twice) == AIM_OK,
          "repeat central E projector");
    CHECK(max_error(projected, projected_twice, 4) < 2e-12, "CI central projector is idempotent");
    aim_sym_rep_ci_projector_plan *projector_plan = NULL;
    const double batch_in[8] = {0.2, -0.3, 0.4, 0.5, -0.1, 0.6, 0.25, -0.4};
    double batch_out[8], batch_ref[4];
    CHECK(aim_sym_rep_ci_projector_plan_create(rep, e_irrep, 2, 4, det_a, det_b, NULL, E,
                                               &projector_plan) == AIM_OK,
          "prepare reusable central CI projector plan");
    CHECK(aim_sym_rep_ci_projector_plan_apply(projector_plan, 2, batch_in, batch_out) == AIM_OK,
          "apply reusable projector to a root-major batch");
    sym_ci_batch_op_fn solver_projector = aim_sym_rep_ci_projector_callback;
    CHECK(solver_projector(projector_plan, 4, 2, batch_in, batch_out) == AIM_OK,
          "call the exact multi-root solver projector callback");
    CHECK(solver_projector(projector_plan, 3, 2, batch_in, batch_out) == AIM_ERR_ARG,
          "callback rejects a determinant count different from its certified plan");
    for (int32_t root = 0; root < 2; ++root) {
        CHECK(aim_sym_rep_ci_project_batch(rep, e_irrep, 2, 4, det_a, det_b, NULL, 1, E,
                                           batch_in + (size_t)root * 4u, batch_ref) == AIM_OK,
              "form one-root projector reference");
        CHECK(max_error(batch_out + (size_t)root * 4u, batch_ref, 4) < 2e-12,
              "reusable root-major projector agrees for root %d", (int)root);
    }
    aim_sym_rep_ci_projector_plan_destroy(projector_plan);
    const uint32_t short_a[3] = {1u, 1u, 2u}, short_b[3] = {1u, 2u, 1u};
    double short_in[3] = {1.0, 0.0, 0.0}, short_out[3] = {9.0, 9.0, 9.0};
    CHECK(aim_sym_rep_ci_project_batch(rep, e_irrep, 2, 3, short_a, short_b, NULL, 1, E, short_in, short_out) == AIM_ERR_UNSUPPORTED,
          "a non-closed truncated determinant set is refused");
    CHECK(short_out[0] == 0.0 && short_out[1] == 0.0 && short_out[2] == 0.0,
          "a refused projector leaves no partial symmetry result");

    /* The induced one-electron CI representation must carry each E component with the exact generated Gamma matrices. */
    double generated_E[24];
    for (int32_t g = 0; g < 6; ++g)
        CHECK(aim_sym_rep_irrep_matrix(rep, e_irrep, g, generated_E + (size_t)g * 4u) == AIM_OK,
              "read generated E partner matrix");
    const uint32_t one_e_a[2] = {1u, 2u}, one_e_b[2] = {0u, 0u};
    const int32_t e_mid[2] = {19, 19}, e_ir[2] = {e_irrep, e_irrep}, e_component[2] = {0, 1};
    const double e_ci[4] = {1.0, 0.0, 0.0, 1.0};
    CHECK(aim_sym_rep_ci_multiplet_check(rep, 2, 2, one_e_a, one_e_b, NULL, generated_E, 2,
                                         e_mid, e_ir, e_component, e_ci, 1e-10, &defect) == AIM_OK,
          "the induced determinant action matches every E partner transformation (%.3e)", defect);
    const int32_t swapped_component[2] = {1, 0};
    CHECK(aim_sym_rep_ci_multiplet_check(rep, 2, 2, one_e_a, one_e_b, NULL, generated_E, 2,
                                         e_mid, e_ir, swapped_component, e_ci, 1e-10, NULL) == AIM_ERR_PRECISION,
          "a partner label inconsistent with the actual CI action is rejected");

    /* Extract the spin-singlet E partners in the symmetric-traceless part of E tensor E from the induced determinant
     * representation. Derive their spin-free 1- and chemist-order 2-RDMs directly from those normalized CI vectors. */
    const int32_t mid[2] = {7, 7}, ir[2] = {e_irrep, e_irrep}, component[2] = {0, 1};
    const double energy[2] = {-1.25, -1.25}, weight[2] = {0.5, 0.5};
    double Udet[6 * 4 * 4], det_unit[4], det_image[4];
    for (int32_t g = 0; g < 6; ++g)
        for (int32_t col = 0; col < 4; ++col) {
            memset(det_unit, 0, sizeof(det_unit));
            det_unit[col] = 1.0;
            CHECK(aim_sym_rep_ci_action(2, 4, det_a, det_b, E + (size_t)g * 4u, det_unit, det_image) == AIM_OK,
                  "form a column of the two-electron induced representation");
            for (int32_t row = 0; row < 4; ++row)
                Udet[(size_t)g * 16u + (size_t)row * 4u + (size_t)col] = det_image[row];
        }
    double pair_ci[2 * 4];
    int32_t n_pair_copy = 0;
    CHECK(aim_sym_rep_partner_bases(rep, e_irrep, 4, Udet, 1, pair_ci, &n_pair_copy, &defect) == AIM_OK &&
          n_pair_copy == 1, "extract the complete spin-singlet E CI partner copy");
    CHECK(aim_sym_rep_ci_multiplet_check(rep, 2, 4, det_a, det_b, NULL, E, 2,
                                         mid, ir, component, pair_ci, 1e-10, &defect) == AIM_OK,
          "two-electron CI partners transform componentwise as E (%.3e)", defect);
    const double mixed_ci[4] = {0.31, -0.27, 0.48, 0.63};
    double component_ci[4], component_ref[4];
    double component_overlap = 0.0;
    for (int32_t k = 0; k < 4; ++k) component_overlap += pair_ci[k] * mixed_ci[k];
    for (int32_t k = 0; k < 4; ++k) component_ref[k] = component_overlap * pair_ci[k];
    aim_sym_rep_ci_projector_plan *component_plan = NULL;
    CHECK(aim_sym_rep_ci_component_projector_plan_create(rep, e_irrep, 0, 2, 4, det_a, det_b, NULL,
                                                          E, &component_plan) == AIM_OK,
          "prepare exact E partner-component matrix-unit projector");
    CHECK(aim_sym_rep_ci_projector_plan_apply(component_plan, 1, mixed_ci, component_ci) == AIM_OK &&
          max_error(component_ci, component_ref, 4) < 2e-11,
          "matrix-unit projector equals the exact partner-basis outer product");
    aim_sym_rep_ci_projector_plan_destroy(component_plan);
    double rdm1[8] = {0.0};
    double rdm2[32];
    for (int32_t s = 0; s < 2; ++s) {
        const double *C_pair = pair_ci + (size_t)s * 4u;
        CHECK(fabs(C_pair[0] + C_pair[3]) < 1e-10 && fabs(C_pair[1] - C_pair[2]) < 1e-10,
              "E partner %d is symmetric and traceless in the singlet pair basis", (int)s);
        for (int32_t p = 0; p < 2; ++p)
            for (int32_t q = 0; q < 2; ++q)
                for (int32_t r = 0; r < 2; ++r)
                    rdm1[(size_t)s * 4u + (size_t)p * 2u + (size_t)q] +=
                        2.0 * C_pair[(size_t)p * 2u + (size_t)r] * C_pair[(size_t)q * 2u + (size_t)r];
        CHECK(fabs(rdm1[(size_t)s * 4u] - 1.0) < 1e-10 && fabs(rdm1[(size_t)s * 4u + 1u]) < 1e-10 &&
              fabs(rdm1[(size_t)s * 4u + 2u]) < 1e-10 && fabs(rdm1[(size_t)s * 4u + 3u] - 1.0) < 1e-10,
              "singlet E partner %d has gamma1 = 2 C C^T = I", (int)s);
        for (int32_t p = 0; p < 2; ++p)
            for (int32_t q = 0; q < 2; ++q)
                for (int32_t r = 0; r < 2; ++r)
                    for (int32_t t = 0; t < 2; ++t)
                        rdm2[(size_t)s * 16u + (size_t)(((p * 2 + q) * 2 + r) * 2 + t)] =
                            2.0 * C_pair[(size_t)p * 2u + (size_t)r] * C_pair[(size_t)q * 2u + (size_t)t];
    }
    CHECK(aim_sym_rep_multiplet_check(rep, 2, E, 2, mid, ir, component, energy, weight, rdm1, rdm2, 1e-9, &defect) == AIM_OK,
          "equal-weight E partner ensemble has covariant 1- and 2-RDMs (%.3e)", defect);
    const double unequal[2] = {0.6, 0.4};
    CHECK(aim_sym_rep_multiplet_check(rep, 2, E, 2, mid, ir, component, energy, unequal, rdm1, rdm2, 1e-9, NULL) == AIM_ERR_PRECISION,
          "unbalanced partner weights are rejected");

    /* C3's real two-dimensional irrep has Schur type C; a scalar real matrix-unit component is undefined without a
     * separately anchored partner basis, so this API must refuse it instead of returning a non-projector. */
    int32_t c3_mul[9];
    double c3_R[27];
    const double c3_cos[3] = {1.0, -0.5, -0.5};
    const double c3_sin[3] = {0.0, 0.86602540378443864676, -0.86602540378443864676};
    for (int32_t g = 0; g < 3; ++g) {
        for (int32_t h = 0; h < 3; ++h) c3_mul[3 * g + h] = (g + h) % 3;
        double *R3 = c3_R + (size_t)g * 9u;
        memset(R3, 0, 9u * sizeof(double));
        R3[0] = c3_cos[g]; R3[1] = -c3_sin[g]; R3[3] = c3_sin[g]; R3[4] = c3_cos[g]; R3[8] = 1.0;
    }
    aim_sym_rep *c3_rep = NULL;
    CHECK(aim_sym_rep_create(3, c3_mul, c3_R, 1e-10, &c3_rep) == AIM_OK, "generate the real C3 representation");
    int32_t c3_ir = -1;
    for (int32_t ir = 0; ir < aim_sym_rep_n_irrep(c3_rep); ++ir)
        if (aim_sym_rep_irrep_dim(c3_rep, ir) == 2) c3_ir = ir;
    CHECK(c3_ir >= 0 && aim_sym_rep_irrep_schur_dim(c3_rep, c3_ir) == 2,
          "C3's real E representation is of complex Schur type");
    double c3_U[12];
    for (int32_t g = 0; g < 3; ++g)
        CHECK(aim_sym_rep_irrep_matrix(c3_rep, c3_ir, g, c3_U + (size_t)g * 4u) == AIM_OK,
              "read C3 partner matrices");
    aim_sym_rep_ci_projector_plan *unsupported_component = NULL;
    CHECK(aim_sym_rep_ci_component_projector_plan_create(c3_rep, c3_ir, 0, 2, 2, one_e_a, one_e_b, NULL,
                                                           c3_U, &unsupported_component) == AIM_ERR_UNSUPPORTED &&
          unsupported_component == NULL,
          "complex-type real partner component is refused without an anchored basis");
    const double c3_ci[4] = {1.0, 0.0, 0.0, 1.0};
    const double c3_energy[2] = {-0.75, -0.75};
    const double c3_weight[2] = {0.5, 0.5};
    const double c3_rdm1[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    const double c3_rdm2[32] = {0.0};
    CHECK(aim_sym_rep_ci_bundle_check(c3_rep, 2, 2, one_e_a, one_e_b, NULL, c3_U,
          c3_ir, 2, c3_ci, c3_energy, c3_weight, c3_rdm1, c3_rdm2, 1e-10, &defect) == AIM_OK && defect < 1e-10,
          "complete C3 Schur-2 partner span is certified without selecting a gauge (%.3e)", defect);
    const double c3_unequal[2] = {0.6, 0.4};
    CHECK(aim_sym_rep_ci_bundle_check(c3_rep, 2, 2, one_e_a, one_e_b, NULL, c3_U,
          c3_ir, 2, c3_ci, c3_energy, c3_unequal, c3_rdm1, c3_rdm2, 1e-10, NULL) == AIM_ERR_PRECISION,
          "a C3 bundle with unequal partner weights is refused");
    char c3_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP], c3_identity[AIM_SYM_REP_IDENTITY_CAP];
    int32_t c3_dimension = 0, c3_partner_count = 0;
    CHECK(aim_sym_rep_identity(c3_rep, c3_ir, c3_fingerprint, sizeof(c3_fingerprint), c3_identity,
          sizeof(c3_identity), &c3_dimension, &c3_partner_count) == AIM_OK &&
          c3_dimension == 2 && c3_partner_count == 2,
          "format exact C3 Schur-2 public request identity");
    const aim_gasscf_multiplet_request c3_request = {
        .has_bundle_id = 1, .bundle_id = 91,
        .has_multiplicity = 1, .multiplicity = 1,
        .symmetry_group = "C3", .symmetry_fingerprint = c3_fingerprint, .irrep = c3_identity,
        .irrep_dimension = 2, .multiplet_ordinal = 0, .raw_weight = 3.0
    };
    aim_gasscf_ensemble_spec *bundle_spec = NULL;
    CHECK(aim_gasscf_ensemble_spec_create_multiplets(NULL, 1u, &c3_request, &bundle_spec) == AIM_OK &&
          bundle_spec != NULL && aim_gasscf_ensemble_spec_requires_symmetry_restored(bundle_spec) == 1 &&
          aim_gasscf_ensemble_spec_state_count(bundle_spec) == 2u &&
          aim_gasscf_ensemble_spec_multiplet_count(bundle_spec) == 1u,
          "public C3 Schur-2 request expands to one complete two-state bundle");
    size_t bundle_first = SIZE_MAX, bundle_states = 0u;
    aim_gasscf_multiplet_request copied_bundle;
    CHECK(aim_gasscf_ensemble_spec_multiplet_request(bundle_spec, 0u, &copied_bundle) == AIM_OK &&
          copied_bundle.bundle_id == 91 && copied_bundle.irrep_dimension == 2 &&
          copied_bundle.raw_weight == 3.0 &&
          aim_gasscf_ensemble_spec_multiplet_state_range(bundle_spec, 0u, &bundle_first, &bundle_states) == AIM_OK &&
          bundle_first == 0u && bundle_states == 2u,
          "public bundle identity, total weight and state range are stable");
    for (size_t c = 0u; c < 2u; ++c) {
        aim_gasscf_state_request member;
        CHECK(aim_gasscf_ensemble_spec_state_request(bundle_spec, c, &member) == AIM_OK &&
              member.irrep_component == -1 && member.ordinal_kind == AIM_GASSCF_ORDINAL_SECTOR_LOCAL &&
              member.ordinal == (int64_t)c && member.raw_weight == 1.5 &&
              fabs(aim_gasscf_ensemble_spec_normalized_weight(bundle_spec, c) - 0.5) < 1e-14 &&
              aim_gasscf_ensemble_spec_state_multiplet_index(bundle_spec, c) == 0,
              "member %zu has no gauge label and receives equal weight/root ordinal", c);
    }
    aim_gasscf_ensemble_spec_destroy(bundle_spec);
    aim_sym_rep_destroy(c3_rep);
    const int32_t bad_mul[36] = {0};
    aim_sym_rep *bad = NULL;
    CHECK(aim_sym_rep_create(6, bad_mul, R, 1e-10, &bad) == AIM_ERR_UNSUPPORTED && bad == NULL,
          "invalid multiplication table is rejected");

    aim_sym_rep_destroy(rep);
    puts("PASS: generated finite-group irreps, partner projectors, determinant action and multiplet covariance");
    return 0;
}
