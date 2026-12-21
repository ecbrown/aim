/*
 * test_gasscf_symmetry_catalog.c -- public discovery of exact finite GASSCF irreps
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int fail(const char *message, int32_t status)
{
    fprintf(stderr, "%s (status %d): %s\n", message, (int)status, aim_last_error_detail());
    return 1;
}

/* For these four normalized exponent-0.5 s Gaussians at the vertices of a
 * unit tetrahedron, each distinct-center overlap is exp(-2). Build an
 * S-orthonormal frame with the first orbital exactly the vertex-0 AO; its
 * orthogonal complement is invariant under the C3v stabilizer of that
 * vertex. The Td action is S4, whose one-vertex stabilizer has 3! = 6
 * operations. */
static int make_vertex_c3v_frame(double C[16], double *gram_defect_out)
{
    if (!C || !gram_defect_out) return 0;
    const double off_diagonal = exp(-2.0);
    double S[16];
    for (int32_t i = 0; i < 4; ++i)
        for (int32_t j = 0; j < 4; ++j)
            S[(size_t)i * 4u + (size_t)j] = i == j ? 1.0 : off_diagonal;
    memset(C, 0, 16u * sizeof(double));
    for (int32_t p = 0; p < 4; ++p) {
        C[(size_t)p * 4u + (size_t)p] = 1.0;
        for (int32_t pass = 0; pass < 2; ++pass) {
            for (int32_t q = 0; q < p; ++q) {
                double projection = 0.0;
                for (int32_t mu = 0; mu < 4; ++mu)
                    for (int32_t nu = 0; nu < 4; ++nu)
                        projection += C[(size_t)q * 4u + (size_t)mu] *
                            S[(size_t)mu * 4u + (size_t)nu] *
                            C[(size_t)p * 4u + (size_t)nu];
                for (int32_t nu = 0; nu < 4; ++nu)
                    C[(size_t)p * 4u + (size_t)nu] -=
                        projection * C[(size_t)q * 4u + (size_t)nu];
            }
        }
        double norm_squared = 0.0;
        for (int32_t mu = 0; mu < 4; ++mu)
            for (int32_t nu = 0; nu < 4; ++nu)
                norm_squared += C[(size_t)p * 4u + (size_t)mu] *
                    S[(size_t)mu * 4u + (size_t)nu] * C[(size_t)p * 4u + (size_t)nu];
        if (!(norm_squared > 0.0) || !isfinite(norm_squared)) return 0;
        const double inverse_norm = 1.0 / sqrt(norm_squared);
        for (int32_t nu = 0; nu < 4; ++nu)
            C[(size_t)p * 4u + (size_t)nu] *= inverse_norm;
    }
    double defect = 0.0;
    for (int32_t p = 0; p < 4; ++p) {
        for (int32_t q = 0; q < 4; ++q) {
            double overlap = 0.0;
            for (int32_t mu = 0; mu < 4; ++mu)
                for (int32_t nu = 0; nu < 4; ++nu)
                    overlap += C[(size_t)p * 4u + (size_t)mu] *
                        S[(size_t)mu * 4u + (size_t)nu] *
                        C[(size_t)q * 4u + (size_t)nu];
            defect = fmax(defect, fabs(overlap - (p == q ? 1.0 : 0.0)));
        }
    }
    *gram_defect_out = defect;
    return isfinite(defect);
}

int main(void)
{
    const double r = 1.0;
    const double charges[4] = {1.0, 1.0, 1.0, 1.0};
    const double xyz[12] = {
         r,  r,  r,
         r, -r, -r,
        -r,  r, -r,
        -r, -r,  r
    };
    const int32_t shell_atom[4] = {0, 1, 2, 3};
    const int32_t shell_l[4] = {0, 0, 0, 0};
    const int32_t shell_nprim[4] = {1, 1, 1, 1};
    const double exponent[4] = {0.5, 0.5, 0.5, 0.5};
    const double contraction[4] = {1.0, 1.0, 1.0, 1.0};
    const double occupation[4] = {1.0, 1.0, 1.0, 1.0};
    double orbitals[16];
    double orbital_gram_defect = 0.0;
    aim_ctx *ctx = NULL;
    aim_wfn *seed = NULL;
    aim_gasscf_ensemble_symmetry_catalog *first = NULL;
    aim_gasscf_ensemble_symmetry_catalog *second = NULL;
    aim_gasscf_ensemble_symmetry_catalog *split_first = NULL;
    aim_gasscf_ensemble_symmetry_catalog *split_second = NULL;
    aim_gasscf_ensemble_spec *split_spec = NULL;
    aim_gasscf_ensemble_result *split_result = NULL;
    int status = 1;

    if (!make_vertex_c3v_frame(orbitals, &orbital_gram_defect))
        return fail("C3v split fixture did not construct an S-orthonormal orbital frame", AIM_ERR_PRECISION);
    if (orbital_gram_defect > 1e-13)
        return fail("C3v split fixture orbital metric residual exceeded its independent bound", AIM_ERR_PRECISION);
    ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return fail("Td catalog context creation failed", AIM_ERR_NOMEM);
    seed = aim_wfn_create_gto(4, charges, xyz, 4, shell_atom, shell_l, shell_nprim,
                              exponent, contraction, 0, 1, 4, occupation, orbitals);
    if (!seed) { status = fail("Td catalog seed creation failed", AIM_ERR_PARSE); goto done; }
    int32_t rc = aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &first);
    if (rc != AIM_OK || !first) { status = fail("public Td catalog creation failed", rc); goto done; }
    rc = aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &second);
    if (rc != AIM_OK || !second) { status = fail("repeated public Td catalog creation failed", rc); goto done; }
    if (aim_gasscf_ensemble_symmetry_catalog_operation_count(first) != 24 ||
        aim_gasscf_ensemble_symmetry_catalog_irrep_count(first) != 5u ||
        aim_gasscf_ensemble_symmetry_catalog_operation_count(second) != 24 ||
        aim_gasscf_ensemble_symmetry_catalog_irrep_count(second) != 5u) {
        status = fail("Td catalog did not expose its five irreps and 24 certified operations", AIM_ERR_PRECISION);
        goto done;
    }

    int dimensions[4] = {0, 0, 0, 0};
    int32_t dimension_sum = 0;
    const size_t n_irrep = aim_gasscf_ensemble_symmetry_catalog_irrep_count(first);
    for (size_t i = 0u; i < n_irrep; ++i) {
        aim_gasscf_ensemble_symmetry_identity a, b;
        rc = aim_gasscf_ensemble_symmetry_catalog_identity(first, i, &a);
        if (rc == AIM_OK) rc = aim_gasscf_ensemble_symmetry_catalog_identity(second, i, &b);
        if (rc != AIM_OK || !a.symmetry_group || !a.symmetry_fingerprint || !a.irrep ||
            strcmp(a.symmetry_group, "Td") != 0 || a.irrep_dimension < 1 || a.irrep_dimension > 3 ||
            a.partner_count != a.irrep_dimension || a.component_count != a.irrep_dimension ||
            strcmp(a.symmetry_fingerprint, b.symmetry_fingerprint) != 0 ||
            strcmp(a.irrep, b.irrep) != 0 || strcmp(a.symmetry_group, b.symmetry_group) != 0 ||
            a.irrep_dimension != b.irrep_dimension || a.partner_count != b.partner_count ||
            a.component_count != b.component_count) {
            status = fail("Td public identities were not exact, complete, or deterministic", rc == AIM_OK ? AIM_ERR_PRECISION : rc);
            goto done;
        }
        if (a.irrep_dimension == 1) ++dimensions[1];
        else if (a.irrep_dimension == 2) ++dimensions[2];
        else ++dimensions[3];
        dimension_sum += a.irrep_dimension * a.irrep_dimension;
        for (size_t j = 0u; j < i; ++j) {
            aim_gasscf_ensemble_symmetry_identity earlier;
            rc = aim_gasscf_ensemble_symmetry_catalog_identity(first, j, &earlier);
            if (rc != AIM_OK || strcmp(a.irrep, earlier.irrep) == 0) {
                status = fail("Td catalog returned duplicate canonical irrep tokens", rc == AIM_OK ? AIM_ERR_PRECISION : rc);
                goto done;
            }
        }
    }
    if (dimensions[1] != 2 || dimensions[2] != 1 || dimensions[3] != 2 || dimension_sum != 24) {
        status = fail("Td generated irrep dimensions do not close the regular representation", AIM_ERR_PRECISION);
        goto done;
    }
    aim_gasscf_ensemble_symmetry_catalog *refused = first;
    rc = aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0);
    if (rc != AIM_OK) { status = fail("could not set sym.mode=off for refusal control", rc); goto done; }
    rc = aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &refused);
    if (rc != AIM_ERR_UNSUPPORTED || refused != NULL) {
        if (refused != first) aim_gasscf_ensemble_symmetry_catalog_destroy(refused);
        status = fail("sym.mode=off did not refuse discovery with a null result", rc == AIM_OK ? AIM_ERR_PRECISION : rc);
        goto done;
    }
    rc = aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0);
    if (rc != AIM_OK) { status = fail("could not restore sym.mode=auto", rc); goto done; }

    /* Keep one tetrahedral vertex orbital in GAS 0 and the other three in
     * GAS 1. The actual finite stabilizer is the C3v subgroup fixing vertex
     * zero, not the full Td geometry group. */
    aim_gasscf_spec split_space = {0};
    split_space.n_inactive = 0;
    split_space.n_gas = 2;
    split_space.gas_norb[0] = 1;
    split_space.gas_norb[1] = 3;
    split_space.cum_min[0] = 0;
    split_space.cum_max[0] = 2;
    split_space.cum_min[1] = 4;
    split_space.cum_max[1] = 4;
    split_space.max_iterations = 200;
    split_space.grad_tol = 1e-5;
    rc = aim_gasscf_ensemble_symmetry_catalog_create_for_spec(ctx, seed, &split_space, &split_first);
    if (rc != AIM_OK || !split_first) { status = fail("public split-GAS C3v catalog creation failed", rc); goto done; }
    rc = aim_gasscf_ensemble_symmetry_catalog_create_for_spec(ctx, seed, &split_space, &split_second);
    if (rc != AIM_OK || !split_second) { status = fail("repeated public split-GAS C3v catalog creation failed", rc); goto done; }
    if (aim_gasscf_ensemble_symmetry_catalog_operation_count(split_first) != 6 ||
        aim_gasscf_ensemble_symmetry_catalog_operation_count(split_second) != 6 ||
        aim_gasscf_ensemble_symmetry_catalog_irrep_count(split_first) != 3u ||
        aim_gasscf_ensemble_symmetry_catalog_parent_order(split_first) != 24 ||
        strcmp(aim_gasscf_ensemble_symmetry_catalog_parent_group(split_first), "Td") != 0) {
        status = fail("split-GAS catalog did not distinguish C3v from its 24-operation Td parent", AIM_ERR_PRECISION);
        goto done;
    }
    aim_gasscf_ensemble_symmetry_identity split_identity, split_repeat;
    rc = aim_gasscf_ensemble_symmetry_catalog_identity(split_first, 0u, &split_identity);
    if (rc == AIM_OK) rc = aim_gasscf_ensemble_symmetry_catalog_identity(split_second, 0u, &split_repeat);
    if (rc != AIM_OK || !split_identity.irrep || split_identity.irrep_dimension != 1 ||
        split_identity.partner_count != 1 || split_identity.component_count != 1 ||
        strcmp(split_identity.symmetry_group, "C3v") != 0 ||
        strcmp(split_identity.symmetry_fingerprint, split_repeat.symmetry_fingerprint) != 0 ||
        strcmp(split_identity.irrep, split_repeat.irrep) != 0) {
        status = fail("split-GAS C3v singlet identity was absent or nondeterministic", rc == AIM_OK ? AIM_ERR_PRECISION : rc);
        goto done;
    }
    aim_gasscf_spec common = split_space;
    const aim_gasscf_state_request split_request = {
        .has_state_id = 1, .state_id = 640,
        .has_multiplicity = 1, .multiplicity = 1,
        .symmetry_group = split_identity.symmetry_group,
        .symmetry_fingerprint = split_identity.symmetry_fingerprint,
        .irrep = split_identity.irrep,
        .irrep_dimension = split_identity.irrep_dimension,
        .irrep_component = 0,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL,
        .ordinal = 0, .ordinal_index_base = 0,
        .raw_weight = 1.0, .selected = 1
    };
    const aim_gasscf_ensemble_options split_options = {.require_symmetry_restored = 1};
    rc = aim_gasscf_ensemble_spec_create(&common, 1u, &split_request, &split_options, &split_spec);
    if (rc != AIM_OK || !split_spec) { status = fail("split-GAS exact C3v request creation failed", rc); goto done; }
    aim_gasscf_ensemble_report split_report;
    memset(&split_report, 0, sizeof(split_report));
    split_result = aim_wfn_run_gasscf_ensemble(ctx, seed, split_spec, &split_report);
    if (!split_result) {
        status = fail("split-GAS C3v query-to-solve failed", split_report.status);
        goto done;
    }
    aim_gasscf_ensemble_state_info split_info;
    rc = aim_gasscf_ensemble_result_state_info(split_result, 0u, &split_info);
    const aim_wfn *split_wfn = aim_gasscf_ensemble_result_state_wfn(split_result, 0u);
    if (rc != AIM_OK || split_report.status != AIM_OK || !split_report.converged ||
        !split_report.symmetry_restored || !split_report.has_aggregate_energy ||
        !split_report.has_orbital_objective || !isfinite(split_report.orbital_objective_hartree) ||
        !split_report.has_orbital_grad_max || split_report.orbital_grad_max > split_space.grad_tol ||
        split_report.n_states != 1u || split_report.n_inactive != 0 ||
        split_report.n_active_orbitals != 4 || split_report.n_active_electrons != 4 ||
        !split_info.solved || !split_info.converged || !split_info.has_multiplicity ||
        split_info.multiplicity != 1 || !split_info.has_physical_energy ||
        !split_info.has_s2_expectation || fabs(split_info.s2_expectation) > 1e-9 ||
        !split_info.has_resolved_sector_ordinal || split_info.resolved_sector_ordinal != 0 ||
        !split_info.selected || split_info.irrep_dimension != 1 || split_info.irrep_component != 0 ||
        !split_info.resolved_symmetry_group || strcmp(split_info.resolved_symmetry_group, "C3v") != 0 ||
        !split_info.resolved_symmetry_fingerprint ||
        strcmp(split_info.resolved_symmetry_fingerprint, split_identity.symmetry_fingerprint) != 0 ||
        !split_info.resolved_irrep || strcmp(split_info.resolved_irrep, split_identity.irrep) != 0 ||
        !split_wfn) {
        status = fail("split-GAS C3v solve lost its finite symmetry, exact spin, or convergence report",
                      rc == AIM_OK ? AIM_ERR_PRECISION : rc);
        goto done;
    }

    printf("  public Td catalog: 24 operations, 5 exact irreps; C3v split GAS: 6 of 24 parent operations, Gram %.1e, exact singlet, %d Newton steps\n",
           orbital_gram_defect, (int)split_report.iterations);
    status = 0;

done:
    aim_gasscf_ensemble_result_destroy(split_result);
    aim_gasscf_ensemble_spec_destroy(split_spec);
    aim_gasscf_ensemble_symmetry_catalog_destroy(split_second);
    aim_gasscf_ensemble_symmetry_catalog_destroy(split_first);
    aim_gasscf_ensemble_symmetry_catalog_destroy(second);
    aim_gasscf_ensemble_symmetry_catalog_destroy(first);
    aim_wfn_destroy(seed);
    aim_ctx_destroy(ctx);
    return status;
}
