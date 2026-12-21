/*
 * test_gasscf_symmetry_catalog.c -- public discovery of exact finite GASSCF irreps
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <stdio.h>
#include <string.h>

static int fail(const char *message, int32_t status)
{
    fprintf(stderr, "%s (status %d): %s\n", message, (int)status, aim_last_error_detail());
    return 1;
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
    const double orbitals[16] = {
        1.0, 0.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 0.0,
        0.0, 0.0, 0.0, 1.0
    };
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_wfn *seed = NULL;
    aim_gasscf_ensemble_symmetry_catalog *first = NULL;
    aim_gasscf_ensemble_symmetry_catalog *second = NULL;
    int status = 1;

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

    printf("  public Td identity catalog: 24 operations, 5 exact irreps, deterministic tokens, disabled-mode refusal\n");
    status = 0;

done:
    aim_gasscf_ensemble_symmetry_catalog_destroy(second);
    aim_gasscf_ensemble_symmetry_catalog_destroy(first);
    aim_wfn_destroy(seed);
    aim_ctx_destroy(ctx);
    return status;
}
