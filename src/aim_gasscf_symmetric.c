/*
 * aim_gasscf_symmetric.c — the totally symmetric ground state of a GAS space, by name
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The lowest GASSCF state of a linear molecule in the compact built-in basis is, for HF and CO, not the state of the
 * molecule: the lowest root of a spin sector can belong to another irrep (a Delta state below the Sigma+ ground state of
 * HF in CAS(8,5)), and the lowest stationary determinant breaks the axial group. This request names the state that the
 * Keith-Bader example and every symmetric partition mean: the lowest root of the totally symmetric irrep (Sigma+, or
 * Sigma_g+) of the exact axial group of the geometry, on orbitals that keep the group (aim_wfn_from_geometry_target with
 * AIM_SCF_TARGET_FULL_GROUP).
 */

#include "aim_internal.h"
#include "aim_sym_axial.h"

int32_t aim_gasscf_ensemble_spec_create_symmetric_ground(
    const aim_wfn *seed_wfn, const aim_gasscf_spec *common_spec, int32_t multiplicity,
    aim_gasscf_ensemble_spec **spec_out)
{
    if (spec_out) *spec_out = NULL;
    aim_error_detail_clear();
    if (!seed_wfn || !common_spec || !spec_out || multiplicity < 1 || common_spec->multiplicity != 0 ||
        seed_wfn->nao < 1 || !seed_wfn->no_C || seed_wfn->n_no < 1 || seed_wfn->n_no > seed_wfn->nao)
        return AIM_ERR_ARG;
    const size_t n = (size_t)seed_wfn->nao;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    double *S = malloc(n * n * sizeof(double)), *T = malloc(n * n * sizeof(double)), *V = malloc(n * n * sizeof(double));
    double *h = malloc(n * n * sizeof(double));
    aim_axial_orbitals *plan = NULL;
    int32_t rc = AIM_ERR_NOMEM;
    if (!S || !T || !V || !h) goto done;
    rc = aim_md_int1e(seed_wfn, S, T, V);
    if (rc != AIM_OK) goto done;
    for (size_t i = 0; i < n * n; ++i) h[i] = T[i] + V[i];
    char fingerprint[AIM_SYM_REP_FINGERPRINT_CAP], token[AIM_SYM_REP_IDENTITY_CAP];
    int32_t dimension = 0;
    const char *group = "Cinfv";
    rc = aim_axial_orbitals_create(seed_wfn, S, h, seed_wfn->n_no, seed_wfn->no_C, NULL, 1e-10, &plan);
    if (rc == AIM_OK) {
        rc = aim_axial_identity(plan, 0, 0, 1, fingerprint, sizeof(fingerprint), token, sizeof(token), &dimension);
        if (rc != AIM_OK) {        /* a centre of inversion: the totally symmetric irrep is Sigma_g+ of Dinfh */
            group = "Dinfh";
            rc = aim_axial_identity(plan, 0, 1, 1, fingerprint, sizeof(fingerprint), token, sizeof(token), &dimension);
        }
    }
    if (rc != AIM_OK || dimension != 1) {
        aim_error_detail_set("symmetric_ground_unavailable: the seed does not keep an exact axial group on its orbitals "
                             "(use aim_wfn_from_geometry_target with AIM_SCF_TARGET_FULL_GROUP), or the molecule is not linear");
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    aim_gasscf_state_request request;
    memset(&request, 0, sizeof(request));
    request.has_multiplicity = 1;
    request.multiplicity = multiplicity;
    request.symmetry_group = group;
    request.symmetry_fingerprint = fingerprint;
    request.irrep = token;
    request.irrep_dimension = 1;
    request.irrep_component = 0;
    request.ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL;
    request.ordinal = 0;
    request.ordinal_index_base = 0;
    request.raw_weight = 1.0;
    request.selected = 1;
    aim_gasscf_ensemble_options options;
    memset(&options, 0, sizeof(options));
    rc = aim_gasscf_ensemble_spec_create(common_spec, 1u, &request, &options, spec_out);
done:
    aim_axial_orbitals_destroy(plan);
    free(S); free(T); free(V); free(h);
    return rc;
}
