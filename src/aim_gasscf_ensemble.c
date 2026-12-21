/*
 * aim_gasscf_ensemble.c — State-averaged GASSCF request and result ownership
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_gasscf_ensemble_internal.h"

typedef struct aim_gasscf_ensemble_owned_request {
    aim_gasscf_state_request request;
    char *symmetry_group;
    char *symmetry_fingerprint;
    char *irrep;
    char *spin_sector;
    double normalized_weight;
} aim_gasscf_ensemble_owned_request;

struct aim_gasscf_ensemble_spec {
    aim_gasscf_spec common;
    int32_t require_symmetry_restored;
    size_t n_states;
    aim_gasscf_ensemble_owned_request *states;
};

struct aim_gasscf_ensemble_result {
    aim_gasscf_ensemble_spec *spec;
    size_t n_states;
    aim_gasscf_ensemble_state_info *states;
    aim_wfn **state_wfns;
    char **resolved_symmetry_group;
    char **resolved_symmetry_fingerprint;
    char **resolved_irrep;
    char **resolved_spin_sector;
    aim_gasscf_spin_character **spin_characters;
    aim_wfn *aggregate_wfn;
    aim_gasscf_ensemble_report report;
};

typedef struct aim_gasscf_ensemble_symmetry_entry {
    char irrep[AIM_SYM_REP_IDENTITY_CAP];
    int32_t dimension;
    int32_t partner_count;
    int32_t component_count;
} aim_gasscf_ensemble_symmetry_entry;

struct aim_gasscf_ensemble_symmetry_catalog {
    char group[16];
    char parent_group[16];
    char fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    int32_t operation_count;
    int32_t parent_order;
    size_t irrep_count;
    aim_gasscf_ensemble_symmetry_entry *irrep;
};

AIM_INTERNAL int32_t aim_gasscf_ensemble_symmetry_catalog_from_rep_internal(
    const aim_sym_rep *rep, const char *group, int32_t operation_count,
    const char *parent_group, int32_t parent_order,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out)
{
    if (!catalog_out) return AIM_ERR_ARG;
    *catalog_out = NULL;
    if (!rep || !group || !group[0] || !parent_group || !parent_group[0] ||
        operation_count < 1 || parent_order == 0 || parent_order < -1) return AIM_ERR_ARG;
    const size_t group_length = strlen(group);
    const size_t parent_group_length = strlen(parent_group);
    const int32_t n_irrep = aim_sym_rep_n_irrep(rep);
    if (group_length >= sizeof(((aim_gasscf_ensemble_symmetry_catalog *)0)->group) ||
        parent_group_length >= sizeof(((aim_gasscf_ensemble_symmetry_catalog *)0)->parent_group) || n_irrep < 1)
        return AIM_ERR_UNSUPPORTED;
    aim_gasscf_ensemble_symmetry_catalog *catalog =
        (aim_gasscf_ensemble_symmetry_catalog *)calloc(1u, sizeof(*catalog));
    if (!catalog) return AIM_ERR_NOMEM;
    catalog->irrep = (aim_gasscf_ensemble_symmetry_entry *)calloc((size_t)n_irrep, sizeof(*catalog->irrep));
    if (!catalog->irrep) {
        aim_gasscf_ensemble_symmetry_catalog_destroy(catalog);
        return AIM_ERR_NOMEM;
    }
    catalog->irrep_count = (size_t)n_irrep;
    catalog->operation_count = operation_count;
    catalog->parent_order = parent_order;
    snprintf(catalog->group, sizeof(catalog->group), "%s", group);
    snprintf(catalog->parent_group, sizeof(catalog->parent_group), "%s", parent_group);
    int32_t rc = AIM_OK;
    for (int32_t ir = 0; ir < n_irrep && rc == AIM_OK; ++ir) {
        char fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
        aim_gasscf_ensemble_symmetry_entry *entry = &catalog->irrep[ir];
        rc = aim_sym_rep_identity(rep, ir, fingerprint, sizeof(fingerprint), entry->irrep,
            sizeof(entry->irrep), &entry->dimension, &entry->partner_count);
        if (rc != AIM_OK) break;
        if (ir == 0) snprintf(catalog->fingerprint, sizeof(catalog->fingerprint), "%s", fingerprint);
        else if (strcmp(catalog->fingerprint, fingerprint) != 0) {
            (void)aim_error_detail_set("generated irrep identities disagree on the certified group fingerprint");
            rc = AIM_ERR_PRECISION;
            break;
        }
        const int32_t schur_dim = aim_sym_rep_irrep_schur_dim(rep, ir);
        entry->component_count = schur_dim == 1 ? entry->dimension : 0;
    }
    if (rc == AIM_OK) {
        *catalog_out = catalog;
        return AIM_OK;
    }
    aim_gasscf_ensemble_symmetry_catalog_destroy(catalog);
    return rc;
}

static int32_t aim_gasscf_ensemble_symmetry_catalog_create_basis(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out)
{
    if (!catalog_out) return AIM_ERR_ARG;
    *catalog_out = NULL;
    if (!ctx || !seed_wfn) return AIM_ERR_ARG;
    if (aim_sym_mode(ctx) != AIM_SYM_MODE_AUTO) {
        (void)aim_error_detail_set("symmetry identity discovery requires sym.mode=auto");
        return AIM_ERR_UNSUPPORTED;
    }
    if (seed_wfn->n_atoms < 1 || seed_wfn->nao < 1 || !seed_wfn->no_C || !seed_wfn->no_occ ||
        seed_wfn->wfx_is_spinor || seed_wfn->mo_C_im || seed_wfn->n_edf ||
        seed_wfn->em_has_gauge_origin || seed_wfn->em_has_vec_potential || seed_wfn->em_london_giao ||
        seed_wfn->em_n_pulse_modes > 0 || seed_wfn->nuclear_vel || seed_wfn->hamiltonian[0] != '\0') {
        (void)aim_error_detail_set("symmetry identity discovery requires a real scalar GASSCF-compatible seed");
        return AIM_ERR_UNSUPPORTED;
    }
    for (int32_t a = 0; a < 3; ++a) {
        if (!isfinite(seed_wfn->ext_efield[a]) || !isfinite(seed_wfn->ext_bfield[a]) ||
            fabs(seed_wfn->ext_efield[a]) > 1e-14 || fabs(seed_wfn->ext_bfield[a]) > 1e-14) {
            (void)aim_error_detail_set("symmetry identity discovery requires zero external electric and magnetic fields");
            return AIM_ERR_UNSUPPORTED;
        }
    }
    if (!aim_all_finite(seed_wfn->atomic_Z, (size_t)seed_wfn->n_atoms) ||
        !aim_coords_ok(seed_wfn->atom_xyz, 3u * (size_t)seed_wfn->n_atoms)) {
        (void)aim_error_detail_set("symmetry identity discovery requires finite nuclear charges and coordinates");
        return AIM_ERR_UNSUPPORTED;
    }
    if (seed_wfn->nuclear_zeta) {
        for (int32_t a = 0; a < seed_wfn->n_atoms; ++a) {
            if (!isfinite(seed_wfn->nuclear_zeta[a]) || seed_wfn->nuclear_zeta[a] > 0.0) {
                (void)aim_error_detail_set("symmetry identity discovery requires point nuclei");
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }
    for (int32_t a = 0; a < seed_wfn->n_atoms; ++a) {
        if (aim_wfn_is_external_charge(seed_wfn, a)) {
            (void)aim_error_detail_set("symmetry identity discovery does not support external charge centers");
            return AIM_ERR_UNSUPPORTED;
        }
    }

    const int32_t nao = seed_wfn->nao;
    const size_t n = (size_t)nao;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = n * n;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *h = (double *)calloc(nn, sizeof(double));
    aim_ints *ints = NULL;
    aim_gas_sym *sym = NULL;
    aim_sym_rep *rep = NULL;
    int32_t rc = AIM_ERR_NOMEM;
    if (!S || !T || !V || !h) goto done;

    rc = aim_md_int1e(seed_wfn, S, T, V);
    if (rc != AIM_OK) goto done;
    for (size_t i = 0u; i < nn; ++i) h[i] = T[i] + V[i];
    ints = aim_ints_create(seed_wfn);
    if (!ints) { rc = AIM_ERR_NOMEM; goto done; }
    sym = aim_gas_sym_create(ctx, seed_wfn, ints, S, h);
    if (!sym) { rc = AIM_ERR_NOMEM; goto done; }
    const aim_gasscf_sym_report *sym_report = aim_gas_sym_report_get(sym);
    if (!sym_report || sym_report->mode != AIM_SYM_MODE_AUTO ||
        sym_report->n_found < 1 || sym_report->n_basis < 1 || sym_report->n_verified < 1 ||
        sym_report->n_verified > AIM_SYM_MAX_OPS) {
        (void)aim_error_detail_set("the seed did not produce a certified finite spatial group");
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    rc = aim_gas_sym_rep_create(sym, &rep);
    if (rc != AIM_OK) goto done;
    rc = aim_gasscf_ensemble_symmetry_catalog_from_rep_internal(
        rep, sym_report->label, sym_report->n_verified, sym_report->label,
        sym_report->n_verified, catalog_out);

done:
    aim_sym_rep_destroy(rep);
    aim_gas_sym_destroy(sym);
    aim_ints_destroy(ints);
    free(S); free(T); free(V); free(h);
    return rc;
}

int32_t aim_gasscf_ensemble_symmetry_catalog_create(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out)
{
    aim_error_detail_clear();
    if (!catalog_out) return AIM_ERR_ARG;
    *catalog_out = NULL;
    if (!ctx || !seed_wfn) return AIM_ERR_ARG;
    aim_wfn *owned_seed = NULL;
    const aim_wfn *basis_seed = NULL;
    int32_t rc = aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &basis_seed);
    if (rc == AIM_OK && basis_seed)
        rc = aim_gasscf_ensemble_symmetry_catalog_create_basis(ctx, basis_seed, catalog_out);
    else if (rc == AIM_OK) {
        rc = AIM_ERR_PRECISION;
        (void)aim_error_detail_set("symmetry identity discovery could not establish an exact contracted AO basis");
    } else {
        const char *cause = aim_last_error_detail();
        if (cause && cause[0])
            (void)aim_error_detail_set("symmetry identity discovery basis reconstruction failed: %.135s", cause);
        else
            (void)aim_error_detail_set("symmetry identity discovery basis reconstruction failed (status %d)", (int)rc);
    }
    aim_wfn_destroy(owned_seed);
    return rc;
}

int32_t aim_gasscf_ensemble_symmetry_catalog_create_for_spec(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *space_spec,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out)
{
    aim_error_detail_clear();
    if (!catalog_out) return AIM_ERR_ARG;
    *catalog_out = NULL;
    if (!ctx || !seed_wfn || !space_spec) return AIM_ERR_ARG;
    aim_wfn *owned_seed = NULL;
    const aim_wfn *basis_seed = NULL;
    int32_t rc = aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &basis_seed);
    if (rc == AIM_OK && basis_seed)
        rc = aim_gasscf_ensemble_symmetry_catalog_create_for_spec_internal(
            ctx, basis_seed, space_spec, catalog_out);
    else if (rc == AIM_OK) {
        rc = AIM_ERR_PRECISION;
        (void)aim_error_detail_set("GASSCF active-space symmetry discovery could not establish an exact contracted AO basis");
    } else {
        const char *cause = aim_last_error_detail();
        if (cause && cause[0])
            (void)aim_error_detail_set("GASSCF active-space symmetry basis reconstruction failed: %.125s", cause);
        else
            (void)aim_error_detail_set("GASSCF active-space symmetry basis reconstruction failed (status %d)", (int)rc);
    }
    if (rc != AIM_OK) {
        aim_gasscf_ensemble_symmetry_catalog_destroy(*catalog_out);
        *catalog_out = NULL;
    }
    aim_wfn_destroy(owned_seed);
    return rc;
}

void aim_gasscf_ensemble_symmetry_catalog_destroy(aim_gasscf_ensemble_symmetry_catalog *catalog)
{
    if (!catalog) return;
    free(catalog->irrep);
    free(catalog);
}

size_t aim_gasscf_ensemble_symmetry_catalog_irrep_count(
    const aim_gasscf_ensemble_symmetry_catalog *catalog)
{
    return catalog ? catalog->irrep_count : 0u;
}

int32_t aim_gasscf_ensemble_symmetry_catalog_operation_count(
    const aim_gasscf_ensemble_symmetry_catalog *catalog)
{
    return catalog ? catalog->operation_count : 0;
}

const char *aim_gasscf_ensemble_symmetry_catalog_parent_group(
    const aim_gasscf_ensemble_symmetry_catalog *catalog)
{
    return catalog ? catalog->parent_group : NULL;
}

int32_t aim_gasscf_ensemble_symmetry_catalog_parent_order(
    const aim_gasscf_ensemble_symmetry_catalog *catalog)
{
    return catalog ? catalog->parent_order : 0;
}

int32_t aim_gasscf_ensemble_symmetry_catalog_identity(
    const aim_gasscf_ensemble_symmetry_catalog *catalog,
    size_t index,
    aim_gasscf_ensemble_symmetry_identity *identity_out)
{
    if (!catalog || !identity_out) return AIM_ERR_ARG;
    memset(identity_out, 0, sizeof(*identity_out));
    if (index >= catalog->irrep_count) return AIM_ERR_RANGE;
    const aim_gasscf_ensemble_symmetry_entry *entry = &catalog->irrep[index];
    identity_out->symmetry_group = catalog->group;
    identity_out->symmetry_fingerprint = catalog->fingerprint;
    identity_out->irrep = entry->irrep;
    identity_out->irrep_dimension = entry->dimension;
    identity_out->partner_count = entry->partner_count;
    identity_out->component_count = entry->component_count;
    return AIM_OK;
}

static char *aim_gasscf_ensemble_copy_text(const char *text)
{
    if (!text) return NULL;
    size_t len = strlen(text);
    if (len == SIZE_MAX) return NULL;
    char *copy = (char *)malloc(len + 1u);
    if (copy) memcpy(copy, text, len + 1u);
    return copy;
}

static int aim_gasscf_ensemble_text_valid(const char *text)
{
    return !text || text[0] != '\0';
}

static int aim_gasscf_ensemble_same_text(const char *left, const char *right)
{
    if (!left || !right) return left == right;
    return strcmp(left, right) == 0;
}

static int32_t aim_gasscf_ensemble_request_valid(const aim_gasscf_state_request *request)
{
    if (!request || (request->has_state_id != 0 && request->has_state_id != 1) ||
        (request->has_state_id && request->state_id < 0) ||
        (request->has_multiplicity != 0 && request->has_multiplicity != 1) ||
        (request->has_multiplicity && request->multiplicity < 1) ||
        !aim_gasscf_ensemble_text_valid(request->symmetry_group) ||
        !aim_gasscf_ensemble_text_valid(request->symmetry_fingerprint) ||
        !aim_gasscf_ensemble_text_valid(request->irrep) ||
        !aim_gasscf_ensemble_text_valid(request->spin_sector) ||
        (request->irrep_dimension < 0) ||
        (request->irrep_dimension == 0 && request->irrep_component != -1 && request->irrep_component != 0) ||
        (request->irrep_dimension > 0 && !request->irrep) ||
        (request->irrep_dimension == 1 && request->irrep_component != -1 && request->irrep_component != 0) ||
        (request->irrep_dimension > 1 &&
         (request->irrep_component < 0 || request->irrep_component >= request->irrep_dimension)) ||
        (request->ordinal_kind < AIM_GASSCF_ORDINAL_UNSPECIFIED ||
         request->ordinal_kind > AIM_GASSCF_ORDINAL_NATIVE_ROOT) ||
        !isfinite(request->raw_weight) || request->raw_weight < 0.0 ||
        (request->selected != 0 && request->selected != 1)) {
        return 0;
    }
    if (request->ordinal_kind == AIM_GASSCF_ORDINAL_UNSPECIFIED) return 1;
    if (request->ordinal < 0) return 0;
    if (request->ordinal_kind == AIM_GASSCF_ORDINAL_SECTOR_LOCAL)
        return request->ordinal_index_base == 0;
    return request->ordinal_index_base == 0 || request->ordinal_index_base == 1;
}

static int aim_gasscf_ensemble_same_family(
    const aim_gasscf_state_request *left,
    const aim_gasscf_state_request *right)
{
    return left->has_multiplicity == right->has_multiplicity &&
           (!left->has_multiplicity || left->multiplicity == right->multiplicity) &&
           aim_gasscf_ensemble_same_text(left->symmetry_group, right->symmetry_group) &&
           aim_gasscf_ensemble_same_text(left->symmetry_fingerprint, right->symmetry_fingerprint) &&
           aim_gasscf_ensemble_same_text(left->irrep, right->irrep) &&
           aim_gasscf_ensemble_same_text(left->spin_sector, right->spin_sector) &&
           left->ordinal_kind == right->ordinal_kind &&
           (left->ordinal_kind == AIM_GASSCF_ORDINAL_UNSPECIFIED ||
            (left->ordinal == right->ordinal && left->ordinal_index_base == right->ordinal_index_base)) &&
           left->irrep_dimension == right->irrep_dimension;
}

static int aim_gasscf_ensemble_same_root_identity(
    const aim_gasscf_state_request *left,
    const aim_gasscf_state_request *right)
{
    if (!aim_gasscf_ensemble_same_family(left, right)) return 0;
    if (left->irrep_dimension > 1) return left->irrep_component == right->irrep_component;
    return 1;
}

static int aim_gasscf_ensemble_same_irrep_token(
    const aim_gasscf_state_request *left,
    const aim_gasscf_state_request *right)
{
    return aim_gasscf_ensemble_same_text(left->symmetry_group, right->symmetry_group) &&
           aim_gasscf_ensemble_same_text(left->symmetry_fingerprint, right->symmetry_fingerprint) &&
           aim_gasscf_ensemble_same_text(left->irrep, right->irrep);
}

static int aim_gasscf_ensemble_partner_closure(
    size_t n_states,
    const aim_gasscf_state_request *states)
{
    for (size_t i = 0u; i < n_states; ++i) {
        const aim_gasscf_state_request *request = &states[i];
        if (request->raw_weight == 0.0) continue;
        if (!request->symmetry_group || !request->irrep || request->irrep_dimension < 1 ||
            request->ordinal_kind == AIM_GASSCF_ORDINAL_UNSPECIFIED) return 0;
        if (request->irrep_dimension > 1 && !request->symmetry_fingerprint) return 0;
        if (request->irrep_dimension == 1) continue;
        size_t partner_count = 0u;
        for (size_t j = 0u; j < n_states; ++j) {
            if (states[j].raw_weight == 0.0) continue;
            if (!aim_gasscf_ensemble_same_family(request, &states[j])) continue;
            if (request->raw_weight != states[j].raw_weight) return 0;
            ++partner_count;
        }
        if (partner_count != (size_t)request->irrep_dimension) return 0;
    }
    return 1;
}

static int aim_gasscf_ensemble_spec_partner_closure(const aim_gasscf_ensemble_spec *spec)
{
    if (!spec) return 0;
    for (size_t i = 0u; i < spec->n_states; ++i) {
        const aim_gasscf_state_request *request = &spec->states[i].request;
        if (request->raw_weight == 0.0) continue;
        if (!request->symmetry_group || !request->irrep || request->irrep_dimension < 1 ||
            request->ordinal_kind == AIM_GASSCF_ORDINAL_UNSPECIFIED) return 0;
        if (request->irrep_dimension > 1 && !request->symmetry_fingerprint) return 0;
        if (request->irrep_dimension == 1) continue;
        size_t partner_count = 0u;
        for (size_t j = 0u; j < spec->n_states; ++j) {
            const aim_gasscf_state_request *partner = &spec->states[j].request;
            if (partner->raw_weight == 0.0) continue;
            if (!aim_gasscf_ensemble_same_family(request, partner)) continue;
            if (request->raw_weight != partner->raw_weight) return 0;
            ++partner_count;
        }
        if (partner_count != (size_t)request->irrep_dimension) return 0;
    }
    return 1;
}

static void aim_gasscf_ensemble_spec_free(aim_gasscf_ensemble_spec *spec)
{
    if (!spec) return;
    for (size_t i = 0u; i < spec->n_states; ++i) {
        free(spec->states[i].irrep);
        free(spec->states[i].symmetry_group);
        free(spec->states[i].symmetry_fingerprint);
        free(spec->states[i].spin_sector);
    }
    free(spec->states);
    free(spec);
}

int32_t aim_gasscf_ensemble_spec_create(
    const aim_gasscf_spec *common_spec,
    size_t n_states,
    const aim_gasscf_state_request *states,
    const aim_gasscf_ensemble_options *options,
    aim_gasscf_ensemble_spec **spec_out)
{
    if (!spec_out) return AIM_ERR_ARG;
    *spec_out = NULL;
    if (!states || n_states == 0u || n_states > SIZE_MAX / sizeof(aim_gasscf_ensemble_owned_request))
        return AIM_ERR_ARG;
    if (options && options->require_symmetry_restored != 0 && options->require_symmetry_restored != 1)
        return AIM_ERR_ARG;

    aim_gasscf_spec common;
    memset(&common, 0, sizeof(common));
    if (common_spec) common = *common_spec;
    if (common.multiplicity != 0 || common.n_gas < 0 || common.n_gas > AIM_GASSCF_MAX_SPACES)
        return AIM_ERR_ARG;

    size_t selected_count = 0u;
    size_t explicit_id_count = 0u;
    double max_weight = 0.0;
    for (size_t i = 0u; i < n_states; ++i) {
        if (!aim_gasscf_ensemble_request_valid(&states[i])) return AIM_ERR_ARG;
        selected_count += (size_t)states[i].selected;
        explicit_id_count += (size_t)states[i].has_state_id;
        if (states[i].raw_weight > max_weight) max_weight = states[i].raw_weight;
    }
    if (selected_count > 1u || (explicit_id_count != 0u && explicit_id_count != n_states) || max_weight <= 0.0 ||
        (explicit_id_count == 0u && n_states > (size_t)INT64_MAX))
        return AIM_ERR_ARG;

    double scaled_sum = 0.0;
    for (size_t i = 0u; i < n_states; ++i) scaled_sum += states[i].raw_weight / max_weight;
    if (!isfinite(scaled_sum) || scaled_sum <= 0.0) return AIM_ERR_RANGE;

    for (size_t i = 0u; i < n_states; ++i) {
        for (size_t j = 0u; j < i; ++j) {
            if ((states[i].has_state_id && states[i].state_id == states[j].state_id) ||
                aim_gasscf_ensemble_same_root_identity(&states[i], &states[j])) return AIM_ERR_ARG;
            if (aim_gasscf_ensemble_same_irrep_token(&states[i], &states[j]) &&
                states[i].irrep_dimension > 0 && states[j].irrep_dimension > 0 &&
                states[i].irrep_dimension != states[j].irrep_dimension) return AIM_ERR_ARG;
        }
    }

    const int require_restored = options && options->require_symmetry_restored;
    if (require_restored && !aim_gasscf_ensemble_partner_closure(n_states, states)) return AIM_ERR_UNSUPPORTED;

    aim_gasscf_ensemble_spec *spec = (aim_gasscf_ensemble_spec *)calloc(1u, sizeof(*spec));
    if (!spec) return AIM_ERR_NOMEM;
    spec->states = (aim_gasscf_ensemble_owned_request *)calloc(n_states, sizeof(*spec->states));
    if (!spec->states) {
        free(spec);
        return AIM_ERR_NOMEM;
    }
    spec->common = common;
    spec->n_states = n_states;
    spec->require_symmetry_restored = require_restored;

    int32_t status = AIM_OK;
    for (size_t i = 0u; i < n_states; ++i) {
        aim_gasscf_ensemble_owned_request *owned = &spec->states[i];
        owned->request = states[i];
        if (!owned->request.has_state_id) owned->request.state_id = -1;
        if (!owned->request.has_multiplicity) owned->request.multiplicity = 0;
        if (owned->request.ordinal_kind == AIM_GASSCF_ORDINAL_UNSPECIFIED) {
            owned->request.ordinal = -1;
            owned->request.ordinal_index_base = -1;
        }
        if (owned->request.irrep_dimension == 0) owned->request.irrep_component = -1;
        if (states[i].symmetry_group) {
            owned->symmetry_group = aim_gasscf_ensemble_copy_text(states[i].symmetry_group);
            if (!owned->symmetry_group) { status = AIM_ERR_NOMEM; break; }
        }
        if (states[i].symmetry_fingerprint) {
            owned->symmetry_fingerprint = aim_gasscf_ensemble_copy_text(states[i].symmetry_fingerprint);
            if (!owned->symmetry_fingerprint) { status = AIM_ERR_NOMEM; break; }
        }
        if (states[i].irrep) {
            owned->irrep = aim_gasscf_ensemble_copy_text(states[i].irrep);
            if (!owned->irrep) { status = AIM_ERR_NOMEM; break; }
        }
        if (states[i].spin_sector) {
            owned->spin_sector = aim_gasscf_ensemble_copy_text(states[i].spin_sector);
            if (!owned->spin_sector) { status = AIM_ERR_NOMEM; break; }
        }
        owned->request.irrep = owned->irrep;
        owned->request.symmetry_group = owned->symmetry_group;
        owned->request.symmetry_fingerprint = owned->symmetry_fingerprint;
        owned->request.spin_sector = owned->spin_sector;
        owned->normalized_weight = (states[i].raw_weight / max_weight) / scaled_sum;
        if (states[i].raw_weight == 0.0) owned->normalized_weight = 0.0;
        else if (owned->normalized_weight == 0.0) status = AIM_ERR_RANGE;
        if (status != AIM_OK) break;
    }
    if (status != AIM_OK) {
        aim_gasscf_ensemble_spec_free(spec);
        return status;
    }
    *spec_out = spec;
    return AIM_OK;
}

void aim_gasscf_ensemble_spec_destroy(aim_gasscf_ensemble_spec *spec)
{
    aim_gasscf_ensemble_spec_free(spec);
}

size_t aim_gasscf_ensemble_spec_state_count(const aim_gasscf_ensemble_spec *spec)
{
    return spec ? spec->n_states : 0u;
}

int32_t aim_gasscf_ensemble_spec_state_request(
    const aim_gasscf_ensemble_spec *spec,
    size_t index,
    aim_gasscf_state_request *request_out)
{
    if (!spec || !request_out) return AIM_ERR_ARG;
    if (index >= spec->n_states) return AIM_ERR_RANGE;
    *request_out = spec->states[index].request;
    return AIM_OK;
}

double aim_gasscf_ensemble_spec_normalized_weight(const aim_gasscf_ensemble_spec *spec, size_t index)
{
    if (!spec || index >= spec->n_states) return NAN;
    return spec->states[index].normalized_weight;
}

int32_t aim_gasscf_ensemble_spec_requires_symmetry_restored(const aim_gasscf_ensemble_spec *spec)
{
    return spec ? spec->require_symmetry_restored : 0;
}

const aim_gasscf_spec *aim_gasscf_ensemble_spec_common_internal(const aim_gasscf_ensemble_spec *spec)
{
    return spec ? &spec->common : NULL;
}

static aim_gasscf_ensemble_spec *aim_gasscf_ensemble_spec_clone(const aim_gasscf_ensemble_spec *src)
{
    if (!src) return NULL;
    aim_gasscf_state_request *requests =
        (aim_gasscf_state_request *)malloc(src->n_states * sizeof(*requests));
    if (!requests) return NULL;
    for (size_t i = 0u; i < src->n_states; ++i) requests[i] = src->states[i].request;
    aim_gasscf_ensemble_options options;
    options.require_symmetry_restored = src->require_symmetry_restored;
    aim_gasscf_ensemble_spec *copy = NULL;
    int32_t status = aim_gasscf_ensemble_spec_create(&src->common, src->n_states, requests, &options, &copy);
    free(requests);
    return status == AIM_OK ? copy : NULL;
}

static int32_t aim_gasscf_ensemble_state_output_valid(
    const aim_gasscf_ensemble_spec *spec,
    size_t index,
    const aim_gasscf_ensemble_state_output *state)
{
    if (!spec || !state || state->request_index != index ||
        (state->solved != 0 && state->solved != 1) ||
        (state->converged != 0 && state->converged != 1) ||
        (state->converged && !state->solved) ||
        (state->has_resolved_sector_ordinal != 0 && state->has_resolved_sector_ordinal != 1) ||
        (state->has_resolved_sector_ordinal && state->resolved_sector_ordinal < 0) ||
        (state->has_physical_energy != 0 && state->has_physical_energy != 1) ||
        (state->has_physical_energy && !isfinite(state->physical_energy_hartree)) ||
        (state->has_solver_root_value != 0 && state->has_solver_root_value != 1) ||
        (state->has_solver_root_value && !isfinite(state->solver_root_value_hartree)) ||
        (state->has_s2_expectation != 0 && state->has_s2_expectation != 1) ||
        (state->has_s2_expectation && !isfinite(state->s2_expectation)) ||
        (state->has_root_follow_overlap != 0 && state->has_root_follow_overlap != 1) ||
        (state->has_root_follow_overlap &&
         (!isfinite(state->root_follow_overlap) || state->root_follow_overlap < 0.0 ||
          state->root_follow_overlap > 1.0 + 1e-10)) ||
        state->two_spin_S < -1 ||
        !aim_gasscf_ensemble_text_valid(state->symmetry_group) ||
        !aim_gasscf_ensemble_text_valid(state->symmetry_fingerprint) ||
        !aim_gasscf_ensemble_text_valid(state->irrep) ||
        !aim_gasscf_ensemble_text_valid(state->spin_sector) ||
        (state->n_spin_characters > 0u && !state->spin_characters) ||
        (state->n_spin_characters > SIZE_MAX / sizeof(aim_gasscf_spin_character))) return 0;

    const aim_gasscf_state_request *request = &spec->states[index].request;
    if (state->raw_weight != request->raw_weight ||
        state->normalized_weight != spec->states[index].normalized_weight) return 0;
    if (request->ordinal_kind == AIM_GASSCF_ORDINAL_SECTOR_LOCAL &&
        (!state->has_resolved_sector_ordinal || state->resolved_sector_ordinal != request->ordinal)) return 0;
    if (request->has_multiplicity && state->two_spin_S != request->multiplicity - 1) return 0;
    if (!request->has_multiplicity && state->two_spin_S >= 0) return 0;
    if (request->symmetry_group && state->symmetry_group &&
        strcmp(request->symmetry_group, state->symmetry_group) != 0) return 0;
    if (request->symmetry_fingerprint && state->symmetry_fingerprint &&
        strcmp(request->symmetry_fingerprint, state->symmetry_fingerprint) != 0) return 0;
    if (state->irrep_dimension < 0 ||
        (state->irrep_dimension == 0 && state->irrep_component != -1) ||
        (state->irrep_dimension > 1 &&
         (state->irrep_component < 0 || state->irrep_component >= state->irrep_dimension)) ||
        (state->irrep_dimension == 1 && state->irrep_component < -1)) return 0;
    if (request->irrep && state->irrep && strcmp(request->irrep, state->irrep) != 0) return 0;
    if (request->spin_sector && state->spin_sector && strcmp(request->spin_sector, state->spin_sector) != 0) return 0;
    if (request->irrep_dimension > 0 && state->irrep_dimension > 0 &&
        request->irrep_dimension != state->irrep_dimension) return 0;
    if (request->irrep_component >= 0 && state->irrep_component >= 0 &&
        request->irrep_component != state->irrep_component) return 0;

    if (state->n_ci_coefficients > 0u) {
        if (!state->ci_coefficients_real ||
            state->n_ci_coefficients > SIZE_MAX / sizeof(double)) return 0;
        double norm = 0.0;
        for (size_t i = 0u; i < state->n_ci_coefficients; ++i) {
            double re = state->ci_coefficients_real[i];
            double im = state->ci_coefficients_imag ? state->ci_coefficients_imag[i] : 0.0;
            if (!isfinite(re) || !isfinite(im)) return 0;
            norm += re * re + im * im;
        }
        if (!isfinite(norm) || fabs(norm - 1.0) > 1e-8) return 0;
    } else if (state->ci_coefficients_real || state->ci_coefficients_imag || state->scatter_map) {
        return 0;
    }

    double probability_sum = 0.0;
    for (size_t i = 0u; i < state->n_spin_characters; ++i) {
        const aim_gasscf_spin_character *character = &state->spin_characters[i];
        if (character->multiplicity < 1 || !isfinite(character->probability) || character->probability < 0.0)
            return 0;
        for (size_t j = 0u; j < i; ++j)
            if (state->spin_characters[j].multiplicity == character->multiplicity) return 0;
        probability_sum += character->probability;
    }
    if (state->n_spin_characters > 0u &&
        (!isfinite(probability_sum) || fabs(probability_sum - 1.0) > 1e-8)) return 0;
    if (request->has_multiplicity && state->n_spin_characters > 0u &&
        (state->n_spin_characters != 1u ||
         state->spin_characters[0].multiplicity != request->multiplicity ||
         fabs(state->spin_characters[0].probability - 1.0) > 1e-8)) return 0;
    return 1;
}

static void aim_gasscf_ensemble_result_free(aim_gasscf_ensemble_result *result, int destroy_wfns)
{
    if (!result) return;
    if (destroy_wfns) {
        for (size_t i = 0u; i < result->n_states; ++i) aim_wfn_destroy(result->state_wfns ? result->state_wfns[i] : NULL);
        aim_wfn_destroy(result->aggregate_wfn);
    }
    for (size_t i = 0u; i < result->n_states; ++i) {
        free(result->resolved_symmetry_group ? result->resolved_symmetry_group[i] : NULL);
        free(result->resolved_symmetry_fingerprint ? result->resolved_symmetry_fingerprint[i] : NULL);
        free(result->resolved_irrep ? result->resolved_irrep[i] : NULL);
        free(result->resolved_spin_sector ? result->resolved_spin_sector[i] : NULL);
        free(result->spin_characters ? result->spin_characters[i] : NULL);
    }
    free(result->spin_characters);
    free(result->resolved_spin_sector);
    free(result->resolved_irrep);
    free(result->resolved_symmetry_group);
    free(result->resolved_symmetry_fingerprint);
    free(result->state_wfns);
    free(result->states);
    aim_gasscf_ensemble_spec_destroy(result->spec);
    free(result);
}

aim_gasscf_ensemble_result *aim_gasscf_ensemble_result_create_owned(
    const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states,
    aim_wfn *const *state_wfns,
    aim_wfn *aggregate_wfn,
    const aim_gasscf_ensemble_report *report)
{
    if (!spec || !states || !state_wfns || !report || report->n_states != spec->n_states ||
        (report->converged != 0 && report->converged != 1) ||
        (report->symmetry_restored != 0 && report->symmetry_restored != 1) ||
        (report->has_aggregate_energy != 0 && report->has_aggregate_energy != 1) ||
        (report->has_aggregate_energy && !isfinite(report->aggregate_energy_hartree)) ||
        (report->has_orbital_objective != 0 && report->has_orbital_objective != 1) ||
        (report->has_orbital_objective && !isfinite(report->orbital_objective_hartree)) ||
        (report->has_orbital_grad_max != 0 && report->has_orbital_grad_max != 1) ||
        (report->has_orbital_grad_max && !isfinite(report->orbital_grad_max)) ||
        (spec->require_symmetry_restored && !report->symmetry_restored) ||
        (report->symmetry_restored && !aim_gasscf_ensemble_spec_partner_closure(spec))) return NULL;

    int all_positive_weight_roots_solved = 1;
    for (size_t i = 0u; i < spec->n_states; ++i) {
        if (!aim_gasscf_ensemble_state_output_valid(spec, i, &states[i])) return NULL;
        if ((states[i].solved && !state_wfns[i]) || (!states[i].solved && state_wfns[i])) return NULL;
        if (spec->states[i].request.raw_weight > 0.0 && (!states[i].solved || !state_wfns[i]))
            all_positive_weight_roots_solved = 0;
        if (state_wfns[i] && aggregate_wfn == state_wfns[i]) return NULL;
        for (size_t j = 0u; j < i; ++j)
            if (state_wfns[i] && state_wfns[i] == state_wfns[j]) return NULL;
    }
    if (aggregate_wfn && !all_positive_weight_roots_solved) return NULL;
    if (report->has_aggregate_energy && (!aggregate_wfn || !all_positive_weight_roots_solved)) return NULL;
    if (report->converged) {
        if (!aggregate_wfn || !report->has_aggregate_energy) return NULL;
        for (size_t i = 0u; i < spec->n_states; ++i)
            if (!states[i].solved || !states[i].converged) return NULL;
    }

    aim_gasscf_ensemble_result *result = (aim_gasscf_ensemble_result *)calloc(1u, sizeof(*result));
    if (!result) return NULL;
    result->spec = aim_gasscf_ensemble_spec_clone(spec);
    result->n_states = spec->n_states;
    if (!result->spec) { aim_gasscf_ensemble_result_free(result, 0); return NULL; }
    if (result->n_states > SIZE_MAX / sizeof(*result->states) ||
        result->n_states > SIZE_MAX / sizeof(*result->state_wfns) ||
        result->n_states > SIZE_MAX / sizeof(*result->resolved_symmetry_group) ||
        result->n_states > SIZE_MAX / sizeof(*result->resolved_symmetry_fingerprint) ||
        result->n_states > SIZE_MAX / sizeof(*result->resolved_irrep) ||
        result->n_states > SIZE_MAX / sizeof(*result->resolved_spin_sector) ||
        result->n_states > SIZE_MAX / sizeof(*result->spin_characters)) {
        aim_gasscf_ensemble_result_free(result, 0);
        return NULL;
    }
    result->states = (aim_gasscf_ensemble_state_info *)calloc(result->n_states, sizeof(*result->states));
    result->state_wfns = (aim_wfn **)calloc(result->n_states, sizeof(*result->state_wfns));
    result->resolved_symmetry_group = (char **)calloc(result->n_states, sizeof(*result->resolved_symmetry_group));
    result->resolved_symmetry_fingerprint =
        (char **)calloc(result->n_states, sizeof(*result->resolved_symmetry_fingerprint));
    result->resolved_irrep = (char **)calloc(result->n_states, sizeof(*result->resolved_irrep));
    result->resolved_spin_sector = (char **)calloc(result->n_states, sizeof(*result->resolved_spin_sector));
    result->spin_characters = (aim_gasscf_spin_character **)calloc(result->n_states, sizeof(*result->spin_characters));
    if (!result->states || !result->state_wfns || !result->resolved_symmetry_group ||
        !result->resolved_symmetry_fingerprint || !result->resolved_irrep ||
        !result->resolved_spin_sector || !result->spin_characters) {
        aim_gasscf_ensemble_result_free(result, 0);
        return NULL;
    }

    int32_t status = AIM_OK;
    for (size_t i = 0u; i < result->n_states && status == AIM_OK; ++i) {
        const aim_gasscf_ensemble_state_output *source = &states[i];
        const aim_gasscf_state_request *request = &result->spec->states[i].request;
        aim_gasscf_ensemble_state_info *out = &result->states[i];
        const char *resolved_symmetry_group = source->symmetry_group ? source->symmetry_group : request->symmetry_group;
        const char *resolved_symmetry_fingerprint = source->symmetry_fingerprint ?
            source->symmetry_fingerprint : request->symmetry_fingerprint;
        const char *resolved_irrep = source->irrep ? source->irrep : request->irrep;
        const char *resolved_spin_sector = source->spin_sector ? source->spin_sector : request->spin_sector;
        if (resolved_symmetry_group &&
            !(result->resolved_symmetry_group[i] = aim_gasscf_ensemble_copy_text(resolved_symmetry_group))) {
            status = AIM_ERR_NOMEM;
            break;
        }
        if (resolved_symmetry_fingerprint && !(result->resolved_symmetry_fingerprint[i] =
                aim_gasscf_ensemble_copy_text(resolved_symmetry_fingerprint))) {
            status = AIM_ERR_NOMEM;
            break;
        }
        if (resolved_irrep && !(result->resolved_irrep[i] = aim_gasscf_ensemble_copy_text(resolved_irrep))) {
            status = AIM_ERR_NOMEM;
            break;
        }
        if (resolved_spin_sector &&
            !(result->resolved_spin_sector[i] = aim_gasscf_ensemble_copy_text(resolved_spin_sector))) {
            status = AIM_ERR_NOMEM;
            break;
        }
        if (source->n_spin_characters > 0u) {
            result->spin_characters[i] = (aim_gasscf_spin_character *)malloc(
                source->n_spin_characters * sizeof(*result->spin_characters[i]));
            if (!result->spin_characters[i]) { status = AIM_ERR_NOMEM; break; }
            memcpy(result->spin_characters[i], source->spin_characters,
                   source->n_spin_characters * sizeof(*result->spin_characters[i]));
        }

        out->request_index = i;
        out->state_id = request->has_state_id ? request->state_id : (int64_t)i;
        out->has_multiplicity = request->has_multiplicity;
        out->multiplicity = request->multiplicity;
        out->requested_symmetry_group = request->symmetry_group;
        out->resolved_symmetry_group = result->resolved_symmetry_group[i];
        out->requested_symmetry_fingerprint = request->symmetry_fingerprint;
        out->resolved_symmetry_fingerprint = result->resolved_symmetry_fingerprint[i];
        out->requested_irrep = request->irrep;
        out->resolved_irrep = result->resolved_irrep[i];
        out->irrep_dimension = source->irrep_dimension > 0 ? source->irrep_dimension : request->irrep_dimension;
        out->irrep_component = source->irrep_dimension > 0 ? source->irrep_component : request->irrep_component;
        out->requested_spin_sector = request->spin_sector;
        out->resolved_spin_sector = result->resolved_spin_sector[i];
        out->ordinal_kind = request->ordinal_kind;
        out->ordinal = request->ordinal;
        out->ordinal_index_base = request->ordinal_index_base;
        out->has_resolved_sector_ordinal = source->has_resolved_sector_ordinal;
        out->resolved_sector_ordinal = source->has_resolved_sector_ordinal ? source->resolved_sector_ordinal : -1;
        out->raw_weight = request->raw_weight;
        out->normalized_weight = result->spec->states[i].normalized_weight;
        out->selected = request->selected;
        out->solved = source->solved;
        out->converged = source->converged;
        out->status = source->status;
        out->has_physical_energy = source->has_physical_energy;
        out->physical_energy_hartree = source->has_physical_energy ? source->physical_energy_hartree : NAN;
        out->has_solver_root_value = source->has_solver_root_value;
        out->solver_root_value_hartree = source->has_solver_root_value ? source->solver_root_value_hartree : NAN;
        out->has_s2_expectation = source->has_s2_expectation;
        out->s2_expectation = source->has_s2_expectation ? source->s2_expectation : NAN;
        out->has_root_follow_overlap = source->has_root_follow_overlap;
        out->root_follow_overlap = source->has_root_follow_overlap ? source->root_follow_overlap : NAN;
        out->n_spin_characters = source->n_spin_characters;
        out->spin_characters = result->spin_characters[i];
        if (source->detail) snprintf(out->detail, sizeof(out->detail), "%s", source->detail);
    }
    if (status != AIM_OK) {
        aim_gasscf_ensemble_result_free(result, 0);
        return NULL;
    }
    result->report = *report;
    result->report.n_states = result->n_states;
    if (!report->has_aggregate_energy) result->report.aggregate_energy_hartree = NAN;
    if (!report->has_orbital_objective) result->report.orbital_objective_hartree = NAN;
    if (!report->has_orbital_grad_max) result->report.orbital_grad_max = NAN;
    for (size_t i = 0u; i < result->n_states; ++i) result->state_wfns[i] = state_wfns[i];
    result->aggregate_wfn = aggregate_wfn;
    return result;
}

void aim_gasscf_ensemble_result_destroy(aim_gasscf_ensemble_result *result)
{
    aim_gasscf_ensemble_result_free(result, 1);
}

size_t aim_gasscf_ensemble_result_state_count(const aim_gasscf_ensemble_result *result)
{
    return result ? result->n_states : 0u;
}

int32_t aim_gasscf_ensemble_result_state_info(
    const aim_gasscf_ensemble_result *result,
    size_t index,
    aim_gasscf_ensemble_state_info *info_out)
{
    if (!result || !info_out) return AIM_ERR_ARG;
    if (index >= result->n_states) return AIM_ERR_RANGE;
    *info_out = result->states[index];
    return AIM_OK;
}

int32_t aim_gasscf_ensemble_result_state_request(
    const aim_gasscf_ensemble_result *result,
    size_t index,
    aim_gasscf_state_request *request_out)
{
    if (!result) return AIM_ERR_ARG;
    return aim_gasscf_ensemble_spec_state_request(result->spec, index, request_out);
}

const aim_wfn *aim_gasscf_ensemble_result_state_wfn(const aim_gasscf_ensemble_result *result, size_t index)
{
    if (!result || index >= result->n_states) return NULL;
    return result->state_wfns[index];
}

aim_wfn *aim_gasscf_ensemble_result_take_state_wfn(
    aim_gasscf_ensemble_result *result, size_t index)
{
    if (!result || index >= result->n_states) return NULL;
    aim_wfn *wfn = result->state_wfns[index];
    result->state_wfns[index] = NULL;
    return wfn;
}

const aim_wfn *aim_gasscf_ensemble_result_aggregate_wfn(const aim_gasscf_ensemble_result *result)
{
    return result ? result->aggregate_wfn : NULL;
}

int32_t aim_gasscf_ensemble_result_report(
    const aim_gasscf_ensemble_result *result,
    aim_gasscf_ensemble_report *report_out)
{
    if (!result || !report_out) return AIM_ERR_ARG;
    *report_out = result->report;
    return AIM_OK;
}
