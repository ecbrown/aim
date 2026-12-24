/*
 * aim_gasscf_export.c — Native spin-free GASSCF state and ensemble densities
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_gasscf_export_internal.h"
#include "aim_wfx_internal.h"
#include <inttypes.h>

/* Preserve the actual AO metric, including raw primitive weights and the
 * source shell grouping. A shell archive alone need not be the basis in
 * which C_mo was optimized. No old state, pair or response data carry over. */
static int32_t aim_gas_export_basis(const aim_wfn *p, aim_wfn *w)
{
    if (p->n_atoms < 1 || p->nao < 1 || !p->atom_xyz || !p->atomic_Z ||
        !p->ao_term_off || !p->terms || p->ao_term_off[0] || p->ao_term_off[p->nao] < 1 ||
        p->wfx_is_spinor || p->mo_C_im || p->n_edf || p->has_ext_field_frame ||
        p->em_n_pulse_modes || p->em_london_giao || p->em_has_vec_potential ||
        p->em_has_gauge_origin || p->nuclear_vel || p->n_freq1 || p->n_freq2) return AIM_ERR_UNSUPPORTED;
    for (int k = 0; k < 3; ++k)
        if (p->ext_efield[k] != 0.0 || p->ext_bfield[k] != 0.0) return AIM_ERR_UNSUPPORTED;
    size_t nat = (size_t)p->n_atoms, nao = (size_t)p->nao, nt = (size_t)p->ao_term_off[nao];
    if (nat > SIZE_MAX / 3u / sizeof(double) || nt > SIZE_MAX / sizeof(*w->terms) ||
        nao > SIZE_MAX / nao / sizeof(double)) return AIM_ERR_RANGE;
    if (!aim_all_finite(p->atomic_Z, nat) || !aim_coords_ok(p->atom_xyz, 3u * nat))
        return AIM_ERR_UNSUPPORTED;
    for (size_t mu = 0; mu < nao; ++mu)
        if (p->ao_term_off[mu] >= p->ao_term_off[mu + 1]) return AIM_ERR_UNSUPPORTED;

    w->nao = p->nao;
    w->n_atoms = p->n_atoms;
    w->cart = p->cart;
    w->c_light = aim_wfn_c_au(p);
    w->wfx_basis_archive_missing = p->wfx_basis_archive_missing;
    w->atomic_Z = malloc(nat * sizeof(*w->atomic_Z));
    w->atom_xyz = malloc(3u * nat * sizeof(*w->atom_xyz));
    w->ao_term_off = malloc((nao + 1u) * sizeof(*w->ao_term_off));
    w->terms = malloc(nt * sizeof(*w->terms));
    if (!w->atomic_Z || !w->atom_xyz || !w->ao_term_off || !w->terms) return AIM_ERR_NOMEM;
    memcpy(w->atomic_Z, p->atomic_Z, nat * sizeof(*w->atomic_Z));
    memcpy(w->atom_xyz, p->atom_xyz, 3u * nat * sizeof(*w->atom_xyz));
    memcpy(w->ao_term_off, p->ao_term_off, (nao + 1u) * sizeof(*w->ao_term_off));
    memcpy(w->terms, p->terms, nt * sizeof(*w->terms));
    aim_wfn_basis_shells shells;
    int32_t rc = aim_wfn_get_basis_shells(p, &shells);
    if (rc == AIM_OK) rc = aim_wfn_set_basis_shells(w, &shells);
    if (rc == AIM_OK) rc = aim_wfn_set_nuclear_gaussian_exponents(w, p->nuclear_zeta);
    if (rc == AIM_OK) rc = aim_wfn_assign_center_roles(w);
    double vnn = 0.0, self = 0.0;
    int32_t external = 0;
    if (rc == AIM_OK) rc = aim_center_repulsion(w->n_atoms, w->atomic_Z, w->atom_xyz,
                                                w->center_role, &vnn, &self, &external);
    if (rc == AIM_OK && (external || !isfinite(vnn))) return AIM_ERR_UNSUPPORTED;
    if (rc == AIM_OK) rc = aim_wfn_build_jet_plan(w);
    return rc == AIM_ERR_ARG ? AIM_ERR_UNSUPPORTED : rc;
}

/* The source orbitals are still in w->no_C here. Bind the active tensors
 * through the same unique raw primitives as the WFX writer. The primary
 * NOs are diagonalized separately for this payload, so the active map is
 * deliberately never advertised as the Extended MO coefficient matrix. */
static int32_t aim_gas_export_maps(const aim_wfn *w, int32_t n_inactive, int32_t n_active)
{
    int32_t *center = NULL, *type = NULL, *powers = NULL;
    double *exps = NULL, *mo = NULL;
    int32_t raw = aim_unfold_raw_primitives_ex(w, &center, &type, &powers, &exps, &mo, NULL);
    free(center); free(type); free(powers); free(exps);
    if (raw <= 0) return raw < 0 ? raw : AIM_ERR_UNSUPPORTED;
    size_t nr = (size_t)raw, no = (size_t)w->n_no, na = (size_t)n_active;
    double *coeff = malloc(nr * no * sizeof(*coeff));
    double *selector = calloc(no * na, sizeof(*selector));
    if (!coeff || !selector) { free(mo); free(coeff); free(selector); return AIM_ERR_NOMEM; }
    for (size_t r = 0; r < nr; ++r)
        for (size_t i = 0; i < no; ++i) coeff[r * no + i] = mo[i * nr + r];
    free(mo);
    uint64_t active[AIM_GASSCF_MAX_ACT_ORBITALS];
    for (size_t i = 0; i < na; ++i) {
        active[i] = (uint64_t)n_inactive + i;
        selector[((size_t)n_inactive + i) * na + i] = 1.0;
    }
    aim_rdm_basis_root root = {"wfx.raw_primitives", nr};
    aim_rdm_basis_map shared = {"gasscf.inactive_active", root.basis_id, -1, nr, no, coeff, NULL, NULL};
    aim_rdm_basis_map act = {"gasscf.active", shared.basis_id, -1, no, na, selector, NULL, active};
    int32_t rc = aim_rdm_archive_add_basis_root(w->rdm_archive, &root);
    if (rc == AIM_OK) rc = aim_rdm_archive_add_basis_map(w->rdm_archive, &shared);
    if (rc == AIM_OK) rc = aim_rdm_archive_add_basis_map(w->rdm_archive, &act);
    free(coeff); free(selector);
    return rc;
}

/* Keep the requested preference distinct from this file's single selected
 * payload. Sector ordinals are local to the spin and spatial sector and
 * cannot be interpreted as producer-wide native roots. */
static int32_t aim_gas_export_catalog(
    aim_rdm_archive *archive, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states, const aim_gasscf_ensemble_report *report,
    size_t index, int allow_unconverged, int64_t *id)
{
    const size_t count = report->n_states;
    const char *ensemble = report->symmetry_restored ? "SA-GASSCF symmetry restored" : "SA-GASSCF";
    double energy = 0.0;
    for (size_t i = 0; i < count; ++i) {
        aim_gasscf_state_request req;
        int32_t rc = aim_gasscf_ensemble_spec_state_request(spec, i, &req);
        if (rc != AIM_OK) return rc;
        const aim_gasscf_ensemble_state_output *s = states + i;
        const int32_t ne = report->n_active_electrons;
        const int accepted_status = (s->converged == 1 && s->status == AIM_OK) ||
            (allow_unconverged && s->converged == 0 && s->status == AIM_ERR_CONVERGE);
        if (s->request_index != i || s->solved != 1 || !accepted_status ||
            !s->has_physical_energy || !isfinite(s->physical_energy_hartree) ||
            !s->has_s2_expectation || !isfinite(s->s2_expectation) ||
            !s->has_resolved_sector_ordinal || s->resolved_sector_ordinal < 0 ||
            req.ordinal_kind == AIM_GASSCF_ORDINAL_NATIVE_ROOT ||
            (req.ordinal_kind == AIM_GASSCF_ORDINAL_SECTOR_LOCAL && req.ordinal != s->resolved_sector_ordinal) ||
            !req.has_multiplicity || req.multiplicity - 1 != s->two_spin_S ||
            s->two_spin_S > ne || s->two_spin_S > 2 * report->n_active_orbitals - ne ||
            ((ne - s->two_spin_S) & 1) || req.raw_weight != s->raw_weight ||
            s->normalized_weight != aim_gasscf_ensemble_spec_normalized_weight(spec, i))
            return AIM_ERR_UNSUPPORTED;
        const double spin = 0.5 * (double)s->two_spin_S;
        if (fabs(s->s2_expectation - spin * (spin + 1.0)) > 1e-8) return AIM_ERR_PRECISION;
        const char *irrep = s->irrep ? s->irrep : req.irrep;
        const char *group = s->symmetry_group ? s->symmetry_group : req.symmetry_group;
        const char *fp = s->symmetry_fingerprint ? s->symmetry_fingerprint : req.symmetry_fingerprint;
        const char *sector = s->spin_sector ? s->spin_sector : req.spin_sector;
        /* A member of a complete multiplet bundle (aim_gasscf_ensemble_spec_create_multiplets) has no partner component: its
         * wavefunction is basis-dependent within the bundle, and the header returns it with irrep_component == -1. */
        const int bundle_member = aim_gasscf_ensemble_spec_state_multiplet_index(spec, i) >= 0;
        const int component_ok = bundle_member ? s->irrep_component == -1
                                               : (s->irrep_component >= 0 && s->irrep_component < s->irrep_dimension);
        if ((req.irrep && strcmp(req.irrep, irrep)) ||
            (req.symmetry_fingerprint && strcmp(req.symmetry_fingerprint, fp)) ||
            (req.symmetry_group && strcmp(req.symmetry_group, group)) ||
            (req.spin_sector && strcmp(req.spin_sector, sector)) ||
            (req.irrep_dimension > 0 && req.irrep_dimension != s->irrep_dimension) ||
            (s->irrep_dimension > 1 && req.irrep_component >= 0 && req.irrep_component != s->irrep_component) ||
            (s->irrep_dimension > 1 && (!irrep || !fp || !component_ok)) ||
            (report->symmetry_restored && (!group || !irrep || s->irrep_dimension < 1)))
            return AIM_ERR_UNSUPPORTED;
        char label[AIM_WFX_STATE_TEXT_CAP], status[AIM_WFX_STATE_TEXT_CAP], component_text[16];
        if (bundle_member) snprintf(component_text, sizeof(component_text), "bundle");
        else snprintf(component_text, sizeof(component_text), "%d", s->irrep_dimension == 1 ? 0 : s->irrep_component);
        int nl = snprintf(label, sizeof(label), "group=%s fp=%s dim=%d row=%s ordinal=%" PRId64,
                          group ? group : "unspecified", fp ? fp : "unspecified",
                          s->irrep_dimension, component_text, s->resolved_sector_ordinal);
        int ns = snprintf(status, sizeof(status), "%s requested_selected=%d normalized_weight=%.17g solver_status=%d",
                          i == index ? "active RDMs" : "RDMs in separate state WFN",
                          req.selected, s->normalized_weight, (int)s->status);
        if (nl < 0 || (size_t)nl >= sizeof(label) || ns < 0 || (size_t)ns >= sizeof(status) ||
            (irrep && strlen(irrep) >= AIM_WFX_STATE_TEXT_CAP) ||
            (sector && strlen(sector) >= AIM_WFX_STATE_TEXT_CAP)) return AIM_ERR_RANGE;
        aim_rdm_state row = {
            .state_id = req.has_state_id ? req.state_id : (int64_t)i,
            .producer = "aim", .method = "SA-GASSCF", .symmetry = irrep,
            .spin_sector = sector ? sector : "highest M_S=S",
            .has_multiplicity = 1, .multiplicity = req.multiplicity,
            .has_spin_projection = 1, .spin_projection = spin,
            .has_ensemble_id = 1, .ensemble_id = 0, .ensemble_label = ensemble,
            .has_ensemble_member = 1, .ensemble_member = 1,
            .has_ensemble_weight = 1, .ensemble_weight = s->raw_weight,
            .has_energy = 1, .energy = s->physical_energy_hartree,
            .solved = s->solved, .converged = s->converged, .selected = i == index,
            .label = label, .data_status = status
        };
        rc = aim_rdm_archive_add_state(archive, &row);
        if (rc != AIM_OK) return rc;
        if (i == index) *id = row.state_id;
        energy += s->normalized_weight * s->physical_energy_hartree;
    }
    if (!isfinite(energy) || !report->has_aggregate_energy || !isfinite(report->aggregate_energy_hartree) ||
        fabs(energy - report->aggregate_energy_hartree) > 1e-10 * fmax(1.0, fabs(energy)))
        return AIM_ERR_PRECISION;
    if (index == SIZE_MAX) {
        /* The mixture is a separate payload, never an extra ensemble member. */
        *id = 0;
        for (size_t i = 0; i < count;) {
            aim_rdm_state row;
            int32_t rc = aim_rdm_archive_state_info(archive, i++, &row);
            if (rc != AIM_OK) return rc;
            if (*id == row.state_id) { ++*id; i = 0; }
        }
        aim_rdm_state mixture = {
            .state_id = *id, .producer = "aim", .method = "SA-GASSCF", .ensemble_label = ensemble,
            .has_ensemble_member = 1, .label = "Normalized mixture of ensemble 0",
            .has_energy = 1, .energy = report->aggregate_energy_hartree,
            .solved = 1, .converged = 1, .selected = 1,
            .data_status = "Weighted spin-free active 1-RDM and 2-RDM"
        };
        int32_t rc = aim_rdm_archive_add_state(archive, &mixture);
        if (rc != AIM_OK) return rc;
    }
    aim_rdm_wfx_link primary = {*id, -1, 1, 1, "PRIMARY_ORBITALS", "PRIMARY_ORBITALS"};
    return aim_rdm_archive_add_wfx_link(archive, &primary);
}

static int32_t aim_gas_export_record(
    aim_rdm_archive *archive, int64_t id, int64_t number, size_t rank, size_t n,
    const double *values, double expected, const char *kind, const char *label)
{
    const char *species[] = {"electron", "electron", "electron", "electron"};
    const char *basis[] = {"gasscf.active", "gasscf.active", "gasscf.active", "gasscf.active"};
    const int spin = number == 2;
    const char *component = spin ? "alpha_minus_beta" : "spin_free";
    const char *components[] = {component, component, component, component};
    uint64_t dimensions[] = {n, n, n, n};
    uint64_t permutation[] = {0, 2, 1, 3};
    aim_rdm_record r = {
        .record_id = number, .bra_state_id = id, .ket_state_id = id, .rank = rank, .n_axes = 2u * rank,
        .species_by_axis = species, .basis_by_axis = basis, .spin_component_by_axis = components,
        .dimensions = dimensions, .value_count = rank == 1 ? n*n : n*n*n*n, .real_values = values,
        .density_kind = kind, .normalization = spin ? "spin_difference" : "particle_counting",
        .basis_scope = "active_space", .representation = "real_spatial_mo",
        .index_convention = AIM_RDM_INDEX_CANONICAL_V1,
        .source_index_convention = rank == 2 ? "chemist_pqrs" : NULL,
        .source_axis_permutation = rank == 2 ? permutation : NULL,
        .metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA, .label = label,
        .has_expected_trace = 1, .expected_trace_real = expected, .trace_tolerance = 1e-9
    };
    int32_t rc = aim_rdm_archive_add_record(archive, &r);
    aim_rdm_wfx_link link = {id, number, rank, spin ? 2 : 1, kind, "RDM_BLOCK"};
    if (rc == AIM_OK) rc = aim_rdm_archive_add_wfx_link(archive, &link);
    aim_rdm_coverage cov = {id, rank, rank, species, kind, AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY,
                            "Earlier shared orbitals are doubly occupied"};
    if (rc == AIM_OK) rc = aim_rdm_archive_add_coverage(archive, &cov);
    return rc;
}

/* The source already uses ordered particle counts, including a zero pair
 * tensor for one electron. Check that convention before the general WFN
 * setter, which also accepts a different producer normalization. */
static int32_t aim_gas_export_tensors(
    aim_rdm_archive *archive, int64_t id, const aim_gasscf_ensemble_state_output *root,
    size_t n, double ne, const double *one, const double *spin, const double *pair)
{
    const char *kind = root ? "state_expectation" : "ensemble_average";
    const char *label = root ? "Spin-free state expectation" : "Normalized weighted spin-free state expectations";
    int32_t rc = aim_gas_export_record(archive, id, 0, 1, n, one, ne, kind, label);
    if (rc != AIM_OK) return rc;
    double *tensor = malloc(n*n*n*n * sizeof(*tensor));
    if (!tensor) return AIM_ERR_NOMEM;
    double worst = 0.0;
    for (size_t p = 0; p < n; ++p) {
        for (size_t q = 0; q < n; ++q) {
            double partial = 0.0;
            for (size_t r = 0; r < n; ++r) {
                for (size_t s = 0; s < n; ++s) {
                    double v = pair[((p*n + q)*n + r)*n + s];
                    tensor[((p*n + r)*n + q)*n + s] = v;
                    if (r == s) partial += v;
                    if (ne < 2.0 && v != 0.0) rc = AIM_ERR_PRECISION;
                }
            }
            double error = fabs(partial - (ne - 1.0) * one[p*n + q]);
            if (!isfinite(error)) rc = AIM_ERR_PRECISION;
            worst = fmax(worst, error);
        }
    }
    if (worst > 1e-9 * fmax(1.0, ne)) rc = AIM_ERR_PRECISION;
    char pair_label[128];
    snprintf(pair_label, sizeof(pair_label), "%s max contraction error %.17g", label, worst);
    if (rc == AIM_OK) rc = aim_gas_export_record(archive, id, 1, 2, n, tensor, ne * (ne - 1.0), kind, pair_label);
    free(tensor);
    if (rc == AIM_OK && root)
        rc = aim_gas_export_record(archive, id, 2, 1, n, spin, root->two_spin_S,
                                   "spin_difference", "Highest M_S=S state alpha minus beta");
    return rc;
}

static int32_t aim_gas_export_density(
    aim_wfn *w, int32_t ni, int32_t na, const aim_gasscf_ensemble_state_output *root,
    const double *C, const double *one, const double *spin, const double *pair)
{
    double occ[AIM_GASSCF_MAX_ACT_ORBITALS];
    double U[AIM_GASSCF_MAX_ACT_ORBITALS * AIM_GASSCF_MAX_ACT_ORBITALS];
    int32_t rc = aim_dsyev(na, one, occ, U);
    if (rc != AIM_OK) return rc;
    size_t n = (size_t)na, nao = (size_t)w->nao;
    const double *active = C + (size_t)ni * nao;
    for (int32_t i = 0; i < ni; ++i) w->no_occ[i] = 2.0;
    for (size_t i = 0; i < n; ++i) {
        size_t col = n - 1u - i;
        if (!(occ[col] >= -1e-10 && occ[col] <= 2.0 + 1e-10)) return AIM_ERR_PRECISION;
        w->no_occ[(size_t)ni + i] = fmax(0.0, fmin(2.0, occ[col]));
        double *row = w->no_C + ((size_t)ni + i) * nao;
        memset(row, 0, nao * sizeof(*row));
        for (size_t u = 0; u < n; ++u) {
            rc = aim_daxpy(w->nao, U[u*n + col], active + u*nao, row);
            if (rc != AIM_OK) return rc;
        }
        if (!aim_all_finite(row, nao)) return AIM_ERR_PRECISION;
    }
    rc = aim_wfn_set_active_2rdm(w, ni, NULL, na, NULL, C, one, pair);
    if (rc != AIM_OK || !root) return rc;

    double *tmp = malloc(n * nao * sizeof(*tmp));
    double *dm = malloc(nao * nao * sizeof(*dm));
    if (!tmp || !dm) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, na, w->nao, na, 1.0, spin, active, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, w->nao, w->nao, na, 1.0, active, tmp, 0.0, dm);
    if (rc == AIM_OK) rc = aim_wfn_set_spin_1rdm(w, root->two_spin_S, root->s2_expectation, dm);
    free(tmp); free(dm);
    return rc;
}

static int32_t aim_gasscf_export_wfn_impl(
    const aim_wfn *proto, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states, const aim_gasscf_ensemble_report *report,
    size_t state_index, const double *C_mo, const double *gamma1_act,
    const double *gamma_spin_act, const double *gamma2_act, int allow_unconverged, aim_wfn **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!proto || !spec || !states || !report || !C_mo || !gamma1_act || !gamma2_act ||
        report->n_states != aim_gasscf_ensemble_spec_state_count(spec) ||
        (state_index != SIZE_MAX && state_index >= report->n_states) ||
        (state_index == SIZE_MAX) != (gamma_spin_act == NULL)) return AIM_ERR_ARG;
    const int report_converged = report->status == AIM_OK && report->converged == 1;
    const int report_partial = allow_unconverged && state_index != SIZE_MAX &&
        report->status == AIM_ERR_CONVERGE && report->converged == 0;
    if ((!report_converged && !report_partial) ||
        (report->symmetry_restored != 0 && report->symmetry_restored != 1) ||
        (aim_gasscf_ensemble_spec_requires_symmetry_restored(spec) && report->symmetry_restored != 1))
        return AIM_ERR_UNSUPPORTED;
    const int32_t ni = report->n_inactive, na = report->n_active_orbitals, ne = report->n_active_electrons;
    if (ni < 0 || na < 1 || na > AIM_GASSCF_MAX_ACT_ORBITALS ||
        ne < 0 || ne > 2 * na || ni > AIM_MAX_SQUARE - na || ni + na > proto->nao ||
        !(fabs(proto->nelec - (2.0 * ni + ne)) < 1e-8)) return AIM_ERR_RANGE;

    const aim_gasscf_ensemble_state_output *root = state_index == SIZE_MAX ? NULL : states + state_index;
    aim_wfn *w = calloc(1, sizeof(*w));
    if (!w) return AIM_ERR_NOMEM;
    int32_t rc = aim_gas_export_basis(proto, w);
    if (rc == AIM_OK) rc = aim_rdm_archive_create(&w->rdm_archive);
    int64_t id = -1;
    if (rc == AIM_OK) rc = aim_gas_export_catalog(w->rdm_archive, spec, states, report, state_index,
                                                   allow_unconverged, &id);
    if (rc == AIM_OK) {
        w->n_no = ni + na;
        w->nelec = 2.0 * ni + ne;
        w->no_exchange = 1;
        size_t count = (size_t)w->n_no * (size_t)w->nao;
        w->no_C = malloc(count * sizeof(*w->no_C));
        w->no_occ = malloc((size_t)w->n_no * sizeof(*w->no_occ));
        if (!w->no_C || !w->no_occ) rc = AIM_ERR_NOMEM;
        else {
            memcpy(w->no_C, C_mo, count * sizeof(*w->no_C));
            rc = aim_gas_export_maps(w, ni, na);
        }
    }
    if (rc == AIM_OK) rc = aim_gas_export_tensors(w->rdm_archive, id, root, (size_t)na, ne,
                                                  gamma1_act, gamma_spin_act, gamma2_act);
    if (rc == AIM_OK) rc = aim_gas_export_density(w, ni, na, root, C_mo, gamma1_act, gamma_spin_act, gamma2_act);
    if (rc == AIM_OK) rc = aim_wfx_identity_from_archive(w->rdm_archive, 0, 0, &w->wfx_identity);
    if (rc != AIM_OK) { aim_wfn_destroy(w); return rc; }
    snprintf(w->model, sizeof(w->model), "SA-GASSCF %s%s", root ? "state" : "ensemble",
             report->converged ? "" : " (unconverged)");
    snprintf(w->gasscf_constraint, sizeof(w->gasscf_constraint),
             "SA-GASSCF %s%s, state ID %" PRId64 ", %d inactive, %d active orbitals, %d active electrons, ensemble symmetry %s",
             root ? "state expectation" : "normalized weighted mixture",
             report->converged ? "" : " from last accepted trial", id, ni, na, ne,
             report->symmetry_restored ? "restored" : "uncertified");
    *out = w;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_gasscf_export_wfn(
    const aim_wfn *proto, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states, const aim_gasscf_ensemble_report *report,
    size_t state_index, const double *C_mo, const double *gamma1_act,
    const double *gamma_spin_act, const double *gamma2_act, aim_wfn **out)
{
    return aim_gasscf_export_wfn_impl(proto, spec, states, report, state_index, C_mo,
        gamma1_act, gamma_spin_act, gamma2_act, 0, out);
}

AIM_INTERNAL int32_t aim_gasscf_export_wfn_partial(
    const aim_wfn *proto, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states, const aim_gasscf_ensemble_report *report,
    size_t state_index, const double *C_mo, const double *gamma1_act,
    const double *gamma_spin_act, const double *gamma2_act, aim_wfn **out)
{
    return aim_gasscf_export_wfn_impl(proto, spec, states, report, state_index, C_mo,
        gamma1_act, gamma_spin_act, gamma2_act, 1, out);
}

AIM_INTERNAL int32_t aim_gasscf_export_check_average(
    const aim_gasscf_ensemble_spec *spec, aim_wfn *const *state_wfns, const aim_wfn *aggregate_wfn)
{
    if (!spec || !state_wfns || !aggregate_wfn || !aggregate_wfn->rdm_archive) return AIM_ERR_ARG;
    const size_t count = aim_gasscf_ensemble_spec_state_count(spec);
    const aim_rdm_archive *archive = aggregate_wfn->rdm_archive;
    if (aim_rdm_archive_state_count(archive) != count + 1 ||
        aim_rdm_archive_record_count(archive) != 2) return AIM_ERR_UNSUPPORTED;
    for (size_t i = 0; i < count; ++i) {
        const aim_wfn *w = state_wfns[i];
        aim_rdm_state row;
        aim_gasscf_state_request req;
        if (!w || !w->rdm_archive || aim_gasscf_ensemble_spec_state_request(spec, i, &req) != AIM_OK ||
            aim_rdm_archive_state_info(w->rdm_archive, i, &row) != AIM_OK || !row.selected ||
            row.state_id != (req.has_state_id ? req.state_id : (int64_t)i) ||
            !row.has_ensemble_weight || row.ensemble_weight != req.raw_weight) return AIM_ERR_UNSUPPORTED;
        /* The same input orbitals must give identical shared maps even when
         * the state NOs reorder or rotate in a degenerate eigenspace. */
        for (size_t j = 0; j < 2; ++j) {
            aim_rdm_basis_map a, b;
            if (aim_rdm_archive_basis_map_info(archive, j, &a) != AIM_OK ||
                aim_rdm_archive_basis_map_info(w->rdm_archive, j, &b) != AIM_OK ||
                a.n_parent_functions != b.n_parent_functions || a.n_functions != b.n_functions ||
                strcmp(a.basis_id, b.basis_id) || strcmp(a.parent_basis_id, b.parent_basis_id) ||
                memcmp(a.coefficients_real, b.coefficients_real,
                       (size_t)a.n_parent_functions * (size_t)a.n_functions * sizeof(double)))
                return AIM_ERR_UNSUPPORTED;
        }
    }
    for (size_t k = 0; k < 2; ++k) {
        aim_rdm_record aggregate;
        if (aim_rdm_archive_record_info(archive, k, &aggregate) != AIM_OK ||
            aggregate.rank != k + 1 || strcmp(aggregate.density_kind, "ensemble_average"))
            return AIM_ERR_UNSUPPORTED;
        if (aggregate.value_count > SIZE_MAX / sizeof(long double)) return AIM_ERR_RANGE;
        long double *sum = calloc(aggregate.value_count, sizeof(*sum));
        if (!sum) return AIM_ERR_NOMEM;
        for (size_t i = 0; i < count; ++i) {
            aim_rdm_record r;
            if (aim_rdm_archive_record_info(state_wfns[i]->rdm_archive, k, &r) != AIM_OK ||
                r.rank != aggregate.rank || r.value_count != aggregate.value_count ||
                strcmp(r.density_kind, "state_expectation")) {
                free(sum);
                return AIM_ERR_UNSUPPORTED;
            }
            const double weight = aim_gasscf_ensemble_spec_normalized_weight(spec, i);
            for (size_t j = 0; j < r.value_count; ++j) sum[j] += (long double)weight * r.real_values[j];
        }
        for (size_t j = 0; j < aggregate.value_count; ++j) {
            if (!(fabsl(sum[j] - aggregate.real_values[j]) <= 1e-10L * fmaxl(1.0L, fabsl(sum[j])))) {
                free(sum);
                return AIM_ERR_PRECISION;
            }
        }
        free(sum);
    }
    return AIM_OK;
}
