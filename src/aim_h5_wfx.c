/*
 * aim_h5_wfx.c — aim_h5 v1.0 Structured 14-Group Wavefunction & WFX Codec
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_HAVE_HDF5
#include "aim_wfx_internal.h"

#include <inttypes.h>
#include <limits.h>

static int aim_h5_rdm_u64_to_i64(uint64_t value, int64_t *out)
{
    if (!out || value > (uint64_t)INT64_MAX) return 0;
    *out = (int64_t)value;
    return 1;
}

static int aim_h5_rdm_size_to_i64(size_t value, int64_t *out)
{
    if (!out || value > (size_t)INT64_MAX) return 0;
    *out = (int64_t)value;
    return 1;
}

static int aim_h5_rdm_make_name(char *out, size_t cap, const char *prefix, size_t index)
{
    if (!out || cap == 0u || !prefix) return 0;
    int n = snprintf(out, cap, "%s_%020zu", prefix, index);
    return n >= 0 && (size_t)n < cap;
}

static int aim_h5_rdm_put_text(hid_t group, const char *name, const char *value)
{
    return value == NULL || aim_h5_h5_put_str_scalar(group, name, value);
}

static int aim_h5_rdm_get_count(hid_t group, size_t *count_out)
{
    int64_t value = -1;
    if (!count_out || !aim_h5_h5_get_i64_attr(group, "record_count", &value) || value < 0 ||
        (uint64_t)value > (uint64_t)SIZE_MAX) return 0;
    *count_out = (size_t)value;
    return 1;
}

static int aim_h5_rdm_validate_child_count(hid_t group, size_t expected, size_t optional_children)
{
    if (expected > SIZE_MAX - optional_children) return 0;
    H5G_info_t info;
    if (H5Gget_info(group, &info) < 0 || (uint64_t)info.nlinks > (uint64_t)SIZE_MAX) return 0;
    return (size_t)info.nlinks == expected + optional_children;
}

static int aim_h5_rdm_get_i32_flag(hid_t group, const char *name, int32_t *out)
{
    return aim_h5_h5_get_i32_scalar(group, name, out) && (*out == 0 || *out == 1);
}

static int aim_h5_rdm_get_optional_text(hid_t group, const char *name, char *buffer, size_t cap,
                                        const char **value_out)
{
    if (!buffer || cap == 0u || !value_out) return 0;
    *value_out = NULL;
    if (!aim_h5_h5_link_exists(group, name)) return 1;
    if (!aim_h5_h5_get_str_scalar(group, name, buffer, cap)) return 0;
    *value_out = buffer;
    return 1;
}

static int aim_h5_rdm_read_archive(hid_t g_rdm, aim_rdm_archive **archive_out)
{
    *archive_out = NULL;
    if (!aim_h5_h5_link_exists(g_rdm, "state_catalog") &&
        !aim_h5_h5_link_exists(g_rdm, "tensors") &&
        !aim_h5_h5_link_exists(g_rdm, "basis_roots") &&
        !aim_h5_h5_link_exists(g_rdm, "basis_maps") &&
        !aim_h5_h5_link_exists(g_rdm, "coverage")) return 1;
    int32_t schema = 0;
    if (!aim_h5_h5_get_i32_scalar(g_rdm, "schema_version", &schema) || schema != 1) return 0;

    hid_t gs = aim_h5_h5_group_open_opt(g_rdm, "state_catalog");
    hid_t gt = aim_h5_h5_group_open_opt(g_rdm, "tensors");
    hid_t gr = aim_h5_h5_group_open_opt(g_rdm, "basis_roots");
    hid_t gm = aim_h5_h5_group_open_opt(g_rdm, "basis_maps");
    hid_t gc = aim_h5_h5_group_open_opt(g_rdm, "coverage");
    if (gs < 0 || gt < 0 || gr < 0 || gm < 0 || gc < 0) {
        if (gc >= 0) H5Gclose(gc);
        if (gm >= 0) H5Gclose(gm);
        if (gr >= 0) H5Gclose(gr);
        if (gt >= 0) H5Gclose(gt);
        if (gs >= 0) H5Gclose(gs);
        return 0;
    }
    size_t ns = 0u, nt = 0u, nr = 0u, nm = 0u, nc = 0u;
    int ok = aim_h5_rdm_get_count(gs, &ns) && aim_h5_rdm_get_count(gt, &nt) &&
             aim_h5_rdm_get_count(gr, &nr) && aim_h5_rdm_get_count(gm, &nm) &&
             aim_h5_rdm_get_count(gc, &nc) &&
             aim_h5_rdm_validate_child_count(gs, ns, 0u) &&
             aim_h5_rdm_validate_child_count(gt, nt, 0u) &&
             aim_h5_rdm_validate_child_count(gr, nr, 0u) &&
             aim_h5_rdm_validate_child_count(gm, nm,
                 aim_h5_h5_link_exists(gm, "wfx_orbital_basis_id") ? 1u : 0u) &&
             aim_h5_rdm_validate_child_count(gc, nc, 0u);
    aim_rdm_archive *archive = NULL;
    int32_t create_status = aim_rdm_archive_create(&archive);
    if (!ok || create_status != AIM_OK || ns == 0u) ok = 0;

    for (size_t i = 0u; ok && i < ns; ++i) {
        char name[40];
        if (!aim_h5_rdm_make_name(name, sizeof(name), "state", i)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_open_opt(gs, name);
        aim_rdm_state state;
        memset(&state, 0, sizeof(state));
        state.native_root = -1; state.ensemble_id = -1;
        int32_t has_native = 0, has_ensemble = 0, has_member = 0, member = 0;
        int32_t has_mult = 0, has_projection = 0, has_energy = 0, has_weight = 0;
        char producer[1024], method[1024], symmetry[1024], spin_sector[1024];
        char label[1024], ensemble_label[1024], data_status[1024];
        if (g < 0 || !aim_h5_h5_get_i64_scalar(g, "state_id", &state.state_id) ||
            !aim_h5_rdm_get_i32_flag(g, "has_native_root", &has_native) ||
            !aim_h5_rdm_get_i32_flag(g, "has_ensemble_id", &has_ensemble) ||
            !aim_h5_rdm_get_i32_flag(g, "has_ensemble_member", &has_member) ||
            !aim_h5_rdm_get_i32_flag(g, "has_multiplicity", &has_mult) ||
            !aim_h5_rdm_get_i32_flag(g, "has_spin_projection", &has_projection) ||
            !aim_h5_rdm_get_i32_flag(g, "has_energy", &has_energy) ||
            !aim_h5_rdm_get_i32_flag(g, "has_ensemble_weight", &has_weight) ||
            !aim_h5_rdm_get_i32_flag(g, "solved", &state.solved) ||
            !aim_h5_rdm_get_i32_flag(g, "converged", &state.converged) ||
            !aim_h5_rdm_get_i32_flag(g, "selected", &state.selected)) { ok = 0; }
        if (ok) {
            state.has_native_root = has_native;
            state.has_ensemble_id = has_ensemble;
            state.has_ensemble_member = has_member;
            state.ensemble_member = has_member ? member : 0;
            state.has_multiplicity = has_mult;
            state.has_spin_projection = has_projection;
            state.has_energy = has_energy;
            state.has_ensemble_weight = has_weight;
            if ((has_native && (!aim_h5_h5_link_exists(g, "native_root") ||
                                !aim_h5_h5_get_i64_scalar(g, "native_root", &state.native_root) ||
                                !aim_h5_h5_get_i32_scalar(g, "root_index_base", &state.root_index_base) ||
                                !aim_h5_rdm_get_i32_flag(g, "root_resolved", &state.root_resolved))) ||
                (!has_native && (aim_h5_h5_link_exists(g, "native_root") ||
                                 aim_h5_h5_link_exists(g, "root_index_base") ||
                                 aim_h5_h5_link_exists(g, "root_resolved"))) ||
                (has_ensemble && !aim_h5_h5_get_i64_scalar(g, "ensemble_id", &state.ensemble_id)) ||
                (!has_ensemble && aim_h5_h5_link_exists(g, "ensemble_id")) ||
                (has_mult && !aim_h5_h5_get_i32_scalar(g, "multiplicity", &state.multiplicity)) ||
                (!has_mult && aim_h5_h5_link_exists(g, "multiplicity")) ||
                (has_projection && !aim_h5_h5_get_f64_scalar(g, "spin_projection", &state.spin_projection)) ||
                (!has_projection && aim_h5_h5_link_exists(g, "spin_projection")) ||
                (has_energy && !aim_h5_h5_get_f64_scalar(g, "energy_hartree", &state.energy)) ||
                (!has_energy && aim_h5_h5_link_exists(g, "energy_hartree")) ||
                (has_weight && !aim_h5_h5_get_f64_scalar(g, "ensemble_weight", &state.ensemble_weight)) ||
                (!has_weight && aim_h5_h5_link_exists(g, "ensemble_weight")) ||
                (has_member && !aim_h5_rdm_get_i32_flag(g, "ensemble_member", &member)) ||
                (!has_member && aim_h5_h5_link_exists(g, "ensemble_member"))) ok = 0;
            if (ok && has_member) state.ensemble_member = member;
        }
        if (ok) ok = aim_h5_rdm_get_optional_text(g, "producer", producer, sizeof(producer), &state.producer) &&
            aim_h5_rdm_get_optional_text(g, "method", method, sizeof(method), &state.method) &&
            aim_h5_rdm_get_optional_text(g, "symmetry", symmetry, sizeof(symmetry), &state.symmetry) &&
            aim_h5_rdm_get_optional_text(g, "spin_sector", spin_sector, sizeof(spin_sector), &state.spin_sector) &&
            aim_h5_rdm_get_optional_text(g, "label", label, sizeof(label), &state.label) &&
            aim_h5_rdm_get_optional_text(g, "ensemble_label", ensemble_label, sizeof(ensemble_label), &state.ensemble_label) &&
            aim_h5_rdm_get_optional_text(g, "data_status", data_status, sizeof(data_status), &state.data_status);
        if (ok) {
            int32_t add = aim_rdm_archive_add_state(archive, &state);
            if (add != AIM_OK) ok = 0;
        }
        if (g >= 0) H5Gclose(g);
    }

    for (size_t i = 0u; ok && i < nr; ++i) {
        char name[40], id[1024];
        int64_t functions = -1;
        if (!aim_h5_rdm_make_name(name, sizeof(name), "root", i)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_open_opt(gr, name);
        aim_rdm_basis_root root;
        if (g < 0 || !aim_h5_h5_get_str_scalar(g, "basis_id", id, sizeof(id)) ||
            !aim_h5_h5_get_i64_scalar(g, "n_functions", &functions) || functions <= 0) ok = 0;
        if (ok) {
            root.basis_id = id; root.n_functions = (uint64_t)functions;
            if (aim_rdm_archive_add_basis_root(archive, &root) != AIM_OK) ok = 0;
        }
        if (g >= 0) H5Gclose(g);
    }

    for (size_t i = 0u; ok && i < nm; ++i) {
        char name[40], basis_id[1024], parent_id[1024];
        int64_t state_id = 0, np = 0, nf = 0;
        int32_t has_imag = 0, has_active = 0;
        if (!aim_h5_rdm_make_name(name, sizeof(name), "map", i)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_open_opt(gm, name);
        aim_rdm_basis_map map;
        memset(&map, 0, sizeof(map));
        double *re = NULL, *im = NULL;
        int64_t *active_i64 = NULL;
        uint64_t *active = NULL;
        size_t nre = 0u, nim = 0u, nactive = 0u;
        if (g < 0 || !aim_h5_h5_get_str_scalar(g, "basis_id", basis_id, sizeof(basis_id)) ||
            !aim_h5_h5_get_str_scalar(g, "parent_basis_id", parent_id, sizeof(parent_id)) ||
            !aim_h5_h5_get_i64_scalar(g, "state_id", &state_id) || state_id < -1 ||
            !aim_h5_h5_get_i64_scalar(g, "n_parent_functions", &np) || np <= 0 ||
            !aim_h5_h5_get_i64_scalar(g, "n_functions", &nf) || nf <= 0 ||
            !aim_h5_rdm_get_i32_flag(g, "has_imag", &has_imag) ||
            !aim_h5_rdm_get_i32_flag(g, "has_active_to_parent", &has_active)) ok = 0;
        size_t nvalues = 0u;
        if (ok && ((uint64_t)np > (uint64_t)SIZE_MAX || (uint64_t)nf > (uint64_t)SIZE_MAX ||
                   (size_t)np > SIZE_MAX / (size_t)nf)) ok = 0;
        if (ok) nvalues = (size_t)np * (size_t)nf;
        int rank = 0; hsize_t dims[8] = {0};
        if (ok) {
            re = aim_h5_h5_read_f64_all(g, "coefficients_real", &rank, dims, &nre);
            if (!re || rank != 2 || dims[0] != (hsize_t)np || dims[1] != (hsize_t)nf || nre != nvalues) ok = 0;
        }
        if (ok && has_imag) {
            im = aim_h5_h5_read_f64_all(g, "coefficients_imag", &rank, dims, &nim);
            if (!im || rank != 2 || dims[0] != (hsize_t)np || dims[1] != (hsize_t)nf || nim != nvalues) ok = 0;
        } else if (ok && aim_h5_h5_link_exists(g, "coefficients_imag")) ok = 0;
        if (ok && has_active) {
            active_i64 = aim_h5_h5_read_i64_all(g, "active_to_parent", &rank, dims, &nactive);
            if (!active_i64 || rank != 1 || dims[0] != (hsize_t)nf || nactive != (size_t)nf ||
                nactive > SIZE_MAX / sizeof(uint64_t)) ok = 0;
            if (ok) {
                active = (uint64_t *)malloc(nactive * sizeof(uint64_t));
                if (!active) ok = 0;
                else for (size_t j = 0u; j < nactive; ++j) {
                    if (active_i64[j] < 0) { ok = 0; break; }
                    active[j] = (uint64_t)active_i64[j];
                }
            }
        } else if (ok && aim_h5_h5_link_exists(g, "active_to_parent")) ok = 0;
        if (ok) {
            map.basis_id = basis_id; map.parent_basis_id = parent_id; map.state_id = state_id;
            map.n_parent_functions = (uint64_t)np; map.n_functions = (uint64_t)nf;
            map.coefficients_real = re; map.coefficients_imag = im; map.active_to_parent = active;
            if (aim_rdm_archive_add_basis_map(archive, &map) != AIM_OK) ok = 0;
        }
        free(re); free(im); free(active_i64); free(active);
        if (g >= 0) H5Gclose(g);
    }
    if (ok && aim_h5_h5_link_exists(gm, "wfx_orbital_basis_id")) {
        char basis_id[1024];
        if (!aim_h5_h5_get_str_scalar(gm, "wfx_orbital_basis_id", basis_id, sizeof(basis_id)) ||
            aim_rdm_archive_set_wfx_orbital_basis_id(archive, basis_id) != AIM_OK) ok = 0;
    }

    for (size_t i = 0u; ok && i < nt; ++i) {
        char name[40], density[1024], normalization[1024], scope[1024], representation[1024];
        char index_convention[1024], source_convention[1024], metric[1024], label[1024];
        int64_t record_id = -1, bra = -1, ket = -1, rank_i64 = -1;
        int64_t naxes_i64 = -1, nvalues_i64 = -1;
        int32_t has_perm = 0, has_imag = 0, has_trace = 0, has_expected = 0, verified = 0;
        if (!aim_h5_rdm_make_name(name, sizeof(name), "record", i)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_open_opt(gt, name);
        aim_rdm_record record;
        memset(&record, 0, sizeof(record));
        if (g < 0 || !aim_h5_h5_get_i64_scalar(g, "record_id", &record_id) ||
            !aim_h5_h5_get_i64_scalar(g, "bra_state_id", &bra) ||
            !aim_h5_h5_get_i64_scalar(g, "ket_state_id", &ket) ||
            !aim_h5_h5_get_i64_scalar(g, "rank", &rank_i64) || rank_i64 < 0 ||
            !aim_h5_h5_get_i64_scalar(g, "n_axes", &naxes_i64) || naxes_i64 < 0 ||
            !aim_h5_h5_get_i64_scalar(g, "value_count", &nvalues_i64) || nvalues_i64 <= 0 ||
            !aim_h5_h5_get_str_scalar(g, "density_kind", density, sizeof(density)) ||
            !aim_h5_h5_get_str_scalar(g, "normalization", normalization, sizeof(normalization)) ||
            !aim_h5_h5_get_str_scalar(g, "basis_scope", scope, sizeof(scope)) ||
            !aim_h5_h5_get_str_scalar(g, "representation", representation, sizeof(representation)) ||
            !aim_h5_h5_get_str_scalar(g, "index_convention", index_convention, sizeof(index_convention)) ||
            !aim_h5_h5_get_str_scalar(g, "metric_convention", metric, sizeof(metric)) ||
            !aim_h5_rdm_get_i32_flag(g, "has_source_axis_permutation", &has_perm) ||
            !aim_h5_rdm_get_i32_flag(g, "has_imag", &has_imag) ||
            !aim_h5_rdm_get_i32_flag(g, "has_trace", &has_trace) ||
            !aim_h5_rdm_get_i32_flag(g, "has_expected_trace", &has_expected) ||
            !aim_h5_rdm_get_i32_flag(g, "trace_verified", &verified) ||
            !aim_h5_h5_get_f64_scalar(g, "trace_tolerance", &record.trace_tolerance) ||
            !aim_h5_h5_get_f64_scalar(g, "trace_real", &record.trace_real) ||
            !aim_h5_h5_get_f64_scalar(g, "trace_imag", &record.trace_imag) ||
            !aim_h5_h5_get_f64_scalar(g, "expected_trace_real", &record.expected_trace_real) ||
            !aim_h5_h5_get_f64_scalar(g, "expected_trace_imag", &record.expected_trace_imag) ||
            !aim_h5_rdm_get_optional_text(g, "source_index_convention", source_convention,
                                          sizeof(source_convention), &record.source_index_convention) ||
            !aim_h5_rdm_get_optional_text(g, "label", label, sizeof(label), &record.label)) ok = 0;
        size_t naxes = 0u;
        if (ok && ((uint64_t)naxes_i64 > (uint64_t)SIZE_MAX ||
                   (uint64_t)rank_i64 > (uint64_t)(SIZE_MAX / 2u) ||
                   (uint64_t)nvalues_i64 > (uint64_t)SIZE_MAX)) ok = 0;
        if (ok) naxes = (size_t)naxes_i64;
        if (ok && naxes != (size_t)rank_i64 * 2u) ok = 0;
        const char **species = NULL, **basis = NULL, **spin = NULL;
        char *species_buf = NULL, *basis_buf = NULL, *spin_buf = NULL;
        uint64_t *dimensions = NULL, *permutation = NULL;
        int64_t *dims_i64 = NULL, *perm_i64 = NULL;
        double *real_values = NULL, *imag_values = NULL;
        size_t ndims = 0u, nperm = 0u, nreal = 0u, nimag = 0u;
        int rr = 0; hsize_t rdims[8] = {0};
        if (ok && naxes > 0u) {
            if (naxes > SIZE_MAX / sizeof(char *) || naxes > SIZE_MAX / 1024u || naxes > SIZE_MAX / sizeof(uint64_t)) ok = 0;
            if (ok) {
                species = (const char **)calloc(naxes, sizeof(*species));
                basis = (const char **)calloc(naxes, sizeof(*basis));
                spin = (const char **)calloc(naxes, sizeof(*spin));
                species_buf = (char *)calloc(naxes, 1024u);
                basis_buf = (char *)calloc(naxes, 1024u);
                spin_buf = (char *)calloc(naxes, 1024u);
                dims_i64 = aim_h5_h5_read_i64_all(g, "dimensions", &rr, rdims, &ndims);
                if (!species || !basis || !spin || !species_buf || !basis_buf || !spin_buf ||
                    !dims_i64 || rr != 1 || rdims[0] != (hsize_t)naxes || ndims != naxes) ok = 0;
            }
            if (ok) {
                dimensions = (uint64_t *)malloc(naxes * sizeof(uint64_t));
                if (!dimensions) ok = 0;
            }
            for (size_t axis = 0u; ok && axis < naxes; ++axis) {
                if (dims_i64[axis] <= 0) { ok = 0; break; }
                dimensions[axis] = (uint64_t)dims_i64[axis];
                char aname[40];
                if (!aim_h5_rdm_make_name(aname, sizeof(aname), "axis", axis)) { ok = 0; break; }
                hid_t ga = aim_h5_h5_group_open_opt(g, aname);
                int32_t axis_ord = -1;
                int64_t attr_dim = -1;
                char *sp = species_buf + axis * 1024u, *ba = basis_buf + axis * 1024u, *sc = spin_buf + axis * 1024u;
                if (ga < 0 || axis > (size_t)INT32_MAX ||
                    !aim_h5_h5_get_i32_scalar(ga, "axis_ordinal", &axis_ord) || axis_ord != (int32_t)axis ||
                    !aim_h5_h5_get_i64_scalar(ga, "dimension", &attr_dim) || attr_dim != dims_i64[axis] ||
                    !aim_h5_h5_get_str_scalar(ga, "species", sp, 1024u) ||
                    !aim_h5_h5_get_str_scalar(ga, "basis_id", ba, 1024u)) ok = 0;
                if (ok) {
                    species[axis] = sp; basis[axis] = ba;
                    if (aim_h5_h5_link_exists(ga, "spin_component")) {
                        if (!aim_h5_h5_get_str_scalar(ga, "spin_component", sc, 1024u)) ok = 0;
                        else spin[axis] = sc;
                    }
                }
                if (ga >= 0) H5Gclose(ga);
            }
            if (ok && has_perm) {
                perm_i64 = aim_h5_h5_read_i64_all(g, "source_axis_permutation", &rr, rdims, &nperm);
                if (!perm_i64 || rr != 1 || rdims[0] != (hsize_t)naxes || nperm != naxes) ok = 0;
                if (ok) {
                    permutation = (uint64_t *)malloc(naxes * sizeof(uint64_t));
                    if (!permutation) ok = 0;
                    else for (size_t axis = 0u; axis < naxes; ++axis) {
                        if (perm_i64[axis] < 0) { ok = 0; break; }
                        permutation[axis] = (uint64_t)perm_i64[axis];
                    }
                }
            } else if (ok && aim_h5_h5_link_exists(g, "source_axis_permutation")) ok = 0;
        } else if (ok && (aim_h5_h5_link_exists(g, "dimensions") ||
                          aim_h5_h5_link_exists(g, "source_axis_permutation"))) ok = 0;
        size_t value_count = ok ? (size_t)nvalues_i64 : 0u;
        if (ok) {
            real_values = aim_h5_h5_read_f64_all(g, "real_values", &rr, rdims, &nreal);
            if (!real_values || rr != 1 || rdims[0] != (hsize_t)value_count || nreal != value_count) ok = 0;
        }
        if (ok && has_imag) {
            imag_values = aim_h5_h5_read_f64_all(g, "imag_values", &rr, rdims, &nimag);
            if (!imag_values || rr != 1 || rdims[0] != (hsize_t)value_count || nimag != value_count) ok = 0;
        } else if (ok && aim_h5_h5_link_exists(g, "imag_values")) ok = 0;
        if (ok) {
            record.record_id = record_id; record.bra_state_id = bra; record.ket_state_id = ket;
            record.rank = (uint64_t)rank_i64; record.n_axes = naxes;
            record.species_by_axis = species; record.basis_by_axis = basis; record.spin_component_by_axis = spin;
            record.dimensions = dimensions; record.value_count = value_count;
            record.real_values = real_values; record.imag_values = imag_values;
            record.density_kind = density; record.normalization = normalization; record.basis_scope = scope;
            record.representation = representation; record.index_convention = index_convention;
            record.source_axis_permutation = permutation; record.metric_convention = metric;
            record.has_trace = has_trace; record.has_expected_trace = has_expected; record.trace_verified = verified;
            int32_t add = aim_rdm_archive_add_record(archive, &record);
            if (add != AIM_OK) ok = 0;
        }
        free((void *)species); free((void *)basis); free((void *)spin);
        free(species_buf); free(basis_buf); free(spin_buf); free(dimensions); free(dims_i64); free(perm_i64);
        free(permutation); free(real_values); free(imag_values);
        if (g >= 0) H5Gclose(g);
    }

    for (size_t i = 0u; ok && i < ns; ++i) {
        char name[40];
        if (!aim_h5_rdm_make_name(name, sizeof(name), "state", i)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_open_opt(gs, name);
        hid_t glinks = g >= 0 ? aim_h5_h5_group_open_opt(g, "links") : -1;
        size_t declared_size = 0u;
        if (g < 0 || glinks < 0 || !aim_h5_rdm_get_count(glinks, &declared_size) ||
            !aim_h5_rdm_validate_child_count(glinks, declared_size, 0u)) ok = 0;
        int64_t declared = ok ? (int64_t)declared_size : 0;
        if (g < 0 || glinks < 0 || declared < 0 ||
            (uint64_t)declared > (uint64_t)SIZE_MAX) ok = 0;
        for (size_t j = 0u; ok && j < (size_t)declared; ++j) {
            char lname[40], kind[1024], storage[1024];
            int64_t state_id = -1, record_id = -2, rank = -1;
            int32_t ordinal = 0;
            if (!aim_h5_rdm_make_name(lname, sizeof(lname), "link", j)) { ok = 0; break; }
            hid_t gl = aim_h5_h5_group_open_opt(glinks, lname);
            aim_rdm_wfx_link link;
            if (gl < 0 || !aim_h5_h5_get_i64_scalar(gl, "state_id", &state_id) ||
                !aim_h5_h5_get_i64_scalar(gl, "record_id", &record_id) ||
                !aim_h5_h5_get_i64_scalar(gl, "rank", &rank) || rank <= 0 ||
                !aim_h5_h5_get_i32_scalar(gl, "wfx_ordinal", &ordinal) ||
                !aim_h5_h5_get_str_scalar(gl, "density_kind", kind, sizeof(kind)) ||
                !aim_h5_h5_get_str_scalar(gl, "storage", storage, sizeof(storage))) ok = 0;
            if (ok) {
                link.state_id = state_id; link.record_id = record_id; link.rank = (uint64_t)rank;
                link.wfx_ordinal = ordinal; link.density_kind = kind; link.storage = storage;
                if (aim_rdm_archive_add_wfx_link(archive, &link) != AIM_OK) ok = 0;
            }
            if (gl >= 0) H5Gclose(gl);
        }
        if (glinks >= 0) H5Gclose(glinks);
        if (g >= 0) H5Gclose(g);
    }

    for (size_t i = 0u; ok && i < nc; ++i) {
        char name[40], kind[1024], status[1024], reason[1024];
        int64_t state_id = -1, rank = -1, nlegs = -1;
        if (!aim_h5_rdm_make_name(name, sizeof(name), "coverage", i)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_open_opt(gc, name);
        if (g < 0 || !aim_h5_h5_get_i64_scalar(g, "state_id", &state_id) ||
            !aim_h5_h5_get_i64_scalar(g, "rank", &rank) || rank <= 0 ||
            !aim_h5_h5_get_i64_scalar(g, "species_count", &nlegs) || nlegs != rank ||
            (uint64_t)nlegs > (uint64_t)SIZE_MAX ||
            !aim_h5_h5_get_str_scalar(g, "density_kind", kind, sizeof(kind)) ||
            !aim_h5_h5_get_str_scalar(g, "status", status, sizeof(status))) ok = 0;
        char **legs_text = NULL;
        const char **legs = NULL;
        if (ok && (size_t)nlegs > SIZE_MAX / sizeof(char *)) ok = 0;
        if (ok && (size_t)nlegs > SIZE_MAX / 1024u) ok = 0;
        if (ok) {
            legs_text = (char **)calloc((size_t)nlegs, sizeof(*legs_text));
            legs = (const char **)calloc((size_t)nlegs, sizeof(*legs));
            if (!legs_text || !legs) ok = 0;
        }
        for (size_t leg = 0u; ok && leg < (size_t)nlegs; ++leg) {
            char lname[40];
            if (!aim_h5_rdm_make_name(lname, sizeof(lname), "species_leg", leg)) { ok = 0; break; }
            hid_t gl = aim_h5_h5_group_open_opt(g, lname);
            int32_t leg_ord = -1;
            legs_text[leg] = (char *)malloc(1024u);
            if (gl < 0 || !legs_text[leg] || leg > (size_t)INT32_MAX ||
                !aim_h5_h5_get_i32_scalar(gl, "leg_ordinal", &leg_ord) ||
                leg_ord != (int32_t)leg || !aim_h5_h5_get_str_scalar(gl, "species", legs_text[leg], 1024u)) ok = 0;
            else legs[leg] = legs_text[leg];
            if (gl >= 0) H5Gclose(gl);
        }
        const char *reason_ptr = NULL;
        if (ok && !aim_h5_rdm_get_optional_text(g, "reason", reason, sizeof(reason), &reason_ptr)) ok = 0;
        if (ok) {
            aim_rdm_coverage coverage;
            coverage.state_id = state_id; coverage.rank = (uint64_t)rank;
            coverage.species_count = (size_t)nlegs; coverage.species_by_leg = legs;
            coverage.density_kind = kind; coverage.status = status; coverage.reason = reason_ptr;
            if (aim_rdm_archive_add_coverage(archive, &coverage) != AIM_OK) ok = 0;
        }
        if (legs_text) for (size_t leg = 0u; leg < (size_t)nlegs; ++leg) free(legs_text[leg]);
        free(legs_text); free((void *)legs);
        if (g >= 0) H5Gclose(g);
    }

    H5Gclose(gc); H5Gclose(gm); H5Gclose(gr); H5Gclose(gt); H5Gclose(gs);
    if (!ok) {
        aim_rdm_archive_destroy(archive);
        return 0;
    }
    *archive_out = archive;
    return 1;
}

static void aim_h5_rdm_emit_text(aim_h5_sbuf *sb, const char *tag, const char *value)
{
    if (!value) return;
    aim_h5_sbuf_printf(sb, "<%s>\n ", tag);
    for (const unsigned char *p = (const unsigned char *)value; *p; ++p) {
        switch (*p) {
            case '&': aim_h5_sbuf_printf(sb, "&amp;"); break;
            case '<': aim_h5_sbuf_printf(sb, "&lt;"); break;
            case '>': aim_h5_sbuf_printf(sb, "&gt;"); break;
            case '"': aim_h5_sbuf_printf(sb, "&quot;"); break;
            case '\'': aim_h5_sbuf_printf(sb, "&apos;"); break;
            default: aim_h5_sbuf_printf(sb, "%c", (int)*p); break;
        }
    }
    aim_h5_sbuf_printf(sb, "\n</%s>\n", tag);
}

static void aim_h5_rdm_emit_real_values(aim_h5_sbuf *sb, const char *tag,
                                        size_t count, const double *values)
{
    aim_h5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0u; i < count; ++i)
        aim_h5_sbuf_printf(sb, " %.17e%s", values[i], (i % 4u == 3u || i + 1u == count) ? "\n" : "");
    aim_h5_sbuf_printf(sb, "</%s>\n", tag);
}

static void aim_h5_rdm_emit_u64_values(aim_h5_sbuf *sb, const char *tag,
                                       size_t count, const uint64_t *values)
{
    aim_h5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0u; i < count; ++i)
        aim_h5_sbuf_printf(sb, " %" PRIu64 "%s", values[i], (i % 8u == 7u || i + 1u == count) ? "\n" : "");
    aim_h5_sbuf_printf(sb, "</%s>\n", tag);
}

static int aim_h5_rdm_binding_matches_orbitals(const aim_rdm_archive *archive, hid_t g_orb,
                                              int32_t n_prim, const char **basis_id_out)
{
    *basis_id_out = NULL;
    const char *basis_id = NULL;
    if (aim_rdm_archive_get_wfx_orbital_basis_id(archive, &basis_id) != AIM_OK || !basis_id || n_prim <= 0)
        return 1;
    int32_t n_ext = 0;
    size_t n_coeff = 0u;
    double *coeff = NULL;
    if (g_orb < 0 || !aim_h5_h5_get_i32_scalar(g_orb, "extended_mo_count", &n_ext) || n_ext <= 0 ||
        !aim_h5_h5_link_exists(g_orb, "extended_prim_coeffs_re")) return 1;
    coeff = aim_h5_h5_read_f64_all(g_orb, "extended_prim_coeffs_re", NULL, NULL, &n_coeff);
    if (!coeff || n_coeff != (size_t)n_ext * (size_t)n_prim) { free(coeff); return 1; }
    int matches = 0;
    for (size_t i = 0u; i < aim_rdm_archive_basis_map_count(archive); ++i) {
        aim_rdm_basis_map map;
        if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK || strcmp(map.basis_id, basis_id) != 0) continue;
        if (map.n_parent_functions != (uint64_t)n_prim || map.n_functions != (uint64_t)n_ext ||
            map.n_parent_functions > (uint64_t)(SIZE_MAX / (size_t)map.n_functions)) break;
        size_t matrix_count = (size_t)map.n_parent_functions * (size_t)map.n_functions;
        int same = 1;
        for (int32_t mo = 0; same && mo < n_ext; ++mo) {
            for (int32_t prim = 0; prim < n_prim; ++prim) {
                size_t map_i = (size_t)prim * (size_t)n_ext + (size_t)mo;
                size_t wfx_i = (size_t)mo * (size_t)n_prim + (size_t)prim;
                if (map_i >= matrix_count || map.coefficients_real[map_i] != coeff[wfx_i] ||
                    (map.coefficients_imag && map.coefficients_imag[map_i] != 0.0)) { same = 0; break; }
            }
        }
        if (same) { matches = 1; *basis_id_out = basis_id; }
        break;
    }
    free(coeff);
    return matches;
}

static int aim_h5_rdm_emit_archive(aim_h5_sbuf *sb, hid_t g_rdm, hid_t g_orb, int32_t n_prim)
{
    aim_rdm_archive *archive = NULL;
    const char *orbital_basis_id = NULL;
    int ok = aim_h5_rdm_read_archive(g_rdm, &archive);
    if (!ok || !archive) { aim_rdm_archive_destroy(archive); return ok; }

    int bound = aim_h5_rdm_binding_matches_orbitals(archive, g_orb, n_prim, &orbital_basis_id);
    if (!bound && aim_rdm_archive_get_wfx_orbital_basis_id(archive, &orbital_basis_id) != AIM_OK)
        orbital_basis_id = NULL;
    if (bound) aim_h5_rdm_emit_text(sb, "AIM RDM WFX Orbital Basis ID", orbital_basis_id);

    if (aim_rdm_archive_state_count(archive) > 0u) {
        aim_h5_sbuf_printf(sb, "<AIM RDM State Catalog>\n");
        for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
            aim_rdm_state state;
            if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) { ok = 0; break; }
            aim_h5_sbuf_printf(sb, "<AIM State Identity Record>\n<AIM State ID>\n %" PRId64 "\n</AIM State ID>\n", state.state_id);
            aim_h5_rdm_emit_text(sb, "AIM Producer", state.producer);
            aim_h5_rdm_emit_text(sb, "AIM Method", state.method);
            aim_h5_sbuf_printf(sb, "<AIM Has Native Root>\n %d\n</AIM Has Native Root>\n", state.has_native_root);
            if (state.has_native_root) {
                aim_h5_sbuf_printf(sb, "<AIM Native Root>\n %" PRId64 "\n</AIM Native Root>\n", state.native_root);
                aim_h5_sbuf_printf(sb, "<AIM Native Root Index Base>\n %d\n</AIM Native Root Index Base>\n", state.root_index_base);
                aim_h5_sbuf_printf(sb, "<AIM Native Root Resolved>\n %d\n</AIM Native Root Resolved>\n", state.root_resolved);
            }
            aim_h5_rdm_emit_text(sb, "AIM State Symmetry", state.symmetry);
            aim_h5_rdm_emit_text(sb, "AIM State Spin Sector", state.spin_sector);
            aim_h5_sbuf_printf(sb, "<AIM Has State Multiplicity>\n %d\n</AIM Has State Multiplicity>\n", state.has_multiplicity);
            if (state.has_multiplicity)
                aim_h5_sbuf_printf(sb, "<AIM State Multiplicity>\n %d\n</AIM State Multiplicity>\n", state.multiplicity);
            aim_h5_sbuf_printf(sb, "<AIM Has State Spin Projection>\n %d\n</AIM Has State Spin Projection>\n", state.has_spin_projection);
            if (state.has_spin_projection)
                aim_h5_sbuf_printf(sb, "<AIM State Spin Projection>\n %.17e\n</AIM State Spin Projection>\n", state.spin_projection);
            aim_h5_rdm_emit_text(sb, "AIM State Label", state.label);
            aim_h5_sbuf_printf(sb, "<AIM Has State Energy>\n %d\n</AIM Has State Energy>\n", state.has_energy);
            if (state.has_energy)
                aim_h5_sbuf_printf(sb, "<AIM State Energy Hartree>\n %.17e\n</AIM State Energy Hartree>\n", state.energy);
            aim_h5_sbuf_printf(sb, "<AIM Has Ensemble ID>\n %d\n</AIM Has Ensemble ID>\n", state.has_ensemble_id);
            if (state.has_ensemble_id)
                aim_h5_sbuf_printf(sb, "<AIM Ensemble ID>\n %" PRId64 "\n</AIM Ensemble ID>\n", state.ensemble_id);
            aim_h5_rdm_emit_text(sb, "AIM Ensemble Label", state.ensemble_label);
            aim_h5_sbuf_printf(sb, "<AIM Has Ensemble Member>\n %d\n</AIM Has Ensemble Member>\n", state.has_ensemble_member);
            if (state.has_ensemble_member)
                aim_h5_sbuf_printf(sb, "<AIM Ensemble Member>\n %d\n</AIM Ensemble Member>\n", state.ensemble_member);
            aim_h5_sbuf_printf(sb, "<AIM Has Ensemble Weight>\n %d\n</AIM Has Ensemble Weight>\n", state.has_ensemble_weight);
            if (state.has_ensemble_weight)
                aim_h5_sbuf_printf(sb, "<AIM Ensemble Weight>\n %.17e\n</AIM Ensemble Weight>\n", state.ensemble_weight);
            aim_h5_sbuf_printf(sb, "<AIM State Solved>\n %d\n</AIM State Solved>\n", state.solved);
            aim_h5_sbuf_printf(sb, "<AIM State Converged>\n %d\n</AIM State Converged>\n", state.converged);
            aim_h5_sbuf_printf(sb, "<AIM State Selected>\n %d\n</AIM State Selected>\n", state.selected);
            aim_h5_rdm_emit_text(sb, "AIM State Data Status", state.data_status);
            for (size_t j = 0u; j < aim_rdm_archive_wfx_link_count(archive); ++j) {
                aim_rdm_wfx_link link;
                if (aim_rdm_archive_wfx_link_info(archive, j, &link) != AIM_OK) { ok = 0; break; }
                if (link.state_id != state.state_id) continue;
                aim_h5_sbuf_printf(sb, "<AIM RDM Block Link>\n<AIM RDM Record ID>\n %" PRId64 "\n</AIM RDM Record ID>\n", link.record_id);
                aim_h5_sbuf_printf(sb, "<AIM RDM Rank>\n %" PRIu64 "\n</AIM RDM Rank>\n", link.rank);
                aim_h5_rdm_emit_text(sb, "AIM Density Kind", link.density_kind);
                aim_h5_sbuf_printf(sb, "<AIM WFX State Ordinal>\n %d\n</AIM WFX State Ordinal>\n", link.wfx_ordinal);
                aim_h5_rdm_emit_text(sb, "AIM RDM Storage", link.storage);
                aim_h5_sbuf_printf(sb, "</AIM RDM Block Link>\n");
            }
            aim_h5_sbuf_printf(sb, "</AIM State Identity Record>\n");
        }
        aim_h5_sbuf_printf(sb, "</AIM RDM State Catalog>\n");
    }

    if (ok && (aim_rdm_archive_basis_root_count(archive) || aim_rdm_archive_basis_map_count(archive))) {
        aim_h5_sbuf_printf(sb, "<AIM RDM Basis Maps>\n");
        for (size_t i = 0u; i < aim_rdm_archive_basis_root_count(archive); ++i) {
            aim_rdm_basis_root root;
            if (aim_rdm_archive_basis_root_info(archive, i, &root) != AIM_OK) { ok = 0; break; }
            aim_h5_sbuf_printf(sb, "<AIM RDM Basis Root>\n");
            aim_h5_rdm_emit_text(sb, "AIM RDM Basis ID", root.basis_id);
            aim_h5_sbuf_printf(sb, "<AIM RDM Basis Function Count>\n %" PRIu64 "\n</AIM RDM Basis Function Count>\n", root.n_functions);
            aim_h5_sbuf_printf(sb, "</AIM RDM Basis Root>\n");
        }
        for (size_t i = 0u; ok && i < aim_rdm_archive_basis_map_count(archive); ++i) {
            aim_rdm_basis_map map;
            if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK) { ok = 0; break; }
            size_t nvalues = (size_t)map.n_parent_functions * (size_t)map.n_functions;
            aim_h5_sbuf_printf(sb, "<AIM RDM Basis Map>\n");
            aim_h5_rdm_emit_text(sb, "AIM RDM Basis ID", map.basis_id);
            aim_h5_rdm_emit_text(sb, "AIM RDM Parent Basis ID", map.parent_basis_id);
            aim_h5_sbuf_printf(sb, "<AIM State ID>\n %" PRId64 "\n</AIM State ID>\n", map.state_id);
            aim_h5_sbuf_printf(sb, "<AIM RDM Parent Function Count>\n %" PRIu64 "\n</AIM RDM Parent Function Count>\n", map.n_parent_functions);
            aim_h5_sbuf_printf(sb, "<AIM RDM Function Count>\n %" PRIu64 "\n</AIM RDM Function Count>\n", map.n_functions);
            aim_h5_rdm_emit_real_values(sb, "AIM RDM Coefficients Real", nvalues, map.coefficients_real);
            if (map.coefficients_imag) aim_h5_rdm_emit_real_values(sb, "AIM RDM Coefficients Imag", nvalues, map.coefficients_imag);
            if (map.active_to_parent) aim_h5_rdm_emit_u64_values(sb, "AIM Active-to-Parent Map", (size_t)map.n_functions, map.active_to_parent);
            aim_h5_sbuf_printf(sb, "</AIM RDM Basis Map>\n");
        }
        aim_h5_sbuf_printf(sb, "</AIM RDM Basis Maps>\n");
    }

    if (ok && aim_rdm_archive_record_count(archive)) {
        aim_h5_sbuf_printf(sb, "<AIM RDM Tensor Blocks>\n");
        for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
            aim_rdm_record record;
            if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) { ok = 0; break; }
            aim_h5_sbuf_printf(sb, "<AIM RDM Tensor Block>\n");
            aim_h5_sbuf_printf(sb, "<AIM RDM Record ID>\n %" PRId64 "\n</AIM RDM Record ID>\n", record.record_id);
            aim_h5_sbuf_printf(sb, "<AIM Bra State ID>\n %" PRId64 "\n</AIM Bra State ID>\n", record.bra_state_id);
            aim_h5_sbuf_printf(sb, "<AIM Ket State ID>\n %" PRId64 "\n</AIM Ket State ID>\n", record.ket_state_id);
            aim_h5_sbuf_printf(sb, "<AIM RDM Rank>\n %" PRIu64 "\n</AIM RDM Rank>\n", record.rank);
            int any_spin = 0;
            for (size_t a = 0u; a < record.n_axes; ++a) if (record.spin_component_by_axis[a]) any_spin = 1;
            for (size_t a = 0u; a < record.n_axes; ++a) {
                aim_h5_rdm_emit_text(sb, "AIM RDM Species Axis", record.species_by_axis[a]);
                aim_h5_rdm_emit_text(sb, "AIM RDM Basis Axis", record.basis_by_axis[a]);
                if (any_spin) aim_h5_rdm_emit_text(sb, "AIM RDM Spin Component Axis",
                                                    record.spin_component_by_axis[a] ? record.spin_component_by_axis[a] : "");
                aim_h5_sbuf_printf(sb, "<AIM RDM Axis Dimension>\n %" PRIu64 "\n</AIM RDM Axis Dimension>\n", record.dimensions[a]);
            }
            aim_h5_rdm_emit_text(sb, "AIM RDM Density Kind", record.density_kind);
            aim_h5_rdm_emit_text(sb, "AIM RDM Normalization", record.normalization);
            aim_h5_rdm_emit_text(sb, "AIM RDM Basis Scope", record.basis_scope);
            aim_h5_rdm_emit_text(sb, "AIM RDM Representation", record.representation);
            aim_h5_rdm_emit_text(sb, "AIM RDM Index Convention", record.index_convention);
            aim_h5_rdm_emit_text(sb, "AIM RDM Source Index Convention", record.source_index_convention);
            if (record.source_axis_permutation)
                aim_h5_rdm_emit_u64_values(sb, "AIM RDM Source Axis Permutation", record.n_axes, record.source_axis_permutation);
            aim_h5_rdm_emit_text(sb, "AIM RDM Metric Convention", record.metric_convention);
            aim_h5_rdm_emit_text(sb, "AIM RDM Label", record.label);
            aim_h5_sbuf_printf(sb, "<AIM RDM Has Trace>\n %d\n</AIM RDM Has Trace>\n", record.has_trace);
            if (record.has_trace) {
                double tr[2] = {record.trace_real, record.trace_imag};
                aim_h5_rdm_emit_real_values(sb, "AIM RDM Trace", 2u, tr);
            }
            aim_h5_sbuf_printf(sb, "<AIM RDM Has Expected Trace>\n %d\n</AIM RDM Has Expected Trace>\n", record.has_expected_trace);
            if (record.has_expected_trace) {
                double tr[2] = {record.expected_trace_real, record.expected_trace_imag};
                aim_h5_rdm_emit_real_values(sb, "AIM RDM Expected Trace", 2u, tr);
            }
            aim_h5_sbuf_printf(sb, "<AIM RDM Trace Tolerance>\n %.17e\n</AIM RDM Trace Tolerance>\n", record.trace_tolerance);
            aim_h5_sbuf_printf(sb, "<AIM RDM Trace Verified>\n %d\n</AIM RDM Trace Verified>\n", record.trace_verified);
            aim_h5_rdm_emit_real_values(sb, "AIM RDM Real Values", record.value_count, record.real_values);
            if (record.imag_values) aim_h5_rdm_emit_real_values(sb, "AIM RDM Imag Values", record.value_count, record.imag_values);
            aim_h5_sbuf_printf(sb, "</AIM RDM Tensor Block>\n");
        }
        aim_h5_sbuf_printf(sb, "</AIM RDM Tensor Blocks>\n");
    }

    if (ok && aim_rdm_archive_coverage_count(archive)) {
        aim_h5_sbuf_printf(sb, "<AIM RDM Coverage>\n");
        for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
            aim_rdm_coverage coverage;
            if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK) { ok = 0; break; }
            aim_h5_sbuf_printf(sb, "<AIM RDM Coverage Record>\n<AIM State ID>\n %" PRId64 "\n</AIM State ID>\n", coverage.state_id);
            aim_h5_sbuf_printf(sb, "<AIM RDM Rank>\n %" PRIu64 "\n</AIM RDM Rank>\n", coverage.rank);
            for (size_t leg = 0u; leg < coverage.species_count; ++leg)
                aim_h5_rdm_emit_text(sb, "AIM RDM Species Leg", coverage.species_by_leg[leg]);
            aim_h5_rdm_emit_text(sb, "AIM Density Kind", coverage.density_kind);
            aim_h5_rdm_emit_text(sb, "AIM RDM Coverage Status", coverage.status);
            aim_h5_rdm_emit_text(sb, "AIM RDM Coverage Reason", coverage.reason);
            aim_h5_sbuf_printf(sb, "</AIM RDM Coverage Record>\n");
        }
        aim_h5_sbuf_printf(sb, "</AIM RDM Coverage>\n");
    }
    if (sb->oom) ok = 0;
    aim_rdm_archive_destroy(archive);
    return ok;
}

static int aim_h5_rdm_write_archive(hid_t g_rdm, const char *wfx)
{
    aim_rdm_archive *archive = NULL;
    int32_t status = aim_wfx_parse_rdm_archive_buffer(wfx, &archive);
    if (status != AIM_OK) return 0;
    if (!archive) return 1;

    size_t ns = aim_rdm_archive_state_count(archive);
    size_t nr = aim_rdm_archive_record_count(archive);
    size_t nroot = aim_rdm_archive_basis_root_count(archive);
    size_t nm = aim_rdm_archive_basis_map_count(archive);
    size_t nc = aim_rdm_archive_coverage_count(archive);
    int64_t is = 0, ir = 0, iroot = 0, im = 0, ic = 0;
    int ok = aim_h5_rdm_size_to_i64(ns, &is) && aim_h5_rdm_size_to_i64(nr, &ir) &&
             aim_h5_rdm_size_to_i64(nroot, &iroot) && aim_h5_rdm_size_to_i64(nm, &im) &&
             aim_h5_rdm_size_to_i64(nc, &ic) && aim_h5_h5_put_i32_scalar(g_rdm, "schema_version", 1);
    hid_t g_states = ok ? aim_h5_h5_group_create(g_rdm, "state_catalog") : -1;
    hid_t g_tensors = ok ? aim_h5_h5_group_create(g_rdm, "tensors") : -1;
    hid_t g_roots = ok ? aim_h5_h5_group_create(g_rdm, "basis_roots") : -1;
    hid_t g_maps = ok ? aim_h5_h5_group_create(g_rdm, "basis_maps") : -1;
    hid_t g_coverage = ok ? aim_h5_h5_group_create(g_rdm, "coverage") : -1;
    if (g_states < 0 || g_tensors < 0 || g_roots < 0 || g_maps < 0 || g_coverage < 0) ok = 0;
    if (ok) ok = aim_h5_h5_put_i64_attr(g_states, "record_count", is) &&
                 aim_h5_h5_put_i64_attr(g_tensors, "record_count", ir) &&
                 aim_h5_h5_put_i64_attr(g_roots, "record_count", iroot) &&
                 aim_h5_h5_put_i64_attr(g_maps, "record_count", im) &&
                 aim_h5_h5_put_i64_attr(g_coverage, "record_count", ic);

    for (size_t i = 0u; ok && i < ns; ++i) {
        aim_rdm_state state;
        char name[40];
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK ||
            !aim_h5_rdm_make_name(name, sizeof(name), "state", i)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_create(g_states, name);
        int64_t link_count = 0;
        for (size_t j = 0u; j < aim_rdm_archive_wfx_link_count(archive); ++j) {
            aim_rdm_wfx_link link;
            if (aim_rdm_archive_wfx_link_info(archive, j, &link) != AIM_OK) { ok = 0; break; }
            if (link.state_id == state.state_id) {
                if (link_count == INT64_MAX) { ok = 0; break; }
                ++link_count;
            }
        }
        int64_t rank = 0;
        if (g < 0 || !aim_h5_rdm_size_to_i64((size_t)link_count, &rank)) ok = 0;
        if (ok) ok =
            aim_h5_h5_replace_i64_scalar(g, "state_id", state.state_id) &&
            aim_h5_h5_put_i32_scalar(g, "has_native_root", state.has_native_root) &&
            aim_h5_h5_put_i32_scalar(g, "has_ensemble_id", state.has_ensemble_id) &&
            aim_h5_h5_put_i32_scalar(g, "has_ensemble_member", state.has_ensemble_member) &&
            aim_h5_h5_put_i32_scalar(g, "has_multiplicity", state.has_multiplicity) &&
            aim_h5_h5_put_i32_scalar(g, "has_spin_projection", state.has_spin_projection) &&
            aim_h5_h5_put_i32_scalar(g, "has_energy", state.has_energy) &&
            aim_h5_h5_put_i32_scalar(g, "has_ensemble_weight", state.has_ensemble_weight) &&
            aim_h5_h5_put_i32_scalar(g, "solved", state.solved) &&
            aim_h5_h5_put_i32_scalar(g, "converged", state.converged) &&
            aim_h5_h5_put_i32_scalar(g, "selected", state.selected) &&
            aim_h5_rdm_put_text(g, "producer", state.producer) &&
            aim_h5_rdm_put_text(g, "method", state.method) &&
            aim_h5_rdm_put_text(g, "symmetry", state.symmetry) &&
            aim_h5_rdm_put_text(g, "spin_sector", state.spin_sector) &&
            aim_h5_rdm_put_text(g, "label", state.label) &&
            aim_h5_rdm_put_text(g, "ensemble_label", state.ensemble_label) &&
            aim_h5_rdm_put_text(g, "data_status", state.data_status);
        if (ok && state.has_native_root)
            ok = aim_h5_h5_replace_i64_scalar(g, "native_root", state.native_root) &&
                 aim_h5_h5_put_i32_scalar(g, "root_index_base", state.root_index_base) &&
                 aim_h5_h5_put_i32_scalar(g, "root_resolved", state.root_resolved);
        if (ok && state.has_ensemble_id) ok = aim_h5_h5_replace_i64_scalar(g, "ensemble_id", state.ensemble_id);
        if (ok && state.has_multiplicity) ok = aim_h5_h5_put_i32_scalar(g, "multiplicity", state.multiplicity);
        if (ok && state.has_spin_projection) ok = aim_h5_h5_put_f64_scalar(g, "spin_projection", state.spin_projection);
        if (ok && state.has_energy) ok = aim_h5_h5_put_f64_scalar(g, "energy_hartree", state.energy);
        if (ok && state.has_ensemble_weight) ok = aim_h5_h5_put_f64_scalar(g, "ensemble_weight", state.ensemble_weight);
        if (ok && state.has_ensemble_member) ok = aim_h5_h5_put_i32_scalar(g, "ensemble_member", state.ensemble_member);

        hid_t g_links = ok ? aim_h5_h5_group_create(g, "links") : -1;
        if (ok && g_links < 0) ok = 0;
        if (ok) ok = aim_h5_h5_put_i64_attr(g_links, "record_count", rank);
        size_t li = 0u;
        for (size_t j = 0u; ok && j < aim_rdm_archive_wfx_link_count(archive); ++j) {
            aim_rdm_wfx_link link;
            if (aim_rdm_archive_wfx_link_info(archive, j, &link) != AIM_OK) { ok = 0; break; }
            if (link.state_id != state.state_id) continue;
            char lname[40];
            int64_t link_rank = 0;
            if (!aim_h5_rdm_make_name(lname, sizeof(lname), "link", li++) ||
                !aim_h5_rdm_u64_to_i64(link.rank, &link_rank)) { ok = 0; break; }
            hid_t gl = aim_h5_h5_group_create(g_links, lname);
            if (gl < 0) { ok = 0; break; }
            ok = aim_h5_h5_replace_i64_scalar(gl, "state_id", link.state_id) &&
                 aim_h5_h5_replace_i64_scalar(gl, "record_id", link.record_id) &&
                 aim_h5_h5_replace_i64_scalar(gl, "rank", link_rank) &&
                 aim_h5_h5_put_i32_scalar(gl, "wfx_ordinal", link.wfx_ordinal) &&
                 aim_h5_h5_put_str_scalar(gl, "density_kind", link.density_kind) &&
                 aim_h5_h5_put_str_scalar(gl, "storage", link.storage);
            H5Gclose(gl);
        }
        if (g_links >= 0) H5Gclose(g_links);
        if (g >= 0) H5Gclose(g);
    }

    for (size_t i = 0u; ok && i < nroot; ++i) {
        aim_rdm_basis_root root;
        char name[40];
        int64_t functions = 0;
        if (aim_rdm_archive_basis_root_info(archive, i, &root) != AIM_OK ||
            !aim_h5_rdm_make_name(name, sizeof(name), "root", i) ||
            !aim_h5_rdm_u64_to_i64(root.n_functions, &functions)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_create(g_roots, name);
        if (g < 0) { ok = 0; break; }
        ok = aim_h5_h5_put_str_scalar(g, "basis_id", root.basis_id) &&
             aim_h5_h5_replace_i64_scalar(g, "n_functions", functions);
        H5Gclose(g);
    }

    for (size_t i = 0u; ok && i < nm; ++i) {
        aim_rdm_basis_map map;
        char name[40];
        int64_t np = 0, nf = 0;
        size_t nvalues = 0u;
        if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK ||
            !aim_h5_rdm_make_name(name, sizeof(name), "map", i) ||
            !aim_h5_rdm_u64_to_i64(map.n_parent_functions, &np) || !aim_h5_rdm_u64_to_i64(map.n_functions, &nf) ||
            map.n_parent_functions > (uint64_t)SIZE_MAX || map.n_functions > (uint64_t)SIZE_MAX ||
            map.n_parent_functions > (uint64_t)(SIZE_MAX / (size_t)map.n_functions)) { ok = 0; break; }
        nvalues = (size_t)map.n_parent_functions * (size_t)map.n_functions;
        if (nvalues == 0u || nvalues > SIZE_MAX / sizeof(double)) { ok = 0; break; }
        int64_t *active = NULL;
        if (map.active_to_parent) {
            if (map.n_functions > (uint64_t)(SIZE_MAX / sizeof(int64_t))) { ok = 0; break; }
            active = (int64_t *)malloc((size_t)map.n_functions * sizeof(int64_t));
            if (!active) { ok = 0; break; }
            for (size_t u = 0u; u < (size_t)map.n_functions; ++u) {
                if (!aim_h5_rdm_u64_to_i64(map.active_to_parent[u], &active[u])) { ok = 0; break; }
            }
        }
        hid_t g = ok ? aim_h5_h5_group_create(g_maps, name) : -1;
        if (g < 0) ok = 0;
        if (ok) {
            hsize_t shape[2] = {(hsize_t)map.n_parent_functions, (hsize_t)map.n_functions};
            if ((uint64_t)shape[0] != map.n_parent_functions || (uint64_t)shape[1] != map.n_functions) ok = 0;
            else ok = aim_h5_h5_put_str_scalar(g, "basis_id", map.basis_id) &&
                aim_h5_h5_put_str_scalar(g, "parent_basis_id", map.parent_basis_id) &&
                aim_h5_h5_replace_i64_scalar(g, "state_id", map.state_id) &&
                aim_h5_h5_replace_i64_scalar(g, "n_parent_functions", np) &&
                aim_h5_h5_replace_i64_scalar(g, "n_functions", nf) &&
                aim_h5_h5_put_i32_scalar(g, "has_imag", map.coefficients_imag != NULL) &&
                aim_h5_h5_put_i32_scalar(g, "has_active_to_parent", map.active_to_parent != NULL) &&
                aim_h5_h5_put_f64_arr(g, "coefficients_real", 2, shape, map.coefficients_real);
            if (ok && map.coefficients_imag)
                ok = aim_h5_h5_put_f64_arr(g, "coefficients_imag", 2, shape, map.coefficients_imag);
            if (ok && map.active_to_parent) {
                hsize_t n[1] = {(hsize_t)map.n_functions};
                ok = aim_h5_h5_put_i64_arr(g, "active_to_parent", 1, n, active);
            }
        }
        free(active);
        if (g >= 0) H5Gclose(g);
    }
    if (ok) {
        const char *basis_id = NULL;
        int32_t bstatus = aim_rdm_archive_get_wfx_orbital_basis_id(archive, &basis_id);
        if (bstatus == AIM_OK)
            ok = aim_h5_h5_put_str_scalar(g_maps, "wfx_orbital_basis_id", basis_id);
        else if (bstatus != AIM_ERR_UNSUPPORTED) ok = 0;
    }

    for (size_t i = 0u; ok && i < nr; ++i) {
        aim_rdm_record record;
        char name[40];
        int64_t rank = 0, n_axes = 0, value_count = 0;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK ||
            !aim_h5_rdm_make_name(name, sizeof(name), "record", i) ||
            !aim_h5_rdm_u64_to_i64(record.rank, &rank) ||
            !aim_h5_rdm_size_to_i64(record.n_axes, &n_axes) ||
            !aim_h5_rdm_size_to_i64(record.value_count, &value_count)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_create(g_tensors, name);
        if (g < 0) { ok = 0; break; }
        ok = aim_h5_h5_replace_i64_scalar(g, "record_id", record.record_id) &&
             aim_h5_h5_replace_i64_scalar(g, "bra_state_id", record.bra_state_id) &&
             aim_h5_h5_replace_i64_scalar(g, "ket_state_id", record.ket_state_id) &&
             aim_h5_h5_replace_i64_scalar(g, "rank", rank) &&
             aim_h5_h5_replace_i64_scalar(g, "n_axes", n_axes) &&
             aim_h5_h5_replace_i64_scalar(g, "value_count", value_count) &&
             aim_h5_h5_put_str_scalar(g, "density_kind", record.density_kind) &&
             aim_h5_h5_put_str_scalar(g, "normalization", record.normalization) &&
             aim_h5_h5_put_str_scalar(g, "basis_scope", record.basis_scope) &&
             aim_h5_h5_put_str_scalar(g, "representation", record.representation) &&
             aim_h5_h5_put_str_scalar(g, "index_convention", record.index_convention) &&
             aim_h5_rdm_put_text(g, "source_index_convention", record.source_index_convention) &&
             aim_h5_h5_put_str_scalar(g, "metric_convention", record.metric_convention) &&
             aim_h5_rdm_put_text(g, "label", record.label) &&
             aim_h5_h5_put_i32_scalar(g, "has_source_axis_permutation", record.source_axis_permutation != NULL) &&
             aim_h5_h5_put_i32_scalar(g, "has_imag", record.imag_values != NULL) &&
             aim_h5_h5_put_i32_scalar(g, "has_trace", record.has_trace) &&
             aim_h5_h5_put_i32_scalar(g, "has_expected_trace", record.has_expected_trace) &&
             aim_h5_h5_put_i32_scalar(g, "trace_verified", record.trace_verified) &&
             aim_h5_h5_put_f64_scalar(g, "trace_tolerance", record.trace_tolerance) &&
             aim_h5_h5_put_f64_scalar(g, "trace_real", record.trace_real) &&
             aim_h5_h5_put_f64_scalar(g, "trace_imag", record.trace_imag) &&
             aim_h5_h5_put_f64_scalar(g, "expected_trace_real", record.expected_trace_real) &&
             aim_h5_h5_put_f64_scalar(g, "expected_trace_imag", record.expected_trace_imag);
        if (ok && record.n_axes > 0u) {
            int64_t *dimensions = (int64_t *)malloc(record.n_axes * sizeof(int64_t));
            int64_t *permutation = record.source_axis_permutation
                ? (int64_t *)malloc(record.n_axes * sizeof(int64_t)) : NULL;
            if (!dimensions || (record.source_axis_permutation && !permutation)) ok = 0;
            for (size_t axis = 0u; ok && axis < record.n_axes; ++axis) {
                if (!aim_h5_rdm_u64_to_i64(record.dimensions[axis], &dimensions[axis]) ||
                    (permutation && !aim_h5_rdm_u64_to_i64(record.source_axis_permutation[axis], &permutation[axis]))) {
                    ok = 0; break;
                }
                char aname[40];
                if (axis > (size_t)INT32_MAX || !aim_h5_rdm_make_name(aname, sizeof(aname), "axis", axis)) { ok = 0; break; }
                hid_t ga = aim_h5_h5_group_create(g, aname);
                if (ga < 0) { ok = 0; break; }
                ok = aim_h5_h5_put_i32_scalar(ga, "axis_ordinal", (int32_t)axis) &&
                     aim_h5_h5_replace_i64_scalar(ga, "dimension", dimensions[axis]) &&
                     aim_h5_h5_put_str_scalar(ga, "species", record.species_by_axis[axis]) &&
                     aim_h5_h5_put_str_scalar(ga, "basis_id", record.basis_by_axis[axis]) &&
                     aim_h5_rdm_put_text(ga, "spin_component", record.spin_component_by_axis[axis]);
                H5Gclose(ga);
            }
            if (ok) {
                hsize_t ad[1] = {(hsize_t)record.n_axes};
                ok = aim_h5_h5_put_i64_arr(g, "dimensions", 1, ad, dimensions);
                if (ok && permutation) ok = aim_h5_h5_put_i64_arr(g, "source_axis_permutation", 1, ad, permutation);
            }
            free(dimensions); free(permutation);
        }
        if (ok) {
            hsize_t vd[1] = {(hsize_t)record.value_count};
            if ((size_t)vd[0] != record.value_count) ok = 0;
            else ok = aim_h5_h5_put_f64_arr(g, "real_values", 1, vd, record.real_values);
            if (ok && record.imag_values) ok = aim_h5_h5_put_f64_arr(g, "imag_values", 1, vd, record.imag_values);
        }
        H5Gclose(g);
    }

    for (size_t i = 0u; ok && i < nc; ++i) {
        aim_rdm_coverage coverage;
        char name[40];
        int64_t rank = 0, n_species = 0;
        if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK ||
            !aim_h5_rdm_make_name(name, sizeof(name), "coverage", i) ||
            !aim_h5_rdm_u64_to_i64(coverage.rank, &rank) ||
            !aim_h5_rdm_size_to_i64(coverage.species_count, &n_species)) { ok = 0; break; }
        hid_t g = aim_h5_h5_group_create(g_coverage, name);
        if (g < 0) { ok = 0; break; }
        ok = aim_h5_h5_replace_i64_scalar(g, "state_id", coverage.state_id) &&
             aim_h5_h5_replace_i64_scalar(g, "rank", rank) &&
             aim_h5_h5_replace_i64_scalar(g, "species_count", n_species) &&
             aim_h5_h5_put_str_scalar(g, "density_kind", coverage.density_kind) &&
             aim_h5_h5_put_str_scalar(g, "status", coverage.status) &&
             aim_h5_rdm_put_text(g, "reason", coverage.reason);
        for (size_t leg = 0u; ok && leg < coverage.species_count; ++leg) {
            char lname[40];
            if (leg > (size_t)INT32_MAX || !aim_h5_rdm_make_name(lname, sizeof(lname), "species_leg", leg)) { ok = 0; break; }
            hid_t gl = aim_h5_h5_group_create(g, lname);
            if (gl < 0) { ok = 0; break; }
            ok = aim_h5_h5_put_i32_scalar(gl, "leg_ordinal", (int32_t)leg) &&
                 aim_h5_h5_put_str_scalar(gl, "species", coverage.species_by_leg[leg]);
            H5Gclose(gl);
        }
        H5Gclose(g);
    }

    if (g_coverage >= 0) H5Gclose(g_coverage);
    if (g_maps >= 0) H5Gclose(g_maps);
    if (g_roots >= 0) H5Gclose(g_roots);
    if (g_tensors >= 0) H5Gclose(g_tensors);
    if (g_states >= 0) H5Gclose(g_states);
    aim_rdm_archive_destroy(archive);
    return ok;
}

static void aim_h5_emit_real_list(aim_h5_sbuf *sb, const char *tag, size_t n, const double *arr);

/* The first occurrence of needle in [p, end) */
static const char *aim_h5_wfx_find_text(const char *p, const char *end, const char *needle)
{
    const size_t n = strlen(needle);
    if (!p || !end || end < p || (size_t)(end - p) < n) return NULL;
    for (const char *q = p; q + n <= end; ++q) {
        if (*q == needle[0] && memcmp(q, needle, n) == 0) return q;
    }
    return NULL;
}

/* One KEY value line of an approximation block: key matches name (blanks around, case ignored) */
static int aim_h5_approx_key_is(const char *key, size_t klen, const char *name)
{
    if (klen != strlen(name)) return 0;
    for (size_t i = 0; i < klen; ++i) {
        if (toupper((unsigned char)key[i]) != name[i]) return 0;
    }
    return 1;
}

/* <AIM Two-Electron Approximation> blocks (AIM-WFX-3.0; CONVENTIONS.md 4.4) as /system/two_electron_approximation:
 * n_records and the arrays component, method, auxiliary_basis, robust, one row per block. Every block is a record,
 * whatever it holds, and an opened block that is never closed is an empty record: a declaration is never dropped,
 * because a dropped one would read as an exact operator. The first AIM_TWO_ELECTRON_APPROX_MAX blocks are kept. */
static int aim_h5_store_two_electron_approximation(hid_t g_sys, const char *buf, const char *end)
{
    static const char open_tag[] = "<AIM Two-Electron Approximation>";
    static const char close_tag[] = "</AIM Two-Electron Approximation>";
    enum { MAXR = AIM_TWO_ELECTRON_APPROX_MAX, WC = 16, WM = 32, WA = 192 };
    char component[MAXR * WC], method[MAXR * WM], aux[MAXR * WA];
    int32_t robust[MAXR];
    memset(component, 0, sizeof(component));
    memset(method, 0, sizeof(method));
    memset(aux, 0, sizeof(aux));
    for (int k = 0; k < MAXR; ++k) robust[k] = -1;
    if (!buf) return 1;
    if (!end) end = buf + strlen(buf);
    size_t n = 0;
    const char *p = buf;
    while (p < end) {
        const char *o = aim_h5_wfx_find_text(p, end, open_tag);
        if (!o) break;
        o += sizeof(open_tag) - 1u;
        const char *next = aim_h5_wfx_find_text(o, end, open_tag);
        const char *c = aim_h5_wfx_find_text(o, end, close_tag);
        const int closed = c && (!next || c < next);
        const char *stop = closed ? c : o;
        if (n < (size_t)MAXR) {
            for (const char *line = o; line < stop; ) {
                const char *le = memchr(line, '\n', (size_t)(stop - line));
                if (!le) le = stop;
                const char *k0 = line;
                while (k0 < le && isspace((unsigned char)*k0)) ++k0;
                const char *k1 = k0;
                while (k1 < le && !isspace((unsigned char)*k1)) ++k1;
                const char *v0 = k1;
                while (v0 < le && isspace((unsigned char)*v0)) ++v0;
                const char *v1 = le;
                while (v1 > v0 && isspace((unsigned char)v1[-1])) --v1;
                const size_t klen = (size_t)(k1 - k0), vlen = (size_t)(v1 - v0);
                if (aim_h5_approx_key_is(k0, klen, "COMPONENT")) {
                    memcpy(component + n * WC, v0, vlen < (size_t)WC - 1u ? vlen : (size_t)WC - 1u);
                } else if (aim_h5_approx_key_is(k0, klen, "METHOD")) {
                    memcpy(method + n * WM, v0, vlen < (size_t)WM - 1u ? vlen : (size_t)WM - 1u);
                } else if (aim_h5_approx_key_is(k0, klen, "AUXILIARY_BASIS") ||
                           aim_h5_approx_key_is(k0, klen, "AUX_BASIS")) {
                    memcpy(aux + n * WA, v0, vlen < (size_t)WA - 1u ? vlen : (size_t)WA - 1u);
                } else if (aim_h5_approx_key_is(k0, klen, "ROBUST") && vlen > 0) {
                    char *e = NULL;
                    const long x = strtol(v0, &e, 10);
                    if (e != v0 && e <= v1 && (x == 0 || x == 1)) robust[n] = (int32_t)x;
                }
                line = le < stop ? le + 1 : stop;
            }
        }
        ++n;
        p = closed ? c + (sizeof(close_tag) - 1u) : o;
    }
    if (n == 0) return 1;
    const size_t kept = n < (size_t)MAXR ? n : (size_t)MAXR;
    aim_h5_h5_delete_if_exists(g_sys, "two_electron_approximation"); /* a record of another layout is replaced */
    hid_t g = aim_h5_h5_ensure_group(g_sys, "two_electron_approximation");
    hsize_t dr[1] = {(hsize_t)kept};
    int ok = g >= 0 &&
             aim_h5_h5_put_i32_scalar(g, "n_records", n > (size_t)INT32_MAX ? INT32_MAX : (int32_t)n) &&
             aim_h5_h5_put_str_arr(g, "component", kept, (size_t)WC, component) &&
             aim_h5_h5_put_str_arr(g, "method", kept, (size_t)WM, method) &&
             aim_h5_h5_put_str_arr(g, "auxiliary_basis", kept, (size_t)WA, aux) &&
             aim_h5_h5_put_i32_arr(g, "robust", 1, dr, robust);
    if (g >= 0) H5Gclose(g);
    return ok;
}

/* Host description of the native SCF operator and its energy manifest (CONVENTIONS.md 4.4, 4.8). Every record is stored
 * whole or the conversion fails with aim_last_error_detail naming the block: a malformed or duplicated record that was
 * skipped read afterwards as an operator the host never described (B34). */
static int aim_h5_store_native_operator(hid_t g_sys, const char *buf, const char *end)
{
    const char *v = NULL, *close = NULL;
    int found = aim_wfx_unique_block(buf, end, "AIM Two-Electron Integral Classes", &v, &close);
    if (found < 0) return 0;
    if (found) {
        int32_t cls[4];
        if (aim_wfx_parse_integral_classes(v, close, cls) != AIM_OK) return 0;
        hsize_t d4[1] = {4};
        if (!aim_h5_h5_put_i32_arr(g_sys, "two_electron_integral_classes", 1, d4, cls)) return 0;
    }
    found = aim_wfx_unique_block(buf, end, "AIM Small-Small Model", &v, &close);
    if (found < 0) return 0;
    if (found) {
        char model[32];
        if (aim_wfx_parse_ss_model(v, close, model) != AIM_OK ||
            !aim_h5_h5_put_str_scalar(g_sys, "small_small_model", model)) return 0;
    }
    found = aim_wfx_unique_block(buf, end, "AIM Small-Small Model Energy Hartree", &v, &close);
    if (found < 0) return 0;
    if (found) {
        double x = NAN;
        if (aim_wfx_parse_single_real("AIM Small-Small Model Energy Hartree", v, close, &x) != AIM_OK ||
            !aim_h5_h5_put_f64_scalar(g_sys, "small_small_model_energy_hartree", x)) return 0;
    }
    found = aim_wfx_unique_block(buf, end, "AIM Small Component Atomic Charges", &v, &close);
    if (found < 0) return 0;
    if (found) {
        int32_t nn = 0;
        if (!aim_h5_block_ints_span(buf, end, "Number of Nuclei", 1, &nn) || nn < 1) {
            aim_error_detail_set("<AIM Small Component Atomic Charges>: <Number of Nuclei> is needed to read it");
            return 0;
        }
        double *qv = (double *)malloc((size_t)nn * sizeof(double));
        if (!qv) return 0;
        hsize_t dn[1] = {(hsize_t)nn};
        const int ok = aim_wfx_parse_real_list("AIM Small Component Atomic Charges", v, close, (size_t)nn, qv) == AIM_OK &&
                       aim_h5_h5_put_f64_arr(g_sys, "small_component_atomic_charges", 1, dn, qv);
        free(qv);
        if (!ok) return 0;
    }
    found = aim_wfx_unique_block(buf, end, "AIM Native 4C Operator Metadata", &v, &close);
    if (found < 0) return 0;
    if (found) {
        aim_native_4c_operator_metadata metadata;
        if (aim_wfx_parse_native_4c_operator_metadata(v, close, &metadata) != AIM_OK) return 0;
        const size_t n = (size_t)(close - v);
        char *body = (char *)malloc(n + 1u);
        if (!body) return 0;
        memcpy(body, v, n);
        body[n] = '\0';
        const int ok = aim_h5_h5_put_str_scalar(g_sys, "native_4c_operator_metadata", body);
        free(body);
        if (!ok) return 0;
    }
    found = aim_wfx_unique_block(buf, end, "AIM One-Electron Operator", &v, &close);
    if (found < 0) return 0;
    if (found) {
        /* the whole record or a refusal naming the line: the body, trimmed, is kept as written (CONVENTIONS.md 4.11.15) */
        aim_one_electron_operator record;
        if (aim_wfx_parse_one_electron_operator(v, close, &record) != AIM_OK) return 0;
        while (v < close && isspace((unsigned char)*v)) ++v;
        while (close > v && isspace((unsigned char)close[-1])) --close;
        const size_t n = (size_t)(close - v);
        char *body = (char *)malloc(n + 1u);
        if (!body) return 0;
        memcpy(body, v, n);
        body[n] = '\0';
        const int ok = aim_h5_h5_put_str_scalar(g_sys, "one_electron_operator", body);
        free(body);
        if (!ok) return 0;
    }
    found = aim_wfx_unique_block(buf, end, "AIM Native Energy Terms", &v, &close);
    if (found < 0) return 0;
    if (found) {
        /* the whole manifest or a refusal naming the line: a part of it, or none, would read as an absent one */
        aim_native_terms_text t;
        if (aim_wfx_parse_native_terms(v, close, &t) != AIM_OK) return 0; /* aim_last_error_detail has the line */
        hid_t g = aim_h5_h5_ensure_group(g_sys, "native_energy_terms");
        hsize_t dn[1] = {(hsize_t)t.n};
        int w = g >= 0 && aim_h5_h5_put_str_scalar(g, "state", t.state) &&
                aim_h5_h5_put_str_scalar(g, "identity", t.identity) &&
                aim_h5_h5_put_str_arr(g, "names", t.n, t.stride, t.names) &&
                aim_h5_h5_put_f64_arr(g, "values_hartree", 1, dn, t.values);
        if (g >= 0) H5Gclose(g);
        aim_native_terms_text_free(&t);
        if (!w) {
            aim_error_detail_set("native energy terms: the manifest could not be written to /system/native_energy_terms");
            return 0;
        }
    }
    return aim_h5_store_two_electron_approximation(g_sys, buf, end);
}

/* <AIM Two-Electron Approximation> blocks from /system/two_electron_approximation, one per record. */
static int aim_h5_emit_two_electron_approximation(hid_t g_sys, aim_h5_sbuf *sb)
{
    aim_two_electron_approximation ap;
    if (!aim_h5_read_two_electron_approximation_group(g_sys, &ap)) return 1;
    const int32_t shown = ap.n_records < AIM_TWO_ELECTRON_APPROX_MAX ? ap.n_records : AIM_TWO_ELECTRON_APPROX_MAX;
    for (int32_t k = 0; k < shown; ++k) {
        aim_h5_sbuf_printf(sb, "<AIM Two-Electron Approximation>\n");
        if (ap.component[k][0]) aim_h5_sbuf_printf(sb, " COMPONENT %s\n", ap.component[k]);
        if (ap.method[k][0]) aim_h5_sbuf_printf(sb, " METHOD %s\n", ap.method[k]);
        if (ap.auxiliary_basis[k][0]) aim_h5_sbuf_printf(sb, " AUXILIARY_BASIS %s\n", ap.auxiliary_basis[k]);
        if (ap.robust[k] >= 0) aim_h5_sbuf_printf(sb, " ROBUST %d\n", (int)ap.robust[k]);
        aim_h5_sbuf_printf(sb, "</AIM Two-Electron Approximation>\n");
    }
    return 1;
}

/* <AIM Exchange-Correlation Functional Definition> to /system/xc_definition (CONVENTIONS.md 4.11.14): the whole record or a
 * refusal that names the line (a part of it, or none, would leave a Kohn-Sham state to be read as a determinant). */
static int aim_h5_store_xc_definition(hid_t g_sys, const char *buf, const char *end)
{
    const char *v = NULL, *close = NULL;
    const int found = aim_wfx_unique_block(buf, end, "AIM Exchange-Correlation Functional Definition", &v, &close);
    if (found < 0) {
        aim_error_detail_set("xc functional definition: the record is given twice or never closed");
        return 0;
    }
    if (!found) return 1;
    aim_ks_xc_definition d;
    if (aim_ks_definition_parse(v, close, &d) != AIM_OK) return 0; /* aim_last_error_detail has the line */
    hid_t g = aim_h5_h5_ensure_group(g_sys, "xc_definition");
    if (g < 0) return 0;
    int ok = aim_h5_h5_put_i32_scalar(g, "version", d.version);
    if (ok && d.version == 1) {
        hsize_t d3[1] = {3}, dn[1] = {(hsize_t)d.n_components};
        char names[AIM_KS_MAX_COMPONENTS * 48];
        memset(names, 0, sizeof(names));
        for (int32_t k = 0; k < d.n_components; ++k) memcpy(names + (size_t)k * 48u, d.component_name[k], 47u);
        ok = aim_h5_h5_put_str_scalar(g, "evaluator", d.evaluator) &&
             aim_h5_h5_put_str_scalar(g, "spin_form", d.noncollinear ? "noncollinear" : "collinear") &&
             aim_h5_h5_put_f64_arr(g, "exact_exchange", 1, d3, d.exact_exchange) &&
             aim_h5_h5_put_i32_scalar(g, "exchange_in_two_electron", d.exchange_in_two_electron) &&
             aim_h5_h5_put_i32_arr(g, "component_libxc_id", 1, dn, d.component_number) &&
             aim_h5_h5_put_f64_arr(g, "component_coefficient", 1, dn, d.component_coefficient) &&
             aim_h5_h5_put_str_arr(g, "component_name", (size_t)d.n_components, 48u, names);
        if (ok && d.name[0]) ok = aim_h5_h5_put_str_scalar(g, "name", d.name);
        if (ok && d.quadrature[0]) ok = aim_h5_h5_put_str_scalar(g, "quadrature", d.quadrature);
        if (ok && d.unknown_keys[0]) ok = aim_h5_h5_put_str_scalar(g, "unknown_keys", d.unknown_keys);
    }
    H5Gclose(g);
    if (!ok) aim_error_detail_set("xc functional definition: the record could not be written to /system/xc_definition");
    return ok;
}

/* The record again from /system/xc_definition */
static int aim_h5_emit_xc_definition(hid_t g_sys, aim_h5_sbuf *sb)
{
    aim_ks_xc_definition d;
    const int found = aim_h5_read_xc_definition_group(g_sys, &d);
    if (found == 0) return 1;
    if (found < 0) {
        aim_error_detail_set("xc functional definition: /system/xc_definition is malformed");
        return 0;
    }
    char *text = aim_ks_definition_format(&d);
    if (!text) return 0;
    aim_h5_sbuf_printf(sb, "<AIM Exchange-Correlation Functional Definition>\n%s</AIM Exchange-Correlation Functional Definition>\n", text);
    free(text);
    return 1;
}

/* Top-level <AIM One-Electron Operator> from /system/one_electron_operator, the body as it was stored. */
static int aim_h5_emit_one_electron_operator(hid_t g_sys, aim_h5_sbuf *sb)
{
    if (!aim_h5_h5_link_exists(g_sys, "one_electron_operator")) return 1;
    char *body = aim_h5_h5_get_str_scalar_alloc(g_sys, "one_electron_operator");
    aim_one_electron_operator record;
    const int ok = body && aim_wfx_parse_one_electron_operator(body, body + strlen(body), &record) == AIM_OK;
    if (ok) aim_h5_sbuf_printf(sb, "<AIM One-Electron Operator>\n%s\n</AIM One-Electron Operator>\n", body);
    free(body);
    return ok;
}

/* Top-level <AIM Native Energy Terms> from /system/native_energy_terms. */
static int aim_h5_emit_native_terms(hid_t g_sys, aim_h5_sbuf *sb)
{
    if (!aim_h5_h5_link_exists(g_sys, "native_energy_terms/values_hartree")) return 1;
    size_t nv = 0, nn = 0, stride = 0;
    double *vals = aim_h5_h5_read_f64_all(g_sys, "native_energy_terms/values_hartree", NULL, NULL, &nv);
    char *names = aim_h5_h5_read_str_arr(g_sys, "native_energy_terms/names", &nn, &stride);
    int ok = vals && names && nn == nv && stride > 0;
    if (ok) {
        /* STATE and IDENTITY whole: a label cut at an arbitrary length is a different label */
        char *state = aim_h5_h5_get_str_scalar_alloc(g_sys, "native_energy_terms/state");
        char *identity = aim_h5_h5_get_str_scalar_alloc(g_sys, "native_energy_terms/identity");
        aim_h5_sbuf_printf(sb, "<AIM Native Energy Terms>\n");
        if (state && state[0]) aim_h5_sbuf_printf(sb, " STATE %s\n", state);
        if (identity && identity[0]) aim_h5_sbuf_printf(sb, " IDENTITY %s\n", identity);
        free(state);
        free(identity);
        for (size_t k = 0; k < nv; ++k) {
            size_t len = strnlen(names + k * stride, stride);
            while (len > 0 && names[k * stride + len - 1] == ' ') --len;
            aim_h5_sbuf_printf(sb, " %.*s %.17e\n", (int)len, names + k * stride, vals[k]);
        }
        aim_h5_sbuf_printf(sb, "</AIM Native Energy Terms>\n");
    }
    free(vals); free(names);
    return ok;
}

/* Operator record inside <Relativistic 4c and X2C Spinor Blocks>. */
static int aim_h5_emit_native_operator(hid_t g_sys, int32_t n_atoms, aim_h5_sbuf *sb)
{
    if (aim_h5_h5_link_exists(g_sys, "two_electron_integral_classes")) {
        size_t n = 0;
        int64_t *cls = aim_h5_h5_read_i64_all(g_sys, "two_electron_integral_classes", NULL, NULL, &n);
        if (cls && n == 4u) {
            aim_h5_sbuf_printf(sb, "<AIM Two-Electron Integral Classes>\n %lld %lld %lld %lld\n</AIM Two-Electron Integral Classes>\n",
                               (long long)cls[0], (long long)cls[1], (long long)cls[2], (long long)cls[3]);
        }
        free(cls);
    }
    char model[32] = "";
    if (aim_h5_h5_get_str_scalar(g_sys, "small_small_model", model, sizeof(model)) && model[0]) {
        aim_h5_sbuf_printf(sb, "<AIM Small-Small Model>\n %s\n</AIM Small-Small Model>\n", model);
    }
    double e = NAN;
    if (aim_h5_h5_link_exists(g_sys, "small_small_model_energy_hartree") &&
        aim_h5_h5_get_f64_scalar(g_sys, "small_small_model_energy_hartree", &e) && isfinite(e)) {
        aim_h5_sbuf_printf(sb, "<AIM Small-Small Model Energy Hartree>\n %.17e\n</AIM Small-Small Model Energy Hartree>\n", e);
    }
    size_t nq = 0;
    double *q = aim_h5_h5_link_exists(g_sys, "small_component_atomic_charges")
                    ? aim_h5_h5_read_f64_all(g_sys, "small_component_atomic_charges", NULL, NULL, &nq) : NULL;
    if (q && nq == (size_t)n_atoms) aim_h5_emit_real_list(sb, "AIM Small Component Atomic Charges", nq, q);
    free(q);
    if (aim_h5_h5_link_exists(g_sys, "native_4c_operator_metadata")) {
        char *body = aim_h5_h5_get_str_scalar_alloc(g_sys, "native_4c_operator_metadata");
        aim_native_4c_operator_metadata metadata;
        const int ok = body &&
                       aim_wfx_parse_native_4c_operator_metadata(body, body + strlen(body), &metadata) == AIM_OK;
        if (ok) {
            aim_h5_sbuf_printf(sb, "<AIM Native 4C Operator Metadata>\n%s\n</AIM Native 4C Operator Metadata>\n", body);
        }
        free(body);
        if (!ok) return 0;
    }
    return 1;
}

static int aim_h5_store_xc_functional(hid_t g_sys, const char *buf, const char *end)
{
    const char *close = NULL;
    const char *name = "AIM Exchange-Correlation Functional";
    const char *value = aim_h5_find_tag_span(buf, end, name, &close);
    if (!value) return !strstr(buf, "<AIM Exchange-Correlation Functional>");
    size_t capacity = (size_t)(close - value) + 1u;
    char *text = malloc(capacity);
    int ok = text && aim_h5_copy_trimmed_tag(buf, end, name, text, capacity) &&
             text[0] && !strchr(text, '<') && aim_h5_h5_put_str_scalar(g_sys, "xc_functional", text);
    free(text);
    return ok;
}

/* <AIM Potential Family> (CP2K; lines "index kind family potential Z charge", family ALL, GTH, SGP-ECP, UPF or GHOST) as
 * /geometry/potential_family: one 96-byte string "kind family potential" per line, as CP2K writes its own AIM-H5. A
 * pseudopotential declared there is part of the state's definition (CONVENTIONS 4.2, B24), so it must travel with the file. */
static int aim_h5_store_potential_family(hid_t g_geom, const char *buf, const char *end)
{
    const char *close = NULL;
    const char *v = aim_h5_find_tag_span(buf, end, "AIM Potential Family", &close);
    if (!v) return 1;
    size_t cap_rows = 1u;
    for (const char *p = v; p < close; ++p) cap_rows += *p == '\n';
    char *rows = (char *)calloc(cap_rows, 96u);
    if (!rows) return 0;
    size_t n = 0;
    for (const char *p = v; p < close; ) {
        const char *le = (const char *)memchr(p, '\n', (size_t)(close - p));
        if (!le) le = close;
        const char *tok[4] = {NULL, NULL, NULL, NULL};
        size_t len[4] = {0, 0, 0, 0};
        int k = 0;
        for (const char *q = p; q < le && k < 4; ) {
            while (q < le && isspace((unsigned char)*q)) ++q;
            const char *s = q;
            while (q < le && !isspace((unsigned char)*q)) ++q;
            if (q > s) { tok[k] = s; len[k] = (size_t)(q - s); ++k; }
        }
        if (k >= 3) {
            char *row = rows + n * 96u;
            int used = snprintf(row, 96u, "%.*s %.*s", (int)len[1], tok[1], (int)len[2], tok[2]);
            if (k >= 4 && used > 0 && (size_t)used < 95u) {
                (void)snprintf(row + used, 96u - (size_t)used, " %.*s", (int)len[3], tok[3]);
            }
            ++n;
        }
        p = le < close ? le + 1 : close;
    }
    int ok = 1;
    if (n > 0) ok = aim_h5_h5_put_str_arr(g_geom, "potential_family", n, 96u, rows);
    free(rows);
    return ok;
}

/* <AIM Potential Family> from /geometry/potential_family; the atomic number and the charge come from the geometry */
static int aim_h5_emit_potential_family(hid_t g_geom, aim_h5_sbuf *sb)
{
    if (g_geom < 0 || !aim_h5_h5_link_exists(g_geom, "potential_family")) return 1;
    size_t n = 0, stride = 0, nz = 0, nq = 0;
    char *rows = aim_h5_h5_read_str_arr(g_geom, "potential_family", &n, &stride);
    double *zn = aim_h5_h5_read_f64_all(g_geom, "atomic_numbers", NULL, NULL, &nz);
    double *q = aim_h5_h5_read_f64_all(g_geom, "nuclear_charges", NULL, NULL, &nq);
    int ok = rows != NULL && n > 0 && stride > 0;
    if (ok) {
        aim_h5_sbuf_printf(sb, "<AIM Potential Family>\n");
        for (size_t i = 0; i < n; ++i) {
            aim_h5_sbuf_printf(sb, " %zu %s %.4f %.4f\n", i + 1u, rows + i * stride, i < nz && zn ? zn[i] : 0.0,
                               i < nq && q ? q[i] : 0.0);
        }
        aim_h5_sbuf_printf(sb, "</AIM Potential Family>\n");
    }
    free(rows);
    free(zn);
    free(q);
    return ok;
}

static int aim_h5_emit_xc_functional(hid_t g_sys, aim_h5_sbuf *sb)
{
    if (!aim_h5_h5_link_exists(g_sys, "xc_functional")) return 1;
    for (size_t cap = 256; cap <= SIZE_MAX / 2u; cap *= 2u) {
        char *text = malloc(cap);
        if (!text) return 0;
        int ok = aim_h5_h5_get_str_scalar(g_sys, "xc_functional", text, cap) && text[0] && !strchr(text, '<');
        int complete = ok && strlen(text) + 1u < cap;
        if (complete) aim_h5_sbuf_printf(sb, "<AIM Exchange-Correlation Functional>\n %s\n</AIM Exchange-Correlation Functional>\n", text);
        free(text);
        if (!ok || complete) return ok;
    }
    return 0;
}

static int aim_h5_write_unrolled_prims(
    hid_t g_basis, const char *sector_name, int32_t n_prims,
    const int32_t *ctr0, const int32_t *lx, const int32_t *ly, const int32_t *lz,
    const double *exps, const double *coeffs_opt)
{
    hid_t gs = aim_h5_h5_group_create(g_basis, sector_name);
    if (gs < 0) return 0;
    hid_t gu = aim_h5_h5_group_create(gs, "unrolled_primitives");
    if (gu < 0) { H5Gclose(gs); return 0; }
    hsize_t dp[1] = {(hsize_t)n_prims};
    int ok = aim_h5_h5_put_i32_scalar(gu, "n_primitives", n_prims) &&
             aim_h5_h5_put_i32_arr(gu, "center_index", 1, dp, ctr0) &&
             aim_h5_h5_put_i32_arr(gu, "lx", 1, dp, lx) &&
             aim_h5_h5_put_i32_arr(gu, "ly", 1, dp, ly) &&
             aim_h5_h5_put_i32_arr(gu, "lz", 1, dp, lz) &&
             aim_h5_h5_put_f64_arr(gu, "exponents", 1, dp, exps);
    if (ok && coeffs_opt) {
        ok = aim_h5_h5_put_f64_arr(gu, "coefficients", 1, dp, coeffs_opt);
    }
    H5Gclose(gu);
    H5Gclose(gs);
    return ok;
}

static int aim_h5_write_contracted_shell_archive_data(
    hid_t g_basis, const char *sector, const aim_wfn_basis_shells *basis)
{
    if (!basis) return 0;
    if (basis->n_shells == 0) return basis->n_primitives == 0;
    if (basis->n_shells < 0 || basis->n_primitives <= 0 || !basis->center_index ||
        !basis->angular_momentum || !basis->is_cartesian || !basis->group_index ||
        !basis->coefficients_are_normalized || !basis->primitive_offsets ||
        !basis->exponents || !basis->contraction_coefficients) return 0;
    hid_t g_electronic = H5Gopen2(g_basis, sector, H5P_DEFAULT);
    hid_t g_shell = g_electronic >= 0 ? aim_h5_h5_group_create(g_electronic, "contracted_shells") : -1;
    if (g_electronic < 0 || g_shell < 0) {
        if (g_shell >= 0) H5Gclose(g_shell);
        if (g_electronic >= 0) H5Gclose(g_electronic);
        return 0;
    }
    hsize_t ds[1] = {(hsize_t)basis->n_shells};
    hsize_t doff[1] = {(hsize_t)basis->n_shells + 1u};
    hsize_t dp[1] = {(hsize_t)basis->n_primitives};
    int ok = aim_h5_h5_put_i32_scalar(g_shell, "n_shell_records", basis->n_shells) &&
             aim_h5_h5_put_i32_scalar(g_shell, "n_primitives", basis->n_primitives) &&
             aim_h5_h5_put_i32_arr(g_shell, "center_index", 1, ds, basis->center_index) &&
             aim_h5_h5_put_i32_arr(g_shell, "angular_momentum", 1, ds, basis->angular_momentum) &&
             aim_h5_h5_put_i32_arr(g_shell, "is_cartesian", 1, ds, basis->is_cartesian) &&
             aim_h5_h5_put_i32_arr(g_shell, "group_index", 1, ds, basis->group_index) &&
             aim_h5_h5_put_i32_arr(g_shell, "coefficients_are_normalized", 1, ds,
                                   basis->coefficients_are_normalized) &&
             aim_h5_h5_put_i32_arr(g_shell, "primitive_offsets", 1, doff, basis->primitive_offsets) &&
             aim_h5_h5_put_f64_arr(g_shell, "exponents", 1, dp, basis->exponents) &&
             aim_h5_h5_put_f64_arr(g_shell, "contraction_coefficients", 1, dp, basis->contraction_coefficients);
    H5Gclose(g_shell);
    H5Gclose(g_electronic);
    return ok;
}

static int aim_h5_write_contracted_shell_archive(hid_t g_basis, const aim_wfn *wfn)
{
    if (wfn->n_basis_shells == 0) return 1;
    aim_wfn_basis_shells basis;
    return aim_wfn_get_basis_shells(wfn, &basis) == AIM_OK &&
           aim_h5_write_contracted_shell_archive_data(g_basis, "electronic_scalar", &basis);
}

static int aim_h5_write_contracted_shell_archive_from_wfx(
    hid_t g_basis, const char *sector, const char *tag_prefix,
    const char *buf, const char *end, int32_t n_atoms)
{
    static const char *const suffixes[5] = {
        "Record Count", "Records", "Primitive Offsets", "Primitive Exponents", "Contraction Coefficients"};
    char tags[5][128];
    int present = 0, fields = 0;
    for (size_t i = 0; i < 5u; ++i) {
        int n = snprintf(tags[i], sizeof(tags[i]), "%s %s", tag_prefix, suffixes[i]);
        if (n < 0 || (size_t)n >= sizeof(tags[i])) return 0;
        char open[136];
        n = snprintf(open, sizeof(open), "<%s>", tags[i]);
        if (n < 0 || (size_t)n >= sizeof(open)) return 0;
        const char *p = buf;
        int count = 0;
        while ((p = strstr(p, open)) != NULL && p < end) {
            ++count;
            if (count > 1) return 0;
            p += (size_t)n;
        }
        if (count) { present = 1; ++fields; }
    }
    if (!present) return 1;
    if (fields != 5) return 0;
    if (!strstr(buf, "<AIM Extended WFX Version>")) return 0;

    int32_t n_shells = 0;
    if (!aim_h5_block_ints_span(buf, end, tags[0], 1u, &n_shells) ||
        n_shells <= 0 || n_shells > AIM_MAX_SQUARE) return 0;
    size_t ns = (size_t)n_shells;
    if (ns > SIZE_MAX / (6u * sizeof(int32_t)) || ns + 1u > SIZE_MAX / sizeof(int32_t)) return 0;
    int32_t *records = calloc(6u * ns, sizeof(*records));
    int32_t *offsets = calloc(ns + 1u, sizeof(*offsets));
    int32_t *center = NULL, *l = NULL, *cart = NULL, *group = NULL, *normalized = NULL;
    double *exponents = NULL, *coefficients = NULL;
    aim_wfn temp;
    memset(&temp, 0, sizeof(temp));
    temp.n_atoms = n_atoms;
    int ok = records && offsets;
    if (ok) {
        ok = aim_h5_block_ints_span(buf, end, tags[1], 6u * ns, records) &&
             aim_h5_block_ints_span(buf, end, tags[2], ns + 1u, offsets);
    }
    int32_t n_primitives = (ok) ? offsets[n_shells] : 0;
    if (ok && (offsets[0] != 0 || n_primitives <= 0 ||
               (size_t)n_primitives > SIZE_MAX / sizeof(double))) ok = 0;
    if (ok) {
        size_t np = (size_t)n_primitives;
        center = calloc(ns, sizeof(*center));
        l = calloc(ns, sizeof(*l));
        cart = calloc(ns, sizeof(*cart));
        group = calloc(ns, sizeof(*group));
        normalized = calloc(ns, sizeof(*normalized));
        exponents = calloc(np, sizeof(*exponents));
        coefficients = calloc(np, sizeof(*coefficients));
        ok = center && l && cart && group && normalized && exponents && coefficients;
    }
    for (int32_t i = 0; ok && i < n_shells; ++i) {
        int32_t *r = records + 6u * (size_t)i;
        if (offsets[i] < 0 || offsets[i + 1] <= offsets[i] || offsets[i + 1] > n_primitives ||
            r[0] <= 0 || r[0] > n_atoms || r[3] < 0 ||
            r[5] != offsets[i + 1] - offsets[i]) {
            ok = 0;
            break;
        }
        center[i] = r[0] - 1;
        l[i] = r[1];
        cart[i] = r[2];
        group[i] = r[3];
        normalized[i] = r[4];
    }
    if (ok) {
        ok = aim_h5_block_reals_span(buf, end, tags[3], (size_t)n_primitives, exponents) &&
             aim_h5_block_reals_span(buf, end, tags[4], (size_t)n_primitives, coefficients);
    }
    if (ok) {
        aim_wfn_basis_shells basis = {n_shells, n_primitives, center, l, cart, group, normalized,
                                      offsets, exponents, coefficients};
        ok = aim_wfn_set_basis_shells(&temp, &basis) == AIM_OK;
    }
    if (ok) {
        aim_wfn_basis_shells basis;
        ok = aim_wfn_get_basis_shells(&temp, &basis) == AIM_OK &&
             aim_h5_write_contracted_shell_archive_data(g_basis, sector, &basis);
    }
    free(records); free(offsets); free(center); free(l); free(cart); free(group); free(normalized);
    free(exponents); free(coefficients);
    free(temp.basis_shell_center); free(temp.basis_shell_l); free(temp.basis_shell_cart);
    free(temp.basis_shell_group); free(temp.basis_shell_coeffs_normalized);
    free(temp.basis_shell_prim_off); free(temp.basis_shell_exponents); free(temp.basis_shell_coefficients);
    return ok;
}

/* Check declared tensor extents against the array actually read, without
 * forming an overflowing product from file-supplied dimensions. */
static int aim_h5_block_size(size_t available, int32_t dim, int rank, size_t *per)
{
    if (dim <= 0) return 0;
    size_t n = 1;
    for (int k = 0; k < rank; ++k) {
        if (n > available / (size_t)dim) return 0;
        n *= (size_t)dim;
    }
    *per = n;
    return 1;
}

static int aim_h5_valid_indices(const int32_t *indices, size_t n, int32_t base, int32_t extent)
{
    if (!indices || (base != 0 && base != 1)) return 0;
    for (size_t i = 0; i < n; ++i) {
        if (indices[i] < base || indices[i] - base >= extent) return 0;
    }
    return 1;
}

static int aim_h5_write_multicomp_from_wfx(hid_t g_mc, const char *buf, const char *end)
{
    const char *sec_close = NULL;
    const char *sec = aim_h5_find_tag_span(buf, end, "Non-BO Quantum Species", &sec_close);
    if (!sec || !sec_close) return 1;
    int32_t n_sp = 0;
    if (!aim_h5_block_ints_span(sec, sec_close, "Number of Quantum Species", 1, &n_sp) ||
        n_sp <= 0 || n_sp >= AIM_MC_MAX_SPECIES) {
        return 0;
    }
    char frame[64] = "body_frame";
    char rnorm_tok[64] = "PARTICLE_COUNTING";
    (void)aim_h5_copy_trimmed_tag(sec, sec_close, "Coordinate Frame", frame, sizeof(frame));
    (void)aim_h5_copy_trimmed_tag(sec, sec_close, "RDM Normalization", rnorm_tok, sizeof(rnorm_tok));
    int32_t rdm_norm = (strcmp(rnorm_tok, "UNIT") == 0)
                           ? AIM_MC_NORM_UNIT
                           : AIM_MC_NORM_PARTICLE_COUNTING;

    int ok = aim_h5_h5_put_str_scalar(g_mc, "coordinate_frame", frame) &&
             aim_h5_h5_put_i32_scalar(g_mc, "rdm_norm", rdm_norm) &&
             aim_h5_h5_put_i32_scalar(g_mc, "n_species", n_sp);

    const char *cur = sec;
    for (int32_t s = 0; ok && s < n_sp; ++s) {
        const char *sp_close = NULL;
        const char *sp = aim_h5_find_tag_span(cur, sec_close, "Quantum Species", &sp_close);
        if (!sp || !sp_close) { ok = 0; break; }
        char sym[32] = {0}, stats[32] = {0};
        double mass_me = 0.0, chg = 0.0, spin = 0.0, npart = 0.0;
        int32_t np = 0;
        if (!aim_h5_copy_trimmed_tag(sp, sp_close, "Species Symbol", sym, sizeof(sym)) ||
            !aim_h5_block_reals_span(sp, sp_close, "Species Mass Me", 1, &mass_me) ||
            !aim_h5_block_reals_span(sp, sp_close, "Species Charge", 1, &chg) ||
            !aim_h5_block_reals_span(sp, sp_close, "Species Spin", 1, &spin) ||
            !aim_h5_copy_trimmed_tag(sp, sp_close, "Species Statistics", stats, sizeof(stats)) ||
            !aim_h5_block_reals_span(sp, sp_close, "Species Particle Count", 1, &npart) ||
            !aim_h5_block_ints_span(sp, sp_close, "Species Number of Primitives", 1, &np) ||
            np <= 0 || 3 * (uint64_t)np > (size_t)(sp_close - sp)) {
            ok = 0;
            break;
        }
        size_t unp = (size_t)np;
        double *ctr = (double *)calloc(3u * unp, sizeof(double));
        int32_t *ptyp = (int32_t *)calloc(unp, sizeof(int32_t));
        int32_t *plxyz = (int32_t *)calloc(3u * unp, sizeof(int32_t));
        int32_t *lx = (int32_t *)calloc(unp, sizeof(int32_t));
        int32_t *ly = (int32_t *)calloc(unp, sizeof(int32_t));
        int32_t *lz = (int32_t *)calloc(unp, sizeof(int32_t));
        double *exps = (double *)calloc(unp, sizeof(double));
        if (!ctr || !ptyp || !plxyz || !lx || !ly || !lz || !exps) {
            free(ctr); free(ptyp); free(plxyz); free(lx); free(ly); free(lz); free(exps);
            ok = 0;
            break;
        }
        int has_lxyz = aim_h5_find_tag_span(sp, sp_close, "Species Primitive Exponents Lx Ly Lz", NULL) != NULL;
        ok = aim_h5_block_reals_span(sp, sp_close, "Species Primitive Centers", 3u * unp, ctr) &&
             aim_h5_block_ints_span(sp, sp_close, "Species Primitive Types", unp, ptyp) &&
             aim_h5_block_reals_span(sp, sp_close, "Species Primitive Exponents", unp, exps) &&
             (!has_lxyz || aim_h5_block_ints_span(sp, sp_close, "Species Primitive Exponents Lx Ly Lz", 3u * unp, plxyz));
        if (ok) {
            for (int32_t mu = 0; mu < np; ++mu) {
                int32_t e[3] = {0, 0, 0};
                if (has_lxyz) {
                    e[0] = plxyz[3 * (size_t)mu + 0];
                    e[1] = plxyz[3 * (size_t)mu + 1];
                    e[2] = plxyz[3 * (size_t)mu + 2];
                } else if (aim_keith_type_to_lxyz(ptyp[mu], e) != AIM_OK) {
                    ok = 0;
                    break;
                }
                lx[mu] = e[0]; ly[mu] = e[1]; lz[mu] = e[2];
            }
        }
        if (ok) {
            char gname[32];
            (void)snprintf(gname, sizeof(gname), "species_%d", (int)s);
            hid_t gs = aim_h5_h5_group_create(g_mc, gname);
            if (gs < 0) {
                ok = 0;
            } else {
                hsize_t d_ctr[2] = {(hsize_t)np, 3};
                hsize_t d_1[1] = {(hsize_t)np};
                ok = aim_h5_h5_put_str_scalar(gs, "symbol", sym) &&
                     aim_h5_h5_put_f64_scalar(gs, "mass_me", mass_me) &&
                     aim_h5_h5_put_f64_scalar(gs, "charge", chg) &&
                     aim_h5_h5_put_f64_scalar(gs, "spin", spin) &&
                     aim_h5_h5_put_str_scalar(gs, "statistics", stats) &&
                     aim_h5_h5_put_f64_scalar(gs, "n_particles", npart) &&
                     aim_h5_h5_put_i32_scalar(gs, "n_prims", np) &&
                     aim_h5_h5_put_f64_arr(gs, "coordinates_bohr", 2, d_ctr, ctr) &&
                     aim_h5_h5_put_i32_arr(gs, "lx", 1, d_1, lx) &&
                     aim_h5_h5_put_i32_arr(gs, "ly", 1, d_1, ly) &&
                     aim_h5_h5_put_i32_arr(gs, "lz", 1, d_1, lz) &&
                     aim_h5_h5_put_f64_arr(gs, "exponents", 1, d_1, exps);
                if (ok && aim_h5_find_tag_span(sp, sp_close, "Species Natural Orbitals Count", NULL)) {
                    int32_t norb = 0;
                    if (!aim_h5_block_ints_span(sp, sp_close, "Species Natural Orbitals Count", 1, &norb) || norb <= 0 ||
                        (uint64_t)norb * unp > (size_t)(sp_close - sp)) {
                        ok = 0;
                    } else {
                        double *occ = (double *)calloc((size_t)norb, sizeof(double));
                        double *moc = (double *)calloc((size_t)norb * unp, sizeof(double));
                        if (!occ || !moc ||
                            !aim_h5_block_reals_span(sp, sp_close, "Species Natural Orbital Occupations", (size_t)norb, occ) ||
                            !aim_h5_block_reals_span(sp, sp_close, "Species Natural Orbital Coefficients", (size_t)norb * unp, moc)) {
                            ok = 0;
                        } else {
                            hsize_t d_no[1] = {(hsize_t)norb};
                            hsize_t d_mc[2] = {(hsize_t)norb, (hsize_t)np};
                            ok = aim_h5_h5_put_i32_scalar(gs, "n_orb", norb) &&
                                 aim_h5_h5_put_f64_arr(gs, "occ", 1, d_no, occ) &&
                                 aim_h5_h5_put_f64_arr(gs, "orb_coeffs", 2, d_mc, moc);
                        }
                        free(occ); free(moc);
                    }
                } else if (ok && aim_h5_find_tag_span(sp, sp_close, "Species Primitive 1-RDM", NULL)) {
                    double *gp = (uint64_t)np * np <= (size_t)(sp_close - sp) ? calloc(unp * unp, sizeof(double)) : NULL;
                    if (!gp || !aim_h5_block_reals_span(sp, sp_close, "Species Primitive 1-RDM", unp * unp, gp)) {
                        ok = 0;
                    } else {
                        hsize_t d_gp[2] = {(hsize_t)np, (hsize_t)np};
                        ok = aim_h5_h5_put_i32_scalar(gs, "n_orb", 0) &&
                             aim_h5_h5_put_f64_arr(gs, "rdm1", 2, d_gp, gp);
                    }
                    free(gp);
                }
                const char *pea_c = NULL;
                const char *pea = ok ? aim_h5_find_tag_span(sp, sp_close, "Species Electron-Nucleus Pair 2-RDM", &pea_c) : NULL;
                if (ok && pea && pea_c) {
                    int32_t edims[2] = {0, 0};
                    const char *pc = pea;
                    size_t ne2 = 0, na2 = 0;
                    if (!aim_h5_read_ints_cur(&pc, pea_c, 2, edims) ||
                        !aim_h5_block_size((size_t)(pea_c - pc), edims[0], 2, &ne2) ||
                        !aim_h5_block_size((size_t)(pea_c - pc) / ne2, edims[1], 2, &na2)) {
                        ok = 0;
                    } else {
                        double *gea = (double *)calloc(ne2 * na2, sizeof(double));
                        if (!gea || !aim_h5_read_reals_cur(&pc, pea_c, ne2 * na2, gea)) {
                            ok = 0;
                        } else {
                            hsize_t d_ea[1] = {(hsize_t)(ne2 * na2)};
                            ok = aim_h5_h5_put_i32_scalar(gs, "has_ea_2rdm", 1) &&
                                 aim_h5_h5_put_i32_scalar(gs, "ea_n_e_orb", edims[0]) &&
                                 aim_h5_h5_put_i32_scalar(gs, "ea_n_sp_orb", edims[1]) &&
                                 aim_h5_h5_put_f64_arr(gs, "gamma_ea", 1, d_ea, gea);
                        }
                        free(gea);
                    }
                }
                H5Gclose(gs);
            }
        }
        free(ctr); free(ptyp); free(plxyz); free(lx); free(ly); free(lz); free(exps);
        cur = sp_close;
    }
    return ok;
}

/* ---- <AIM Species Active Spaces> --------------------------------------------------------------------------------------
 * The active space of the electrons and of each quantum species of a state whose CI runs over all of them (CONVENTIONS.md 4.4,
 * HOST_SYNC_SPEC.md): one <AIM Species Active Space Record> for each, with its symbol (`electron`, or the symbol of the species
 * in <Non-BO Quantum Species>), the orbitals of its whole space and of its active space, its particles and the particles that
 * are active. The import keeps it as /system/species_active_spaces (n_records, symbol, n_orbitals, n_active_orbitals,
 * n_particles, n_active_particles), and a WFX written back from the container has it again. A file without the record gets no
 * group: an absent record is not a statement that the spaces are whole. A record that contradicts the file (a symbol that no
 * species has, a particle count that is not the state's, a number out of range, a symbol twice) refuses the import. */
#define AIM_H5_ACTIVE_SPACES_MAX (AIM_MC_MAX_SPECIES + 1)

/* the particle count that the species block of the document gives to the species `symbol`; 0 when it has none */
static int aim_h5_species_particle_count(const char *buf, const char *end, const char *symbol, double *count)
{
    const char *sec_close = NULL;
    const char *sec = aim_h5_find_tag_span(buf, end, "Non-BO Quantum Species", &sec_close);
    if (!sec || !sec_close) return 0;
    const char *cur = sec;
    for (;;) {
        const char *sp_close = NULL;
        const char *sp = aim_h5_find_tag_span(cur, sec_close, "Quantum Species", &sp_close);
        if (!sp || !sp_close) return 0;
        char name[64] = "";
        if (aim_h5_copy_trimmed_tag(sp, sp_close, "Species Symbol", name, sizeof(name)) && strcmp(name, symbol) == 0)
            return aim_h5_block_reals_span(sp, sp_close, "Species Particle Count", 1, count);
        cur = sp_close;
    }
}

/* the number of times `needle` occurs in [from, to) */
static size_t aim_h5_count_text(const char *from, const char *to, const char *needle)
{
    const size_t len = strlen(needle);
    size_t count = 0u;
    for (const char *p = from; p + len <= to; ++p) {
        if (memcmp(p, needle, len) == 0) ++count;
    }
    return count;
}

static int aim_h5_put_species_active_spaces(hid_t g_sys, const char *buf, const char *end)
{
    const char *close = NULL;
    const char *body = aim_h5_find_tag_span(buf, end, "AIM Species Active Spaces", &close);
    if (!body || !close) {
        const char *open = strstr(buf, "<AIM Species Active Spaces>");
        return !(open && open < end);
    }
    char symbol[AIM_H5_ACTIVE_SPACES_MAX][32];
    int32_t value[4][AIM_H5_ACTIVE_SPACES_MAX]; /* orbitals, active orbitals, particles, active particles */
    int n = 0, ok = 1;
    const char *cur = body;
    for (;;) {
        const char *rec_close = NULL;
        const char *rec = aim_h5_find_tag_span(cur, close, "AIM Species Active Space Record", &rec_close);
        if (!rec || !rec_close) break;
        if (n >= AIM_H5_ACTIVE_SPACES_MAX) { ok = 0; break; }
        char name[64] = "";
        int32_t o = 0, ao = 0, p = 0, ap = 0;
        ok = aim_h5_copy_trimmed_tag(rec, rec_close, "AIM Species Symbol", name, sizeof(name)) && name[0] &&
             strlen(name) < sizeof(symbol[0]) && !strpbrk(name, " \t\r\n") &&
             aim_h5_block_ints_span(rec, rec_close, "AIM Species Orbitals", 1, &o) &&
             aim_h5_block_ints_span(rec, rec_close, "AIM Species Active Orbitals", 1, &ao) &&
             aim_h5_block_ints_span(rec, rec_close, "AIM Species Particles", 1, &p) &&
             aim_h5_block_ints_span(rec, rec_close, "AIM Species Active Particles", 1, &ap) &&
             o >= 1 && p >= 1 && ao >= 0 && ao <= o && ap >= 0 && ap <= p;
        for (int j = 0; ok && j < n; ++j) {
            if (strcmp(name, symbol[j]) == 0) ok = 0; /* a symbol twice */
        }
        if (!ok) break;
        (void)snprintf(symbol[n], sizeof(symbol[n]), "%.31s", name);
        value[0][n] = o; value[1][n] = ao; value[2][n] = p; value[3][n] = ap;
        ++n;
        cur = rec_close + strlen("</AIM Species Active Space Record>");
    }
    if (ok && n == 0) ok = 0;
    /* every record is closed once: a record whose closing tag is missing would swallow the next one */
    if (ok && (aim_h5_count_text(body, close, "<AIM Species Active Space Record>") != (size_t)n ||
               aim_h5_count_text(body, close, "</AIM Species Active Space Record>") != (size_t)n)) ok = 0;
    /* the record agrees with the file: the electrons are the electrons of the state, a species is one of its species */
    for (int k = 0; ok && k < n; ++k) {
        double have = 0.0;
        if (strcmp(symbol[k], "electron") == 0) {
            ok = aim_h5_block_reals_span(buf, end, "Number of Electrons", 1, &have) && isfinite(have) &&
                 fabs(have - floor(have + 0.5)) < 1e-6;
        } else {
            ok = aim_h5_species_particle_count(buf, end, symbol[k], &have) && isfinite(have);
        }
        if (ok && fabs(have - (double)value[2][k]) > 1e-6) ok = 0;
    }
    if (!ok) {
        (void)aim_error_detail_set("<AIM Species Active Spaces> does not agree with the file: each record needs a symbol (electron, or "
                                   "a species of <Non-BO Quantum Species>) once, orbitals and particles of at least one, active numbers "
                                   "within them, and the particle count of its species");
        return 0;
    }
    char names[AIM_H5_ACTIVE_SPACES_MAX * 32];
    memset(names, 0, sizeof(names));
    for (int k = 0; k < n; ++k) (void)snprintf(names + (size_t)k * 32u, 32u, "%.31s", symbol[k]);
    hsize_t dn[1] = {(hsize_t)n};
    hid_t g = aim_h5_h5_group_create(g_sys, "species_active_spaces");
    ok = g >= 0 && aim_h5_h5_put_i32_scalar(g, "n_records", n) &&
         aim_h5_h5_put_str_arr(g, "symbol", (size_t)n, 32u, names) &&
         aim_h5_h5_put_i32_arr(g, "n_orbitals", 1, dn, value[0]) &&
         aim_h5_h5_put_i32_arr(g, "n_active_orbitals", 1, dn, value[1]) &&
         aim_h5_h5_put_i32_arr(g, "n_particles", 1, dn, value[2]) &&
         aim_h5_h5_put_i32_arr(g, "n_active_particles", 1, dn, value[3]);
    if (g >= 0) H5Gclose(g);
    return ok;
}

/* /geometry/atomic_numbers holds integers: the element number of a centre (1 to 118, Oganesson), 0 for a ghost centre,
 * and a negative number for a point charge, which is how DIRAC writes the charge of an embedding point (-2, -1). Anything
 * else, NaN, an infinity, a value beyond 118 in magnitude (and so beyond int) or a fraction, is not one of these and
 * must not reach the (int) conversion that writes <Atomic Numbers>, which is undefined for it. */
#define AIM_H5_MAX_ATOMIC_NUMBER 118
#define AIM_H5_ATOMIC_NUMBER_TOL 1e-6 /* an integer written with rounding noise is still that integer */

static int32_t aim_h5_bad_atomic_number(const double *atn, int32_t n_atoms) /* index of the first one, or -1 */
{
    for (int32_t a = 0; a < n_atoms; ++a) {
        double z = atn[a];
        if (!isfinite(z) || fabs(z) > (double)AIM_H5_MAX_ATOMIC_NUMBER ||
            fabs(z - floor(z + 0.5)) > AIM_H5_ATOMIC_NUMBER_TOL) return a;
    }
    return -1;
}

/* The number recorded for a centre when the file has no <Atomic Numbers>: its nuclear charge rounded to the nearest
 * integer (a point charge of -0.8 is -1, as before), or 0, not an element, when that is beyond 118 in magnitude, as for
 * the charge of a hydrogen-like ion past Oganesson. The container then always holds what aim_h5_bad_atomic_number
 * accepts. */
static double aim_h5_atomic_number_from_charge(double charge)
{
    double z = floor(charge + 0.5);
    return (isfinite(z) && fabs(z) <= (double)AIM_H5_MAX_ATOMIC_NUMBER) ? z : 0.0;
}

/* ---- <AIM Active 2-RDM Provenance> --------------------------------------------------------------------------------------
 * A host that exports an active pair block states, once per file, whether the rest of the space is reconstructed exactly: the
 * scope of the block (`basis_scope`), the flag `full_space_reconstruction_supported` (0 or 1) and a sentence
 * (`reconstruction`). ChronusQ's own AIM-H5 export keeps the flag per block, with the state of the block, beside the pair
 * tensors (/rdm/kramers_active_2rdm and /rdm/active_2rdm: state_id, basis_scope, basis_scope_by_block,
 * full_space_reconstruction_supported). The import of its WFX writes the same datasets, so that the container of a WFX and the
 * host's own container of the same state say the same thing (CONVENTIONS.md 4.4, item 4). A file without the record gets no
 * dataset: an absent record is never written as a 0. */
typedef struct aim_h5_pair_provenance {
    int     present;
    int32_t full_space;           /* full_space_reconstruction_supported: 0 or 1 */
    char    scope[32];            /* basis_scope: a token */
    char    reconstruction[512];  /* the sentence of <reconstruction>; "" when the record has none */
} aim_h5_pair_provenance;

/* The record of the document [buf, end). 1 when the file has none (present stays 0) or a readable one; 0 for a record that
 * cannot be read (no closing tag, a flag that is not 0 or 1, no scope): a record that states a limit is never dropped. */
static int aim_h5_read_pair_provenance(const char *buf, const char *end, aim_h5_pair_provenance *out)
{
    memset(out, 0, sizeof(*out));
    const char *close = NULL;
    const char *body = aim_h5_find_tag_span(buf, end, "AIM Active 2-RDM Provenance", &close);
    if (!body || !close) {
        const char *open = strstr(buf, "<AIM Active 2-RDM Provenance>");
        return !(open && open < end);
    }
    int32_t flag = -1;
    if (!aim_h5_block_ints_span(body, close, "full_space_reconstruction_supported", 1, &flag) ||
        (flag != 0 && flag != 1)) return 0;
    if (!aim_h5_copy_trimmed_tag(body, close, "basis_scope", out->scope, sizeof(out->scope)) || !out->scope[0] ||
        strpbrk(out->scope, " \t\r\n")) return 0;
    (void)aim_h5_copy_trimmed_tag(body, close, "reconstruction", out->reconstruction, sizeof(out->reconstruction));
    out->full_space = flag;
    out->present = 1;
    return 1;
}

/* The state of each pair block: the state_id of the rank-two RDM_BLOCK link of the catalog whose one-based WFX ordinal is the
 * block's own (and whose density kind is the block's, when the block names it). -1 when the file has no catalog, no such link,
 * or two states claim the ordinal. st_idx holds the zero-based ordinals; kinds (nullable) holds the kind of each block in rows
 * of kstride bytes. */
static void aim_h5_pair_block_state_ids(const char *buf, size_t nblk, const int32_t *st_idx, const char *kinds, size_t kstride,
                                        int64_t *ids)
{
    for (size_t b = 0u; b < nblk; ++b) ids[b] = -1;
    aim_rdm_archive *archive = NULL;
    if (aim_wfx_parse_rdm_archive_buffer(buf, &archive) != AIM_OK || !archive) {
        aim_rdm_archive_destroy(archive);
        return;
    }
    int *clash = (int *)calloc(nblk ? nblk : 1u, sizeof(int));
    const size_t nlinks = aim_rdm_archive_wfx_link_count(archive);
    for (size_t j = 0u; clash && j < nlinks; ++j) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, j, &link) != AIM_OK || link.rank != 2u || link.wfx_ordinal < 1 ||
            !link.storage || strcmp(link.storage, "RDM_BLOCK") != 0) continue;
        for (size_t b = 0u; b < nblk; ++b) {
            if (st_idx[b] + 1 != link.wfx_ordinal) continue;
            if (kinds && link.density_kind && strcmp(kinds + b * kstride, link.density_kind) != 0) continue;
            if (ids[b] == -1) ids[b] = link.state_id;
            else if (ids[b] != link.state_id) clash[b] = 1;
        }
    }
    for (size_t b = 0u; b < nblk; ++b) {
        if (!clash || clash[b]) ids[b] = -1;
    }
    free(clash);
    aim_rdm_archive_destroy(archive);
}

/* The provenance of the pair blocks of `group` (/rdm/kramers_active_2rdm or /rdm/active_2rdm), read from the document [buf, end).
 * Nothing is written when the document has no record. */
static int aim_h5_put_pair_provenance(hid_t group, const char *buf, const char *end, size_t nblk, const int32_t *st_idx,
                                      const char *kinds, size_t kstride)
{
    aim_h5_pair_provenance prov;
    if (!aim_h5_read_pair_provenance(buf, end, &prov)) return 0;
    if (!prov.present || nblk == 0u) return 1;
    int64_t *ids = (int64_t *)calloc(nblk, sizeof(int64_t));
    int32_t *flags = (int32_t *)calloc(nblk, sizeof(int32_t));
    char *scopes = (char *)calloc(nblk, 32u);
    if (!ids || !flags || !scopes) {
        free(ids); free(flags); free(scopes);
        return 0;
    }
    aim_h5_pair_block_state_ids(buf, nblk, st_idx, kinds, kstride, ids);
    for (size_t b = 0u; b < nblk; ++b) {
        flags[b] = prov.full_space;
        (void)snprintf(scopes + b * 32u, 32u, "%.31s", prov.scope);
    }
    hsize_t db1[1] = {(hsize_t)nblk};
    int ok = aim_h5_h5_put_i64_arr(group, "state_id", 1, db1, ids) &&
             aim_h5_h5_put_str_scalar(group, "basis_scope", prov.scope) &&
             aim_h5_h5_put_str_arr(group, "basis_scope_by_block", nblk, 32u, scopes) &&
             aim_h5_h5_put_i32_arr(group, "full_space_reconstruction_supported", 1, db1, flags);
    if (ok && prov.reconstruction[0]) ok = aim_h5_h5_put_str_scalar(group, "reconstruction", prov.reconstruction);
    free(ids); free(flags); free(scopes);
    return ok;
}

/* ---- <AIM Import Record> -> /system/import_record ---------------------------------------------------------------------------
 * What a foreign-format import (the Molden reader, aim_molden.c) did to the file it read: the source format, the exporter the file
 * names, the convention that the orbitals turned out to be written in and the largest overlap deviation before and after (CONVENTIONS.md,
 * "Molden Import and Its Convention Guard"). A handle that did not come from an import has no group: an absent record says nothing. */
static int aim_h5_put_import_record(hid_t g_sys, const aim_import_record *rec)
{
    if (!rec || !rec->present) return 1;
    hid_t g = aim_h5_h5_group_create(g_sys, "import_record");
    if (g < 0) return 0;
    int ok = aim_h5_h5_put_str_scalar(g, "source_format", rec->source_format) &&
             aim_h5_h5_put_str_scalar(g, "program", rec->program) &&
             aim_h5_h5_put_str_scalar(g, "dialect", rec->dialect) &&
             aim_h5_h5_put_str_scalar(g, "normalization", rec->normalization) &&
             aim_h5_h5_put_str_scalar(g, "ordering", rec->ordering) &&
             aim_h5_h5_put_f64_scalar(g, "ortho_error_before", rec->ortho_error_before) &&
             aim_h5_h5_put_f64_scalar(g, "ortho_error_after", rec->ortho_error_after) &&
             aim_h5_h5_put_i32_scalar(g, "repaired", rec->repaired) &&
             aim_h5_h5_put_f64_scalar(g, "implied_charge", rec->implied_charge) &&
             aim_h5_h5_put_i32_scalar(g, "n_orbitals_file", rec->n_orbitals_file) &&
             aim_h5_h5_put_i32_scalar(g, "declared_determinant", rec->declared_determinant);
    H5Gclose(g);
    return ok;
}

static int aim_h5_put_spin_free_image(hid_t g_sys, hid_t g_orb, hid_t g_rdm, const char *buf, const char *end,
                                      int32_t n_prims);

static int aim_h5_write_four_component(
    hid_t fid, hid_t g_geom, hid_t g_sys, hid_t g_basis, hid_t g_orb, hid_t g_rdm,
    hid_t g_fields, hid_t g_meta, hid_t g_resp, const char *buf, size_t len)
{
    const char *end = buf + len;
    int32_t n_atoms = 0, n_prim_l = 0, n_prim_s = 0;
    double n_elec_d = 0.0;
    if (!aim_h5_block_ints_span(buf, end, "Number of Nuclei", 1, &n_atoms) ||
        !aim_h5_block_ints_span(buf, end, "Number of Primitives", 1, &n_prim_l) ||
        !aim_h5_block_reals_span(buf, end, "Number of Electrons", 1, &n_elec_d) ||
        !aim_h5_block_ints_span(buf, end, "Small Component Primitive Count", 1, &n_prim_s) ||
        n_atoms < 1 || n_prim_l < 1 || n_prim_s < 0) {
        return 0;
    }

    double c_au = AIM_C_AU;
    if (aim_wfx_hamiltonian_c_light(buf, &c_au) != AIM_OK) return 0;

    int32_t n_spinors = 0, n_kp = 0;
    if (!aim_h5_block_ints_span(buf, end, "Kramers Spinor Count", 1, &n_spinors)) {
        if (!aim_h5_block_ints_span(buf, end, "Kramers Pair Spinor Count", 1, &n_kp)) return 0;
        if (n_kp <= 0 || n_kp > INT32_MAX / 2) return 0;
        n_spinors = 2 * n_kp;
    } else if (!aim_h5_block_ints_span(buf, end, "Kramers Pair Spinor Count", 1, &n_kp)) {
        n_kp = n_spinors / 2;
    }
    if (n_spinors < 1 || (uint64_t)n_atoms * 3 > len ||
        (uint64_t)n_spinors * 4 * (uint64_t)n_prim_l > len ||
        (uint64_t)n_spinors * 4 * (uint64_t)n_prim_s > len) return 0;

    double *Z = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *at_num = (double *)calloc((size_t)n_atoms, sizeof(double));
    double *xyz = (double *)calloc(3u * (size_t)n_atoms, sizeof(double));
    int32_t *lc0 = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *lt = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *llx = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *lly = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    int32_t *llz = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    double *le = (double *)calloc((size_t)n_prim_l, sizeof(double));
    int ok = Z && at_num && xyz && lc0 && lt && llx && lly && llz && le;

    if (ok) {
        ok = aim_h5_block_reals_span(buf, end, "Nuclear Charges", (size_t)n_atoms, Z) &&
             aim_h5_block_reals_span(buf, end, "Nuclear Cartesian Coordinates", 3u * (size_t)n_atoms, xyz) &&
             aim_h5_block_ints_span(buf, end, "Primitive Centers", (size_t)n_prim_l, lc0) &&
             aim_h5_block_ints_span(buf, end, "Primitive Types", (size_t)n_prim_l, lt) &&
             aim_h5_block_reals_span(buf, end, "Primitive Exponents", (size_t)n_prim_l, le);
    }
    if (ok) {
        if (!aim_h5_block_reals_span(buf, end, "Atomic Numbers", (size_t)n_atoms, at_num)) {
            for (int32_t a = 0; a < n_atoms; ++a) at_num[a] = aim_h5_atomic_number_from_charge(Z[a]);
        }
        int has_ll = aim_h5_find_tag_span(buf, end, "Primitive Exponents Lx Ly Lz", NULL) != NULL;
        int32_t *tmp_lxyz = has_ll ? (int32_t *)calloc(3u * (size_t)n_prim_l, sizeof(int32_t)) : NULL;
        if (has_ll && (!tmp_lxyz || !aim_h5_block_ints_span(buf, end, "Primitive Exponents Lx Ly Lz", 3u * (size_t)n_prim_l, tmp_lxyz))) {
            ok = 0;
        }
        for (int32_t i = 0; ok && i < n_prim_l; ++i) {
            if (lc0[i] < 1 || lc0[i] > n_atoms) { ok = 0; break; }
            lc0[i] -= 1;
            int32_t e[3] = {0, 0, 0};
            if (has_ll) {
                e[0] = tmp_lxyz[3 * (size_t)i + 0]; e[1] = tmp_lxyz[3 * (size_t)i + 1]; e[2] = tmp_lxyz[3 * (size_t)i + 2];
            } else if (aim_keith_type_to_lxyz(lt[i], e) != AIM_OK) {
                ok = 0;
                break;
            }
            llx[i] = e[0]; lly[i] = e[1]; llz[i] = e[2];
        }
        free(tmp_lxyz);
    }
    if (ok) {
        hsize_t da[1] = {(hsize_t)n_atoms};
        hsize_t dc[2] = {(hsize_t)n_atoms, 3};
        ok = aim_h5_h5_put_i32_scalar(g_geom, "n_atoms", n_atoms) &&
             aim_h5_h5_put_f64_arr(g_geom, "atomic_numbers", 1, da, at_num) &&
             aim_h5_h5_put_f64_arr(g_geom, "nuclear_charges", 1, da, Z) &&
             aim_h5_h5_put_f64_arr(g_geom, "coordinates_bohr", 2, dc, xyz) &&
             aim_h5_write_unrolled_prims(g_basis, "electronic_large", n_prim_l, lc0, llx, lly, llz, le, NULL) &&
             aim_h5_write_contracted_shell_archive_from_wfx(
                 g_basis, "electronic_large", "AIM Large Basis Shell", buf, end, n_atoms);
        double *gnu = (double *)calloc((size_t)n_atoms, sizeof(double));
        if (ok && gnu && aim_h5_block_reals_span(buf, end, "Nuclear Gaussian Exponents", (size_t)n_atoms, gnu)) {
            ok = aim_h5_h5_put_f64_arr(g_geom, "nuclear_gaussian_exponents", 1, da, gnu);
        }
        free(gnu);
        char nuc_mod[64] = {0};
        if (ok && aim_h5_copy_trimmed_tag(buf, end, "Nuclear Charge Distribution", nuc_mod, sizeof(nuc_mod))) {
            ok = aim_h5_h5_put_str_scalar(g_geom, "nuclear_charge_model", nuc_mod);
        }
        if (ok) ok = aim_h5_store_potential_family(g_geom, buf, end);
    }
    free(Z); free(at_num); free(xyz); free(lc0); free(lt); free(llx); free(lly); free(llz); free(le);

    if (ok && n_prim_s > 0) {
        int32_t *sc0 = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *st = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *slx = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *sly = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        int32_t *slz = (int32_t *)calloc((size_t)n_prim_s, sizeof(int32_t));
        double *se = (double *)calloc((size_t)n_prim_s, sizeof(double));
        ok = sc0 && st && slx && sly && slz && se &&
             aim_h5_block_ints_span(buf, end, "Small Component Primitive Centers", (size_t)n_prim_s, sc0) &&
             aim_h5_block_ints_span(buf, end, "Small Component Primitive Types", (size_t)n_prim_s, st) &&
             aim_h5_block_reals_span(buf, end, "Small Component Primitive Exponents", (size_t)n_prim_s, se);
        if (ok) {
            int has_sl = aim_h5_find_tag_span(buf, end, "Small Component Primitive Exponents Lx Ly Lz", NULL) != NULL;
            int32_t *tmp_sl = has_sl ? (int32_t *)calloc(3u * (size_t)n_prim_s, sizeof(int32_t)) : NULL;
            if (has_sl && (!tmp_sl || !aim_h5_block_ints_span(buf, end, "Small Component Primitive Exponents Lx Ly Lz",
                                                             3u * (size_t)n_prim_s, tmp_sl))) {
                ok = 0;
            }
            for (int32_t i = 0; ok && i < n_prim_s; ++i) {
                if (sc0[i] < 1 || sc0[i] > n_atoms) { ok = 0; break; }
                sc0[i] -= 1;
                int32_t e[3] = {0, 0, 0};
                if (has_sl) {
                    e[0] = tmp_sl[3 * (size_t)i + 0]; e[1] = tmp_sl[3 * (size_t)i + 1]; e[2] = tmp_sl[3 * (size_t)i + 2];
                } else if (aim_keith_type_to_lxyz(st[i], e) != AIM_OK) {
                    ok = 0;
                    break;
                }
                slx[i] = e[0]; sly[i] = e[1]; slz[i] = e[2];
            }
            free(tmp_sl);
            if (ok) ok = aim_h5_write_unrolled_prims(g_basis, "electronic_small", n_prim_s, sc0, slx, sly, slz, se, NULL);
        }
        free(sc0); free(st); free(slx); free(sly); free(slz); free(se);
    }
    if (ok) {
        ok = aim_h5_write_contracted_shell_archive_from_wfx(
            g_basis, "electronic_small", "AIM Small Basis Shell", buf, end, n_atoms);
    }

    if (ok) {
        char title[256] = "AIM 4c Wavefunction", kw[128] = "GTO", model[128] = "Dirac-Coulomb";
        char ham[64] = {0}, ksm[32] = {0}, pga_ver[128] = {0}, aim_ver[128] = {0};
        double net_chg = 0.0, etot = NAN, vir = NAN, scf_conv = 0.0;
        int32_t na = 0, nb = 0, mult = 1, npert = 0;
        (void)aim_h5_copy_trimmed_tag(buf, end, "Title", title, sizeof(title));
        (void)aim_h5_copy_trimmed_tag(buf, end, "Keywords", kw, sizeof(kw));
        (void)aim_h5_copy_trimmed_tag(buf, end, "Model", model, sizeof(model));
        aim_wfx_hamiltonian(buf, ham, sizeof(ham));
        (void)aim_h5_copy_trimmed_tag(buf, end, "Kramers Symmetry Mode", ksm, sizeof(ksm));
        (void)aim_h5_copy_trimmed_tag(buf, end, "PGA Extended WFX Version", pga_ver, sizeof(pga_ver));
        (void)aim_h5_copy_trimmed_tag(buf, end, "AIM Extended WFX Version", aim_ver, sizeof(aim_ver));
        (void)aim_h5_block_reals_span(buf, end, "Net Charge", 1, &net_chg);
        const char *energy_tag = "Energy = T + Vne + Vee + Vnn";
        const char *virial_tag = "Virial Ratio (-V/T)";
        int has_energy = aim_h5_find_tag_span(buf, end, energy_tag, NULL) != NULL;
        int has_virial = aim_h5_find_tag_span(buf, end, virial_tag, NULL) != NULL;
        int has_scf_conv = strstr(buf, "<AIM SCF Density Convergence>") != NULL;

        (void)aim_h5_h5_put_str_attr(fid, "title", title);
        ok = aim_h5_h5_put_str_scalar(g_sys, "title", title) &&
             aim_h5_h5_put_str_scalar(g_sys, "keywords", kw) &&
             aim_h5_h5_put_str_scalar(g_sys, "model", model) &&
             aim_h5_h5_put_f64_scalar(g_sys, "net_charge", net_chg) &&
             aim_h5_h5_put_f64_scalar(g_sys, "n_electrons", n_elec_d) &&
             (!has_energy || (aim_h5_block_reals_span(buf, end, energy_tag, 1, &etot) &&
                              isfinite(etot) && aim_h5_h5_put_f64_scalar(g_sys, "energy_hartree", etot))) &&
             (!has_virial || (aim_h5_block_reals_span(buf, end, virial_tag, 1, &vir) &&
                              isfinite(vir) && aim_h5_h5_put_f64_scalar(g_sys, "virial_ratio", vir))) &&
             (!has_scf_conv || (aim_h5_block_reals_span(buf, end, "AIM SCF Density Convergence", 1, &scf_conv) &&
                                isfinite(scf_conv) && scf_conv > 0.0)) &&
             aim_h5_h5_put_f64_scalar(g_sys, "scf_density_convergence", scf_conv) &&
             aim_h5_h5_put_i32_scalar(g_sys, "is_four_component", aim_wfx_is_four_component(buf)) &&
             aim_h5_h5_put_i32_scalar(g_sys, "is_spinor", 1) &&
             aim_h5_h5_put_i32_scalar(g_sys, "is_spin_free", 0) &&
             aim_h5_h5_put_f64_scalar(g_sys, "c_au", c_au);
        if (ok && aim_h5_block_ints_span(buf, end, "Number of Alpha Electrons", 1, &na)) {
            ok = aim_h5_h5_put_i32_scalar(g_sys, "n_alpha_electrons", na);
        }
        if (ok && aim_h5_block_ints_span(buf, end, "Number of Beta Electrons", 1, &nb)) {
            ok = aim_h5_h5_put_i32_scalar(g_sys, "n_beta_electrons", nb);
        }
        if (ok && aim_h5_block_ints_span(buf, end, "Electronic Spin Multiplicity", 1, &mult)) {
            ok = aim_h5_h5_put_i32_scalar(g_sys, "multiplicity", mult);
        }
        if (ok && aim_h5_block_ints_span(buf, end, "Number of Perturbations", 1, &npert)) {
            ok = aim_h5_h5_put_i32_scalar(g_sys, "n_perturbations", npert);
        }
        if (ok) ok = aim_h5_store_xc_functional(g_sys, buf, end);
        if (ok) ok = aim_h5_store_xc_definition(g_sys, buf, end);
        if (ok) ok = aim_h5_store_native_operator(g_sys, buf, end);
        if (ok && ham[0]) ok = aim_h5_h5_put_str_scalar(g_sys, "relativistic_hamiltonian", ham);
        if (ok && ksm[0]) ok = aim_h5_h5_put_str_scalar(g_sys, "kramers_symmetry_mode", ksm);
        if (ok && pga_ver[0]) ok = aim_h5_h5_put_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver);
        if (ok && aim_ver[0]) ok = aim_h5_h5_put_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver);
        if (ok && strstr(buf, "<AIM Pair Density Unavailable>")) {
            ok = aim_h5_h5_put_i32_scalar(g_sys, "pair_density_unavailable", 1);
        }
        if (ok) (void)aim_h5_h5_put_str_scalar(g_meta, "wfx_source_tag", pga_ver[0] ? pga_ver : aim_ver);
    }

    /* Optional scalar projection MOs in 4c WFX */
    if (ok) {
        int32_t nmo = 0;
        if (aim_h5_block_ints_span(buf, end, "Number of Occupied Molecular Orbitals", 1, &nmo) && nmo > 0) {
            if ((uint64_t)nmo * (uint64_t)n_prim_l > len) return 0;
            const char *mc_c = NULL;
            const char *mc_b = aim_h5_find_tag_span(buf, end, "Molecular Orbital Primitive Coefficients", &mc_c);
            double *occ = (double *)calloc((size_t)nmo, sizeof(double));
            double *ene = (double *)calloc((size_t)nmo, sizeof(double));
            double *coef = (double *)calloc((size_t)nmo * (size_t)n_prim_l, sizeof(double));
            if (occ && coef && mc_b && mc_c &&
                aim_h5_block_reals_span(buf, end, "Molecular Orbital Occupation Numbers", (size_t)nmo, occ)) {
                const char *cur = mc_b;
                int mok = 1;
                for (int32_t im = 0; mok && im < nmo; ++im) {
                    int32_t mn = 0;
                    const char *mn_c = NULL;
                    const char *mn_b = aim_h5_find_tag_span(cur, mc_c, "MO Number", &mn_c);
                    if (!mn_b || !mn_c) { mok = 0; break; }
                    const char *mcur = mn_b;
                    if (!aim_h5_read_ints_cur(&mcur, mn_c, 1, &mn)) { mok = 0; break; }
                    cur = mn_c + 12; /* past </MO Number> */
                    if (!aim_h5_read_reals_cur(&cur, mc_c, (size_t)n_prim_l, coef + (size_t)im * (size_t)n_prim_l)) {
                        mok = 0;
                        break;
                    }
                }
                if (mok) {
                    hsize_t d_no[1] = {(hsize_t)nmo};
                    hsize_t d_mc[2] = {(hsize_t)nmo, (hsize_t)n_prim_l};
                    ok = aim_h5_h5_put_i32_scalar(g_orb, "mo_count", nmo) &&
                         aim_h5_h5_put_f64_arr(g_orb, "occupations", 1, d_no, occ) &&
                         aim_h5_h5_put_f64_arr(g_orb, "prim_coeffs_re", 2, d_mc, coef);
                    if (ok && ene &&
                        aim_h5_block_reals_span(buf, end, "Molecular Orbital Energies", (size_t)nmo, ene)) {
                        ok = aim_h5_h5_put_f64_arr(g_orb, "energies_hartree", 1, d_no, ene);
                    }
                } else {
                    ok = 0;
                }
            }
            free(occ); free(ene); free(coef);
        }
    }

    /* 4c Quaternion Kramers Spinor Basis -> /orbitals/spinor_basis */
    if (ok) {
        const char *spb_c = NULL;
        const char *spb = aim_h5_find_tag_span(buf, end, "Quaternion Kramers Spinor Basis", &spb_c);
        if (!spb || !spb_c) {
            ok = 0;
        } else {
            ok = aim_h5_h5_put_i32_scalar(g_orb, "n_spinors", n_spinors) &&
                 aim_h5_h5_put_i32_scalar(g_orb, "n_kramers_pairs", n_kp);
            hid_t gspb = ok ? aim_h5_h5_group_create(g_orb, "spinor_basis") : -1;
            if (gspb < 0) {
                ok = 0;
            } else {
                int32_t *pair_idx = (int32_t *)calloc((size_t)n_spinors, sizeof(int32_t));
                int32_t *kpartner = (int32_t *)calloc((size_t)n_spinors, sizeof(int32_t));
                int32_t *sclass   = (int32_t *)calloc((size_t)n_spinors, sizeof(int32_t));
                double  *s_ene    = (double *)calloc((size_t)n_spinors, sizeof(double));
                double  *s_occ    = (double *)calloc((size_t)n_spinors, sizeof(double));
                double  *l_ab     = (double *)calloc((size_t)n_spinors * (size_t)n_prim_l * 4u, sizeof(double));
                double  *s_ab     = (n_prim_s > 0)
                    ? (double *)calloc((size_t)n_spinors * (size_t)n_prim_s * 4u, sizeof(double))
                    : NULL;
                ok = pair_idx && kpartner && sclass && s_ene && s_occ && l_ab && (n_prim_s == 0 || s_ab);
                const char *cur = spb;
                for (int32_t s = 0; ok && s < n_spinors; ++s) {
                    const char *sn_c = NULL;
                    const char *sn_b = aim_h5_find_tag_span(cur, spb_c, "Spinor Number", &sn_c);
                    if (!sn_b || !sn_c) { ok = 0; break; }
                    const char *after_sn = sn_c + strlen("</Spinor Number>");
                    const char *next_sn = strstr(after_sn, "<Spinor Number>");
                    const char *blk_end = (next_sn && next_sn < spb_c) ? next_sn : spb_c;
                    const char *lc_c = NULL;
                    const char *lc_b = aim_h5_find_tag_span(after_sn, blk_end, "Large Spinor AlphaRe AlphaIm BetaRe BetaIm", &lc_c);
                    if (!lc_b || !lc_c) { ok = 0; break; }
                    const char *hdr_end = strstr(after_sn, "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>");
                    const char *hcur = after_sn;
                    int32_t pi1 = s / 2 + 1, kp1 = (s % 2 == 0) ? 1 : -1, sc = 0;
                    double ee = 0.0, oo = 0.0;
                    if (hdr_end && hdr_end > after_sn) {
                        int32_t tmp_i[2] = {0, 0};
                        double tmp_r[2] = {0.0, 0.0};
                        if (aim_h5_read_ints_cur(&hcur, hdr_end, 2, tmp_i) &&
                            aim_h5_read_reals_allow_unavail_cur(&hcur, hdr_end, 2, tmp_r)) {
                            pi1 = tmp_i[0];
                            kp1 = tmp_i[1];
                            ee = tmp_r[0];
                            oo = tmp_r[1];
                            (void)aim_h5_read_ints_cur(&hcur, hdr_end, 1, &sc);
                        }
                    }
                    pair_idx[s] = (pi1 > 0) ? (pi1 - 1) : (s / 2);
                    kpartner[s] = kp1;
                    s_ene[s] = ee;
                    s_occ[s] = oo;
                    sclass[s] = sc;
                    const char *lcur = lc_b;
                    if (!aim_h5_read_reals_cur(&lcur, lc_c, 4u * (size_t)n_prim_l,
                                              l_ab + (size_t)s * (size_t)n_prim_l * 4u)) {
                        ok = 0;
                        break;
                    }
                    if (n_prim_s > 0) {
                        const char *sc_c = NULL;
                        const char *sc_b = aim_h5_find_tag_span(after_sn, blk_end, "Small Spinor AlphaRe AlphaIm BetaRe BetaIm", &sc_c);
                        const char *scur = sc_b;
                        if (!sc_b || !sc_c ||
                            !aim_h5_read_reals_cur(&scur, sc_c, 4u * (size_t)n_prim_s,
                                                  s_ab + (size_t)s * (size_t)n_prim_s * 4u)) {
                            ok = 0;
                            break;
                        }
                    }
                    cur = blk_end;
                }
                if (ok) {
                    hsize_t ds1[1] = {(hsize_t)n_spinors};
                    hsize_t d_la[3] = {(hsize_t)n_spinors, (hsize_t)n_prim_l, 4};
                    ok = aim_h5_h5_put_i32_arr(gspb, "pair_index", 1, ds1, pair_idx) &&
                         aim_h5_h5_put_i32_arr(gspb, "kramers_partner", 1, ds1, kpartner) &&
                         aim_h5_h5_put_f64_arr(gspb, "energies_hartree", 1, ds1, s_ene) &&
                         aim_h5_h5_put_f64_arr(gspb, "occupations", 1, ds1, s_occ) &&
                         aim_h5_h5_put_i32_arr(gspb, "shell_class", 1, ds1, sclass) &&
                         aim_h5_h5_put_f64_arr(gspb, "large_alpha_beta_re_im", 3, d_la, l_ab);
                    if (ok && n_prim_s > 0 && s_ab) {
                        hsize_t d_sa[3] = {(hsize_t)n_spinors, (hsize_t)n_prim_s, 4};
                        ok = aim_h5_h5_put_f64_arr(gspb, "small_alpha_beta_re_im", 3, d_sa, s_ab);
                    }
                }
                free(pair_idx); free(kpartner); free(sclass); free(s_ene); free(s_occ); free(l_ab); free(s_ab);
                H5Gclose(gspb);
            }
        }
    }

    /* 4c Kramers State Specific Spinor 1-RDMs -> /rdm/kramers_1rdm */
    if (ok) {
        const char *sec_c = NULL;
        const char *sec_b = aim_h5_find_tag_span(buf, end, "Kramers State Specific Spinor 1-RDMs", &sec_c);
        if (sec_b && sec_c) {
            int32_t nblk = 0;
            const char *cur = sec_b;
            while (cur < sec_c) {
                const char *bc = NULL;
                const char *bb = aim_h5_find_tag_span(cur, sec_c, "KRDM Block", &bc);
                if (!bb || !bc) break;
                ++nblk;
                cur = bc + strlen("</KRDM Block>");
            }
            if (nblk > 0) {
                hid_t gk1 = aim_h5_h5_group_create(g_rdm, "kramers_1rdm");
                if (gk1 < 0) {
                    ok = 0;
                } else {
                    size_t nmat = 0;
                    int fits = aim_h5_block_size((size_t)(sec_c - sec_b) / (size_t)nblk, n_spinors, 2, &nmat);
                    int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                    int32_t *dim_a = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                    char *kbuf = (char *)calloc((size_t)nblk * 64u, 1u);
                    double *dre = fits ? calloc((size_t)nblk * nmat, sizeof(double)) : NULL;
                    double *dim = fits ? calloc((size_t)nblk * nmat, sizeof(double)) : NULL;
                    ok = st_idx && dim_a && kbuf && dre && dim;
                    cur = sec_b;
                    for (int32_t b = 0; ok && b < nblk; ++b) {
                        const char *bc = NULL;
                        const char *bb = aim_h5_find_tag_span(cur, sec_c, "KRDM Block", &bc);
                        if (!bb || !bc) { ok = 0; break; }
                        const char *hcur = bb;
                        int32_t sv = 0, dv = 0;
                        char kd_tok[64];
                        if (!aim_h5_read_ints_cur(&hcur, bc, 1, &sv) ||
                            !aim_h5_read_token_cur(&hcur, bc, kd_tok, sizeof(kd_tok)) ||
                            !aim_h5_read_ints_cur(&hcur, bc, 1, &dv)) {
                            ok = 0;
                            break;
                        }
                        if (sv < 1 || dv != n_spinors) { ok = 0; break; }
                        st_idx[b] = sv - 1;
                        dim_a[b] = dv;
                        (void)snprintf(kbuf + (size_t)b * 64u, 64u, "%s", kd_tok);
                        if (!aim_h5_block_reals_span(hcur, bc, "Real Part", nmat, dre + (size_t)b * nmat) ||
                            !aim_h5_block_reals_span(hcur, bc, "Imag Part", nmat, dim + (size_t)b * nmat)) {
                            ok = 0;
                            break;
                        }
                        cur = bc + strlen("</KRDM Block>");
                    }
                    if (ok) {
                        hsize_t db1[1] = {(hsize_t)nblk};
                        hsize_t dm3[3] = {(hsize_t)nblk, (hsize_t)n_spinors, (hsize_t)n_spinors};
                        ok = aim_h5_h5_put_i32_scalar(gk1, "block_count", nblk) &&
                             aim_h5_h5_put_i32_arr(gk1, "state_index", 1, db1, st_idx) &&
                             aim_h5_h5_put_str_arr(gk1, "kind", (size_t)nblk, 64u, kbuf) &&
                             aim_h5_h5_put_i32_arr(gk1, "dimension", 1, db1, dim_a) &&
                             aim_h5_h5_put_f64_arr(gk1, "re", 3, dm3, dre) &&
                             aim_h5_h5_put_f64_arr(gk1, "im", 3, dm3, dim);
                    }
                    free(st_idx); free(dim_a); free(kbuf); free(dre); free(dim);
                    H5Gclose(gk1);
                }
            }
        }
    }

    /* 4c Kramers State Specific Active 2-RDMs -> /rdm/kramers_active_2rdm */
    if (ok) {
        const char *sec_c = NULL;
        const char *sec_b = aim_h5_find_tag_span(buf, end, "Kramers State Specific Active 2-RDMs", &sec_c);
        if (sec_b && sec_c) {
            int32_t hdr[3] = {0, 0, 0};
            const char *cur = sec_b;
            if (!aim_h5_read_ints_cur(&cur, sec_c, 3, hdr) || hdr[1] < 0 || hdr[2] != n_spinors) {
                ok = 0;
            } else if (hdr[1] > 0) {
                int32_t n_roots = hdr[0], n_act = hdr[1], n_sp_h = hdr[2];
                int32_t *amap = (int32_t *)calloc((size_t)n_act, sizeof(int32_t));
                if (!amap || !aim_h5_block_ints_span(cur, sec_c, "Active Spinor Map", (size_t)n_act, amap) ||
                    !aim_h5_valid_indices(amap, (size_t)n_act, 1, n_spinors)) {
                    ok = 0;
                } else {
                    for (int32_t u = 0; u < n_act; ++u) amap[u] -= 1;
                    int32_t nblk = 0;
                    const char *bcur = cur;
                    while (bcur < sec_c) {
                        const char *bc = NULL;
                        const char *bb = aim_h5_find_tag_span(bcur, sec_c, "K2RDM Block", &bc);
                        if (!bb || !bc) break;
                        ++nblk;
                        bcur = bc + strlen("</K2RDM Block>");
                    }
                    hid_t gk2 = aim_h5_h5_group_create(g_rdm, "kramers_active_2rdm");
                    if (gk2 < 0) {
                        ok = 0;
                    } else {
                        size_t n4 = 0;
                        int fits = !nblk || aim_h5_block_size((size_t)(sec_c - cur) / (size_t)nblk, n_act, 4, &n4);
                        hsize_t dam[1] = {(hsize_t)n_act};
                        ok = fits && aim_h5_h5_put_i32_scalar(gk2, "n_roots", n_roots) &&
                             aim_h5_h5_put_i32_scalar(gk2, "n_active", n_act) &&
                             aim_h5_h5_put_i32_scalar(gk2, "n_spinors", n_sp_h) &&
                             aim_h5_h5_put_i32_arr(gk2, "active_spinor_map", 1, dam, amap) &&
                             aim_h5_h5_put_i32_scalar(gk2, "block_count", nblk);
                        if (ok && nblk > 0) {
                            int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                            char *kbuf = (char *)calloc((size_t)nblk * 64u, 1u);
                            double *kre = (double *)calloc((size_t)nblk * n4, sizeof(double));
                            double *kim = (double *)calloc((size_t)nblk * n4, sizeof(double));
                            ok = st_idx && kbuf && kre && kim;
                            bcur = cur;
                            for (int32_t b = 0; ok && b < nblk; ++b) {
                                const char *bc = NULL;
                                const char *bb = aim_h5_find_tag_span(bcur, sec_c, "K2RDM Block", &bc);
                                if (!bb || !bc) { ok = 0; break; }
                                const char *hcur = bb;
                                int32_t sv = 0, dv = 0;
                                char kd_tok[64];
                                if (!aim_h5_read_ints_cur(&hcur, bc, 1, &sv) ||
                                    !aim_h5_read_token_cur(&hcur, bc, kd_tok, sizeof(kd_tok)) ||
                                    !aim_h5_read_ints_cur(&hcur, bc, 1, &dv)) {
                                    ok = 0;
                                    break;
                                }
                                if (sv < 1 || dv != n_act) { ok = 0; break; }
                                st_idx[b] = sv - 1;
                                (void)snprintf(kbuf + (size_t)b * 64u, 64u, "%s", kd_tok);
                                if (!aim_h5_block_reals_span(hcur, bc, "Real Part", n4, kre + (size_t)b * n4) ||
                                    !aim_h5_block_reals_span(hcur, bc, "Imag Part", n4, kim + (size_t)b * n4)) {
                                    ok = 0;
                                    break;
                                }
                                bcur = bc + strlen("</K2RDM Block>");
                            }
                            if (ok) {
                                hsize_t db1[1] = {(hsize_t)nblk};
                                hsize_t d2r[2] = {(hsize_t)nblk, (hsize_t)n4};
                                ok = aim_h5_h5_put_i32_arr(gk2, "state_index", 1, db1, st_idx) &&
                                     aim_h5_h5_put_str_arr(gk2, "kind", (size_t)nblk, 64u, kbuf) &&
                                     aim_h5_h5_put_f64_arr(gk2, "re", 2, d2r, kre) &&
                                     aim_h5_h5_put_f64_arr(gk2, "im", 2, d2r, kim);
                                /* <AIM Active 2-RDM Provenance>: whether the rest of the space is reconstructed */
                                if (ok) ok = aim_h5_put_pair_provenance(gk2, buf, end, (size_t)nblk, st_idx, kbuf, 64u);
                            }
                            free(st_idx); free(kbuf); free(kre); free(kim);
                        }
                        H5Gclose(gk2);
                    }
                }
                free(amap);
            }
        }
    }

    /* Optional COSCI / KR-SA-GASSCF / State Ensemble provenance tags preserved natively */
    if (ok) {
        static const struct { const char *tag; const char *ds; } prov_tags[] = {
            { "COSCI TRDM Density Provenance", "cosci_trdm_provenance_wfx" },
            { "State Ensemble Metadata", "state_ensemble_wfx" },
            { "KR-SA-GASSCF Convergence", "kr_sa_gasscf_convergence_wfx" },
            { "GAS Subspace Specification", "gas_subspace_wfx" },
            { "Kramers Transition Spinor 1-RDMs", "kramers_transition_1rdm_wfx" }
        };
        for (size_t it = 0; ok && it < sizeof(prov_tags) / sizeof(prov_tags[0]); ++it) {
            const char *tc = NULL;
            const char *tb = aim_h5_find_tag_span(buf, end, prov_tags[it].tag, &tc);
            if (tb && tc && tc >= tb) {
                hsize_t du[1] = {(hsize_t)(tc - tb)};
                if (du[0] > 0) {
                    ok = aim_h5_h5_put_u8_arr(g_rdm, prov_tags[it].ds, 1, du, (const uint8_t *)tb);
                }
            }
        }
    }

    /* The scalar and spinor WFX records share the same field, time, and
     * velocity blocks. Keep their native HDF representation identical. */
    if (ok) {
        aim_wfn *fields = calloc(1, sizeof(*fields));
        if (!fields) return 0;
        fields->n_atoms = n_atoms;
        aim_em_target em = aim_wfx_bind_wfn_em(fields);
        ok = aim_wfx_parse_em_extensions(buf, len, &em) == AIM_OK && aim_h5_write_wfn_fields(g_fields, fields);
        if (ok && fields->nuclear_vel) {
            hsize_t shape[2] = {(hsize_t)n_atoms, 3};
            ok = aim_h5_h5_put_f64_arr(g_geom, "nuclear_velocities_au", 2, shape, fields->nuclear_vel);
        }
        aim_wfn_destroy(fields);
    }
    if (ok) ok = aim_h5_put_spin_free_image(g_sys, g_orb, g_rdm, buf, end, n_prim_l);
    (void)g_resp;
    return ok;
}

/* <Extended MO Count> and <Extended MO Primitive Coefficients> -> /orbitals/extended_mo_count and extended_prim_coeffs_re.
 * Nothing to write is success. */
static int aim_h5_put_extended_mos(hid_t g_orb, const char *buf, const char *end, int32_t n_prims)
{
    int ok = 1;
    /* Optional Extended MO Primitive Coefficients + State Specific 1-RDMs */
    int32_t n_ext = 0;
    const char *ec_c = NULL;
    const char *ec_b = aim_h5_find_tag_span(buf, end, "Extended MO Primitive Coefficients", &ec_c);
    if (ok && ec_b && ec_c && aim_h5_block_ints_span(buf, end, "Extended MO Count", 1, &n_ext) && n_ext > 0) {
        double *ecoef = (double *)calloc((size_t)n_ext * (size_t)n_prims, sizeof(double));
        if (!ecoef) {
            ok = 0;
        } else {
            const char *cur = ec_b;
            for (int32_t im = 0; ok && im < n_ext; ++im) {
                const char *mn_c = NULL;
                const char *mn_b = aim_h5_find_tag_span(cur, ec_c, "MO Number", &mn_c);
                int32_t mn = 0;
                if (!mn_b || !mn_c) { ok = 0; break; }
                const char *mcur = mn_b;
                if (!aim_h5_read_ints_cur(&mcur, mn_c, 1, &mn)) { ok = 0; break; }
                cur = mn_c + strlen("</MO Number>");
                if (!aim_h5_read_reals_cur(&cur, ec_c, (size_t)n_prims,
                                          ecoef + (size_t)im * (size_t)n_prims)) {
                    ok = 0;
                    break;
                }
            }
            if (ok) {
                hsize_t d_ex[2] = {(hsize_t)n_ext, (hsize_t)n_prims};
                ok = aim_h5_h5_put_i32_scalar(g_orb, "extended_mo_count", n_ext) &&
                     aim_h5_h5_put_f64_arr(g_orb, "extended_prim_coeffs_re", 2, d_ex, ecoef);
            }
            free(ecoef);
        }
    }
    return ok;
}

/* The dimension of the extended orbitals of a file: <Extended MO Count>, else the fallback. */
static int32_t aim_h5_extended_dimension(const char *buf, const char *end, int32_t fallback)
{
    int32_t n_ext_dim = 0;
    (void)aim_h5_block_ints_span(buf, end, "Extended MO Count", 1, &n_ext_dim);
    return n_ext_dim > 0 ? n_ext_dim : fallback;
}

/* <State Specific 1-RDMs> -> /rdm/state_specific_1rdm. Nothing to write is success. */
static int aim_h5_put_state_specific_1rdm(hid_t g_rdm, const char *buf, const char *end, int32_t n_ext_dim)
{
    int ok = 1;
    /* /rdm: State Specific 1-RDMs */
    const char *ss_c = NULL;
    const char *ss_b = aim_h5_find_tag_span(buf, end, "State Specific 1-RDMs", &ss_c);
    if (ss_b && ss_c) {
        int32_t nblk = 0;
        const char *cur = ss_b;
        while (cur < ss_c) {
            const char *bc = NULL;
            const char *bb = aim_h5_find_tag_span(cur, ss_c, "RDM Block", &bc);
            if (!bb || !bc) break;
            ++nblk;
            cur = bc + strlen("</RDM Block>");
        }
        if (nblk > 0) {
            hid_t gss = aim_h5_h5_group_create(g_rdm, "state_specific_1rdm");
            if (gss < 0) {
                ok = 0;
            } else {
                size_t n2 = 0;
                int fits = aim_h5_block_size((size_t)(ss_c - ss_b) / (size_t)nblk, n_ext_dim, 2, &n2);
                int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                char *kbuf = (char *)calloc((size_t)nblk * 32u, 1u);
                double *mats = fits ? calloc((size_t)nblk * n2, sizeof(double)) : NULL;
                ok = st_idx && kbuf && mats;
                cur = ss_b;
                for (int32_t b = 0; ok && b < nblk; ++b) {
                    const char *bc = NULL;
                    const char *bb = aim_h5_find_tag_span(cur, ss_c, "RDM Block", &bc);
                    if (!bb || !bc) { ok = 0; break; }
                    const char *hcur = bb;
                    int32_t sv = 0;
                    char kd_tok[32];
                    if (!aim_h5_read_ints_cur(&hcur, bc, 1, &sv) ||
                        !aim_h5_read_token_cur(&hcur, bc, kd_tok, sizeof(kd_tok))) {
                        ok = 0;
                        break;
                    }
                    if (sv < 1) { ok = 0; break; }
                    st_idx[b] = sv - 1;
                    (void)snprintf(kbuf + (size_t)b * 32u, 32u, "%s", kd_tok);
                    /* Advance to end of header line in case extra token was present */
                    const char *nl = strchr(hcur, '\n');
                    if (nl && nl < bc) hcur = nl + 1;
                    if (!aim_h5_read_reals_cur(&hcur, bc, n2, mats + (size_t)b * n2)) {
                        ok = 0;
                        break;
                    }
                    cur = bc + strlen("</RDM Block>");
                }
                if (ok) {
                    hsize_t db1[1] = {(hsize_t)nblk};
                    hsize_t dm3[3] = {(hsize_t)nblk, (hsize_t)n_ext_dim, (hsize_t)n_ext_dim};
                    ok = aim_h5_h5_put_i32_scalar(gss, "block_count", nblk) &&
                         aim_h5_h5_put_i32_scalar(gss, "dimension", n_ext_dim) &&
                         aim_h5_h5_put_i32_arr(gss, "state_index", 1, db1, st_idx) &&
                         aim_h5_h5_put_str_arr(gss, "kind", (size_t)nblk, 32u, kbuf) &&
                         aim_h5_h5_put_f64_arr(gss, "matrices", 3, dm3, mats);
                }
                free(st_idx); free(kbuf); free(mats);
                H5Gclose(gss);
            }
        }
    }
    return ok;
}

/* <Active 2-RDMs> -> /rdm/active_2rdm. Nothing to write is success. with_provenance: the file's <AIM Active 2-RDM Provenance>
 * describes these blocks (0 for the scalar image of a spinor state, whose record describes the spinor pair block). */
static int aim_h5_put_active_2rdm(hid_t g_rdm, const char *buf, const char *end, int32_t n_ext_dim, int with_provenance)
{
    int ok = 1;
    /* /rdm: Active 2-RDMs */
    const char *a2_c = NULL;
    const char *a2_b = aim_h5_find_tag_span(buf, end, "Active 2-RDMs", &a2_c);
    if (ok && a2_b && a2_c) {
        const char *cur = a2_b;
        int32_t n_act = -1;
        if (!aim_h5_read_ints_cur(&cur, a2_c, 1, &n_act) || n_act < 0 || n_act > 200) {
            ok = 0;
        } else {
            hid_t ga2 = aim_h5_h5_group_create(g_rdm, "active_2rdm");
            if (ga2 < 0) {
                ok = 0;
            } else {
                ok = aim_h5_h5_put_i32_scalar(ga2, "n_active", n_act);
                if (ok && n_act > 0) {
                    int32_t *aidx = (int32_t *)calloc((size_t)n_act, sizeof(int32_t));
                    if (!aidx || !aim_h5_read_ints_cur(&cur, a2_c, (size_t)n_act, aidx) ||
                        !aim_h5_valid_indices(aidx, (size_t)n_act, 1, n_ext_dim)) {
                        ok = 0;
                    } else {
                        for (int32_t u = 0; u < n_act; ++u) aidx[u] -= 1;
                        hsize_t da[1] = {(hsize_t)n_act};
                        ok = aim_h5_h5_put_i32_arr(ga2, "active_mo_indices", 1, da, aidx);
                        if (ok) {
                            int32_t nblk = 0;
                            const char *bcur = cur;
                            while (bcur < a2_c) {
                                const char *bc = NULL;
                                const char *bb = aim_h5_find_tag_span(bcur, a2_c, "2RDM Block", &bc);
                                if (!bb || !bc) break;
                                ++nblk;
                                bcur = bc + strlen("</2RDM Block>");
                            }
                            ok = aim_h5_h5_put_i32_scalar(ga2, "block_count", nblk);
                            if (ok && nblk > 0) {
                                size_t n4 = 0;
                                int fits = aim_h5_block_size((size_t)(a2_c - cur) / (size_t)nblk, n_act, 4, &n4);
                                int32_t *st_idx = (int32_t *)calloc((size_t)nblk, sizeof(int32_t));
                                double *tens = fits ? calloc((size_t)nblk * n4, sizeof(double)) : NULL;
                                ok = st_idx && tens;
                                bcur = cur;
                                for (int32_t b = 0; ok && b < nblk; ++b) {
                                    const char *bc = NULL;
                                    const char *bb = aim_h5_find_tag_span(bcur, a2_c, "2RDM Block", &bc);
                                    if (!bb || !bc) { ok = 0; break; }
                                    const char *tcur = bb;
                                    int32_t sv = 0;
                                    if (!aim_h5_read_ints_cur(&tcur, bc, 1, &sv) || sv < 1 ||
                                        !aim_h5_read_reals_cur(&tcur, bc, n4, tens + (size_t)b * n4)) {
                                        ok = 0;
                                        break;
                                    }
                                    st_idx[b] = sv - 1;
                                    bcur = bc + strlen("</2RDM Block>");
                                }
                                if (ok) {
                                    hsize_t db1[1] = {(hsize_t)nblk};
                                    hsize_t dt2[2] = {(hsize_t)nblk, (hsize_t)n4};
                                    ok = aim_h5_h5_put_i32_arr(ga2, "state_index", 1, db1, st_idx) &&
                                         aim_h5_h5_put_f64_arr(ga2, "tensors", 2, dt2, tens);
                                    /* <AIM Active 2-RDM Provenance>: whether the rest of the space is reconstructed */
                                    if (ok && with_provenance)
                                        ok = aim_h5_put_pair_provenance(ga2, buf, end, (size_t)nblk, st_idx, NULL, 0u);
                                }
                                free(st_idx); free(tens);
                            }
                        }
                    }
                    free(aidx);
                }
                H5Gclose(ga2);
            }
        }
    }
    return ok;
}

/* <AIM Spin-Free Image> -> /system/spin_free_image_kind and spin_free_image_ordinal, with the scalar sections it declares
 * (the extended orbitals, the state-specific 1-RDM and the active pair) kept in their groups. A file without the declaration
 * writes nothing here. The reader returns them as the same tags, so that the declaration survives the container. */
static int aim_h5_put_spin_free_image(hid_t g_sys, hid_t g_orb, hid_t g_rdm, const char *buf, const char *end,
                                      int32_t n_prims)
{
    const char *c = NULL;
    const char *b = aim_h5_find_tag_span(buf, end, "AIM Spin-Free Image", &c);
    if (!b || !c) return 1;
    const char *cur = b;
    char kind[64];
    int32_t ordinal = 0;
    if (!aim_h5_read_token_cur(&cur, c, kind, sizeof(kind)) || !aim_h5_read_ints_cur(&cur, c, 1, &ordinal) || ordinal < 1)
        return 0;
    const int32_t n_ext_dim = aim_h5_extended_dimension(buf, end, 0);
    if (n_ext_dim <= 0) return 0;
    int ok = aim_h5_h5_put_str_scalar(g_sys, "spin_free_image_kind", kind) &&
             aim_h5_h5_put_i32_scalar(g_sys, "spin_free_image_ordinal", ordinal);
    if (ok) ok = aim_h5_put_extended_mos(g_orb, buf, end, n_prims);
    if (ok) ok = aim_h5_put_state_specific_1rdm(g_rdm, buf, end, n_ext_dim);
    if (ok) ok = aim_h5_put_active_2rdm(g_rdm, buf, end, n_ext_dim, 0);
    return ok;
}

static int aim_h5_write_scalar_or_wide(
    hid_t fid, hid_t g_geom, hid_t g_sys, hid_t g_basis, hid_t g_orb, hid_t g_rdm,
    hid_t g_fields, hid_t g_mc, hid_t g_meta, const char *buf, size_t len)
{
    const char *end = buf + len;
    int has_nuclei = (strstr(buf, "<Number of Nuclei>") != NULL);
    int has_mc = (strstr(buf, "<Non-BO Quantum Species>") != NULL);

    /* Validate & decode through libaim when electronic density exists */
    aim_wfn *wfn = NULL;
    int32_t fmt = AIM_FMT_UNKNOWN;
    if (has_nuclei || !has_mc) {
        int32_t wfn_st = AIM_OK;
        wfn = aim_wfx_load_wfn_buffer_internal(buf, len, &wfn_st);
        if (!wfn) return 0;
        if (!has_nuclei) {
            fmt = (strncmp(buf, "WIDE WFN", 8) == 0 || strstr(buf, "WIDE_WFN") != NULL)
                      ? AIM_FMT_WIDE_WFN
                      : AIM_FMT_WFN_CLASSIC;
        } else if (strstr(buf, "<AIM Extended WFX Version>")) {
            fmt = AIM_FMT_WFX_3_0;
        } else if (strstr(buf, "<PGA Extended WFX Version>")) {
            fmt = AIM_FMT_PGA_WFX_2_0;
        } else {
            fmt = AIM_FMT_WFX_1_0;
        }
    }

    int ok = 1;
    if (has_mc) {
        ok = aim_h5_write_multicomp_from_wfx(g_mc, buf, end);
    }
    if (!ok || !wfn) {
        if (wfn) aim_wfn_destroy(wfn);
        return ok;
    }

    const char *src_fmt_str = (fmt == AIM_FMT_WFN_CLASSIC) ? "WFN-Classic"
                            : (fmt == AIM_FMT_WIDE_WFN)    ? "Wide-WFN"
                            : (fmt == AIM_FMT_WFX_1_0)     ? "WFX-1.0"
                            : (fmt == AIM_FMT_PGA_WFX_2_0) ? "PGA-WFX-2.0"
                                                             : "AIM-WFX-3.0";
    /* the state of a Molden import keeps the format it came from, whatever text it travelled in */
    if (wfn->import.present && wfn->import.source_format[0]) src_fmt_str = wfn->import.source_format;
    (void)aim_h5_h5_put_str_attr(fid, "source_format", src_fmt_str);

    /* Determine raw primitive set & unfurled (lx, ly, lz) */
    int32_t n_atoms = wfn->n_atoms;
    int32_t n_prims = 0;
    int32_t n_mo_occ = wfn->n_no;
    int32_t *ctr0 = NULL, *lx = NULL, *ly = NULL, *lz = NULL;
    double *exps = NULL, *occ = NULL, *coef_re = NULL, *coef_im = NULL;
    char *spin_strs = NULL;

    if (has_nuclei) {
        int32_t p_npr = 0, p_nmo_o = 0;
        if (!aim_h5_block_ints_span(buf, end, "Number of Primitives", 1, &p_npr) ||
            !aim_h5_block_ints_span(buf, end, "Number of Occupied Molecular Orbitals", 1, &p_nmo_o) ||
            p_npr <= 0 || p_nmo_o <= 0) {
            ok = 0;
        } else {
            n_prims = p_npr;
            n_mo_occ = p_nmo_o;
            ctr0 = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            int32_t *ptyp = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            lx = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            ly = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            lz = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            exps = (double *)calloc((size_t)n_prims, sizeof(double));
            occ = (double *)calloc((size_t)n_mo_occ, sizeof(double));
            coef_re = (double *)calloc((size_t)n_mo_occ * (size_t)n_prims, sizeof(double));
            ok = ctr0 && ptyp && lx && ly && lz && exps && occ && coef_re &&
                 aim_h5_block_ints_span(buf, end, "Primitive Centers", (size_t)n_prims, ctr0) &&
                 aim_h5_block_ints_span(buf, end, "Primitive Types", (size_t)n_prims, ptyp) &&
                 aim_h5_block_reals_span(buf, end, "Primitive Exponents", (size_t)n_prims, exps) &&
                 aim_h5_block_reals_span(buf, end, "Molecular Orbital Occupation Numbers", (size_t)n_mo_occ, occ);
            if (ok) {
                int has_lxyz = aim_h5_find_tag_span(buf, end, "Primitive Exponents Lx Ly Lz", NULL) != NULL;
                int32_t *lxyz_file = has_lxyz ? (int32_t *)calloc(3u * (size_t)n_prims, sizeof(int32_t)) : NULL;
                if (has_lxyz && (!lxyz_file || !aim_h5_block_ints_span(buf, end, "Primitive Exponents Lx Ly Lz",
                                                                      3u * (size_t)n_prims, lxyz_file))) {
                    ok = 0;
                }
                for (int32_t ip = 0; ok && ip < n_prims; ++ip) {
                    ctr0[ip] -= 1;
                    if (has_lxyz) {
                        lx[ip] = lxyz_file[3 * (size_t)ip + 0];
                        ly[ip] = lxyz_file[3 * (size_t)ip + 1];
                        lz[ip] = lxyz_file[3 * (size_t)ip + 2];
                    } else if (wfn->nao == n_prims) {
                        /* Honor any d..i shell ordering repair performed during wfn load */
                        lx[ip] = wfn->terms[ip].exp_xyz[0];
                        ly[ip] = wfn->terms[ip].exp_xyz[1];
                        lz[ip] = wfn->terms[ip].exp_xyz[2];
                    } else {
                        int32_t e[3] = {0, 0, 0};
                        if (aim_keith_type_to_lxyz(ptyp[ip], e) != AIM_OK) { ok = 0; break; }
                        lx[ip] = e[0]; ly[ip] = e[1]; lz[ip] = e[2];
                    }
                }
                free(lxyz_file);
            }
            /* Parse exact MO coefficients block */
            if (ok) {
                const char *mc_c = NULL;
                const char *mc_b = aim_h5_find_tag_span(buf, end, "Molecular Orbital Primitive Coefficients", &mc_c);
                const char *cur = mc_b;
                if (!mc_b || !mc_c) ok = 0;
                for (int32_t im = 0; ok && im < n_mo_occ; ++im) {
                    const char *mn_c = NULL;
                    const char *mn_b = aim_h5_find_tag_span(cur, mc_c, "MO Number", &mn_c);
                    int32_t mn = 0;
                    if (!mn_b || !mn_c) { ok = 0; break; }
                    const char *mcur = mn_b;
                    if (!aim_h5_read_ints_cur(&mcur, mn_c, 1, &mn)) { ok = 0; break; }
                    cur = mn_c + strlen("</MO Number>");
                    if (!aim_h5_read_reals_cur(&cur, mc_c, (size_t)n_prims,
                                              coef_re + (size_t)im * (size_t)n_prims)) {
                        ok = 0;
                        break;
                    }
                }
                const char *mci_c = NULL;
                const char *mci_b = ok ? aim_h5_find_tag_span(buf, end, "Molecular Orbital Primitive Coefficients Imag", &mci_c) : NULL;
                if (ok && mci_b && mci_c) {
                    coef_im = (double *)calloc((size_t)n_mo_occ * (size_t)n_prims, sizeof(double));
                    if (!coef_im) ok = 0;
                    const char *icur = mci_b;
                    for (int32_t im = 0; ok && im < n_mo_occ; ++im) {
                        const char *mn_c = NULL;
                        const char *mn_b = aim_h5_find_tag_span(icur, mci_c, "MO Number", &mn_c);
                        int32_t mn = 0;
                        if (!mn_b || !mn_c) { ok = 0; break; }
                        const char *mcur = mn_b;
                        if (!aim_h5_read_ints_cur(&mcur, mn_c, 1, &mn)) { ok = 0; break; }
                        icur = mn_c + strlen("</MO Number>");
                        if (!aim_h5_read_reals_cur(&icur, mci_c, (size_t)n_prims,
                                                  coef_im + (size_t)im * (size_t)n_prims)) {
                            ok = 0;
                            break;
                        }
                    }
                }
            }
            free(ptyp);
        }
    } else {
        /* Classic .wfn or Wide-WFN: obtain unfolded raw Cartesian primitives + MOs from aim_wfn */
        int32_t *ptyp = NULL, *plxyz = NULL;
        n_prims = aim_wfx_unfold_raw_primitives_internal(wfn, &ctr0, &ptyp, &plxyz, &exps, &coef_re, &coef_im);
        free(ptyp);
        if (n_prims <= 0 || !plxyz) {
            free(plxyz);
            ok = 0;
        } else {
            lx = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            ly = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            lz = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
            occ = (double *)calloc((size_t)n_mo_occ, sizeof(double));
            if (!lx || !ly || !lz || !occ) {
                ok = 0;
            } else {
                for (int32_t i = 0; i < n_prims; ++i) {
                    lx[i] = plxyz[3 * (size_t)i + 0];
                    ly[i] = plxyz[3 * (size_t)i + 1];
                    lz[i] = plxyz[3 * (size_t)i + 2];
                }
                memcpy(occ, wfn->no_occ, (size_t)n_mo_occ * sizeof(double));
            }
            free(plxyz);
        }
    }

    if (ok) {
        /* /geometry */
        double *at_num = (double *)calloc((size_t)n_atoms, sizeof(double));
        if (!at_num) {
            ok = 0;
        } else {
            if (!has_nuclei || !aim_h5_block_reals_span(buf, end, "Atomic Numbers", (size_t)n_atoms, at_num)) {
                for (int32_t a = 0; a < n_atoms; ++a) at_num[a] = aim_h5_atomic_number_from_charge(wfn->atomic_Z[a]);
            }
            hsize_t da[1] = {(hsize_t)n_atoms};
            hsize_t dc[2] = {(hsize_t)n_atoms, 3};
            ok = aim_h5_h5_put_i32_scalar(g_geom, "n_atoms", n_atoms) &&
                 aim_h5_h5_put_f64_arr(g_geom, "atomic_numbers", 1, da, at_num) &&
                 aim_h5_h5_put_f64_arr(g_geom, "nuclear_charges", 1, da, wfn->atomic_Z) &&
                 aim_h5_h5_put_f64_arr(g_geom, "coordinates_bohr", 2, dc, wfn->atom_xyz);
            if (ok && wfn->nuclear_vel) {
                ok = aim_h5_h5_put_f64_arr(g_geom, "nuclear_velocities_au", 2, dc, wfn->nuclear_vel);
            }
            /* The nuclear charge model travels with the geometry, as the four-component converter stores it. */
            if (ok) {
                double *gnu = (double *)calloc((size_t)n_atoms, sizeof(double));
                char nuc_mod[64] = {0};
                int have_exponents = 0;
                if (!gnu) {
                    ok = 0;
                } else if (has_nuclei &&
                           aim_h5_block_reals_span(buf, end, "Nuclear Gaussian Exponents", (size_t)n_atoms, gnu)) {
                    have_exponents = 1;
                } else if (wfn->nuclear_zeta) {
                    memcpy(gnu, wfn->nuclear_zeta, (size_t)n_atoms * sizeof(double));
                    have_exponents = 1;
                }
                if (ok && have_exponents) ok = aim_h5_h5_put_f64_arr(g_geom, "nuclear_gaussian_exponents", 1, da, gnu);
                if (ok && has_nuclei && aim_h5_copy_trimmed_tag(buf, end, "Nuclear Charge Distribution",
                                                                nuc_mod, sizeof(nuc_mod))) {
                    ok = aim_h5_h5_put_str_scalar(g_geom, "nuclear_charge_model", nuc_mod);
                } else if (ok && wfn->nuclear_zeta) {
                    ok = aim_h5_h5_put_str_scalar(g_geom, "nuclear_charge_model", "GAUSSIAN");
                }
                if (ok && has_nuclei) ok = aim_h5_store_potential_family(g_geom, buf, end);
                free(gnu);
            }
            free(at_num);
        }
    }

    if (ok) {
        /* /system */
        char title[256] = "AIM Wavefunction", kw[128] = "GTO", model[128] = "Unknown";
        char pga_ver[128] = {0}, aim_ver[128] = {0};
        if (has_nuclei) {
            (void)aim_h5_copy_trimmed_tag(buf, end, "Title", title, sizeof(title));
            (void)aim_h5_copy_trimmed_tag(buf, end, "Keywords", kw, sizeof(kw));
            (void)aim_h5_copy_trimmed_tag(buf, end, "Model", model, sizeof(model));
            (void)aim_h5_copy_trimmed_tag(buf, end, "PGA Extended WFX Version", pga_ver, sizeof(pga_ver));
            (void)aim_h5_copy_trimmed_tag(buf, end, "AIM Extended WFX Version", aim_ver, sizeof(aim_ver));
        }
        double z_tot = 0.0;
        for (int32_t a = 0; a < n_atoms; ++a) z_tot += wfn->atomic_Z[a];
        double net_chg = z_tot - wfn->nelec;
        if (has_nuclei) (void)aim_h5_block_reals_span(buf, end, "Net Charge", 1, &net_chg);
        double etot = 0.0, vir = 2.0;
        /* an energy that AIM computed for a converted WFX (aim convert) is not the source program's and is not stored as such */
        const int own_e = has_nuclei && strstr(buf, "<AIM Computed Energy>") != NULL;
        int has_e = has_nuclei && !own_e && aim_h5_block_reals_span(buf, end, "Energy = T + Vne + Vee + Vnn", 1, &etot);
        int has_v = has_nuclei && !own_e && aim_h5_block_reals_span(buf, end, "Virial Ratio (-V/T)", 1, &vir);

        (void)aim_h5_h5_put_str_attr(fid, "title", title);
        int file_has_pair_unavail = has_nuclei ? (strstr(buf, "<AIM Pair Density Unavailable>") != NULL)
                                               : (wfn->pair_unavailable != 0);
        int file_has_no_exch = has_nuclei ? (strstr(buf, "<AIM No Exchange>") != NULL)
                                          : (wfn->no_exchange != 0);
        int32_t file_xc_tier = wfn->xc_tier;
        int has_file_xc_tier = !has_nuclei;
        if (has_nuclei && aim_h5_block_ints_span(buf, end, "AIM XC Tier", 1, &file_xc_tier)) {
            has_file_xc_tier = 1;
        }
        ok = aim_h5_h5_put_str_scalar(g_sys, "title", title) &&
             aim_h5_h5_put_str_scalar(g_sys, "keywords", kw) &&
             aim_h5_h5_put_str_scalar(g_sys, "model", model) &&
             aim_h5_h5_put_f64_scalar(g_sys, "net_charge", net_chg) &&
             aim_h5_h5_put_f64_scalar(g_sys, "n_electrons", wfn->nelec) &&
             aim_h5_h5_put_i32_scalar(g_sys, "is_four_component", 0) &&
             aim_h5_h5_put_i32_scalar(g_sys, "is_spinor", 0) &&
             aim_h5_h5_put_i32_scalar(g_sys, "is_spin_free", 1) &&
             aim_h5_h5_put_f64_scalar(g_sys, "c_au", wfn->c_light > 0.0 ? wfn->c_light : AIM_C_AU) &&
             aim_h5_h5_put_f64_scalar(g_sys, "xc_trunc_residual", wfn->xc_trunc_residual) &&
             aim_h5_h5_put_f64_scalar(g_sys, "horizon_lambda_c", wfn->horizon_lambda_c) &&
             aim_h5_h5_put_f64_scalar(g_sys, "scf_density_convergence", wfn->scf_conv) &&
             aim_h5_h5_put_i32_scalar(g_sys, "pair_density_unavailable", file_has_pair_unavail ? 1 : 0) &&
             aim_h5_h5_put_i32_scalar(g_sys, "no_exchange", file_has_no_exch ? 1 : 0);
        if (ok && wfn->gasscf_constraint[0]) ok = aim_h5_h5_put_str_scalar(g_sys, "gasscf_constraint", wfn->gasscf_constraint);
        if (ok && has_nuclei) ok = aim_h5_store_xc_functional(g_sys, buf, end);
        if (ok && has_nuclei) ok = aim_h5_store_xc_definition(g_sys, buf, end);
        if (ok && has_nuclei) ok = aim_h5_store_native_operator(g_sys, buf, end);
        if (ok && has_file_xc_tier) {
            ok = aim_h5_h5_put_i32_scalar(g_sys, "xc_tier", file_xc_tier);
        }
        if (ok && has_e) ok = aim_h5_h5_put_f64_scalar(g_sys, "energy_hartree", etot);
        if (ok && has_v) ok = aim_h5_h5_put_f64_scalar(g_sys, "virial_ratio", vir);
        if (ok && has_nuclei) {
            int32_t na = 0, nb = 0, mult = 0;
            if (aim_h5_block_ints_span(buf, end, "Number of Alpha Electrons", 1, &na)) {
                ok = aim_h5_h5_put_i32_scalar(g_sys, "n_alpha_electrons", na);
            }
            if (ok && aim_h5_block_ints_span(buf, end, "Number of Beta Electrons", 1, &nb)) {
                ok = aim_h5_h5_put_i32_scalar(g_sys, "n_beta_electrons", nb);
            }
            if (ok && aim_h5_block_ints_span(buf, end, "Electronic Spin Multiplicity", 1, &mult)) {
                ok = aim_h5_h5_put_i32_scalar(g_sys, "multiplicity", mult);
            }
        }
        if (ok) ok = aim_h5_put_import_record(g_sys, &wfn->import);
        if (ok && pga_ver[0]) ok = aim_h5_h5_put_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver);
        if (ok && aim_ver[0]) ok = aim_h5_h5_put_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver);
        if (ok) (void)aim_h5_h5_put_str_scalar(g_meta, "wfx_source_tag", aim_ver[0] ? aim_ver : pga_ver);
    }

    if (ok) {
        /* /basis/electronic_scalar/unrolled_primitives (+ optional /basis/edf) */
        ok = aim_h5_write_unrolled_prims(g_basis, "electronic_scalar", n_prims, ctr0, lx, ly, lz, exps, NULL) &&
             aim_h5_write_contracted_shell_archive(g_basis, wfn);
        if (ok && wfn->n_edf > 0 && wfn->edf_terms) {
            int32_t ne = wfn->n_edf;
            size_t une = (size_t)ne;
            int32_t *ec0 = (int32_t *)calloc(une, sizeof(int32_t));
            int32_t *elx = (int32_t *)calloc(une, sizeof(int32_t));
            int32_t *ely = (int32_t *)calloc(une, sizeof(int32_t));
            int32_t *elz = (int32_t *)calloc(une, sizeof(int32_t));
            double *eex = (double *)calloc(une, sizeof(double));
            double *ecf = (double *)calloc(une, sizeof(double));
            if (ec0 && elx && ely && elz && eex && ecf) {
                for (int32_t i = 0; i < ne; ++i) {
                    int32_t best_a = 0;
                    double best_d2 = 1e300;
                    for (int32_t a = 0; a < n_atoms; ++a) {
                        double dx = wfn->edf_terms[i].center[0] - wfn->atom_xyz[3 * (size_t)a + 0];
                        double dy = wfn->edf_terms[i].center[1] - wfn->atom_xyz[3 * (size_t)a + 1];
                        double dz = wfn->edf_terms[i].center[2] - wfn->atom_xyz[3 * (size_t)a + 2];
                        double d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 < best_d2) { best_d2 = d2; best_a = a; }
                    }
                    ec0[i] = best_a;
                    elx[i] = wfn->edf_terms[i].exp_xyz[0];
                    ely[i] = wfn->edf_terms[i].exp_xyz[1];
                    elz[i] = wfn->edf_terms[i].exp_xyz[2];
                    eex[i] = wfn->edf_terms[i].alpha;
                    ecf[i] = wfn->edf_terms[i].coeff;
                }
                ok = aim_h5_write_unrolled_prims(g_basis, "edf", ne, ec0, elx, ely, elz, eex, ecf);
            } else {
                ok = 0;
            }
            free(ec0); free(elx); free(ely); free(elz); free(eex); free(ecf);
        }
    }

    if (ok) {
        /* /orbitals */
        hsize_t d_no[1] = {(hsize_t)n_mo_occ};
        hsize_t d_mc[2] = {(hsize_t)n_mo_occ, (hsize_t)n_prims};
        ok = aim_h5_h5_put_i32_scalar(g_orb, "mo_count", n_mo_occ) &&
             aim_h5_h5_put_f64_arr(g_orb, "occupations", 1, d_no, occ) &&
             aim_h5_h5_put_f64_arr(g_orb, "prim_coeffs_re", 2, d_mc, coef_re);
        if (ok && coef_im) {
            ok = aim_h5_h5_put_f64_arr(g_orb, "prim_coeffs_im", 2, d_mc, coef_im);
        }
        if (ok && wfn->no_spin) {
            spin_strs = (char *)calloc((size_t)n_mo_occ * 16u, 1u);
            if (!spin_strs) {
                ok = 0;
            } else {
                for (int32_t im = 0; im < n_mo_occ; ++im) {
                    uint8_t sp = (im < wfn->n_no) ? wfn->no_spin[im] : AIM_SPIN_ANY;
                    const char *lbl = (sp == AIM_SPIN_ALPHA) ? "Alpha"
                                    : (sp == AIM_SPIN_BETA)  ? "Beta"
                                                               : "Alpha and Beta";
                    (void)snprintf(spin_strs + (size_t)im * 16u, 16u, "%s", lbl);
                }
                ok = aim_h5_h5_put_str_arr(g_orb, "spin_types", (size_t)n_mo_occ, 16u, spin_strs);
            }
            free(spin_strs);
        }
        if (ok && has_nuclei) {
            double *ene = (double *)calloc((size_t)n_mo_occ, sizeof(double));
            if (ene && aim_h5_block_reals_span(buf, end, "Molecular Orbital Energies", (size_t)n_mo_occ, ene)) {
                ok = aim_h5_h5_put_f64_arr(g_orb, "energies_hartree", 1, d_no, ene);
            }
            free(ene);

            if (ok) ok = aim_h5_put_extended_mos(g_orb, buf, end, n_prims);
        }
    }

    if (ok && has_nuclei) {
        /* /rdm: the state-specific 1-RDMs and the active 2-RDMs, in the extended orbitals */
        const int32_t n_ext_dim = aim_h5_extended_dimension(buf, end, n_mo_occ);
        if (ok) ok = aim_h5_put_state_specific_1rdm(g_rdm, buf, end, n_ext_dim);
        if (ok) ok = aim_h5_put_active_2rdm(g_rdm, buf, end, n_ext_dim, 1);
    }

    if (ok) {
        ok = aim_h5_write_wfn_fields(g_fields, wfn);
    }

    free(ctr0); free(lx); free(ly); free(lz);
    free(exps); free(occ); free(coef_re); free(coef_im);
    aim_wfn_destroy(wfn);
    return ok;
}



/* Canonical groups describe the first instant. Later instants are standalone
 * WFX records, so a sparse overlay inherits only its original shared fields. */
static int32_t aim_h5_store_trajectory(hid_t traj, const char *raw, size_t len, char **first, size_t *first_len)
{
    int32_t count = 0;
    int32_t rc = aim_wfx_collect_frames(raw, NULL, NULL, NULL, NULL, &count);
    if (rc != AIM_OK || count < 1) return rc != AIM_OK ? rc : AIM_ERR_PARSE;
    if (!aim_h5_h5_put_i32_scalar(traj, "wfx_frame_count", count)) return AIM_ERR_IO;
    for (int32_t i = 0; i < count; ++i) {
        char *frame = NULL;
        size_t length = 0;
        rc = aim_wfx_materialize_frame(raw, len, i, &frame, &length, NULL, NULL);
        if (rc != AIM_OK) return rc;
        char name[40];
        snprintf(name, sizeof(name), "frame_%d_wfx", (int)i);
        const hsize_t dims[1] = {(hsize_t)length};
        if (!length || (size_t)dims[0] != length ||
            !aim_h5_h5_put_u8_arr(traj, name, 1, dims, (const uint8_t *)frame)) {
            free(frame);
            return AIM_ERR_IO;
        }
        /* Keep a structured copy of every frame's state/RDM catalog alongside
         * the standalone WFX snapshot. The top-level /rdm group remains the
         * canonical first-frame view used by existing consumers. */
        char frame_group_name[40];
        (void)snprintf(frame_group_name, sizeof(frame_group_name), "frame_%020d", (int)i);
        hid_t g_frame = aim_h5_h5_group_create(traj, frame_group_name);
        hid_t g_frame_rdm = g_frame >= 0 ? aim_h5_h5_group_create(g_frame, "rdm") : -1;
        int frame_ok = g_frame >= 0 && g_frame_rdm >= 0 &&
                       aim_h5_h5_put_i32_scalar(g_frame, "frame_index", i) &&
                       aim_h5_rdm_write_archive(g_frame_rdm, frame) &&
                       aim_h5_h5_put_i32_scalar(g_frame,
                           "has_structured_rdm", aim_h5_h5_link_exists(g_frame_rdm, "schema_version"));
        if (g_frame_rdm >= 0) H5Gclose(g_frame_rdm);
        if (g_frame >= 0) H5Gclose(g_frame);
        if (!frame_ok) {
            free(frame);
            return AIM_ERR_IO;
        }
        if (i == 0) {
            *first = frame;
            *first_len = length;
        } else free(frame);
    }
    return AIM_OK;
}

static int32_t aim_h5_write_raw_wfx_into_mol_root(
    hid_t file_root, hid_t mol_root, const char *raw_buf, size_t raw_len, const char *title_opt)
{
    int ok = aim_h5_h5_replace_i32_attr(mol_root, "index_base", 0) &&
             aim_h5_h5_replace_str_attr(mol_root, "format", "aim_h5") &&
             aim_h5_h5_replace_str_attr(mol_root, "format_name", "AIM HDF5") &&
             aim_h5_h5_replace_str_attr(mol_root, "format_version", "1.0.0") &&
             aim_h5_h5_replace_str_attr(mol_root, "units", "hartree_atomic_units");

    hid_t g_geom   = ok ? aim_h5_h5_group_create(mol_root, "geometry") : -1;
    hid_t g_sys    = ok ? aim_h5_h5_group_create(mol_root, "system") : -1;
    hid_t g_bas    = ok ? aim_h5_h5_group_create(mol_root, "basis") : -1;
    hid_t g_orb    = ok ? aim_h5_h5_group_create(mol_root, "orbitals") : -1;
    hid_t g_rdm    = ok ? aim_h5_h5_group_create(mol_root, "rdm") : -1;
    hid_t g_fld    = ok ? aim_h5_h5_group_create(mol_root, "fields") : -1;
    hid_t g_mc     = ok ? aim_h5_h5_group_create(mol_root, "multicomponent") : -1;
    hid_t g_int    = ok ? aim_h5_h5_group_create(mol_root, "integrals") : -1;
    hid_t g_approx = ok ? aim_h5_h5_group_create(mol_root, "approx_density") : -1;
    hid_t g_aim     = ok ? aim_h5_h5_group_create(mol_root, "aim") : -1;
    hid_t g_meta   = ok ? aim_h5_h5_group_create(mol_root, "metadata") : -1;
    hid_t g_traj   = ok ? aim_h5_h5_group_create(mol_root, "trajectory") : -1;
    hid_t g_resp   = ok ? aim_h5_h5_group_create(mol_root, "response") : -1;
    hid_t g_pass   = ok ? aim_h5_h5_group_create(mol_root, "wfx_passthrough") : -1;
    if (g_geom < 0 || g_sys < 0 || g_bas < 0 || g_orb < 0 || g_rdm < 0 || g_fld < 0 ||
        g_mc < 0 || g_int < 0 || g_approx < 0 || g_aim < 0 || g_meta < 0 ||
        g_traj < 0 || g_resp < 0 || g_pass < 0) {
        ok = 0;
    }

    if (ok) {
        ok = aim_h5_h5_put_i32_scalar(g_int, "has_integrals", 0) &&
             aim_h5_h5_put_i32_attr(g_approx, "present", 0) &&
             aim_h5_h5_put_str_scalar(g_aim, "status", "pending") &&
             aim_h5_h5_put_i32_scalar(g_aim, "has_topology", 0) &&
             aim_h5_h5_put_i32_scalar(g_aim, "has_basins", 0) &&
             aim_h5_h5_put_i32_scalar(g_aim, "has_bie", 0) &&
             aim_h5_h5_put_str_scalar(g_meta, "producer", "libaim") &&
             aim_h5_h5_put_str_scalar(g_meta, "format_version", "1.0.0");
    }

    char *first = NULL;
    size_t first_len = raw_len;
    int32_t frame_rc = AIM_OK;
    if (ok && aim_wfx_has_frames(raw_buf)) {
        frame_rc = aim_h5_store_trajectory(g_traj, raw_buf, raw_len, &first, &first_len);
        ok = frame_rc == AIM_OK;
    } else if (ok) {
        ok = aim_h5_h5_put_i32_scalar(g_traj, "wfx_frame_count", 0);
    }
    const char *canonical = first ? first : raw_buf;
    /* The spinor layout is for the files the loaders call four-component (small-component functions or a 4C label) and
     * for any file that states the small-component count the spinor writer needs. A two-component Kramers file (Dalton's
     * 2C-BP1E, X2C) has a quaternion spinor basis but no small component: it is read as its scalar projection, in the
     * same way as aim_wfx_is_four_component and the loaders read it (B23). */
    int is_4c = aim_wfx_is_four_component(canonical) ||
                (strstr(canonical, "<Small Component Primitive Count>") != NULL);
    if (ok && aim_wfx_check_unique_blocks(canonical, canonical + first_len) != AIM_OK) ok = 0; /* the detail names the block */
    if (ok) {
        /* <AIM Active 2-RDM Provenance> that cannot be read refuses the import, whether or not the file has pair blocks */
        aim_h5_pair_provenance provenance_check;
        if (!aim_h5_read_pair_provenance(canonical, canonical + first_len, &provenance_check)) {
            aim_error_detail_set("<AIM Active 2-RDM Provenance> must be closed and hold a scope token and a full_space_reconstruction_supported of 0 or 1");
            ok = 0;
        }
    }
    if (ok && aim_wfx_check_edf_count(canonical, canonical + first_len, NULL) != AIM_OK) ok = 0;
    if (ok) {
        if (is_4c) {
            if (file_root == mol_root) (void)aim_h5_h5_replace_str_attr(file_root, "source_format", "PGA-WFX-2.0");
            (void)aim_h5_h5_replace_str_attr(mol_root, "source_format", "PGA-WFX-2.0");
            ok = aim_h5_write_four_component(mol_root, g_geom, g_sys, g_bas, g_orb, g_rdm,
                                            g_fld, g_meta, g_resp, canonical, first_len);
            /* A multicomponent state exported in the spinor layout (ChronusQ NEO in a four-component frame) carries its
             * quantum species as the scalar layout does: without them the project of its .wfx would read as an
             * electronic-only state, and its audit would differ from that of the host's own container. */
            if (ok && strstr(canonical, "<Non-BO Quantum Species>"))
                ok = aim_h5_write_multicomp_from_wfx(g_mc, canonical, canonical + first_len);
        } else {
            ok = aim_h5_write_scalar_or_wide(mol_root, g_geom, g_sys, g_bas, g_orb, g_rdm,
                                            g_fld, g_mc, g_meta, canonical, first_len);
        }
    }
    if (ok) ok = aim_h5_rdm_write_archive(g_rdm, canonical);
    if (ok) ok = aim_h5_put_species_active_spaces(g_sys, canonical, canonical + first_len);

    free(first);

    if (ok && title_opt && *title_opt && g_meta >= 0) {
        (void)aim_h5_h5_replace_str_scalar(g_meta, "molecule_title", title_opt);
    }

    /* Optional audit passthrough only for provenance; structured readers never depend on it */
    if (ok && raw_len > 0) {
        hsize_t d_raw[1] = {(hsize_t)raw_len};
        ok = aim_h5_h5_put_u8_arr(g_pass, "raw_wfx_text", 1, d_raw, (const uint8_t *)raw_buf);
    }

    if (g_pass   >= 0) H5Gclose(g_pass);
    if (g_resp   >= 0) H5Gclose(g_resp);
    if (g_traj   >= 0) H5Gclose(g_traj);
    if (g_meta   >= 0) H5Gclose(g_meta);
    if (g_aim     >= 0) H5Gclose(g_aim);
    if (g_approx >= 0) H5Gclose(g_approx);
    if (g_int    >= 0) H5Gclose(g_int);
    if (g_mc     >= 0) H5Gclose(g_mc);
    if (g_fld    >= 0) H5Gclose(g_fld);
    if (g_rdm    >= 0) H5Gclose(g_rdm);
    if (g_orb    >= 0) H5Gclose(g_orb);
    if (g_bas    >= 0) H5Gclose(g_bas);
    if (g_sys    >= 0) H5Gclose(g_sys);
    if (g_geom   >= 0) H5Gclose(g_geom);

    return ok ? AIM_OK : (frame_rc != AIM_OK ? frame_rc : AIM_ERR_PARSE);
}

static int32_t aim_h5_add_raw_wfx_molecule_locked(
    const char *h5_path, const char *mol_id, const char *raw_buf, size_t raw_len, const char *title_opt)
{
    int32_t rc = AIM_OK;
    int exists = aim_h5_file_has_magic(h5_path);
    H5E_auto2_t old_f; void *old_c;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fid = -1;
    if (!exists) {
        hid_t fcpl = aim_h5_make_fcpl();
        hid_t fapl = aim_h5_make_fapl(1);
        fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(h5_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
        if (fcpl >= 0) H5Pclose(fcpl);
        if (fapl >= 0) H5Pclose(fapl);
        if (fid >= 0) rc = aim_h5_init_project_root_nolock(fid, NULL);
        else rc = AIM_ERR_IO;
    } else {
        hid_t fapl = aim_h5_make_fapl(1);
        fid = (fapl >= 0) ? H5Fopen(h5_path, H5F_ACC_RDWR, fapl) : -1;
        if (fapl >= 0) H5Pclose(fapl);
        if (fid < 0) rc = AIM_ERR_IO;
        else {
            char fmt[64] = {0};
            if (!aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || !aim_h5_format_attr_ok(fmt)) {
                rc = AIM_ERR_PARSE;
            }
        }
    }

    if (fid >= 0 && rc == AIM_OK) {
        if (!aim_h5_h5_link_exists(fid, "project") || !aim_h5_h5_link_exists(fid, "molecules")) {
            /* Do not silently convert a non-empty root single-molecule file lacking /molecules unless empty */
            if (aim_h5_is_root_single_mol_nolock(fid)) {
                rc = AIM_ERR_UNSUPPORTED;
            } else {
                rc = aim_h5_init_project_root_nolock(fid, NULL);
            }
        }
    }

    if (fid >= 0 && rc == AIM_OK) {
        hid_t gm = aim_h5_h5_ensure_group(fid, "molecules");
        if (gm < 0) {
            rc = AIM_ERR_IO;
        } else {
            hid_t gcpl = aim_h5_make_gcpl();
            hid_t fresh = gcpl >= 0 ? H5Gcreate_anon(gm, gcpl, H5P_DEFAULT) : -1;
            if (gcpl >= 0) H5Pclose(gcpl);
            rc = fresh >= 0 ? aim_h5_write_raw_wfx_into_mol_root(fid, fresh, raw_buf, raw_len, title_opt)
                            : AIM_ERR_IO;
            if (rc == AIM_OK) {
                int has_old = aim_h5_h5_link_exists(gm, mol_id);
                hid_t old = has_old ? H5Oopen(gm, mol_id, H5P_DEFAULT) : -1;
                if (has_old && (old < 0 || H5Ldelete(gm, mol_id, H5P_DEFAULT) < 0)) rc = AIM_ERR_IO;
                else if (H5Olink(fresh, gm, mol_id, H5P_DEFAULT, H5P_DEFAULT) < 0) {
                    if (old >= 0) (void)H5Olink(old, gm, mol_id, H5P_DEFAULT, H5P_DEFAULT);
                    rc = AIM_ERR_IO;
                }
                if (old >= 0) H5Oclose(old);
            }
            if (fresh >= 0) H5Gclose(fresh);
            H5Gclose(gm);
        }
        if (rc == AIM_OK) {
            char **ids = NULL;
            int32_t cnt = 0;
            if (aim_h5_list_molecules_nolock(fid, &ids, &cnt) == AIM_OK) {
                hid_t gp = aim_h5_h5_ensure_group(fid, "project");
                if (gp >= 0) {
                    char act[256] = {0};
                    (void)aim_h5_h5_get_str_attr(gp, "active_molecule", act, sizeof(act));
                    if (!act[0]) (void)aim_h5_h5_replace_str_attr(gp, "active_molecule", mol_id);
                    (void)aim_h5_h5_replace_i32_attr(gp, "molecule_count", cnt);
                    H5Gclose(gp);
                }
            }
            aim_h5_free_molecule_list(ids, cnt);
        }
    }
    if (fid >= 0) H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_f, old_c);
    return rc;
}

/* -------------------------------------------------------------------------
 * Bidirectional <AIM ...> WFX Results Serializer & Parser + aim_wfx_augment_from_h5
 * ------------------------------------------------------------------------- */

static void aim_h5_emit_f64_tok(aim_h5_sbuf *sb, double v)
{
    if (isfinite(v)) aim_h5_sbuf_printf(sb, " %.17e", v);
    else if (isnan(v)) aim_h5_sbuf_printf(sb, " NaN");
    else if (v < 0.0) aim_h5_sbuf_printf(sb, " -Inf");
    else aim_h5_sbuf_printf(sb, " Inf");
}

static int aim_h5_read_reals_allow_nan_cur(
    const char **cur, const char *end, size_t n, double *out)
{
    const char *p = *cur;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        const char *s = p;
        while (p < end && !isspace((unsigned char)*p) && *p != '<') ++p;
        size_t tlen = (size_t)(p - s);
        if (tlen == 0 || tlen > 63u) return 0;
        char tmp[64];
        for (size_t k = 0; k < tlen; ++k) {
            char c = s[k];
            if (c == 'D' || c == 'd') c = 'E';
            tmp[k] = c;
        }
        tmp[tlen] = '\0';
        int ci_nan = ((tlen == 3u && (tmp[0] == 'n' || tmp[0] == 'N') &&
                       (tmp[1] == 'a' || tmp[1] == 'A') && (tmp[2] == 'n' || tmp[2] == 'N')) ||
                      (tlen == 4u && (tmp[0] == '+' || tmp[0] == '-') &&
                       (tmp[1] == 'n' || tmp[1] == 'N') && (tmp[2] == 'a' || tmp[2] == 'A') &&
                       (tmp[3] == 'n' || tmp[3] == 'N')));
        if (ci_nan) {
            out[i] = NAN;
            continue;
        }
        if ((tlen == 3u && tolower((unsigned char)tmp[0]) == 'i' &&
             tolower((unsigned char)tmp[1]) == 'n' && tolower((unsigned char)tmp[2]) == 'f') ||
            (tlen == 4u && tmp[0] == '+' && tolower((unsigned char)tmp[1]) == 'i' &&
             tolower((unsigned char)tmp[2]) == 'n' && tolower((unsigned char)tmp[3]) == 'f')) {
            out[i] = INFINITY;
            continue;
        }
        if (tlen == 4u && tmp[0] == '-' && tolower((unsigned char)tmp[1]) == 'i' &&
            tolower((unsigned char)tmp[2]) == 'n' && tolower((unsigned char)tmp[3]) == 'f') {
            out[i] = -INFINITY;
            continue;
        }
        char *e = NULL;
        double v = aim_wfx_strtod_fortran(s, &e);
        if (e != p || !isfinite(v)) return 0;
        out[i] = v;
    }
    *cur = p;
    return 1;
}

static int aim_h5_read_i64_cur(const char **cur, const char *end, size_t n, int64_t *out)
{
    const char *p = *cur;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        char *e = NULL;
        errno = 0;
        long long v = strtoll(p, &e, 10);
        if (errno == ERANGE || v < INT64_MIN || v > INT64_MAX || e == p || (e < end && !isspace((unsigned char)*e) && *e != '<')) return 0;
        out[i] = (int64_t)v;
        p = e;
    }
    *cur = p;
    return 1;
}

static double *aim_h5_read_bie_vector(hid_t group, const char *name, size_t count, int *ok)
{
    if (!aim_h5_h5_link_exists(group, name)) return NULL;
    size_t n = 0;
    double *v = aim_h5_h5_read_f64_all(group, name, NULL, NULL, &n);
    if (!v || n != count) { free(v); *ok = 0; return NULL; }
    return v;
}

static int aim_h5_read_aim_bie_block_data(
    const char *h5_path, int32_t nat, int32_t *is_4c_out,
    double **mats_out, aim_4c_atom_bie **a4c_out, aim_4c_bie_report **r4c_out)
{
    static const char *const mnames[8] = {
        "e_intra", "e_inter_matrix", "v_coul_matrix", "v_xc_matrix",
        "v_gaunt_matrix", "v_breit_retard_matrix", "v_nuc_rep_matrix", "4c_delta_ab"
    };
    *is_4c_out = 0;
    for (int m = 0; m < 8; ++m) mats_out[m] = NULL;
    *a4c_out = NULL;
    *r4c_out = NULL;

    int valid = 1;
    for (int m = 0; m < 8; ++m) {
        int32_t nr = 0, nc = 0;
        int32_t rc = aim_h5_read_bie_matrix(h5_path, mnames[m], &nr, &nc, 0, NULL);
        if (rc == AIM_ERR_UNSUPPORTED) continue;
        if (rc != AIM_OK || nr != nat || nc != (m == 0 ? 1 : nat) ||
            nr <= 0 || (size_t)nr > SIZE_MAX / sizeof(double) / (size_t)nc) { valid = 0; break; }
        size_t count = (size_t)nr * (size_t)nc;
        mats_out[m] = (double *)malloc(count * sizeof(double));
        if (!mats_out[m] || aim_h5_read_bie_matrix(h5_path, mnames[m], &nr, &nc, count, mats_out[m]) != AIM_OK) {
            valid = 0;
            break;
        }
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int found_bie = 0;
    if (g_aim >= 0) {
        char cnb_grp[8];
        hid_t gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
        if (gbie >= 0) {
            found_bie = 1;
            int32_t n_at_bie = nat, is4c = 0;
            (void)aim_h5_h5_get_i32_scalar(gbie, "n_atoms", &n_at_bie);
            (void)aim_h5_h5_get_i32_scalar(gbie, "is_four_component", &is4c);
            *is_4c_out = is4c ? 1 : 0;
            if (n_at_bie != nat) valid = 0;
            if (valid && is4c && n_at_bie > 0 && aim_h5_h5_link_exists(gbie, "4c_T_dirac")) {
                aim_4c_atom_bie *a4 = (aim_4c_atom_bie *)calloc((size_t)n_at_bie, sizeof(aim_4c_atom_bie));
                if (a4) {
                    size_t n = (size_t)n_at_bie, dummy = 0;
                    int32_t *conv = aim_h5_h5_read_i32_all(gbie, "4c_converged", NULL, NULL, &dummy);
                    if (conv && dummy != n) { free(conv); conv = NULL; valid = 0; }
                    double *td   = aim_h5_read_bie_vector(gbie, "4c_T_dirac", n, &valid);
                    double *vns  = aim_h5_read_bie_vector(gbie, "4c_V_ne_self", n, &valid);
                    double *vno  = aim_h5_read_bie_vector(gbie, "4c_V_ne_other", n, &valid);
                    double *vnt  = aim_h5_read_bie_vector(gbie, "4c_V_ne_total", n, &valid);
                    double *vnn  = aim_h5_read_bie_vector(gbie, "4c_V_nn_half", n, &valid);
                    double *vch  = aim_h5_read_bie_vector(gbie, "4c_V_ee_coulomb_hartree", n, &valid);
                    double *vcx  = aim_h5_read_bie_vector(gbie, "4c_V_ee_coulomb_xc", n, &valid);
                    double *vct  = aim_h5_read_bie_vector(gbie, "4c_V_ee_coulomb_total", n, &valid);
                    double *vgh  = aim_h5_read_bie_vector(gbie, "4c_V_ee_gaunt_hartree", n, &valid);
                    double *vgx  = aim_h5_read_bie_vector(gbie, "4c_V_ee_gaunt_xc", n, &valid);
                    double *vgt  = aim_h5_read_bie_vector(gbie, "4c_V_ee_gaunt_total", n, &valid);
                    double *vbh  = aim_h5_read_bie_vector(gbie, "4c_V_ee_breit_retard_hartree", n, &valid);
                    double *vbx  = aim_h5_read_bie_vector(gbie, "4c_V_ee_breit_retard_xc", n, &valid);
                    double *vbr  = aim_h5_read_bie_vector(gbie, "4c_V_ee_breit_retard_total", n, &valid);
                    double *vbt  = aim_h5_read_bie_vector(gbie, "4c_V_ee_breit_total", n, &valid);
                    double *ec   = aim_h5_read_bie_vector(gbie, "4c_E_coulomb", n, &valid);
                    double *edcg = aim_h5_read_bie_vector(gbie, "4c_E_dcg", n, &valid);
                    double *edcb = aim_h5_read_bie_vector(gbie, "4c_E_dcb", n, &valid);
                    double *lam  = aim_h5_read_bie_vector(gbie, "4c_lambda_loc", n, &valid);
                    for (size_t i = 0; i < n; ++i) {
                        a4[i].atom_index = (int32_t)i;
                        a4[i].converged = conv ? conv[i] : 0;
                        a4[i].T_dirac = td ? td[i] : NAN;
                        a4[i].V_ne_self = vns ? vns[i] : NAN;
                        a4[i].V_ne_other = vno ? vno[i] : NAN;
                        a4[i].V_ne_total = vnt ? vnt[i] : NAN;
                        a4[i].V_nn_half = vnn ? vnn[i] : NAN;
                        a4[i].V_ee_coulomb_hartree = vch ? vch[i] : NAN;
                        a4[i].V_ee_coulomb_xc = vcx ? vcx[i] : NAN;
                        a4[i].V_ee_coulomb_total = vct ? vct[i] : NAN;
                        a4[i].V_ee_gaunt_hartree = vgh ? vgh[i] : NAN;
                        a4[i].V_ee_gaunt_xc = vgx ? vgx[i] : NAN;
                        a4[i].V_ee_gaunt_total = vgt ? vgt[i] : NAN;
                        a4[i].V_ee_breit_retard_hartree = vbh ? vbh[i] : NAN;
                        a4[i].V_ee_breit_retard_xc = vbx ? vbx[i] : NAN;
                        a4[i].V_ee_breit_retard_total = vbr ? vbr[i] : NAN;
                        a4[i].V_ee_breit_total = vbt ? vbt[i] : NAN;
                        a4[i].E_coulomb = ec ? ec[i] : NAN;
                        a4[i].E_dcg = edcg ? edcg[i] : NAN;
                        a4[i].E_dcb = edcb ? edcb[i] : NAN;
                        a4[i].lambda_loc = lam ? lam[i] : NAN;
                    }
                    free(conv); free(td); free(vns); free(vno); free(vnt); free(vnn);
                    free(vch); free(vcx); free(vct); free(vgh); free(vgx); free(vgt);
                    free(vbh); free(vbx); free(vbr); free(vbt); free(ec); free(edcg); free(edcb); free(lam);
                    *a4c_out = a4;
                }
            }
            if (is4c && aim_h5_h5_link_exists(gbie, "4c_sum_N")) {
                aim_4c_bie_report *r4 = (aim_4c_bie_report *)calloc(1, sizeof(aim_4c_bie_report));
                if (r4) {
                    r4->n_atoms = n_at_bie;
                    r4->ref_energy_total = NAN;
                    r4->closure_residual_N = NAN;
                    r4->closure_residual_T_dirac = NAN;
                    r4->closure_residual_V_ne = NAN;
                    r4->closure_residual_V_ee_coulomb = NAN;
                    r4->closure_residual_V_ee_gaunt = NAN;
                    r4->closure_residual_V_ee_breit_retard = NAN;
                    (void)aim_h5_h5_get_i32_scalar(gbie, "4c_xc_tier", &r4->xc_tier);
                    (void)aim_h5_h5_get_i32_scalar(gbie, "4c_finite_nucleus", &r4->finite_nucleus);
                    (void)aim_h5_h5_get_i32_scalar(gbie, "4c_closure_verified", &r4->closure_verified);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_N", &r4->sum_N);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_T_dirac", &r4->sum_T_dirac);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_V_ne", &r4->sum_V_ne);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_V_nn", &r4->sum_V_nn);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_V_ee_coulomb", &r4->sum_V_ee_coulomb);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_V_ee_gaunt", &r4->sum_V_ee_gaunt);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_V_ee_breit_retard", &r4->sum_V_ee_breit_retard);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_V_ee_breit_total", &r4->sum_V_ee_breit_total);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_E_coulomb", &r4->sum_E_coulomb);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_E_dcg", &r4->sum_E_dcg);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_sum_E_dcb", &r4->sum_E_dcb);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_ref_energy_total", &r4->ref_energy_total);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_closure_residual_N", &r4->closure_residual_N);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_closure_residual_T_dirac", &r4->closure_residual_T_dirac);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_closure_residual_V_ne", &r4->closure_residual_V_ne);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_closure_residual_V_ee_coulomb", &r4->closure_residual_V_ee_coulomb);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_closure_residual_V_ee_gaunt", &r4->closure_residual_V_ee_gaunt);
                    (void)aim_h5_h5_get_f64_scalar(gbie, "4c_closure_residual_V_ee_breit_retard", &r4->closure_residual_V_ee_breit_retard);
                    *r4c_out = r4;
                }
            }
            H5Gclose(gbie);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return valid ? found_bie : -1;
}

static int aim_h5_wfx_bie_status_known(const char *status)
{
    return status && (strcmp(status, "available") == 0 || strcmp(status, "unavailable") == 0 ||
                      strcmp(status, "unsupported") == 0 ||
                      strcmp(status, "convergence_unresolved") == 0 ||
                      strcmp(status, "not_requested") == 0);
}

static int aim_h5_wfx_bie_token_valid(const char *token, size_t capacity, int allow_empty)
{
    if (!token || capacity < 2u) return 0;
    size_t n = strlen(token);
    if (n >= capacity || (!allow_empty && n == 0u)) return 0;
    for (size_t i = 0; i < n; ++i) {
        const unsigned char c = (unsigned char)token[i];
        if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.')) return 0;
    }
    return 1;
}

static int aim_h5_append_aim_results_to_sbuf(const char *h5_path, aim_h5_sbuf *sb)
{
    char status_str[64] = {0}, ver_str[64] = {0};
    double wall_s = NAN;
    int32_t has_top = 0, has_bas = 0, has_bie = 0, has_ap = 0, has_tp = 0;
    int32_t errs_pres = 0, report_pres = 0;
    int32_t spinor_basins = -1;
    char energy_operator[32] = {0};
    int metadata_ok = 1;
    int32_t ap_ncent = 0, ap_lmax = 0, ap_nlm = 0, ap_nang = 0, ap_tnod = 0;
    int32_t native_status = 0, has_native = 0;
    char native_op[48] = {0}, basin_op[16] = {0};
    double native_sum = NAN, native_ref = NAN, native_host = NAN;
    aim_h5_bie_status_record bie_status;
    memset(&bie_status, 0, sizeof(bie_status));
    int has_aim_group = 0;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim >= 0) {
        has_aim_group = 1;
        (void)aim_h5_h5_get_str_scalar(g_aim, "status", status_str, sizeof(status_str));
        (void)aim_h5_h5_get_str_scalar(g_aim, "engine_version", ver_str, sizeof(ver_str));
        (void)aim_h5_h5_get_f64_scalar(g_aim, "wall_time_sec", &wall_s);
        (void)aim_h5_h5_get_i32_scalar(g_aim, "has_topology", &has_top);
        (void)aim_h5_h5_get_i32_scalar(g_aim, "has_basins", &has_bas);
        { char cnb_hb[32]; (void)aim_h5_h5_get_i32_scalar(g_aim, aim_h5_compat_name(g_aim, "has_bie", cnb_hb, sizeof(cnb_hb)), &has_bie); }
        char bpath[96];
        const char *op_path = aim_h5_bie_path(g_aim, "4c_energy_operator", bpath, sizeof(bpath));
        const char *spinor_path = "debug/basin_integration/is_four_component";
        if (aim_h5_h5_link_exists(g_aim, op_path))
            metadata_ok = aim_h5_h5_get_str_scalar(g_aim, op_path, energy_operator, sizeof(energy_operator)) &&
                          aim_h5_4c_operator_flag(energy_operator) != 0;
        if (aim_h5_h5_link_exists(g_aim, spinor_path))
            metadata_ok = metadata_ok && aim_h5_h5_get_i32_scalar(g_aim, spinor_path, &spinor_basins) &&
                          (spinor_basins == 0 || spinor_basins == 1);
        if (aim_h5_h5_link_exists(g_aim, aim_h5_bie_path(g_aim, "4c_native_status", bpath, sizeof(bpath))) &&
            aim_h5_h5_get_i32_scalar(g_aim, aim_h5_bie_path(g_aim, "4c_native_status", bpath, sizeof(bpath)), &native_status)) {
            has_native = 1;
            (void)aim_h5_h5_get_str_scalar(g_aim, aim_h5_bie_path(g_aim, "4c_native_operator", bpath, sizeof(bpath)), native_op, sizeof(native_op));
            (void)aim_h5_h5_get_str_scalar(g_aim, aim_h5_bie_path(g_aim, "4c_basin_energy_operator", bpath, sizeof(bpath)), basin_op, sizeof(basin_op));
            (void)aim_h5_h5_get_f64_scalar(g_aim, aim_h5_bie_path(g_aim, "4c_sum_E_native", bpath, sizeof(bpath)), &native_sum);
            (void)aim_h5_h5_get_f64_scalar(g_aim, aim_h5_bie_path(g_aim, "4c_ref_E_native", bpath, sizeof(bpath)), &native_ref);
            (void)aim_h5_h5_get_f64_scalar(g_aim, aim_h5_bie_path(g_aim, "4c_native_minus_host", bpath, sizeof(bpath)), &native_host);
        }
        hid_t gtop = aim_h5_h5_group_open_opt(g_aim, "topology");
        if (gtop >= 0) {
            has_top = 1;
            (void)aim_h5_h5_get_i32_scalar(gtop, "report_present", &report_pres);
            H5Gclose(gtop);
        }
        hid_t gbas = aim_h5_h5_group_open_opt(g_aim, "basins");
        if (gbas >= 0) {
            has_bas = 1;
            (void)aim_h5_h5_get_i32_scalar(gbas, "errors_present", &errs_pres);
            H5Gclose(gbas);
        }
        hid_t gdbg = aim_h5_h5_group_open_opt(g_aim, "debug");
        if (gdbg >= 0) {
            hid_t gtp = aim_h5_h5_group_open_opt(gdbg, "traced_paths");
            if (gtp >= 0) {
                int32_t np = 0;
                if (aim_h5_h5_get_i32_scalar(gtp, "n_paths", &np) && np > 0) has_tp = 1;
                H5Gclose(gtp);
            }
            H5Gclose(gdbg);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);

    fid = -1; mol = -1; close_mol = 0; open_rc = AIM_ERR_IO;
    hid_t g_ap = aim_h5_open_mol_subgroup_ro_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &open_rc);
    if (g_ap >= 0) {
        int32_t pres = 0;
        if (aim_h5_h5_get_i32_attr(g_ap, "present", &pres) && pres) {
            has_ap = 1;
            (void)aim_h5_h5_get_i32_attr(g_ap, "n_centers", &ap_ncent);
            (void)aim_h5_h5_get_i32_attr(g_ap, "lmax", &ap_lmax);
            (void)aim_h5_h5_get_i32_attr(g_ap, "nlm", &ap_nlm);
            (void)aim_h5_h5_get_i32_attr(g_ap, "n_angular", &ap_nang);
            (void)aim_h5_h5_get_i32_attr(g_ap, "n_total_nodes", &ap_tnod);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_ap);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!metadata_ok) return 0;

    const int32_t bie_status_rc = has_aim_group ? aim_h5_read_bie_status(h5_path, &bie_status) : AIM_ERR_UNSUPPORTED;
    if (bie_status_rc != AIM_OK && bie_status_rc != AIM_ERR_UNSUPPORTED) return 0;
    if (bie_status_rc == AIM_OK &&
        (!aim_h5_wfx_bie_status_known(bie_status.status) ||
         !aim_h5_wfx_bie_token_valid(bie_status.status, sizeof(bie_status.status), 0) ||
         !aim_h5_wfx_bie_token_valid(bie_status.reason, 64u, 1))) return 0;

    if (!has_top && !has_bas && !has_bie && !has_ap && !has_tp && !status_str[0] && bie_status_rc != AIM_OK) {
        return 1;
    }

    int32_t ncps = 0, nat = 0, np_tp = 0, npts_tp = 0, n_peaks = 0;
    if (has_top) (void)aim_h5_read_topology(h5_path, &ncps, 0, NULL, NULL);
    if (has_bas && aim_h5_read_basins(h5_path, &nat, &has_bie, 0, NULL, NULL) != AIM_OK) return 0;
    if (has_tp) (void)aim_h5_read_traced_paths(h5_path, &np_tp, &npts_tp, 0, NULL, 0, NULL, NULL, NULL);
    aim_persistence_report prep;
    memset(&prep, 0, sizeof(prep));
    int has_pers = (aim_h5_read_persistence_tree(h5_path, &n_peaks, 0, NULL, &prep) == AIM_OK && n_peaks > 0);

    double *bie_mats[8];
    aim_4c_atom_bie *a4c = NULL;
    aim_4c_bie_report *r4c = NULL;
    int32_t is_4c_bie = 0;
    int has_bie_grp = 0;
    if (has_bie || nat > 0) {
        has_bie_grp = aim_h5_read_aim_bie_block_data(h5_path, nat, &is_4c_bie, bie_mats, &a4c, &r4c);
        if (has_bie_grp < 0) {
            for (int m = 0; m < 8; ++m) free(bie_mats[m]);
            free(a4c); free(r4c);
            return 0;
        }
    } else {
        for (int m = 0; m < 8; ++m) bie_mats[m] = NULL;
    }

    aim_h5_sbuf_printf(sb, "<AIM Results Summary>\n");
    aim_h5_sbuf_printf(sb, "status %s\n", status_str[0] ? status_str : "unknown");
    aim_h5_sbuf_printf(sb, "engine_version %s\n", ver_str[0] ? ver_str : aim_version_string());
    aim_h5_sbuf_printf(sb, "wall_time_sec");
    aim_h5_emit_f64_tok(sb, wall_s);
    aim_h5_sbuf_printf(sb, "\nhas_topology %d\nhas_basins %d\nhas_bie %d\nis_four_component %d\nhas_approx_density %d\nhas_traced_paths %d\n",
                      (int)has_top, (int)has_bas, (int)has_bie, (int)is_4c_bie, (int)has_ap, (int)(np_tp > 0));
    if (has_bas && spinor_basins >= 0) aim_h5_sbuf_printf(sb, "spinor_basins %d\n", (int)spinor_basins);
    if (has_bie) {
        /* the partition of the energies of the rows, when the project records it: the rows of two partitions are not
         * comparable (an inferred one is not written: the file that reads this one can infer it the same way) */
        char part[64] = {0};
        int32_t inferred = 0;
        if (aim_h5_read_bie_partition(h5_path, part, sizeof(part), &inferred) == AIM_OK && !inferred && part[0])
            aim_h5_sbuf_printf(sb, "bie_partition %s\n", part);
    }
    if (bie_status_rc == AIM_OK && bie_status.recorded) {
        aim_h5_sbuf_printf(sb, "bie_status %s\n", bie_status.status);
        if (bie_status.reason[0]) aim_h5_sbuf_printf(sb, "bie_reason %s\n", bie_status.reason);
    }
    if (has_bie && is_4c_bie && energy_operator[0])
        aim_h5_sbuf_printf(sb, "4c_energy_operator %s\n", energy_operator);
    if (has_bie && is_4c_bie && has_native) {
        aim_h5_sbuf_printf(sb, "4c_native_status %d\n", (int)native_status);
        if (native_op[0]) aim_h5_sbuf_printf(sb, "4c_native_operator %s\n", native_op);
        if (basin_op[0]) aim_h5_sbuf_printf(sb, "4c_basin_energy_operator %s\n", basin_op);
        aim_h5_sbuf_printf(sb, "4c_sum_E_native");
        aim_h5_emit_f64_tok(sb, native_sum);
        aim_h5_sbuf_printf(sb, "\n4c_ref_E_native");
        aim_h5_emit_f64_tok(sb, native_ref);
        aim_h5_sbuf_printf(sb, "\n4c_native_minus_host");
        aim_h5_emit_f64_tok(sb, native_host);
        aim_h5_sbuf_printf(sb, "\n");
    }
    aim_h5_sbuf_printf(sb, "</AIM Results Summary>\n");

    if (has_top) {
        aim_cp *cps = (ncps > 0) ? (aim_cp *)calloc((size_t)ncps, sizeof(aim_cp)) : NULL;
        aim_cp_search_report rep;
        memset(&rep, 0, sizeof(rep));
        if ((ncps == 0 || cps) && aim_h5_read_topology_checked(h5_path, ncps, cps, &rep) == AIM_OK) {
            aim_h5_sbuf_printf(sb, "<AIM Critical Points>\n");
            aim_h5_sbuf_printf(sb, " %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %lld %lld %lld %lld\n",
                              (int)ncps, (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1],
                              (int)rep.counts_nbrc[2], (int)rep.counts_nbrc[3], (int)rep.euler,
                              (int)report_pres, (int)rep.status_flags, (int)rep.n_found, (int)rep.n_written,
                              (int)rep.n_degenerate, (int)rep.n_local_test_failed, (int)rep.rounds,
                              (int)rep.n_new_last_round, (int)rep.source_status,
                              (long long)rep.n_seeds, (long long)rep.n_unconverged,
                              (long long)rep.n_left_region, (long long)rep.n_below_floor);
            for (int32_t i = 0; i < ncps; ++i) {
                aim_h5_sbuf_printf(sb, " %d %d %d %d %d",
                                  (int)(i + 1), (int)cps[i].rank, (int)cps[i].signature,
                                  (int)cps[i].type, (int)cps[i].local_test_passed);
                aim_h5_emit_f64_tok(sb, cps[i].xyz[0]);
                aim_h5_emit_f64_tok(sb, cps[i].xyz[1]);
                aim_h5_emit_f64_tok(sb, cps[i].xyz[2]);
                aim_h5_emit_f64_tok(sb, cps[i].rho);
                aim_h5_emit_f64_tok(sb, cps[i].grad_norm);
                aim_h5_emit_f64_tok(sb, cps[i].hess_eig[0]);
                aim_h5_emit_f64_tok(sb, cps[i].hess_eig[1]);
                aim_h5_emit_f64_tok(sb, cps[i].hess_eig[2]);
                aim_h5_emit_f64_tok(sb, cps[i].laplacian);
                aim_h5_emit_f64_tok(sb, cps[i].krawczyk_radius);
                aim_h5_sbuf_printf(sb, "\n");
            }
            aim_h5_sbuf_printf(sb, "</AIM Critical Points>\n");
        }
        free(cps);
    }

    if (has_bas && nat > 0) {
        aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat, sizeof(aim_atom_result));
        aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat, sizeof(aim_basin_error));
        int have_rows = atoms && errs && aim_h5_read_basins(h5_path, &nat, &has_bie, nat, atoms, errs) == AIM_OK;
        if (have_rows) {
            int any_host = 0;
            for (int32_t i = 0; i < nat; ++i) if (atoms[i].host_basin != 0) any_host = 1;
            aim_h5_sbuf_printf(sb, "<AIM Atomic Basins>\n");
            /* version 3 adds the K3 host column; a file without multi-nuclear basins keeps version 2 */
            aim_h5_sbuf_printf(sb, " %d %d %d %d\n", (int)nat, (int)(has_bie ? 1 : 0), (int)(errs_pres ? 1 : 0),
                               any_host ? 3 : 2);
            for (int32_t i = 0; i < nat; ++i) {
                aim_h5_sbuf_printf(sb, " %d", (int)(atoms[i].atom_index + 1));
                aim_h5_emit_f64_tok(sb, atoms[i].nuclear_charge);
                aim_h5_emit_f64_tok(sb, atoms[i].center[0]);
                aim_h5_emit_f64_tok(sb, atoms[i].center[1]);
                aim_h5_emit_f64_tok(sb, atoms[i].center[2]);
                aim_h5_emit_f64_tok(sb, atoms[i].N);
                aim_h5_emit_f64_tok(sb, atoms[i].q);
                aim_h5_emit_f64_tok(sb, atoms[i].dipole[0]);
                aim_h5_emit_f64_tok(sb, atoms[i].dipole[1]);
                aim_h5_emit_f64_tok(sb, atoms[i].dipole[2]);
                aim_h5_emit_f64_tok(sb, atoms[i].volume);
                aim_h5_emit_f64_tok(sb, atoms[i].G);
                aim_h5_emit_f64_tok(sb, atoms[i].K);
                aim_h5_emit_f64_tok(sb, atoms[i].L);
                aim_h5_emit_f64_tok(sb, atoms[i].V_BIE);
                aim_h5_emit_f64_tok(sb, atoms[i].E_BIE);
                aim_h5_emit_f64_tok(sb, atoms[i].dV_surf);
                aim_h5_emit_f64_tok(sb, atoms[i].lambda_loc);
                aim_h5_emit_f64_tok(sb, errs[i].radial_error_N);
                aim_h5_emit_f64_tok(sb, errs[i].radial_error_L);
                if (any_host)
                    aim_h5_sbuf_printf(sb, " %lld %d %d\n", (long long)errs[i].n_points,
                                       (int)errs[i].n_unconverged_panels, (int)atoms[i].host_basin);
                else
                    aim_h5_sbuf_printf(sb, " %lld %d\n", (long long)errs[i].n_points, (int)errs[i].n_unconverged_panels);
            }
            aim_h5_sbuf_printf(sb, "</AIM Atomic Basins>\n");
        }
        free(atoms); free(errs);
        if (!have_rows) {
            for (int m = 0; m < 8; ++m) free(bie_mats[m]);
            free(a4c); free(r4c);
            return 0;
        }
    }

    if (has_bie && has_bie_grp && nat > 0) {
        static const char *const mtags[8] = {
            "AIM BIE e_intra", "AIM BIE e_inter_matrix", "AIM BIE v_coul_matrix", "AIM BIE v_xc_matrix",
            "AIM BIE v_gaunt_matrix", "AIM BIE v_breit_retard_matrix", "AIM BIE v_nuc_rep_matrix", "AIM BIE 4c Delta AB"
        };
        aim_h5_sbuf_printf(sb, "<AIM BIE>\n %d %d\n", (int)nat, (int)is_4c_bie);
        for (int m = 0; m < 8; ++m) {
            if (!bie_mats[m]) continue;
            size_t cnt = (m == 0) ? (size_t)nat : (size_t)nat * (size_t)nat;
            aim_h5_sbuf_printf(sb, "<%s>\n", mtags[m]);
            for (size_t k = 0; k < cnt; ++k) {
                aim_h5_emit_f64_tok(sb, bie_mats[m][k]);
                if (k % 5u == 4u || k + 1u == cnt) aim_h5_sbuf_printf(sb, "\n");
            }
            aim_h5_sbuf_printf(sb, "</%s>\n", mtags[m]);
        }
        if (a4c) {
            aim_h5_sbuf_printf(sb, "<AIM BIE 4c Atoms>\n");
            for (int32_t i = 0; i < nat; ++i) {
                aim_h5_sbuf_printf(sb, " %d %d", (int)(i + 1), (int)a4c[i].converged);
                aim_h5_emit_f64_tok(sb, a4c[i].T_dirac);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ne_self);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ne_other);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ne_total);
                aim_h5_emit_f64_tok(sb, a4c[i].V_nn_half);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_coulomb_hartree);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_coulomb_xc);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_coulomb_total);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_gaunt_hartree);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_gaunt_xc);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_gaunt_total);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_breit_retard_hartree);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_breit_retard_xc);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_breit_retard_total);
                aim_h5_emit_f64_tok(sb, a4c[i].V_ee_breit_total);
                aim_h5_emit_f64_tok(sb, a4c[i].E_coulomb);
                aim_h5_emit_f64_tok(sb, a4c[i].E_dcg);
                aim_h5_emit_f64_tok(sb, a4c[i].E_dcb);
                aim_h5_emit_f64_tok(sb, a4c[i].lambda_loc);
                aim_h5_sbuf_printf(sb, "\n");
            }
            aim_h5_sbuf_printf(sb, "</AIM BIE 4c Atoms>\n");
        }
        if (r4c) {
            aim_h5_sbuf_printf(sb, "<AIM BIE 4c Report>\n %d %d %d",
                              (int)r4c->xc_tier, (int)r4c->finite_nucleus, (int)r4c->closure_verified);
            aim_h5_emit_f64_tok(sb, r4c->sum_N);
            aim_h5_emit_f64_tok(sb, r4c->sum_T_dirac);
            aim_h5_emit_f64_tok(sb, r4c->sum_V_ne);
            aim_h5_emit_f64_tok(sb, r4c->sum_V_nn);
            aim_h5_emit_f64_tok(sb, r4c->sum_V_ee_coulomb);
            aim_h5_emit_f64_tok(sb, r4c->sum_V_ee_gaunt);
            aim_h5_emit_f64_tok(sb, r4c->sum_V_ee_breit_retard);
            aim_h5_emit_f64_tok(sb, r4c->sum_V_ee_breit_total);
            aim_h5_emit_f64_tok(sb, r4c->sum_E_coulomb);
            aim_h5_emit_f64_tok(sb, r4c->sum_E_dcg);
            aim_h5_emit_f64_tok(sb, r4c->sum_E_dcb);
            aim_h5_emit_f64_tok(sb, r4c->ref_energy_total);
            aim_h5_emit_f64_tok(sb, r4c->closure_residual_N);
            aim_h5_emit_f64_tok(sb, r4c->closure_residual_T_dirac);
            aim_h5_emit_f64_tok(sb, r4c->closure_residual_V_ne);
            aim_h5_emit_f64_tok(sb, r4c->closure_residual_V_ee_coulomb);
            aim_h5_emit_f64_tok(sb, r4c->closure_residual_V_ee_gaunt);
            aim_h5_emit_f64_tok(sb, r4c->closure_residual_V_ee_breit_retard);
            aim_h5_sbuf_printf(sb, "\n</AIM BIE 4c Report>\n");
        }
        aim_h5_sbuf_printf(sb, "</AIM BIE>\n");
    }
    for (int m = 0; m < 8; ++m) free(bie_mats[m]);
    free(a4c);
    free(r4c);

    if (has_ap) {
        aim_h5_sbuf_printf(sb, "<AIM Approximate Density Summary>\n %d %d %d %d %d\n</AIM Approximate Density Summary>\n",
                          (int)ap_ncent, (int)ap_lmax, (int)ap_nlm, (int)ap_nang, (int)ap_tnod);
    }
    if (has_pers) {
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)n_peaks, sizeof(aim_persistence_peak));
        if (pks && aim_h5_read_persistence_tree(h5_path, &n_peaks, n_peaks, pks, &prep) == AIM_OK) {
            aim_h5_sbuf_printf(sb, "<AIM Persistence Peaks>\n %d %d %d %d %d %d",
                              (int)n_peaks, (int)prep.n_superbasin_maxima, (int)prep.n_folded_ripples,
                              (int)prep.n_loop_bonds, (int)prep.n_loop_rings, (int)prep.graph_consistent);
            aim_h5_emit_f64_tok(sb, prep.persistence_tol);
            aim_h5_emit_f64_tok(sb, prep.atom_capture_bohr);
            aim_h5_sbuf_printf(sb, "\n");
            for (int32_t i = 0; i < n_peaks; ++i) {
                aim_h5_sbuf_printf(sb, " %d %d %d %d %d %d",
                                  (pks[i].cp_index >= 0) ? (int)(pks[i].cp_index + 1) : 0,
                                  (pks[i].parent_peak >= 0) ? (int)(pks[i].parent_peak + 1) : 0,
                                  (pks[i].saddle_cp_index >= 0) ? (int)(pks[i].saddle_cp_index + 1) : 0,
                                  (pks[i].superbasin_maximum_peak >= 0) ? (int)(pks[i].superbasin_maximum_peak + 1) : 0,
                                  (pks[i].nearest_atom >= 0) ? (int)(pks[i].nearest_atom + 1) : 0,
                                  (int)pks[i].is_superbasin_maximum);
                aim_h5_emit_f64_tok(sb, pks[i].xyz[0]);
                aim_h5_emit_f64_tok(sb, pks[i].xyz[1]);
                aim_h5_emit_f64_tok(sb, pks[i].xyz[2]);
                aim_h5_emit_f64_tok(sb, pks[i].rho);
                aim_h5_emit_f64_tok(sb, pks[i].persistence);
                aim_h5_sbuf_printf(sb, "\n");
            }
            aim_h5_sbuf_printf(sb, "</AIM Persistence Peaks>\n");
        }
        free(pks);
    }

    if (np_tp > 0 && npts_tp > 0) {
        aim_h5_traced_path_meta *pmeta = (aim_h5_traced_path_meta *)calloc((size_t)np_tp, sizeof(aim_h5_traced_path_meta));
        double *pxyz = (double *)malloc((size_t)npts_tp * 3u * sizeof(double));
        double *prho = (double *)malloc((size_t)npts_tp * sizeof(double));
        double *pgrd = (double *)malloc((size_t)npts_tp * sizeof(double));
        if (pmeta && pxyz && prho && pgrd &&
            aim_h5_read_traced_paths(h5_path, &np_tp, &npts_tp, np_tp, pmeta, (size_t)npts_tp, pxyz, prho, pgrd) == AIM_OK) {
            aim_h5_sbuf_printf(sb, "<AIM Traced Paths>\n %d %d\n<AIM Traced Path Meta>\n",
                              (int)np_tp, (int)npts_tp);
            for (int32_t i = 0; i < np_tp; ++i) {
                aim_h5_sbuf_printf(sb, " %d %d %d %d %d %d %d %d %d",
                                  (int)(i + 1), (int)pmeta[i].path_kind,
                                  (pmeta[i].source_cp_index >= 0) ? (int)(pmeta[i].source_cp_index + 1) : 0,
                                  (int)pmeta[i].branch_sign,
                                  (pmeta[i].terminus_atom_index >= 0) ? (int)(pmeta[i].terminus_atom_index + 1) : 0,
                                  (pmeta[i].terminus_cp_index >= 0) ? (int)(pmeta[i].terminus_cp_index + 1) : 0,
                                  (int)pmeta[i].n_points, (int)pmeta[i].point_offset, (int)pmeta[i].converged);
                aim_h5_emit_f64_tok(sb, pmeta[i].arc_length_bohr);
                aim_h5_emit_f64_tok(sb, pmeta[i].min_rho);
                aim_h5_emit_f64_tok(sb, pmeta[i].max_rho);
                aim_h5_sbuf_printf(sb, "\n");
            }
            aim_h5_sbuf_printf(sb, "</AIM Traced Path Meta>\n<AIM Traced Path Points>\n");
            for (int32_t j = 0; j < npts_tp; ++j) {
                aim_h5_emit_f64_tok(sb, pxyz[3 * j + 0]);
                aim_h5_emit_f64_tok(sb, pxyz[3 * j + 1]);
                aim_h5_emit_f64_tok(sb, pxyz[3 * j + 2]);
                aim_h5_emit_f64_tok(sb, prho[j]);
                aim_h5_emit_f64_tok(sb, pgrd[j]);
                aim_h5_sbuf_printf(sb, "\n");
            }
            aim_h5_sbuf_printf(sb, "</AIM Traced Path Points>\n</AIM Traced Paths>\n");
        }
        free(pmeta); free(pxyz); free(prho); free(pgrd);
    }

    return 1;
}

static int32_t aim_h5_parse_wfx_result_sections(
    const char *h5_spec, const char *raw_buf, size_t raw_len)
{
    if (!h5_spec || !raw_buf || raw_len == 0) return AIM_OK;
    const char *end = raw_buf + raw_len;
    const char *c_end = NULL;

    /* 1. <AIM Critical Points> */
    const char *cp_span = aim_h5_find_tag_span(raw_buf, end, "AIM Critical Points", &c_end);
    if (cp_span && c_end) {
        const char *p = cp_span;
        int32_t head_i[15] = {0};
        int64_t head_l[4] = {0};
        if (aim_h5_read_ints_cur(&p, c_end, 15, head_i) && aim_h5_read_i64_cur(&p, c_end, 4, head_l)) {
            int32_t ncps = head_i[0];
            int32_t rep_pres = head_i[6];
            aim_cp_search_report rep;
            memset(&rep, 0, sizeof(rep));
            rep.counts_nbrc[0] = head_i[1];
            rep.counts_nbrc[1] = head_i[2];
            rep.counts_nbrc[2] = head_i[3];
            rep.counts_nbrc[3] = head_i[4];
            rep.euler = head_i[5];
            rep.status_flags = head_i[7];
            rep.n_found = head_i[8];
            rep.n_written = head_i[9];
            rep.n_degenerate = head_i[10];
            rep.n_local_test_failed = head_i[11];
            rep.rounds = head_i[12];
            rep.n_new_last_round = head_i[13];
            rep.source_status = head_i[14];
            rep.n_seeds = head_l[0];
            rep.n_unconverged = head_l[1];
            rep.n_left_region = head_l[2];
            rep.n_below_floor = head_l[3];
            if (ncps >= 0 && ncps < 1000000) {
                aim_cp *cps = (ncps > 0) ? (aim_cp *)calloc((size_t)ncps, sizeof(aim_cp)) : NULL;
                int ok = (ncps == 0 || cps != NULL);
                for (int32_t i = 0; ok && i < ncps; ++i) {
                    int32_t row_i[5] = {0};
                    double row_d[10] = {0};
                    if (!aim_h5_read_ints_cur(&p, c_end, 5, row_i) ||
                        !aim_h5_read_reals_allow_nan_cur(&p, c_end, 10, row_d)) {
                        ok = 0;
                        break;
                    }
                    cps[i].rank = row_i[1];
                    cps[i].signature = row_i[2];
                    cps[i].type = row_i[3];
                    cps[i].local_test_passed = row_i[4];
                    cps[i].xyz[0] = row_d[0];
                    cps[i].xyz[1] = row_d[1];
                    cps[i].xyz[2] = row_d[2];
                    cps[i].rho = row_d[3];
                    cps[i].grad_norm = row_d[4];
                    cps[i].hess_eig[0] = row_d[5];
                    cps[i].hess_eig[1] = row_d[6];
                    cps[i].hess_eig[2] = row_d[7];
                    cps[i].laplacian = row_d[8];
                    cps[i].krawczyk_radius = row_d[9];
                }
                if (ok) {
                    int32_t rc = aim_h5_write_topology(h5_spec, ncps, cps, rep_pres ? &rep : NULL);
                    free(cps);
                    if (rc != AIM_OK) return rc;
                } else {
                    free(cps);
                }
            }
        }
    }

    /* 2. <AIM Atomic Basins> */
    int32_t parsed_nat = 0, parsed_has_bie = 0;
    const char *bas_span = aim_h5_find_tag_span(raw_buf, end, "AIM Atomic Basins", &c_end);
    if (bas_span && c_end) {
        const char *p = bas_span;
        int32_t hdr[3] = {0};
        if (aim_h5_read_ints_cur(&p, c_end, 3, hdr) && hdr[0] > 0 && hdr[0] < 100000) {
            int32_t nat = hdr[0], hbie = hdr[1], epres = hdr[2];
            if ((hbie != 0 && hbie != 1) || (epres != 0 && epres != 1)) return AIM_ERR_PARSE;
            int32_t ver_tag = 1;
            {
                const char *q = p;
                while (q < c_end && (*q == ' ' || *q == '\t')) ++q;
                if (q < c_end && *q != '\n' && *q != '\r' && isdigit((unsigned char)*q)) {
                    int32_t vtmp = 1;
                    if (aim_h5_read_ints_cur(&p, c_end, 1, &vtmp)) ver_tag = vtmp;
                }
            }
            if (ver_tag != 1 && ver_tag != 2 && ver_tag != 3) return AIM_ERR_PARSE;
            int32_t n_reals = (ver_tag >= 2) ? 19 : 20;
            parsed_nat = nat;
            parsed_has_bie = hbie ? 1 : 0;
            aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat, sizeof(aim_atom_result));
            aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat, sizeof(aim_basin_error));
            if (!atoms || !errs) { free(atoms); free(errs); return AIM_ERR_NOMEM; }
            int ok = 1;
            for (int32_t i = 0; ok && i < nat; ++i) {
                int32_t idx1 = 0, nun = 0, host1 = 0;
                int64_t npt = 0;
                double vals[20] = {0};
                if (!aim_h5_read_ints_cur(&p, c_end, 1, &idx1) ||
                    !aim_h5_read_reals_allow_nan_cur(&p, c_end, n_reals, vals) ||
                    !aim_h5_read_i64_cur(&p, c_end, 1, &npt) ||
                    !aim_h5_read_ints_cur(&p, c_end, 1, &nun) ||
                    (ver_tag >= 3 && !aim_h5_read_ints_cur(&p, c_end, 1, &host1))) {
                    ok = 0;
                    break;
                }
                atoms[i].host_basin = host1;
                int off = (ver_tag >= 2) ? 13 : 14;
                atoms[i].atom_index = (idx1 > 0) ? (idx1 - 1) : -1;
                atoms[i].nuclear_charge = vals[0];
                atoms[i].center[0] = vals[1];
                atoms[i].center[1] = vals[2];
                atoms[i].center[2] = vals[3];
                atoms[i].N = vals[4];
                atoms[i].q = vals[5];
                atoms[i].dipole[0] = vals[6];
                atoms[i].dipole[1] = vals[7];
                atoms[i].dipole[2] = vals[8];
                atoms[i].volume = vals[9];
                atoms[i].G = vals[10];
                atoms[i].K = vals[11];
                atoms[i].L = vals[12];
                atoms[i].reserved_energy = NAN;
                atoms[i].V_BIE = vals[off + 0];
                atoms[i].E_BIE = vals[off + 1];
                atoms[i].dV_surf = vals[off + 2];
                atoms[i].lambda_loc = vals[off + 3];
                errs[i].radial_error_N = vals[off + 4];
                errs[i].radial_error_L = vals[off + 5];
                errs[i].n_points = npt;
                errs[i].n_unconverged_panels = nun;
            }
            if (ok) {
                int32_t rc = aim_h5_write_basins(h5_spec, nat, atoms, epres ? errs : NULL, parsed_has_bie);
                free(atoms); free(errs);
                if (rc != AIM_OK) return rc;
                /* Legacy result summaries lack an explicit route outcome. Restore the recorded status
                 * below if present; otherwise the reader infers availability from the imported rows. */
                if (parsed_has_bie) {
                    rc = aim_h5_write_bie_status(h5_spec, NULL, NULL);
                    if (rc != AIM_OK) return rc;
                }
            } else {
                free(atoms); free(errs);
                return AIM_ERR_PARSE;
            }
        } else return AIM_ERR_PARSE;
    }

    /* 3. <AIM BIE> */
    const char *bie_span = aim_h5_find_tag_span(raw_buf, end, "AIM BIE", &c_end);
    int legacy_bie_tags = 0; /* pre-0.0.2 files spell the same block <AIM IQA ...> */
    if (!bie_span) {
        bie_span = aim_h5_find_tag_span(raw_buf, end, "AIM IQA", &c_end);
        legacy_bie_tags = bie_span != NULL;
    }
    if (bie_span && c_end) {
        const char *p = bie_span;
        int32_t ihdr[2] = {0};
        if (aim_h5_read_ints_cur(&p, c_end, 2, ihdr) && ihdr[0] > 0 && ihdr[0] < 100000) {
            int32_t nat = ihdr[0], is_4c = ihdr[1];
            static const char *const mtags_bie[8] = {
                "AIM BIE e_intra", "AIM BIE e_inter_matrix", "AIM BIE v_coul_matrix", "AIM BIE v_xc_matrix",
                "AIM BIE v_gaunt_matrix", "AIM BIE v_breit_retard_matrix", "AIM BIE v_nuc_rep_matrix", "AIM BIE 4c Delta AB"
            };
            static const char *const mtags_legacy[8] = {
                "AIM IQA e_intra", "AIM IQA e_inter_matrix", "AIM IQA v_coul_matrix", "AIM IQA v_xc_matrix",
                "AIM IQA v_gaunt_matrix", "AIM IQA v_breit_retard_matrix", "AIM IQA v_nuc_rep_matrix", "AIM IQA 4c Delta AB"
            };
            const char *const *mtags = legacy_bie_tags ? mtags_legacy : mtags_bie;
            double *mats[8];
            for (int m = 0; m < 8; ++m) {
                mats[m] = NULL;
                const char *me = NULL;
                const char *ms = aim_h5_find_tag_span(bie_span, c_end, mtags[m], &me);
                if (ms && me) {
                    size_t cnt = (m == 0) ? (size_t)nat : (size_t)nat * (size_t)nat;
                    double *buf = (double *)malloc(cnt * sizeof(double));
                    const char *mp = ms;
                    if (buf && aim_h5_read_reals_allow_nan_cur(&mp, me, cnt, buf)) {
                        mats[m] = buf;
                    } else {
                        free(buf);
                    }
                }
            }
            aim_4c_atom_bie *a4c = NULL;
            const char *ae = NULL;
            const char *as = aim_h5_find_tag_span(bie_span, c_end, legacy_bie_tags ? "AIM IQA 4c Atoms" : "AIM BIE 4c Atoms", &ae);
            if (as && ae) {
                a4c = (aim_4c_atom_bie *)calloc((size_t)nat, sizeof(aim_4c_atom_bie));
                const char *ap = as;
                int ok4 = (a4c != NULL);
                for (int32_t i = 0; ok4 && i < nat; ++i) {
                    int32_t h2[2] = {0};
                    double v19[19] = {0};
                    if (!aim_h5_read_ints_cur(&ap, ae, 2, h2) ||
                        !aim_h5_read_reals_allow_nan_cur(&ap, ae, 19, v19)) {
                        ok4 = 0;
                        break;
                    }
                    a4c[i].atom_index = i;
                    a4c[i].converged = h2[1];
                    a4c[i].T_dirac = v19[0];
                    a4c[i].V_ne_self = v19[1];
                    a4c[i].V_ne_other = v19[2];
                    a4c[i].V_ne_total = v19[3];
                    a4c[i].V_nn_half = v19[4];
                    a4c[i].V_ee_coulomb_hartree = v19[5];
                    a4c[i].V_ee_coulomb_xc = v19[6];
                    a4c[i].V_ee_coulomb_total = v19[7];
                    a4c[i].V_ee_gaunt_hartree = v19[8];
                    a4c[i].V_ee_gaunt_xc = v19[9];
                    a4c[i].V_ee_gaunt_total = v19[10];
                    a4c[i].V_ee_breit_retard_hartree = v19[11];
                    a4c[i].V_ee_breit_retard_xc = v19[12];
                    a4c[i].V_ee_breit_retard_total = v19[13];
                    a4c[i].V_ee_breit_total = v19[14];
                    a4c[i].E_coulomb = v19[15];
                    a4c[i].E_dcg = v19[16];
                    a4c[i].E_dcb = v19[17];
                    a4c[i].lambda_loc = v19[18];
                }
                if (!ok4) { free(a4c); a4c = NULL; }
            }
            aim_4c_bie_report *r4c = NULL;
            const char *re = NULL;
            const char *rs = aim_h5_find_tag_span(bie_span, c_end, legacy_bie_tags ? "AIM IQA 4c Report" : "AIM BIE 4c Report", &re);
            if (rs && re) {
                const char *rp = rs;
                int32_t rh[3] = {0};
                double rv[18] = {0};
                if (aim_h5_read_ints_cur(&rp, re, 3, rh) &&
                    aim_h5_read_reals_allow_nan_cur(&rp, re, 18, rv)) {
                    r4c = (aim_4c_bie_report *)calloc(1, sizeof(aim_4c_bie_report));
                    if (r4c) {
                        r4c->n_atoms = nat;
                        r4c->xc_tier = rh[0];
                        r4c->finite_nucleus = rh[1];
                        r4c->closure_verified = rh[2];
                        r4c->sum_N = rv[0];
                        r4c->sum_T_dirac = rv[1];
                        r4c->sum_V_ne = rv[2];
                        r4c->sum_V_nn = rv[3];
                        r4c->sum_V_ee_coulomb = rv[4];
                        r4c->sum_V_ee_gaunt = rv[5];
                        r4c->sum_V_ee_breit_retard = rv[6];
                        r4c->sum_V_ee_breit_total = rv[7];
                        r4c->sum_E_coulomb = rv[8];
                        r4c->sum_E_dcg = rv[9];
                        r4c->sum_E_dcb = rv[10];
                        r4c->ref_energy_total = rv[11];
                        r4c->closure_residual_N = rv[12];
                        r4c->closure_residual_T_dirac = rv[13];
                        r4c->closure_residual_V_ne = rv[14];
                        r4c->closure_residual_V_ee_coulomb = rv[15];
                        r4c->closure_residual_V_ee_gaunt = rv[16];
                        r4c->closure_residual_V_ee_breit_retard = rv[17];
                    }
                }
            }
            aim_h5_bie_data bie_d;
            memset(&bie_d, 0, sizeof(bie_d));
            bie_d.n_atoms = nat;
            bie_d.is_four_component = is_4c ? 1 : 0;
            bie_d.e_intra = mats[0];
            bie_d.e_inter_matrix = mats[1];
            bie_d.v_coul_matrix = mats[2];
            bie_d.v_xc_matrix = mats[3];
            bie_d.v_gaunt_matrix = mats[4];
            bie_d.v_breit_retard_matrix = mats[5];
            bie_d.v_nuc_rep_matrix = mats[6];
            bie_d.atoms_4c = a4c;
            bie_d.report_4c = r4c;
            int32_t rc = aim_h5_write_bie(h5_spec, &bie_d);
            if (rc == AIM_OK && (mats[7] || r4c)) {
                aim_h5_io_lock();
                H5E_auto2_t old_func = NULL; void *old_client = NULL;
                aim_h5_silence_h5_errors_begin(&old_func, &old_client);
                hid_t fid = -1, mol = -1; int close_mol = 0; int32_t orc = AIM_OK;
                hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_spec, "aim", &fid, &mol, &close_mol, &orc);
                if (g_aim >= 0) {
                    char cnb_grp[8];
                    hid_t gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
                    if (gbie >= 0) {
                        if (mats[7]) {
                            hsize_t d2[2] = {(hsize_t)nat, (hsize_t)nat};
                            (void)aim_h5_h5_replace_f64_arr(gbie, "4c_delta_ab", 2, d2, mats[7]);
                        }
                        if (r4c) {
                            (void)aim_h5_h5_replace_f64_scalar(gbie, "4c_ref_energy_total", r4c->ref_energy_total);
                            (void)aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_N", r4c->closure_residual_N);
                            (void)aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_T_dirac", r4c->closure_residual_T_dirac);
                            (void)aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ne", r4c->closure_residual_V_ne);
                            (void)aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ee_coulomb", r4c->closure_residual_V_ee_coulomb);
                            (void)aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ee_gaunt", r4c->closure_residual_V_ee_gaunt);
                            (void)aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ee_breit_retard", r4c->closure_residual_V_ee_breit_retard);
                        }
                        H5Gclose(gbie);
                    }
                }
                aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
                aim_h5_silence_h5_errors_end(old_func, old_client);
                aim_h5_io_unlock();
            }
            for (int m = 0; m < 8; ++m) free(mats[m]);
            free(a4c);
            free(r4c);
            if (rc != AIM_OK) return rc;
        }
    }

    /* 4. <AIM Persistence Peaks> */
    const char *pk_span = aim_h5_find_tag_span(raw_buf, end, "AIM Persistence Peaks", &c_end);
    if (pk_span && c_end) {
        const char *p = pk_span;
        int32_t ph[6] = {0};
        double pd[2] = {0};
        if (aim_h5_read_ints_cur(&p, c_end, 6, ph) && aim_h5_read_reals_allow_nan_cur(&p, c_end, 2, pd)) {
            int32_t npk = ph[0];
            if (npk > 0 && npk < 1000000) {
                aim_persistence_report prep;
                memset(&prep, 0, sizeof(prep));
                prep.n_peaks = npk;
                prep.n_superbasin_maxima = ph[1];
                prep.n_folded_ripples = ph[2];
                prep.n_loop_bonds = ph[3];
                prep.n_loop_rings = ph[4];
                prep.graph_consistent = ph[5];
                prep.persistence_tol = pd[0];
                prep.atom_capture_bohr = pd[1];
                aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)npk, sizeof(aim_persistence_peak));
                int ok = (pks != NULL);
                for (int32_t i = 0; ok && i < npk; ++i) {
                    int32_t ri[6] = {0};
                    double rd[5] = {0};
                    if (!aim_h5_read_ints_cur(&p, c_end, 6, ri) ||
                        !aim_h5_read_reals_allow_nan_cur(&p, c_end, 5, rd)) {
                        ok = 0;
                        break;
                    }
                    pks[i].cp_index = (ri[0] > 0) ? (ri[0] - 1) : -1;
                    pks[i].parent_peak = (ri[1] > 0) ? (ri[1] - 1) : -1;
                    pks[i].saddle_cp_index = (ri[2] > 0) ? (ri[2] - 1) : -1;
                    pks[i].superbasin_maximum_peak = (ri[3] > 0) ? (ri[3] - 1) : -1;
                    pks[i].nearest_atom = (ri[4] > 0) ? (ri[4] - 1) : -1;
                    pks[i].is_superbasin_maximum = ri[5];
                    pks[i].xyz[0] = rd[0];
                    pks[i].xyz[1] = rd[1];
                    pks[i].xyz[2] = rd[2];
                    pks[i].rho = rd[3];
                    pks[i].persistence = rd[4];
                }
                if (ok) {
                    int32_t rc = aim_h5_write_persistence_tree(h5_spec, npk, pks, &prep);
                    free(pks);
                    if (rc != AIM_OK) return rc;
                } else {
                    free(pks);
                }
            }
        }
    }

    /* 5. <AIM Traced Paths> */
    const char *tp_span = aim_h5_find_tag_span(raw_buf, end, "AIM Traced Paths", &c_end);
    if (tp_span && c_end) {
        const char *p = tp_span;
        int32_t th[2] = {0};
        if (aim_h5_read_ints_cur(&p, c_end, 2, th) && th[0] > 0 && th[1] > 0 &&
            th[0] < 1000000 && th[1] < 50000000) {
            int32_t np = th[0], npts = th[1];
            const char *me = NULL, *pe = NULL;
            const char *ms = aim_h5_find_tag_span(tp_span, c_end, "AIM Traced Path Meta", &me);
            const char *ps = aim_h5_find_tag_span(tp_span, c_end, "AIM Traced Path Points", &pe);
            if (ms && me && ps && pe) {
                aim_h5_traced_path_meta *pmeta = (aim_h5_traced_path_meta *)calloc((size_t)np, sizeof(aim_h5_traced_path_meta));
                double *pxyz = (double *)malloc((size_t)npts * 3u * sizeof(double));
                double *prho = (double *)malloc((size_t)npts * sizeof(double));
                double *pgrd = (double *)malloc((size_t)npts * sizeof(double));
                int ok = (pmeta && pxyz && prho && pgrd);
                const char *mp = ms;
                for (int32_t i = 0; ok && i < np; ++i) {
                    int32_t ri[9] = {0};
                    double rd[3] = {0};
                    if (!aim_h5_read_ints_cur(&mp, me, 9, ri) ||
                        !aim_h5_read_reals_allow_nan_cur(&mp, me, 3, rd)) {
                        ok = 0;
                        break;
                    }
                    pmeta[i].path_kind = ri[1];
                    pmeta[i].source_cp_index = (ri[2] > 0) ? (ri[2] - 1) : -1;
                    pmeta[i].branch_sign = ri[3];
                    pmeta[i].terminus_atom_index = (ri[4] > 0) ? (ri[4] - 1) : -1;
                    pmeta[i].terminus_cp_index = (ri[5] > 0) ? (ri[5] - 1) : -1;
                    pmeta[i].n_points = ri[6];
                    pmeta[i].point_offset = ri[7];
                    pmeta[i].converged = ri[8];
                    pmeta[i].arc_length_bohr = rd[0];
                    pmeta[i].min_rho = rd[1];
                    pmeta[i].max_rho = rd[2];
                }
                const char *pp = ps;
                for (int32_t j = 0; ok && j < npts; ++j) {
                    double pt5[5] = {0};
                    if (!aim_h5_read_reals_allow_nan_cur(&pp, pe, 5, pt5)) {
                        ok = 0;
                        break;
                    }
                    pxyz[3 * j + 0] = pt5[0];
                    pxyz[3 * j + 1] = pt5[1];
                    pxyz[3 * j + 2] = pt5[2];
                    prho[j] = pt5[3];
                    pgrd[j] = pt5[4];
                }
                if (ok) {
                    int32_t rc = aim_h5_write_traced_paths(h5_spec, np, pmeta, npts, pxyz, prho, pgrd);
                    free(pmeta); free(pxyz); free(prho); free(pgrd);
                    if (rc != AIM_OK) return rc;
                } else {
                    free(pmeta); free(pxyz); free(prho); free(pgrd);
                }
            }
        }
    }

    /* 6. <AIM Results Summary> metadata */
    const char *sum_span = aim_h5_find_tag_span(raw_buf, end, "AIM Results Summary", &c_end);
    if (sum_span && c_end) {
        char st_tok[64] = {0}, ver_tok[64] = {0};
        char sum_partition[64] = {0};
        char sum_bie_status[32] = {0}, sum_bie_reason[64] = {0};
        char energy_operator[64] = {0};
        int32_t spinor_basins = -1;
        double wall_s = NAN;
        int32_t sum_native_status = 0, sum_has_native = 0;
        int32_t sum_has_bie_status = 0, sum_has_bie_reason = 0;
        char sum_native_op[64] = {0}, sum_basin_op[64] = {0};
        double sum_native_e = NAN, sum_native_ref = NAN, sum_native_host = NAN;
        const char *p = sum_span;
        char kbuf[64], vbuf[64];
        while (aim_h5_read_token_cur(&p, c_end, kbuf, sizeof(kbuf))) {
            if (!aim_h5_read_token_cur(&p, c_end, vbuf, sizeof(vbuf))) {
                if (strcmp(kbuf, "bie_status") == 0 || strcmp(kbuf, "bie_reason") == 0) return AIM_ERR_PARSE;
                break;
            }
            if (strcmp(kbuf, "status") == 0) {
                (void)snprintf(st_tok, sizeof(st_tok), "%s", vbuf);
            } else if (strcmp(kbuf, "engine_version") == 0) {
                (void)snprintf(ver_tok, sizeof(ver_tok), "%s", vbuf);
            } else if (strcmp(kbuf, "bie_partition") == 0) {
                (void)snprintf(sum_partition, sizeof(sum_partition), "%s", vbuf);
            } else if (strcmp(kbuf, "bie_status") == 0) {
                if (sum_has_bie_status || !aim_h5_wfx_bie_status_known(vbuf) ||
                    !aim_h5_wfx_bie_token_valid(vbuf, sizeof(sum_bie_status), 0)) return AIM_ERR_PARSE;
                memcpy(sum_bie_status, vbuf, strlen(vbuf) + 1u);
                sum_has_bie_status = 1;
            } else if (strcmp(kbuf, "bie_reason") == 0) {
                if (sum_has_bie_reason || !aim_h5_wfx_bie_token_valid(vbuf, sizeof(sum_bie_reason), 0))
                    return AIM_ERR_PARSE;
                memcpy(sum_bie_reason, vbuf, strlen(vbuf) + 1u);
                sum_has_bie_reason = 1;
            } else if (strcmp(kbuf, "wall_time_sec") == 0) {
                const char *vp = vbuf;
                (void)aim_h5_read_reals_allow_nan_cur(&vp, vbuf + strlen(vbuf), 1, &wall_s);
            } else if (strcmp(kbuf, "spinor_basins") == 0) {
                if (spinor_basins >= 0 || !parsed_nat || (strcmp(vbuf, "0") && strcmp(vbuf, "1")))
                    return AIM_ERR_PARSE;
                spinor_basins = vbuf[0] - '0';
            } else if (strcmp(kbuf, "4c_energy_operator") == 0) {
                if (!parsed_has_bie || !bie_span || energy_operator[0] || !aim_h5_4c_operator_flag(vbuf))
                    return AIM_ERR_PARSE;
                memcpy(energy_operator, vbuf, strlen(vbuf) + 1);
            } else if (strcmp(kbuf, "4c_native_status") == 0) {
                char *e = NULL;
                long v = strtol(vbuf, &e, 10);
                if (e == vbuf || *e || v < -1 || v > 1) return AIM_ERR_PARSE;
                sum_native_status = (int32_t)v;
                sum_has_native = 1;
            } else if (strcmp(kbuf, "4c_native_operator") == 0) {
                (void)snprintf(sum_native_op, sizeof(sum_native_op), "%s", vbuf);
            } else if (strcmp(kbuf, "4c_basin_energy_operator") == 0) {
                (void)snprintf(sum_basin_op, sizeof(sum_basin_op), "%s", vbuf);
            } else if (strcmp(kbuf, "4c_sum_E_native") == 0 || strcmp(kbuf, "4c_ref_E_native") == 0 ||
                       strcmp(kbuf, "4c_native_minus_host") == 0) {
                double x = NAN;
                const char *vp = vbuf;
                (void)aim_h5_read_reals_allow_nan_cur(&vp, vbuf + strlen(vbuf), 1, &x);
                if (kbuf[3] == 's') sum_native_e = x;
                else if (kbuf[3] == 'r') sum_native_ref = x;
                else sum_native_host = x;
            }
        }
        if (sum_has_bie_reason && !sum_has_bie_status) return AIM_ERR_PARSE;
        if (st_tok[0] || ver_tok[0] || sum_partition[0] || sum_has_bie_status || isfinite(wall_s) ||
            spinor_basins >= 0 || energy_operator[0] || sum_has_native) {
            aim_h5_io_lock();
            H5E_auto2_t old_func = NULL; void *old_client = NULL;
            aim_h5_silence_h5_errors_begin(&old_func, &old_client);
            hid_t fid = -1, mol = -1; int close_mol = 0; int32_t orc = AIM_OK;
            hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_spec, "aim", &fid, &mol, &close_mol, &orc);
            if (g_aim >= 0) {
                if (spinor_basins >= 0) {
                    hid_t debug = aim_h5_h5_ensure_group(g_aim, "debug");
                    hid_t basin = debug < 0 ? -1 : aim_h5_h5_ensure_group(debug, "basin_integration");
                    if (basin < 0 || !aim_h5_h5_replace_i32_scalar(basin, "is_four_component", spinor_basins) ||
                        !aim_h5_h5_replace_i32_scalar(g_aim, "has_debug", 1)) orc = AIM_ERR_IO;
                    if (basin >= 0) H5Gclose(basin);
                    if (debug >= 0) H5Gclose(debug);
                }
                if (energy_operator[0]) {
                    int32_t is4c = 0;
                    if (!aim_h5_h5_get_i32_scalar(g_aim, "bie/is_four_component", &is4c) || is4c != 1 ||
                        spinor_basins == 0) orc = AIM_ERR_PARSE;
                    else if (!aim_h5_h5_replace_str_scalar(g_aim, "bie/4c_energy_operator", energy_operator))
                        orc = AIM_ERR_IO;
                }
                if (st_tok[0]) (void)aim_h5_h5_replace_str_scalar(g_aim, "status", st_tok);
                if (ver_tok[0]) (void)aim_h5_h5_replace_str_scalar(g_aim, "engine_version", ver_tok);
                if (isfinite(wall_s)) (void)aim_h5_h5_replace_f64_scalar(g_aim, "wall_time_sec", wall_s);
                if (sum_has_native) {
                    hid_t gbie = aim_h5_h5_ensure_group(g_aim, "bie");
                    if (gbie < 0 ||
                        !aim_h5_h5_replace_i32_scalar(gbie, "4c_native_status", sum_native_status) ||
                        !aim_h5_h5_replace_str_scalar(gbie, "4c_native_operator", sum_native_op) ||
                        !aim_h5_h5_replace_str_scalar(gbie, "4c_basin_energy_operator", sum_basin_op) ||
                        !aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_E_native", sum_native_e) ||
                        !aim_h5_h5_replace_f64_scalar(gbie, "4c_ref_E_native", sum_native_ref) ||
                        !aim_h5_h5_replace_f64_scalar(gbie, "4c_native_minus_host", sum_native_host)) orc = AIM_ERR_IO;
                    if (gbie >= 0) H5Gclose(gbie);
                }
            }
            aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
            aim_h5_silence_h5_errors_end(old_func, old_client);
            aim_h5_io_unlock();
            if (orc != AIM_OK) return orc;
            /* a partition name this version does not know is left unrecorded: the file then infers it */
            if (sum_partition[0] && parsed_has_bie) (void)aim_h5_write_bie_partition(h5_spec, sum_partition);
            if (sum_has_bie_status) {
                orc = aim_h5_write_bie_status(
                    h5_spec, sum_bie_status, sum_has_bie_reason ? sum_bie_reason : "");
                if (orc != AIM_OK) return orc;
            }
        }
    }
    (void)parsed_nat;
    return AIM_OK;
}

static int32_t aim_h5_parse_wfx_aim_results_into_target(const char *target, const char *buf, size_t len)
{
    if (!aim_wfx_has_frames(buf)) return aim_h5_parse_wfx_result_sections(target, buf, len);
    char *first = NULL;
    size_t n = 0;
    int32_t rc = aim_wfx_materialize_frame(buf, len, 0, &first, &n, NULL, NULL);
    if (rc == AIM_OK) rc = aim_h5_parse_wfx_result_sections(target, first, n);
    free(first);
    return rc;
}

int32_t aim_h5_add_wfx_molecule(
    const char *h5_path, const char *mol_id, const char *wfx_path)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfx_path || !*wfx_path) return AIM_ERR_ARG;
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) return AIM_ERR_ARG;
    }
    if (strlen(mol_id) > 255 || strcmp(mol_id, ".") == 0 || strcmp(mol_id, "..") == 0) return AIM_ERR_ARG;
    if (aim_h5_file_has_magic(wfx_path)) return AIM_ERR_PARSE;

    char *fpath = NULL, *unused_mid = NULL;
    int32_t rc = aim_h5_split_path_target(h5_path, &fpath, &unused_mid);
    free(unused_mid);
    if (rc != AIM_OK) { free(fpath); return rc; }

    size_t raw_len = 0;
    char *raw_buf = aim_wfx_read_raw_file_buf(wfx_path, &raw_len, &rc);
    if (!raw_buf) { free(fpath); return rc != AIM_OK ? rc : AIM_ERR_IO; }

    aim_h5_io_lock();
    rc = aim_h5_add_raw_wfx_molecule_locked(fpath, mol_id, raw_buf, raw_len, NULL);
    aim_h5_io_unlock();
    if (rc == AIM_OK) {
        char spec[1400];
        int sn = snprintf(spec, sizeof(spec), "%s#%s", fpath, mol_id);
        if (sn > 0 && (size_t)sn < sizeof(spec)) {
            rc = aim_h5_parse_wfx_aim_results_into_target(spec, raw_buf, raw_len);
        }
    }
    free(raw_buf);
    free(fpath);
    return rc;
}

int32_t aim_h5_add_wfn_molecule(
    const char *h5_path, const char *mol_id, const aim_wfn *wfn, const char *title)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfn) return AIM_ERR_ARG;
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) return AIM_ERR_ARG;
    }
    if (strlen(mol_id) > 255 || strcmp(mol_id, ".") == 0 || strcmp(mol_id, "..") == 0) return AIM_ERR_ARG;

    char *fpath = NULL, *unused_mid = NULL;
    int32_t rc = aim_h5_split_path_target(h5_path, &fpath, &unused_mid);
    free(unused_mid);
    if (rc != AIM_OK) { free(fpath); return rc; }

    char *tmp_wfx = NULL;
    rc = aim_h5_reserve_sibling(fpath, ".wfx", &tmp_wfx);
    if (rc != AIM_OK) { free(fpath); return rc; }
    rc = aim_wfn_write_wfx3(wfn, tmp_wfx);
    if (rc != AIM_OK) {
        (void)remove(tmp_wfx); free(tmp_wfx);
        free(fpath);
        return rc;
    }
    size_t raw_len = 0;
    char *raw_buf = aim_wfx_read_raw_file_buf(tmp_wfx, &raw_len, &rc);
    (void)remove(tmp_wfx); free(tmp_wfx);
    if (!raw_buf) {
        free(fpath);
        return rc != AIM_OK ? rc : AIM_ERR_IO;
    }
    aim_h5_io_lock();
    rc = aim_h5_add_raw_wfx_molecule_locked(fpath, mol_id, raw_buf, raw_len, title);
    aim_h5_io_unlock();
    free(raw_buf);
    free(fpath);
    return rc;
}

int32_t aim_wfx_to_h5(const char *wfx_path, const char *h5_path)
{
    aim_error_detail_clear();
    if (!wfx_path || !*wfx_path || !h5_path || !*h5_path) return AIM_ERR_ARG;
    if (aim_h5_file_has_magic(wfx_path)) return AIM_ERR_PARSE;

    char *fpath = NULL, *mol_id = NULL;
    int32_t rc = aim_h5_split_path_target(h5_path, &fpath, &mol_id);
    if (rc != AIM_OK) { free(fpath); free(mol_id); return rc; }

    if (mol_id && *mol_id) {
        rc = aim_h5_add_wfx_molecule(fpath, mol_id, wfx_path);
        free(fpath);
        free(mol_id);
        return rc;
    }
    free(mol_id);

    size_t raw_len = 0;
    char *raw_buf = aim_wfx_read_raw_file_buf(wfx_path, &raw_len, &rc);
    if (!raw_buf) { free(fpath); return rc != AIM_OK ? rc : AIM_ERR_IO; }

    if (aim_h5_file_has_magic(fpath) && !aim_is_h5_file(fpath)) {
        free(raw_buf); free(fpath);
        return AIM_ERR_UNSUPPORTED;
    }
    char *tmp_path = NULL;
    rc = aim_h5_reserve_sibling(fpath, ".aimh5", &tmp_path);
    if (rc != AIM_OK) { free(raw_buf); free(fpath); return rc; }

    int32_t lv_lo = AIM_H5_LIBVER_V110, lv_hi = AIM_H5_LIBVER_V110;
    (void)aim_h5_get_libver(&lv_lo, &lv_hi);

    aim_h5_io_lock();
    H5E_auto2_t old_func; void *old_client;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fcpl = aim_h5_make_fcpl();
    hid_t fapl = aim_h5_make_fapl(1);
    hid_t fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(tmp_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
    if (fcpl >= 0) H5Pclose(fcpl);
    if (fapl >= 0) H5Pclose(fapl);
    int32_t wrc = AIM_ERR_IO;
    if (fid >= 0) {
        int ok = aim_h5_h5_put_str_attr(fid, "format", "aim_h5") &&
                 aim_h5_h5_put_str_attr(fid, "format_name", "AIM HDF5") &&
                 aim_h5_h5_put_str_attr(fid, "format_version", "1.0.0") &&
                 aim_h5_h5_put_str_attr(fid, "container_kind", "single_molecule") &&
                 aim_h5_h5_put_str_attr(fid, "units", "hartree_atomic_units") &&
                 aim_h5_h5_put_i32_attr(fid, "index_base", 0) &&
                 aim_h5_h5_put_str_attr(fid, "producer", "libaim") &&
                 aim_h5_h5_put_str_attr(fid, "hdf5_libver", aim_h5_libver_tag(lv_lo)) &&
                 aim_h5_h5_put_str_attr(fid, "hdf5_libver_high", aim_h5_libver_tag(lv_hi));
        wrc = ok ? aim_h5_write_raw_wfx_into_mol_root(fid, fid, raw_buf, raw_len, NULL) : AIM_ERR_IO;
        if (H5Fclose(fid) < 0) wrc = AIM_ERR_IO;
    }
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (wrc == AIM_OK) wrc = aim_h5_parse_wfx_aim_results_into_target(tmp_path, raw_buf, raw_len);
    if (wrc == AIM_OK) wrc = aim_h5_replace_file(tmp_path, fpath);
    if (wrc != AIM_OK) (void)remove(tmp_path);
    free(tmp_path); free(raw_buf); free(fpath);
    return wrc;
}


static int aim_h5_synth_unrolled_prims(
    hid_t g_bas, const char *sector, int32_t idx_base, int32_t n_atoms,
    int32_t *n_out, int32_t **ctr1_out, int32_t **typ_out, int32_t **lxyz_out,
    double **exp_out, double **coeff_out)
{
    hid_t gs = aim_h5_h5_group_open_opt(g_bas, sector);
    if (gs < 0) return 0;
    hid_t gu = aim_h5_h5_group_open_opt(gs, "unrolled_primitives");
    H5Gclose(gs);
    if (gu < 0) return 0;

    int32_t np = 0;
    size_t nc = 0, nlx = 0, nly = 0, nlz = 0, ne = 0;
    int32_t *ctr = aim_h5_h5_read_i32_all(gu, "center_index", NULL, NULL, &nc);
    int32_t *lx  = aim_h5_h5_read_i32_all(gu, "lx", NULL, NULL, &nlx);
    int32_t *ly  = aim_h5_h5_read_i32_all(gu, "ly", NULL, NULL, &nly);
    int32_t *lz  = aim_h5_h5_read_i32_all(gu, "lz", NULL, NULL, &nlz);
    double  *ex  = aim_h5_h5_read_f64_all(gu, "exponents", NULL, NULL, &ne);
    double  *cf  = NULL;
    if (coeff_out && aim_h5_h5_link_exists(gu, "coefficients")) {
        size_t ncf = 0;
        cf = aim_h5_h5_read_f64_all(gu, "coefficients", NULL, NULL, &ncf);
        if (!cf || ncf != ne) {
            free(ctr); free(lx); free(ly); free(lz); free(ex); free(cf);
            H5Gclose(gu);
            return 0;
        }
    }
    if (!aim_h5_h5_link_exists(gu, "n_primitives")) {
        if (nc <= INT32_MAX) np = (int32_t)nc;
    } else if (!aim_h5_h5_get_i32_scalar(gu, "n_primitives", &np)) {
        np = 0;
    }
    H5Gclose(gu);

    if (!lx || !ly || !lz || !ex || np <= 0 || (uint64_t)np * 3 * sizeof(int32_t) > SIZE_MAX ||
        !aim_h5_valid_indices(ctr, nc, idx_base, n_atoms) || !aim_alphas_ok(ex, ne) ||
        nc != (size_t)np || nlx != (size_t)np || nly != (size_t)np || nlz != (size_t)np || ne != (size_t)np) {
        free(ctr); free(lx); free(ly); free(lz); free(ex); free(cf);
        return 0;
    }
    int32_t *typ = (int32_t *)calloc((size_t)np, sizeof(int32_t));
    int32_t *lxyz = (int32_t *)calloc(3u * (size_t)np, sizeof(int32_t));
    if (!typ || !lxyz) {
        free(ctr); free(lx); free(ly); free(lz); free(ex); free(cf); free(typ); free(lxyz);
        return 0;
    }
    int32_t shift = (idx_base == 0) ? 1 : 0;
    for (int32_t i = 0; i < np; ++i) {
        ctr[i] += shift;
        int32_t e0 = lx[i], e1 = ly[i], e2 = lz[i];
        int32_t kt = aim_lxyz_to_keith_type(e0, e1, e2);
        if (kt < 1) {
            free(ctr); free(lx); free(ly); free(lz); free(ex); free(cf); free(typ); free(lxyz);
            return 0;
        }
        typ[i] = kt;
        lxyz[3 * (size_t)i + 0] = e0;
        lxyz[3 * (size_t)i + 1] = e1;
        lxyz[3 * (size_t)i + 2] = e2;
    }
    free(lx); free(ly); free(lz);
    *n_out = np;
    *ctr1_out = ctr;
    *typ_out = typ;
    *lxyz_out = lxyz;
    *exp_out = ex;
    if (coeff_out) *coeff_out = cf;
    else free(cf);
    return 1;
}

static void aim_h5_emit_int_list(aim_h5_sbuf *sb, const char *tag, size_t n, const int32_t *arr)
{
    aim_h5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0; i < n; ++i) {
        aim_h5_sbuf_printf(sb, " %d%s", (int)arr[i], (i % 5u == 4u || i + 1u == n) ? "\n" : "");
    }
    aim_h5_sbuf_printf(sb, "</%s>\n", tag);
}

static void aim_h5_emit_real_list(aim_h5_sbuf *sb, const char *tag, size_t n, const double *arr)
{
    aim_h5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0; i < n; ++i) {
        aim_h5_sbuf_printf(sb, " %.17e%s", arr[i], (i % 5u == 4u || i + 1u == n) ? "\n" : "");
    }
    aim_h5_sbuf_printf(sb, "</%s>\n", tag);
}

static void aim_h5_emit_lxyz_list(aim_h5_sbuf *sb, const char *tag, size_t n, const int32_t *lxyz)
{
    aim_h5_sbuf_printf(sb, "<%s>\n", tag);
    for (size_t i = 0; i < n; ++i) {
        aim_h5_sbuf_printf(sb, " %d %d %d\n",
                          (int)lxyz[3u * i + 0u], (int)lxyz[3u * i + 1u], (int)lxyz[3u * i + 2u]);
    }
    aim_h5_sbuf_printf(sb, "</%s>\n", tag);
}

static int aim_h5_emit_basis_shell_archive(
    aim_h5_sbuf *sb, hid_t g_basis, const char *sector, const char *tag_prefix, int32_t n_atoms)
{
    static const char *const suffixes[5] = {
        "Record Count", "Records", "Primitive Offsets", "Primitive Exponents", "Contraction Coefficients"};
    char tags[5][128];
    for (size_t i = 0; i < 5u; ++i) {
        int n = snprintf(tags[i], sizeof(tags[i]), "%s %s", tag_prefix, suffixes[i]);
        if (n < 0 || (size_t)n >= sizeof(tags[i])) return 0;
    }

    hid_t g_electronic = aim_h5_h5_group_open_opt(g_basis, sector);
    if (g_electronic < 0) return 1;
    hid_t g_shell = aim_h5_h5_group_open_opt(g_electronic, "contracted_shells");
    H5Gclose(g_electronic);
    if (g_shell < 0) return 1;

    int32_t n_shells = 0, n_primitives = 0;
    int ok = aim_h5_h5_get_i32_scalar(g_shell, "n_shell_records", &n_shells) &&
             aim_h5_h5_get_i32_scalar(g_shell, "n_primitives", &n_primitives) &&
             n_shells > 0 && n_shells <= AIM_MAX_SQUARE && n_primitives > 0 &&
             (size_t)n_primitives <= SIZE_MAX / sizeof(double);
    size_t ns = ok ? (size_t)n_shells : 0u, np = ok ? (size_t)n_primitives : 0u;
    int32_t *center = NULL, *l = NULL, *cart = NULL, *group = NULL, *normalized = NULL, *offsets = NULL;
    double *exponents = NULL, *coefficients = NULL;
    if (ok) {
        int rank = 0;
        size_t count = 0;
#define AIM_H5_SHELL_SHAPE(name, expected) \
        (aim_h5_h5_get_dset_dims(g_shell, name, &rank, NULL, &count) && rank == 1 && count == (expected))
        ok = AIM_H5_SHELL_SHAPE("center_index", ns) && AIM_H5_SHELL_SHAPE("angular_momentum", ns) &&
             AIM_H5_SHELL_SHAPE("is_cartesian", ns) && AIM_H5_SHELL_SHAPE("group_index", ns) &&
             AIM_H5_SHELL_SHAPE("coefficients_are_normalized", ns) &&
             AIM_H5_SHELL_SHAPE("primitive_offsets", ns + 1u) && AIM_H5_SHELL_SHAPE("exponents", np) &&
             AIM_H5_SHELL_SHAPE("contraction_coefficients", np);
#undef AIM_H5_SHELL_SHAPE
    }
    if (ok) {
        size_t count = 0;
        center = aim_h5_h5_read_i32_all(g_shell, "center_index", NULL, NULL, &count);
        l = aim_h5_h5_read_i32_all(g_shell, "angular_momentum", NULL, NULL, &count);
        cart = aim_h5_h5_read_i32_all(g_shell, "is_cartesian", NULL, NULL, &count);
        group = aim_h5_h5_read_i32_all(g_shell, "group_index", NULL, NULL, &count);
        normalized = aim_h5_h5_read_i32_all(g_shell, "coefficients_are_normalized", NULL, NULL, &count);
        offsets = aim_h5_h5_read_i32_all(g_shell, "primitive_offsets", NULL, NULL, &count);
        exponents = aim_h5_h5_read_f64_all(g_shell, "exponents", NULL, NULL, &count);
        coefficients = aim_h5_h5_read_f64_all(g_shell, "contraction_coefficients", NULL, NULL, &count);
        ok = center && l && cart && group && normalized && offsets && exponents && coefficients;
    }
    if (ok) {
        aim_wfn_basis_shells basis = {n_shells, n_primitives, center, l, cart, group, normalized,
                                      offsets, exponents, coefficients};
        aim_wfn temp;
        memset(&temp, 0, sizeof(temp));
        temp.n_atoms = n_atoms;
        ok = aim_wfn_set_basis_shells(&temp, &basis) == AIM_OK;
        free(temp.basis_shell_center); free(temp.basis_shell_l); free(temp.basis_shell_cart);
        free(temp.basis_shell_group); free(temp.basis_shell_coeffs_normalized);
        free(temp.basis_shell_prim_off); free(temp.basis_shell_exponents); free(temp.basis_shell_coefficients);
    }
    if (ok) {
        aim_h5_sbuf_printf(sb, "<%s>\n %d\n</%s>\n", tags[0], n_shells, tags[0]);
        aim_h5_sbuf_printf(sb, "<%s>\n", tags[1]);
        for (int32_t i = 0; i < n_shells; ++i) {
            int32_t p0 = offsets[i], p1 = offsets[i + 1];
            aim_h5_sbuf_printf(sb, " %d %d %d %d %d %d\n", center[i] + 1, l[i], cart[i], group[i],
                               normalized[i], p1 - p0);
        }
        aim_h5_sbuf_printf(sb, "</%s>\n", tags[1]);
        aim_h5_emit_int_list(sb, tags[2], ns + 1u, offsets);
        aim_h5_emit_real_list(sb, tags[3], np, exponents);
        aim_h5_emit_real_list(sb, tags[4], np, coefficients);
    }
    free(center); free(l); free(cart); free(group); free(normalized); free(offsets);
    free(exponents); free(coefficients);
    H5Gclose(g_shell);
    return ok;
}

/* <AIM Active 2-RDM Provenance> of the pair blocks of `group` (/rdm/active_2rdm or /rdm/kramers_active_2rdm), when it holds the
 * flag: the record that the import of a WFX writes there and that a host's own container carries. A WFX has the record once
 * per file, so the flag is 1 only when every block has it 1 (a container that says it per block says less in a file that says
 * it once), and the scope is the one that every block names, else the group's own. 0 for a flag that is not 0 or 1. */
static int aim_h5_emit_pair_provenance(aim_h5_sbuf *sb, hid_t group)
{
    if (group < 0 || !aim_h5_h5_link_exists(group, "full_space_reconstruction_supported")) return 1;
    size_t nf = 0u;
    int32_t *flags = aim_h5_h5_read_i32_all(group, "full_space_reconstruction_supported", NULL, NULL, &nf);
    if (!flags || nf == 0u) {
        free(flags);
        return 0;
    }
    int all = 1;
    for (size_t b = 0u; b < nf; ++b) {
        if (flags[b] != 0 && flags[b] != 1) {
            free(flags);
            return 0;
        }
        if (flags[b] == 0) all = 0;
    }
    free(flags);
    char scope[32] = "active_space";
    char own[32] = "";
    if (aim_h5_h5_get_str_scalar(group, "basis_scope", own, sizeof(own)) && own[0] && !strpbrk(own, " \t\r\n"))
        (void)snprintf(scope, sizeof(scope), "%s", own);
    size_t ns = 0u, stride = 0u;
    char *by_block = aim_h5_h5_link_exists(group, "basis_scope_by_block")
                         ? aim_h5_h5_read_str_arr(group, "basis_scope_by_block", &ns, &stride) : NULL;
    if (by_block && ns > 0u && stride > 0u && by_block[0] && !strpbrk(by_block, " \t\r\n")) {
        int same = 1;
        for (size_t b = 1u; b < ns; ++b) {
            if (strncmp(by_block, by_block + b * stride, stride) != 0) same = 0;
        }
        if (same) (void)snprintf(scope, sizeof(scope), "%.31s", by_block);
    }
    free(by_block);
    char text[512] = "";
    if (!aim_h5_h5_link_exists(group, "reconstruction") ||
        !aim_h5_h5_get_str_scalar(group, "reconstruction", text, sizeof(text)) || !text[0] || strchr(text, '<'))
        (void)snprintf(text, sizeof(text), "%s",
                       all ? "full-space reconstruction of the active pair supported by the producer"
                           : "not established; active-space tensor only");
    aim_h5_sbuf_printf(sb,
                       "<AIM Active 2-RDM Provenance>\n<basis_scope>\n %s\n</basis_scope>\n"
                       "<full_space_reconstruction_supported>\n %d\n</full_space_reconstruction_supported>\n"
                       "<reconstruction>\n %s\n</reconstruction>\n</AIM Active 2-RDM Provenance>\n",
                       scope, all ? 1 : 0, text);
    return 1;
}

/* The record of /system/import_record, when the container has the group. 0 for a group that does not read as the record (a missing
 * member, a flag that is not 0 or 1). */
int aim_h5_get_import_record(hid_t g_sys, aim_import_record *rec, int *present)
{
    memset(rec, 0, sizeof(*rec));
    *present = 0;
    if (g_sys < 0 || !aim_h5_h5_link_exists(g_sys, "import_record")) return 1;
    hid_t g = aim_h5_h5_group_open_opt(g_sys, "import_record");
    if (g < 0) return 0;
    rec->present = 1;
    int ok = aim_h5_h5_get_str_scalar(g, "source_format", rec->source_format, sizeof(rec->source_format)) && rec->source_format[0] &&
             aim_h5_h5_get_str_scalar(g, "program", rec->program, sizeof(rec->program)) &&
             aim_h5_h5_get_str_scalar(g, "dialect", rec->dialect, sizeof(rec->dialect)) && rec->dialect[0] &&
             aim_h5_h5_get_str_scalar(g, "normalization", rec->normalization, sizeof(rec->normalization)) &&
             aim_h5_h5_get_str_scalar(g, "ordering", rec->ordering, sizeof(rec->ordering)) &&
             aim_h5_h5_get_f64_scalar(g, "ortho_error_before", &rec->ortho_error_before) &&
             aim_h5_h5_get_f64_scalar(g, "ortho_error_after", &rec->ortho_error_after) &&
             aim_h5_h5_get_i32_scalar(g, "repaired", &rec->repaired) &&
             aim_h5_h5_get_f64_scalar(g, "implied_charge", &rec->implied_charge) &&
             aim_h5_h5_get_i32_scalar(g, "n_orbitals_file", &rec->n_orbitals_file) &&
             aim_h5_h5_get_i32_scalar(g, "declared_determinant", &rec->declared_determinant);
    H5Gclose(g);
    ok = ok && (rec->repaired == 0 || rec->repaired == 1) && (rec->declared_determinant == 0 || rec->declared_determinant == 1) &&
         rec->n_orbitals_file >= 0 && isfinite(rec->ortho_error_before) && isfinite(rec->ortho_error_after) &&
         isfinite(rec->implied_charge);
    if (!ok) {
        memset(rec, 0, sizeof(*rec));
        return 0;
    }
    *present = 1;
    return 1;
}

/* <AIM Import Record> from /system/import_record, when the container has the group */
static int aim_h5_emit_import_record(aim_h5_sbuf *sb, hid_t g_sys)
{
    aim_import_record rec;
    int present = 0;
    if (!aim_h5_get_import_record(g_sys, &rec, &present)) return 0;
    if (!present) return 1;
    char text[1024];
    if (aim_import_record_format(&rec, text, sizeof(text)) < 0) return 0;
    aim_h5_sbuf_printf(sb, "%s", text);
    return 1;
}

/* <AIM Species Active Spaces> from /system/species_active_spaces, when the container has the group. 0 for a group that does not
 * read as the record (a count that is not the length of its arrays, a number out of range). */
static int aim_h5_emit_species_active_spaces(aim_h5_sbuf *sb, hid_t g_sys)
{
    if (g_sys < 0 || !aim_h5_h5_link_exists(g_sys, "species_active_spaces")) return 1;
    hid_t g = aim_h5_h5_group_open_opt(g_sys, "species_active_spaces");
    if (g < 0) return 0;
    int32_t n = 0;
    size_t nsym = 0u, stride = 0u, n_o = 0u, n_ao = 0u, n_p = 0u, n_ap = 0u;
    char *sym = NULL;
    int32_t *o = NULL, *ao = NULL, *p = NULL, *ap = NULL;
    int ok = aim_h5_h5_get_i32_scalar(g, "n_records", &n) && n > 0 && n <= AIM_H5_ACTIVE_SPACES_MAX;
    if (ok) {
        sym = aim_h5_h5_read_str_arr(g, "symbol", &nsym, &stride);
        o = aim_h5_h5_read_i32_all(g, "n_orbitals", NULL, NULL, &n_o);
        ao = aim_h5_h5_read_i32_all(g, "n_active_orbitals", NULL, NULL, &n_ao);
        p = aim_h5_h5_read_i32_all(g, "n_particles", NULL, NULL, &n_p);
        ap = aim_h5_h5_read_i32_all(g, "n_active_particles", NULL, NULL, &n_ap);
        ok = sym && o && ao && p && ap && stride > 1u && nsym == (size_t)n && n_o == (size_t)n && n_ao == (size_t)n &&
             n_p == (size_t)n && n_ap == (size_t)n;
    }
    for (int32_t k = 0; ok && k < n; ++k) {
        const char *name = sym + (size_t)k * stride;
        ok = name[0] && strnlen(name, stride) < stride && !strpbrk(name, " \t\r\n<>") &&
             o[k] >= 1 && p[k] >= 1 && ao[k] >= 0 && ao[k] <= o[k] && ap[k] >= 0 && ap[k] <= p[k];
    }
    if (ok) {
        aim_h5_sbuf_printf(sb, "<AIM Species Active Spaces>\n");
        for (int32_t k = 0; k < n; ++k) {
            aim_h5_sbuf_printf(sb,
                               "<AIM Species Active Space Record>\n<AIM Species Symbol>\n %s\n</AIM Species Symbol>\n"
                               "<AIM Species Orbitals>\n %d\n</AIM Species Orbitals>\n"
                               "<AIM Species Active Orbitals>\n %d\n</AIM Species Active Orbitals>\n"
                               "<AIM Species Particles>\n %d\n</AIM Species Particles>\n"
                               "<AIM Species Active Particles>\n %d\n</AIM Species Active Particles>\n"
                               "</AIM Species Active Space Record>\n",
                               sym + (size_t)k * stride, (int)o[k], (int)ao[k], (int)p[k], (int)ap[k]);
        }
        aim_h5_sbuf_printf(sb, "</AIM Species Active Spaces>\n");
    }
    free(sym); free(o); free(ao); free(p); free(ap);
    H5Gclose(g);
    return ok;
}

static int aim_h5_emit_multicomp_to_sbuf(aim_h5_sbuf *sb, hid_t g_mc)
{
    int32_t n_sp = 0;
    if (g_mc < 0 || !aim_h5_h5_get_i32_scalar(g_mc, "n_species", &n_sp) || n_sp <= 0) return 1;

    char frame[64] = "body_frame";
    int32_t rdm_norm = AIM_MC_NORM_PARTICLE_COUNTING;
    (void)aim_h5_h5_get_str_scalar(g_mc, "coordinate_frame", frame, sizeof(frame));
    (void)aim_h5_h5_get_i32_scalar(g_mc, "rdm_norm", &rdm_norm);

    aim_h5_sbuf_printf(sb, "<Non-BO Quantum Species>\n");
    aim_h5_sbuf_printf(sb, "<Number of Quantum Species>\n %d\n</Number of Quantum Species>\n", (int)n_sp);
    aim_h5_sbuf_printf(sb, "<Coordinate Frame>\n %s\n</Coordinate Frame>\n", frame);
    aim_h5_sbuf_printf(sb, "<RDM Normalization>\n %s\n</RDM Normalization>\n",
                      (rdm_norm == AIM_MC_NORM_UNIT) ? "UNIT" : "PARTICLE_COUNTING");

    for (int32_t s = 0; s < n_sp; ++s) {
        char gname[32];
        (void)snprintf(gname, sizeof(gname), "species_%d", (int)s);
        hid_t gs = aim_h5_h5_group_open_opt(g_mc, gname);
        if (gs < 0) return 0;
        char sym[32] = "H+", stats[32] = "FERMION";
        double mass_me = 0.0, chg = 1.0, spin = 0.5, npart = 1.0;
        int32_t np = 0, norb = 0;
        (void)aim_h5_h5_get_str_scalar(gs, "symbol", sym, sizeof(sym));
        if (!aim_h5_h5_get_f64_scalar(gs, "mass_me", &mass_me) || !isfinite(mass_me) || !(mass_me > 0.0)) {
            H5Gclose(gs); /* the mass of a species is declared by the state; none is invented for a file without it */
            return 0;
        }
        (void)aim_h5_h5_get_f64_scalar(gs, "charge", &chg);
        (void)aim_h5_h5_get_f64_scalar(gs, "spin", &spin);
        (void)aim_h5_h5_get_str_scalar(gs, "statistics", stats, sizeof(stats));
        (void)aim_h5_h5_get_f64_scalar(gs, "n_particles", &npart);
        (void)aim_h5_h5_get_i32_scalar(gs, "n_prims", &np);
        (void)aim_h5_h5_get_i32_scalar(gs, "n_orb", &norb);

        size_t n_ctr = 0, nlx = 0, nly = 0, nlz = 0, nex = 0;
        double  *ctr = aim_h5_h5_read_f64_all(gs, "coordinates_bohr", NULL, NULL, &n_ctr);
        int32_t *lx  = aim_h5_h5_read_i32_all(gs, "lx", NULL, NULL, &nlx);
        int32_t *ly  = aim_h5_h5_read_i32_all(gs, "ly", NULL, NULL, &nly);
        int32_t *lz  = aim_h5_h5_read_i32_all(gs, "lz", NULL, NULL, &nlz);
        double  *ex  = aim_h5_h5_read_f64_all(gs, "exponents", NULL, NULL, &nex);
        if (np <= 0 || !ctr || !lx || !ly || !lz || !ex ||
            n_ctr != 3u * (size_t)np || nlx != (size_t)np || nly != (size_t)np || nlz != (size_t)np || nex != (size_t)np) {
            free(ctr); free(lx); free(ly); free(lz); free(ex);
            H5Gclose(gs);
            return 0;
        }
        int32_t *ptyp = (int32_t *)calloc((size_t)np, sizeof(int32_t));
        int32_t *lxyz = (int32_t *)calloc(3u * (size_t)np, sizeof(int32_t));
        if (!ptyp || !lxyz) {
            free(ctr); free(lx); free(ly); free(lz); free(ex); free(ptyp); free(lxyz);
            H5Gclose(gs);
            return 0;
        }
        for (int32_t i = 0; i < np; ++i) {
            int32_t kt = aim_lxyz_to_keith_type(lx[i], ly[i], lz[i]);
            ptyp[i] = (kt > 0) ? kt : 1;
            lxyz[3 * (size_t)i + 0] = lx[i];
            lxyz[3 * (size_t)i + 1] = ly[i];
            lxyz[3 * (size_t)i + 2] = lz[i];
        }
        free(lx); free(ly); free(lz);

        aim_h5_sbuf_printf(sb, "<Quantum Species>\n");
        aim_h5_sbuf_printf(sb, "<Species Symbol>\n %s\n</Species Symbol>\n", sym);
        aim_h5_sbuf_printf(sb, "<Species Mass Me>\n %.17e\n</Species Mass Me>\n", mass_me);
        aim_h5_sbuf_printf(sb, "<Species Charge>\n %.17e\n</Species Charge>\n", chg);
        aim_h5_sbuf_printf(sb, "<Species Spin>\n %.17e\n</Species Spin>\n", spin);
        aim_h5_sbuf_printf(sb, "<Species Statistics>\n %s\n</Species Statistics>\n", stats);
        aim_h5_sbuf_printf(sb, "<Species Particle Count>\n %.17e\n</Species Particle Count>\n", npart);
        aim_h5_sbuf_printf(sb, "<Species Number of Primitives>\n %d\n</Species Number of Primitives>\n", (int)np);
        aim_h5_emit_real_list(sb, "Species Primitive Centers", 3u * (size_t)np, ctr);
        aim_h5_emit_int_list(sb, "Species Primitive Types", (size_t)np, ptyp);
        aim_h5_emit_real_list(sb, "Species Primitive Exponents", (size_t)np, ex);
        aim_h5_emit_lxyz_list(sb, "Species Primitive Exponents Lx Ly Lz", (size_t)np, lxyz);
        free(ctr); free(ptyp); free(lxyz); free(ex);

        if (norb > 0) {
            size_t no = 0, nmc = 0;
            double *occ = aim_h5_h5_read_f64_all(gs, "occ", NULL, NULL, &no);
            double *moc = aim_h5_h5_read_f64_all(gs, "orb_coeffs", NULL, NULL, &nmc);
            if (!occ || !moc || no != (size_t)norb || nmc != (size_t)norb * (size_t)np) {
                free(occ); free(moc);
                H5Gclose(gs);
                return 0;
            }
            aim_h5_sbuf_printf(sb, "<Species Natural Orbitals Count>\n %d\n</Species Natural Orbitals Count>\n", (int)norb);
            aim_h5_emit_real_list(sb, "Species Natural Orbital Occupations", no, occ);
            aim_h5_emit_real_list(sb, "Species Natural Orbital Coefficients", nmc, moc);
            free(occ); free(moc);
        } else if (aim_h5_h5_link_exists(gs, "rdm1")) {
            size_t np2 = 0;
            double *gp = aim_h5_h5_read_f64_all(gs, "rdm1", NULL, NULL, &np2);
            if (!gp || np2 != (size_t)np * (size_t)np) {
                free(gp);
                H5Gclose(gs);
                return 0;
            }
            aim_h5_emit_real_list(sb, "Species Primitive 1-RDM", np2, gp);
            free(gp);
        }

        int32_t has_ea = 0;
        if (aim_h5_h5_get_i32_scalar(gs, "has_ea_2rdm", &has_ea) && has_ea) {
            int32_t ne_o = 0, nsp_o = 0;
            size_t ngea = 0;
            double *gea = aim_h5_h5_read_f64_all(gs, "gamma_ea", NULL, NULL, &ngea);
            if (!aim_h5_h5_get_i32_scalar(gs, "ea_n_e_orb", &ne_o) ||
                !aim_h5_h5_get_i32_scalar(gs, "ea_n_sp_orb", &nsp_o) || !gea) {
                free(gea);
                H5Gclose(gs);
                return 0;
            }
            size_t e2 = 0, s2 = 0;
            if (!aim_h5_block_size(ngea, ne_o, 2, &e2) || !aim_h5_block_size(ngea / e2, nsp_o, 2, &s2) ||
                e2 * s2 != ngea) {
                free(gea);
                H5Gclose(gs);
                return 0;
            }
            aim_h5_sbuf_printf(sb, "<Species Electron-Nucleus Pair 2-RDM>\n %d %d\n", (int)ne_o, (int)nsp_o);
            for (size_t i = 0; i < ngea; ++i) {
                aim_h5_sbuf_printf(sb, " %.17e%s", gea[i], (i % 5u == 4u || i + 1u == ngea) ? "\n" : "");
            }
            aim_h5_sbuf_printf(sb, "</Species Electron-Nucleus Pair 2-RDM>\n");
            free(gea);
        }

        aim_h5_sbuf_printf(sb, "</Quantum Species>\n");
        H5Gclose(gs);
    }
    aim_h5_sbuf_printf(sb, "</Non-BO Quantum Species>\n");
    return 1;
}

static void aim_h5_emit_fields_to_sbuf(aim_h5_sbuf *sb, hid_t g_fld)
{
    if (g_fld < 0) return;
    double ef[3] = {0}, bf[3] = {0}, go[3] = {0}, vp[3] = {0};
    int32_t has_ff = 0, giao = 0, tstep = 0;
    double tau = 0.0;
    (void)aim_h5_h5_get_i32_scalar(g_fld, "has_ext_field_frame", &has_ff);
    (void)aim_h5_h5_get_i32_scalar(g_fld, "london_giao", &giao);
    size_t n_ef = 0, n_bf = 0;
    double *ef_p = aim_h5_h5_read_f64_all(g_fld, "ext_efield_au", NULL, NULL, &n_ef);
    double *bf_p = aim_h5_h5_read_f64_all(g_fld, "ext_bfield_au", NULL, NULL, &n_bf);
    if (ef_p && n_ef == 3) memcpy(ef, ef_p, 3u * sizeof(double));
    if (bf_p && n_bf == 3) memcpy(bf, bf_p, 3u * sizeof(double));
    free(ef_p); free(bf_p);

    int nonzero_em = has_ff ||
        fabs(ef[0]) + fabs(ef[1]) + fabs(ef[2]) + fabs(bf[0]) + fabs(bf[1]) + fabs(bf[2]) > 0.0;
    if (nonzero_em) {
        aim_h5_sbuf_printf(sb, "<External Electromagnetic Fields>\n %.17e %.17e %.17e\n %.17e %.17e %.17e\n</External Electromagnetic Fields>\n",
                          ef[0], ef[1], ef[2], bf[0], bf[1], bf[2]);
    }
    if (aim_h5_h5_link_exists(g_fld, "gauge_origin_bohr")) {
        size_t ng = 0;
        double *gp = aim_h5_h5_read_f64_all(g_fld, "gauge_origin_bohr", NULL, NULL, &ng);
        if (gp && ng == 3) {
            memcpy(go, gp, 3u * sizeof(double));
            aim_h5_sbuf_printf(sb, "<Field Gauge Origin>\n %.17e %.17e %.17e\n</Field Gauge Origin>\n",
                              go[0], go[1], go[2]);
        }
        free(gp);
    }
    if (aim_h5_h5_link_exists(g_fld, "vector_potential_au")) {
        size_t nv = 0;
        double *vp_p = aim_h5_h5_read_f64_all(g_fld, "vector_potential_au", NULL, NULL, &nv);
        if (vp_p && nv == 3) {
            memcpy(vp, vp_p, 3u * sizeof(double));
            aim_h5_sbuf_printf(sb, "<External Vector Potential>\n %.17e %.17e %.17e\n</External Vector Potential>\n",
                              vp[0], vp[1], vp[2]);
        }
        free(vp_p);
    }
    if (giao) {
        aim_h5_sbuf_printf(sb, "<London GIAO Flag>\n 1\n</London GIAO Flag>\n");
    }
    if (aim_h5_h5_get_f64_scalar(g_fld, "time_au", &tau) &&
        aim_h5_h5_get_i32_scalar(g_fld, "time_step_index", &tstep)) {
        aim_h5_sbuf_printf(sb, "<Time Units>\n AU\n</Time Units>\n<Time Step Index>\n %d\n</Time Step Index>\n<Time>\n %.17e\n</Time>\n",
                          (int)tstep, tau);
    }

    hid_t gp = aim_h5_h5_group_open_opt(g_fld, "pulse_modes");
    if (gp >= 0) {
        int32_t m = 0;
        if (aim_h5_h5_get_i32_scalar(gp, "mode_count", &m) && m > 0) {
            size_t ne = 0, np5 = 0, ner = 0, nei = 0, nbr = 0, nbi = 0, nar = 0, nai = 0;
            int32_t *env = aim_h5_h5_read_i32_all(gp, "envelope", NULL, NULL, &ne);
            double *p5 = aim_h5_h5_read_f64_all(gp, "params", NULL, NULL, &np5);
            double *ere = aim_h5_h5_read_f64_all(gp, "e_re", NULL, NULL, &ner);
            double *eim = aim_h5_h5_read_f64_all(gp, "e_im", NULL, NULL, &nei);
            double *bre = aim_h5_h5_read_f64_all(gp, "b_re", NULL, NULL, &nbr);
            double *bim = aim_h5_h5_read_f64_all(gp, "b_im", NULL, NULL, &nbi);
            double *are = aim_h5_h5_read_f64_all(gp, "a_re", NULL, NULL, &nar);
            double *aim = aim_h5_h5_read_f64_all(gp, "a_im", NULL, NULL, &nai);
            if (env && p5 && ere && eim && bre && bim && are && aim &&
                ne == (size_t)m && np5 == 5u * (size_t)m && ner == 3u * (size_t)m) {
                aim_h5_sbuf_printf(sb, "<Frequency Dependent Electromagnetic Fields>\n %d\n", (int)m);
                for (int32_t i = 0; i < m; ++i) {
                    aim_h5_sbuf_printf(sb, "<EM Mode>\n %s %.17e %.17e %.17e %.17e %.17e\n",
                                      aim_h5_envelope_name(env[i]),
                                      p5[5 * i + 0], p5[5 * i + 1], p5[5 * i + 2], p5[5 * i + 3], p5[5 * i + 4]);
                    aim_h5_sbuf_printf(sb, " %.17e %.17e %.17e %.17e %.17e %.17e\n",
                                      ere[3 * (size_t)i + 0], ere[3 * (size_t)i + 1], ere[3 * (size_t)i + 2],
                                      eim[3 * (size_t)i + 0], eim[3 * (size_t)i + 1], eim[3 * (size_t)i + 2]);
                    aim_h5_sbuf_printf(sb, " %.17e %.17e %.17e %.17e %.17e %.17e\n",
                                      bre[3 * (size_t)i + 0], bre[3 * (size_t)i + 1], bre[3 * (size_t)i + 2],
                                      bim[3 * (size_t)i + 0], bim[3 * (size_t)i + 1], bim[3 * (size_t)i + 2]);
                    aim_h5_sbuf_printf(sb, " %.17e %.17e %.17e %.17e %.17e %.17e\n</EM Mode>\n",
                                      are[3 * (size_t)i + 0], are[3 * (size_t)i + 1], are[3 * (size_t)i + 2],
                                      aim[3 * (size_t)i + 0], aim[3 * (size_t)i + 1], aim[3 * (size_t)i + 2]);
                }
                aim_h5_sbuf_printf(sb, "</Frequency Dependent Electromagnetic Fields>\n");
            }
            free(env); free(p5); free(ere); free(eim); free(bre); free(bim); free(are); free(aim);
        }
        H5Gclose(gp);
    }

    for (int k = 0; k < 2; ++k) {
        hid_t gr = aim_h5_h5_group_open_opt(g_fld, (k == 0) ? "freq_response_1rdm" : "freq_response_2rdm");
        if (gr >= 0) {
            int32_t cnt = 0;
            if (aim_h5_h5_get_i32_scalar(gr, "block_count", &cnt) && cnt > 0) {
                const char *sec = (k == 0) ? "Frequency Response 1-RDMs" : "Frequency Response 2-RDMs";
                const char *blk = (k == 0) ? "FRDM1 Block" : "FRDM2 Block";
                aim_h5_sbuf_printf(sb, "<%s>\n %d\n", sec, (int)cnt);
                for (int32_t b = 0; b < cnt; ++b) {
                    char bname[32];
                    (void)snprintf(bname, sizeof(bname), "block_%d", (int)b);
                    hid_t gb = aim_h5_h5_group_open_opt(gr, bname);
                    if (gb < 0) break;
                    int32_t is_4c = 0, dim = 0;
                    double omega = 0.0, damp = 0.0;
                    char lbl[64] = "ALPHA";
                    (void)aim_h5_h5_get_str_scalar(gb, "label", lbl, sizeof(lbl));
                    (void)aim_h5_h5_get_f64_scalar(gb, "omega_au", &omega);
                    (void)aim_h5_h5_get_f64_scalar(gb, "damping_au", &damp);
                    (void)aim_h5_h5_get_i32_scalar(gb, "is_4c", &is_4c);
                    (void)aim_h5_h5_get_i32_scalar(gb, "dim", &dim);
                    size_t nr = 0, ni = 0;
                    double *re = aim_h5_h5_read_f64_all(gb, "re", NULL, NULL, &nr);
                    double *im = aim_h5_h5_read_f64_all(gb, "im", NULL, NULL, &ni);
                    /* the header line of a block is its label, omega, the damping, the four-component flag and the dimension, as
                     * aim_wfx_parse_freq_blocks reads it and aim_wfx_write_freq_section writes it: a block has no index of its own
                     * (its place in the section is its index, and the order of the groups block_0, block_1, ... is that place) */
                    aim_h5_sbuf_printf(sb, "<%s>\n %s %.17e %.17e %d %d\n",
                                      blk, lbl[0] ? lbl : "RESP", omega, damp, (int)is_4c, (int)dim);
                    if (re && nr > 0) aim_h5_emit_real_list(sb, "Real Part", nr, re);
                    if (im && ni > 0) aim_h5_emit_real_list(sb, "Imag Part", ni, im);
                    aim_h5_sbuf_printf(sb, "</%s>\n", blk);
                    free(re); free(im);
                    H5Gclose(gb);
                }
                aim_h5_sbuf_printf(sb, "</%s>\n", sec);
            }
            H5Gclose(gr);
        }
    }
    (void)aim_h5_parse_envelope_name;
}



/* Older containers had only the shared canonical state and the archived WFX.
 * Search that archive in bounded chunks before loading a pre-existing trajectory. */
static int aim_h5_legacy_frames(hid_t mol, char **source, size_t *length, int32_t *count)
{
    const char *name = "wfx_passthrough/raw_wfx_text";
    int rank = 0;
    size_t size = 0;
    if (!aim_h5_h5_get_dset_dims(mol, name, &rank, NULL, &size) || rank != 1 || !size) return 1;
    hid_t ds = H5Dopen2(mol, name, H5P_DEFAULT);
    hid_t space = ds >= 0 ? H5Dget_space(ds) : -1;
    int found = 0, ok = space >= 0;
    const char tag[] = "<Frame>";
    size_t matched = 0;
    unsigned char buf[16384];
    for (size_t off = 0; ok && !found && off < size; ) {
        size_t n = size - off;
        if (n > sizeof(buf)) n = sizeof(buf);
        hsize_t start = (hsize_t)off, span = (hsize_t)n;
        hid_t mem = H5Screate_simple(1, &span, NULL);
        ok = mem >= 0 && H5Sselect_hyperslab(space, H5S_SELECT_SET, &start, NULL, &span, NULL) >= 0 &&
             H5Dread(ds, H5T_NATIVE_UINT8, mem, space, H5P_DEFAULT, buf) >= 0;
        if (mem >= 0) H5Sclose(mem);
        for (size_t i = 0; ok && !found && i < n; ++i) {
            matched = buf[i] == (unsigned char)tag[matched] ? matched + 1 : (size_t)(buf[i] == '<');
            found = matched == sizeof(tag) - 1;
        }
        off += n;
    }
    if (space >= 0) H5Sclose(space);
    if (ds >= 0) H5Dclose(ds);
    if (!found) return 1; /* audit data is optional in a canonical scalar file */
    *source = (char *)aim_h5_h5_read_u8_all(mol, name, length);
    return *source && !memchr(*source, 0, *length) &&
           aim_wfx_collect_frames(*source, NULL, NULL, NULL, NULL, count) == AIM_OK;
}

static int aim_h5_wfx_has_rdm_archive(const char *wfx)
{
    return wfx && (strstr(wfx, "<AIM RDM State Catalog>") ||
                   strstr(wfx, "<AIM RDM Basis Maps>") ||
                   strstr(wfx, "<AIM RDM Tensor Blocks>") ||
                   strstr(wfx, "<AIM RDM Coverage>") ||
                   strstr(wfx, "<AIM RDM WFX Orbital Basis ID>"));
}

static int aim_h5_emit_trajectory(aim_h5_sbuf *sb, hid_t mol, hid_t g_rdm,
                                  hid_t g_orb, int32_t n_prim, int *has_frames_out)
{
    if (has_frames_out) *has_frames_out = 0;
    hid_t group = aim_h5_h5_group_open_opt(mol, "trajectory");
    char *legacy = NULL;
    size_t length = 0;
    int32_t count = 0;
    int ok = 1;
    if (group >= 0 && aim_h5_h5_link_exists(group, "wfx_frame_count"))
        ok = aim_h5_h5_get_i32_scalar(group, "wfx_frame_count", &count) && count >= 0;
    else
        ok = aim_h5_legacy_frames(mol, &legacy, &length, &count);
    if (ok && count) {
        if (has_frames_out) *has_frames_out = 1;
        aim_h5_sbuf_printf(sb, "<Time-Dependent Wavefunction Frames>\n<Number of Frames>\n %d\n"
                          "</Number of Frames>\n", (int)count);
        for (int32_t i = 0; ok && i < count; ++i) {
            char *frame = NULL;
            size_t n = 0;
            if (legacy) {
                ok = aim_wfx_materialize_frame(legacy, length, i, &frame, &n, NULL, NULL) == AIM_OK;
            } else {
                char name[40];
                snprintf(name, sizeof(name), "frame_%d_wfx", (int)i);
                frame = (char *)aim_h5_h5_read_u8_all(group, name, &n);
                ok = frame && n && !memchr(frame, 0, n);
            }
            if (ok) ok = !aim_wfx_has_frames(frame) && aim_wfx_is_complete(frame);
            if (ok) {
                const char *end = strstr(frame, "<End of WFX File>");
                aim_h5_sbuf_printf(sb, "<Frame>\n<AIM Full Frame>\n 1\n</AIM Full Frame>\n");
                aim_h5_sbuf_append_n(sb, frame, end ? (size_t)(end - frame) : n);
                /* Full frames carry their own catalogs. If the first frame
                 * inherited its RDM only from the document-level H5 archive,
                 * place that archive inside the frame instead of appending a
                 * duplicate catalog after the trajectory section. */
                if (ok && i == 0 && g_rdm >= 0 && !aim_h5_wfx_has_rdm_archive(frame)) {
                    aim_h5_sbuf rdm_sb = {NULL, 0, 0, 0};
                    ok = aim_h5_rdm_emit_archive(&rdm_sb, g_rdm, g_orb, n_prim);
                    if (ok && rdm_sb.len) aim_h5_sbuf_append_n(sb, rdm_sb.data, rdm_sb.len);
                    aim_h5_sbuf_free(&rdm_sb);
                }
                aim_h5_sbuf_printf(sb, "\n</Frame>\n");
                ok = !sb->oom;
            }
            free(frame);
        }
        if (ok) aim_h5_sbuf_printf(sb, "</Time-Dependent Wavefunction Frames>\n");
    }
    free(legacy);
    if (group >= 0) H5Gclose(group);
    return ok;
}

static char *aim_h5_read_as_wfx_buf_ex(
    const char *h5_path, int include_aim_results, size_t *len_out, int32_t *status_out)
{
    if (len_out) *len_out = 0;
    if (status_out) *status_out = AIM_OK;
    if (!h5_path || !*h5_path) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }

    char *fpath = NULL, *mid = NULL;
    int32_t s_rc = aim_h5_split_path_target(h5_path, &fpath, &mid);
    if (s_rc != AIM_OK) {
        free(fpath); free(mid);
        if (status_out) *status_out = s_rc;
        return NULL;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func; void *old_client;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);

    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    if (fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        free(mid);
        if (status_out) *status_out = AIM_ERR_IO;
        return NULL;
    }

    char fmt[64] = {0};
    int32_t idx_base = 0;
    if (!aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || !aim_h5_format_attr_ok(fmt)) {
        H5Fclose(fid);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        free(mid);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    int close_mol = 0;
    int32_t res_st = AIM_OK;
    hid_t mol = aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, &res_st);
    free(mid);
    if (mol < 0) {
        H5Fclose(fid);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        if (status_out) *status_out = res_st != AIM_OK ? res_st : AIM_ERR_PARSE;
        return NULL;
    }

    if (!aim_h5_h5_get_i32_attr(mol, "index_base", &idx_base)) {
        (void)aim_h5_h5_get_i32_attr(fid, "index_base", &idx_base);
    }
    int32_t idx_shift = (idx_base == 0) ? 1 : 0;

    hid_t g_geom = aim_h5_h5_group_open_opt(mol, "geometry");
    hid_t g_sys  = aim_h5_h5_group_open_opt(mol, "system");
    hid_t g_bas  = aim_h5_h5_group_open_opt(mol, "basis");
    hid_t g_orb  = aim_h5_h5_group_open_opt(mol, "orbitals");
    hid_t g_rdm  = aim_h5_h5_group_open_opt(mol, "rdm");
    hid_t g_fld  = aim_h5_h5_group_open_opt(mol, "fields");
    hid_t g_mc   = aim_h5_h5_group_open_opt(mol, "multicomponent");

    aim_h5_sbuf sb = {NULL, 0, 0, 0};
    int ok = 1;
    int32_t n_prim = 0;
    int has_trajectory = 0;

    /* Pure non-BO multicomponent without electronic geometry */
    if (g_geom < 0 || !aim_h5_h5_link_exists(g_geom, "nuclear_charges")) {
        if (g_mc >= 0) {
            ok = aim_h5_emit_multicomp_to_sbuf(&sb, g_mc);
        } else {
            ok = 0;
        }
        goto done_synth;
    }

    int32_t n_atoms = 0, is_spinor = 0, is_4c = 0;
    if (!aim_h5_h5_get_i32_scalar(g_geom, "n_atoms", &n_atoms) || n_atoms < 1) {
        ok = 0;
        goto done_synth;
    }
    if (g_sys >= 0) {
        (void)aim_h5_h5_get_i32_scalar(g_sys, "is_four_component", &is_4c);
        (void)aim_h5_h5_get_i32_scalar(g_sys, "is_spinor", &is_spinor);
    }
    is_spinor = is_spinor || is_4c ||
                (g_orb >= 0 && aim_h5_h5_link_exists(g_orb, "spinor_basis")) ||
                (g_bas >= 0 && aim_h5_h5_link_exists(g_bas, "electronic_large") &&
                 aim_h5_h5_link_exists(g_bas, "electronic_small"));

    size_t n_z = 0, n_xyz = 0, n_atn = 0;
    double *Z = aim_h5_h5_read_f64_all(g_geom, "nuclear_charges", NULL, NULL, &n_z);
    double *xyz = aim_h5_h5_read_f64_all(g_geom, "coordinates_bohr", NULL, NULL, &n_xyz);
    double *atn = aim_h5_h5_read_f64_all(g_geom, "atomic_numbers", NULL, NULL, &n_atn);
    if (!Z || !xyz || n_z != (size_t)n_atoms || n_xyz != 3u * (uint64_t)n_atoms) {
        free(Z); free(xyz); free(atn);
        ok = 0;
        goto done_synth;
    }
    const int32_t bad_atn = (atn && n_atn == (size_t)n_atoms) ? aim_h5_bad_atomic_number(atn, n_atoms) : -1;
    if (bad_atn >= 0) {
        aim_error_detail_set("/geometry/atomic_numbers[%d] = %.17g is not an integer from -118 to 118", (int)bad_atn,
                             atn[bad_atn]);
        free(Z); free(xyz); free(atn);
        ok = 0;
        goto done_synth;
    }

    int32_t *ctr1 = NULL, *ptyp = NULL, *plxyz = NULL;
    double *pexp = NULL;
    const char *prim_sector = is_spinor ? "electronic_large" : "electronic_scalar";
    if (g_bas < 0 || (!aim_h5_synth_unrolled_prims(g_bas, prim_sector, idx_base, n_atoms,
                                                  &n_prim, &ctr1, &ptyp, &plxyz, &pexp, NULL) &&
                      !(is_spinor && aim_h5_synth_unrolled_prims(g_bas, "electronic_scalar", idx_base, n_atoms,
                                                            &n_prim, &ctr1, &ptyp, &plxyz, &pexp, NULL)))) {
        free(Z); free(xyz); free(atn);
        ok = 0;
        goto done_synth;
    }

    int32_t n_mo_occ = 0;
    double *occ = NULL, *coef_re = NULL, *coef_im = NULL, *ene = NULL;
    size_t n_occ_sz = 0, n_cre_sz = 0, n_cim_sz = 0, n_ene_sz = 0;
    if (g_orb >= 0) {
        (void)aim_h5_h5_get_i32_scalar(g_orb, "mo_count", &n_mo_occ);
        occ = aim_h5_h5_read_f64_all(g_orb, "occupations", NULL, NULL, &n_occ_sz);
        coef_re = aim_h5_h5_read_f64_all(g_orb, "prim_coeffs_re", NULL, NULL, &n_cre_sz);
        coef_im = aim_h5_h5_read_f64_all(g_orb, "prim_coeffs_im", NULL, NULL, &n_cim_sz);
        ene = aim_h5_h5_read_f64_all(g_orb, "energies_hartree", NULL, NULL, &n_ene_sz);
    }
    /* Spinor-only files can omit scalar charge orbitals. When scalar
     * coefficients are supplied, validate them before emitting either spin sector. */
    if ((!is_spinor || coef_re || coef_im) &&
        (n_mo_occ <= 0 || !occ || !coef_re || n_occ_sz != (size_t)n_mo_occ ||
         (uint64_t)n_mo_occ * (uint64_t)n_prim != n_cre_sz ||
         (aim_h5_h5_link_exists(g_orb, "prim_coeffs_im") && (!coef_im || n_cim_sz != n_cre_sz)))) {
        free(Z); free(xyz); free(atn); free(ctr1); free(ptyp); free(plxyz); free(pexp);
        free(occ); free(coef_re); free(coef_im); free(ene);
        ok = 0;
        goto done_synth;
    }

    char title[256] = "aim_h5 Wavefunction", kw[128] = "GTO", model[128] = "Unknown";
    double net_chg = 0.0, n_elec = 0.0, etot = 0.0, vir = 2.0, c_au = AIM_C_AU;
    int has_e = 0, has_v = 0, has_na = 0, has_nb = 0, has_mult = 0, has_np = 0;
    int32_t na = 0, nb = 0, mult = 1, npert = 0;
    if (g_sys >= 0) {
        (void)aim_h5_h5_get_str_scalar(g_sys, "title", title, sizeof(title));
        (void)aim_h5_h5_get_str_scalar(g_sys, "keywords", kw, sizeof(kw));
        (void)aim_h5_h5_get_str_scalar(g_sys, "model", model, sizeof(model));
        (void)aim_h5_h5_get_f64_scalar(g_sys, "net_charge", &net_chg);
        (void)aim_h5_h5_get_f64_scalar(g_sys, "n_electrons", &n_elec);
        has_e = aim_h5_h5_get_f64_scalar(g_sys, "energy_hartree", &etot);
        has_v = aim_h5_h5_get_f64_scalar(g_sys, "virial_ratio", &vir);
        if (aim_h5_h5_link_exists(g_sys, "c_au") &&
            (!aim_h5_h5_get_f64_scalar(g_sys, "c_au", &c_au) || !isfinite(c_au) || c_au <= 0.0)) ok = 0;
        has_na = aim_h5_h5_get_i32_scalar(g_sys, "n_alpha_electrons", &na);
        has_nb = aim_h5_h5_get_i32_scalar(g_sys, "n_beta_electrons", &nb);
        has_mult = aim_h5_h5_get_i32_scalar(g_sys, "multiplicity", &mult);
        if (has_mult && mult < 1) has_mult = 0;
        has_np = aim_h5_h5_get_i32_scalar(g_sys, "n_perturbations", &npert);
    }

    aim_h5_sbuf_printf(&sb, "<Title>\n %s\n</Title>\n<Keywords>\n %s\n</Keywords>\n", title, kw);
    aim_h5_sbuf_printf(&sb, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", (int)n_atoms);
    aim_h5_sbuf_printf(&sb, "<Number of Primitives>\n %d\n</Number of Primitives>\n", (int)n_prim);
    if (n_mo_occ > 0) {
        aim_h5_sbuf_printf(&sb, "<Number of Occupied Molecular Orbitals>\n %d\n</Number of Occupied Molecular Orbitals>\n",
                          (int)n_mo_occ);
    }
    if (has_np) {
        aim_h5_sbuf_printf(&sb, "<Number of Perturbations>\n %d\n</Number of Perturbations>\n", (int)npert);
    }
    aim_h5_sbuf_printf(&sb, "<Net Charge>\n %.17e\n</Net Charge>\n", net_chg);
    if (fabs(n_elec) < 1e9 && n_elec == trunc(n_elec)) {
        aim_h5_sbuf_printf(&sb, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)n_elec);
    } else {
        aim_h5_sbuf_printf(&sb, "<Number of Electrons>\n %.16e\n</Number of Electrons>\n", n_elec);
    }
    if (has_na) aim_h5_sbuf_printf(&sb, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", (int)na);
    if (has_nb) aim_h5_sbuf_printf(&sb, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", (int)nb);
    if (has_mult) aim_h5_sbuf_printf(&sb, "<Electronic Spin Multiplicity>\n %d\n</Electronic Spin Multiplicity>\n", (int)mult);
    aim_h5_sbuf_printf(&sb, "<Model>\n %s\n</Model>\n", model);
    if (atn && n_atn == (size_t)n_atoms && aim_charges_are_elements(atn, n_atoms)) {
        aim_h5_sbuf_printf(&sb, "<Nuclear Names>\n");
        for (int32_t a = 0; a < n_atoms; ++a) aim_h5_sbuf_printf(&sb, " %s%d\n", aim_element_symbol((int32_t)atn[a]), (int)a + 1);
        aim_h5_sbuf_printf(&sb, "</Nuclear Names>\n");
    }
    if (atn && n_atn == (size_t)n_atoms) {
        aim_h5_sbuf_printf(&sb, "<Atomic Numbers>\n");
        for (int32_t a = 0; a < n_atoms; ++a) aim_h5_sbuf_printf(&sb, " %d\n", (int)floor(atn[a] + 0.5));
        aim_h5_sbuf_printf(&sb, "</Atomic Numbers>\n");
    }
    aim_h5_emit_real_list(&sb, "Nuclear Charges", (size_t)n_atoms, Z);
    aim_h5_sbuf_printf(&sb, "<Nuclear Cartesian Coordinates>\n");
    for (int32_t a = 0; a < n_atoms; ++a) {
        aim_h5_sbuf_printf(&sb, " %.17e %.17e %.17e\n",
                          xyz[3 * (size_t)a + 0], xyz[3 * (size_t)a + 1], xyz[3 * (size_t)a + 2]);
    }
    aim_h5_sbuf_printf(&sb, "</Nuclear Cartesian Coordinates>\n");
    /* A spinor export states its nuclear model inside the relativistic block, below; a scalar one here. */
    if (!is_spinor && g_geom >= 0) {
        char nmod[64] = {0};
        if (aim_h5_h5_get_str_scalar(g_geom, "nuclear_charge_model", nmod, sizeof(nmod))) {
            aim_h5_sbuf_printf(&sb, "<Nuclear Charge Distribution>\n %s\n</Nuclear Charge Distribution>\n", nmod);
        }
        size_t ng = 0;
        double *gnu = aim_h5_h5_read_f64_all(g_geom, "nuclear_gaussian_exponents", NULL, NULL, &ng);
        if (gnu && ng == (size_t)n_atoms) aim_h5_emit_real_list(&sb, "Nuclear Gaussian Exponents", ng, gnu);
        free(gnu);
    }
    if (g_geom >= 0 && aim_h5_h5_link_exists(g_geom, "nuclear_velocities_au")) {
        size_t nvel = 0;
        double *vel = aim_h5_h5_read_f64_all(g_geom, "nuclear_velocities_au", NULL, NULL, &nvel);
        if (vel && nvel == 3u * (size_t)n_atoms) {
            aim_h5_sbuf_printf(&sb, "<Nuclear Velocities>\n");
            for (int32_t a = 0; a < n_atoms; ++a) {
                aim_h5_sbuf_printf(&sb, " %.17e %.17e %.17e\n",
                                  vel[3 * (size_t)a + 0], vel[3 * (size_t)a + 1], vel[3 * (size_t)a + 2]);
            }
            aim_h5_sbuf_printf(&sb, "</Nuclear Velocities>\n");
        }
        free(vel);
    }

    aim_h5_emit_int_list(&sb, "Primitive Centers", (size_t)n_prim, ctr1);
    aim_h5_emit_int_list(&sb, "Primitive Types", (size_t)n_prim, ptyp);
    aim_h5_emit_real_list(&sb, "Primitive Exponents", (size_t)n_prim, pexp);

    if (n_mo_occ > 0 && occ && coef_re) {
        aim_h5_emit_real_list(&sb, "Molecular Orbital Occupation Numbers", (size_t)n_mo_occ, occ);
        if (ene && n_ene_sz == (size_t)n_mo_occ) {
            aim_h5_emit_real_list(&sb, "Molecular Orbital Energies", (size_t)n_mo_occ, ene);
        }
        if (g_orb >= 0 && aim_h5_h5_link_exists(g_orb, "spin_types")) {
            size_t ns = 0, ss_stride = 0;
            char *sp_arr = aim_h5_h5_read_str_arr(g_orb, "spin_types", &ns, &ss_stride);
            if (sp_arr && ns == (size_t)n_mo_occ) {
                aim_h5_sbuf_printf(&sb, "<Molecular Orbital Spin Types>\n");
                for (size_t im = 0; im < ns; ++im) {
                    aim_h5_sbuf_printf(&sb, " %s\n", sp_arr + im * ss_stride);
                }
                aim_h5_sbuf_printf(&sb, "</Molecular Orbital Spin Types>\n");
            }
            free(sp_arr);
        } else if (!is_spinor && has_na && has_nb && na == nb && (int64_t)na == (int64_t)n_mo_occ) {
            /* every orbital doubly occupied: the labels, which Multiwfn requires, follow from the occupations */
            int closed_shell = 1;
            for (int64_t im = 0; im < (int64_t)n_mo_occ; ++im) closed_shell = closed_shell && fabs(occ[im] - 2.0) <= AIM_OCC_TOL;
            if (closed_shell) {
                aim_h5_sbuf_printf(&sb, "<Molecular Orbital Spin Types>\n");
                for (int64_t im = 0; im < (int64_t)n_mo_occ; ++im) aim_h5_sbuf_printf(&sb, " Alpha and Beta\n");
                aim_h5_sbuf_printf(&sb, "</Molecular Orbital Spin Types>\n");
            }
        }
        aim_h5_sbuf_printf(&sb, "<Molecular Orbital Primitive Coefficients>\n");
        for (int32_t im = 0; im < n_mo_occ; ++im) {
            aim_h5_sbuf_printf(&sb, "<MO Number>\n %d\n</MO Number>\n", (int)(im + 1));
            const double *row = coef_re + (size_t)im * (size_t)n_prim;
            for (int32_t ip = 0; ip < n_prim; ++ip) {
                aim_h5_sbuf_printf(&sb, " %.17e%s", row[ip], (ip % 5 == 4 || ip + 1 == n_prim) ? "\n" : "");
            }
        }
        aim_h5_sbuf_printf(&sb, "</Molecular Orbital Primitive Coefficients>\n");
        if (coef_im && n_cim_sz == (size_t)n_mo_occ * (size_t)n_prim) {
            aim_h5_sbuf_printf(&sb, "<Molecular Orbital Primitive Coefficients Imag>\n");
            for (int32_t im = 0; im < n_mo_occ; ++im) {
                aim_h5_sbuf_printf(&sb, "<MO Number>\n %d\n</MO Number>\n", (int)(im + 1));
                const double *row = coef_im + (size_t)im * (size_t)n_prim;
                for (int32_t ip = 0; ip < n_prim; ++ip) {
                    aim_h5_sbuf_printf(&sb, " %.17e%s", row[ip], (ip % 5 == 4 || ip + 1 == n_prim) ? "\n" : "");
                }
            }
            aim_h5_sbuf_printf(&sb, "</Molecular Orbital Primitive Coefficients Imag>\n");
        }
    }

    if (has_e) aim_h5_sbuf_printf(&sb, "<Energy = T + Vne + Vee + Vnn>\n %.17e\n</Energy = T + Vne + Vee + Vnn>\n", etot);
    if (has_v) aim_h5_sbuf_printf(&sb, "<Virial Ratio (-V/T)>\n %.17e\n</Virial Ratio (-V/T)>\n", vir);

    /* Always emit AIM-WFX-3.0 / PGA-WFX-2.0 header + explicit Lx Ly Lz */
    char pga_ver[128] = "PGA-WFX-2.0  aim_h5", aim_ver[128] = "AIM-WFX-3.0  aim_h5";
    int has_pga_v = (g_sys >= 0 && aim_h5_h5_get_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver, sizeof(pga_ver)));
    int has_aim_ver = (g_sys >= 0 && aim_h5_h5_get_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver, sizeof(aim_ver)));
    int has_shell_archive = g_bas >= 0 &&
        (aim_h5_h5_link_exists(g_bas, is_spinor ? "electronic_large/contracted_shells" :
                                                 "electronic_scalar/contracted_shells") ||
         (is_spinor && aim_h5_h5_link_exists(g_bas, "electronic_small/contracted_shells")));
    if (has_pga_v || is_spinor) {
        aim_h5_sbuf_printf(&sb, "<PGA Extended WFX Version>\n %s\n</PGA Extended WFX Version>\n", pga_ver);
    }
    if (has_aim_ver || !is_spinor || has_shell_archive) {
        aim_h5_sbuf_printf(&sb, "<AIM Extended WFX Version>\n %s\n</AIM Extended WFX Version>\n", aim_ver);
    }
    aim_h5_emit_lxyz_list(&sb, "Primitive Exponents Lx Ly Lz", (size_t)n_prim, plxyz);
    if (!aim_h5_emit_basis_shell_archive(&sb, g_bas,
                                        is_spinor ? "electronic_large" : "electronic_scalar",
                                        is_spinor ? "AIM Large Basis Shell" : "AIM Basis Shell", n_atoms)) ok = 0;

    if (g_sys >= 0) {
        double tmp_r = 0.0;
        int32_t tmp_i = 0;
        if (!aim_h5_emit_xc_functional(g_sys, &sb)) ok = 0;
        if (!aim_h5_emit_xc_definition(g_sys, &sb)) ok = 0;
        if (!aim_h5_emit_potential_family(g_geom, &sb)) ok = 0;
        if (!aim_h5_emit_two_electron_approximation(g_sys, &sb)) ok = 0;
        if (!aim_h5_emit_one_electron_operator(g_sys, &sb)) ok = 0;
        if (!aim_h5_emit_native_terms(g_sys, &sb)) ok = 0;
        if (!is_spinor && aim_h5_h5_link_exists(g_sys, "c_au")) {
            aim_h5_sbuf_printf(&sb, "<Speed of Light au>\n %.17e\n</Speed of Light au>\n", c_au);
        }
        if (aim_h5_h5_get_i32_scalar(g_sys, "xc_tier", &tmp_i)) {
            aim_h5_sbuf_printf(&sb, "<AIM XC Tier>\n %d\n</AIM XC Tier>\n", (int)tmp_i);
        }
        if (aim_h5_h5_get_f64_scalar(g_sys, "xc_trunc_residual", &tmp_r)) {
            aim_h5_sbuf_printf(&sb, "<AIM XC Truncation Residual>\n %.17e\n</AIM XC Truncation Residual>\n", tmp_r);
        }
        if (aim_h5_h5_get_f64_scalar(g_sys, "horizon_lambda_c", &tmp_r) && tmp_r > 0.0) {
            aim_h5_sbuf_printf(&sb, "<AIM Horizon Lambda C>\n %.17e\n</AIM Horizon Lambda C>\n", tmp_r);
        }
        if (aim_h5_h5_get_f64_scalar(g_sys, "scf_density_convergence", &tmp_r) && tmp_r > 0.0) {
            aim_h5_sbuf_printf(&sb, "<AIM SCF Density Convergence>\n %.17e\n</AIM SCF Density Convergence>\n", tmp_r);
        }
        if (!is_spinor && aim_h5_h5_link_exists(g_sys, "gasscf_constraint")) {
            char constraint[256];
            if (aim_h5_h5_get_str_scalar(g_sys, "gasscf_constraint", constraint, sizeof(constraint)) && constraint[0]) {
                aim_h5_sbuf_printf(&sb, "<AIM GASSCF Constraint>\n ");
                for (const char *c = constraint; *c; ++c) {
                    switch (*c) {
                    case '&': aim_h5_sbuf_printf(&sb, "&amp;"); break;
                    case '<': aim_h5_sbuf_printf(&sb, "&lt;"); break;
                    case '>': aim_h5_sbuf_printf(&sb, "&gt;"); break;
                    case '"': aim_h5_sbuf_printf(&sb, "&quot;"); break;
                    case '\'': aim_h5_sbuf_printf(&sb, "&apos;"); break;
                    default: aim_h5_sbuf_printf(&sb, "%c", *c); break;
                    }
                }
                aim_h5_sbuf_printf(&sb, "\n</AIM GASSCF Constraint>\n");
            }
        }
        if (aim_h5_h5_get_i32_scalar(g_sys, "pair_density_unavailable", &tmp_i) && tmp_i) {
            aim_h5_sbuf_printf(&sb, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n");
        }
        if (aim_h5_h5_get_i32_scalar(g_sys, "no_exchange", &tmp_i) && tmp_i) {
            aim_h5_sbuf_printf(&sb, "<AIM No Exchange>\n 1\n</AIM No Exchange>\n");
        }
    }

    /* Optional <EDF> core density primitives */
    if (!is_spinor && g_bas >= 0 && aim_h5_h5_link_exists(g_bas, "edf")) {
        int32_t n_edf = 0, *ec1 = NULL, *et = NULL, *el = NULL;
        double *ee = NULL, *ecf = NULL;
        if (aim_h5_synth_unrolled_prims(g_bas, "edf", idx_base, n_atoms, &n_edf, &ec1, &et, &el, &ee, &ecf) && ecf) {
            aim_h5_sbuf_printf(&sb, "<Number of EDF Primitives>\n %d\n</Number of EDF Primitives>\n", (int)n_edf);
            aim_h5_emit_int_list(&sb, "EDF Primitive Centers", (size_t)n_edf, ec1);
            aim_h5_emit_int_list(&sb, "EDF Primitive Types", (size_t)n_edf, et);
            aim_h5_emit_real_list(&sb, "EDF Primitive Exponents", (size_t)n_edf, ee);
            aim_h5_emit_real_list(&sb, "EDF Primitive Coefficients", (size_t)n_edf, ecf);
            aim_h5_emit_lxyz_list(&sb, "EDF Primitive Exponents Lx Ly Lz", (size_t)n_edf, el);
        } else {
            ok = 0;
        }
        free(ec1); free(et); free(el); free(ee); free(ecf);
        if (!ok) {
            free(Z); free(xyz); free(atn); free(ctr1); free(ptyp); free(plxyz); free(pexp);
            free(occ); free(coef_re); free(coef_im); free(ene);
            goto done_synth;
        }
    }

    /* Extended MOs + Scalar State Specific 1-RDMs + Active 2-RDMs. A spinor file whose host declared the spin-free image of
     * its state (<AIM Spin-Free Image>) has them too: they are the image, and the declaration is written with them. */
    char image_kind[64] = "";
    int32_t image_ordinal = 0;
    const int has_image = is_spinor && g_sys >= 0 &&
        aim_h5_h5_get_str_scalar(g_sys, "spin_free_image_kind", image_kind, sizeof(image_kind)) && image_kind[0] &&
        aim_h5_h5_get_i32_scalar(g_sys, "spin_free_image_ordinal", &image_ordinal) && image_ordinal >= 1;
    if ((!is_spinor || has_image) && g_orb >= 0 && aim_h5_h5_link_exists(g_orb, "extended_mo_count")) {
        int32_t n_ext = 0;
        size_t n_ec = 0;
        double *ec = aim_h5_h5_read_f64_all(g_orb, "extended_prim_coeffs_re", NULL, NULL, &n_ec);
        if (aim_h5_h5_get_i32_scalar(g_orb, "extended_mo_count", &n_ext) && n_ext > 0 && ec &&
            n_ec == (size_t)n_ext * (size_t)n_prim) {
            aim_h5_sbuf_printf(&sb, "<Extended MO Count>\n %d\n</Extended MO Count>\n", (int)n_ext);
            aim_h5_sbuf_printf(&sb, "<Extended MO Primitive Coefficients>\n");
            for (int32_t im = 0; im < n_ext; ++im) {
                aim_h5_sbuf_printf(&sb, "<MO Number>\n %d\n</MO Number>\n", (int)(im + 1));
                const double *row = ec + (size_t)im * (size_t)n_prim;
                for (int32_t ip = 0; ip < n_prim; ++ip) {
                    aim_h5_sbuf_printf(&sb, " %.17e%s", row[ip], (ip % 5 == 4 || ip + 1 == n_prim) ? "\n" : "");
                }
            }
            aim_h5_sbuf_printf(&sb, "</Extended MO Primitive Coefficients>\n");
        }
        free(ec);
    }
    if ((!is_spinor || has_image) && g_rdm >= 0) {
        hid_t gss = aim_h5_h5_group_open_opt(g_rdm, "state_specific_1rdm");
        if (gss >= 0) {
            int32_t nblk = 0, dim = 0;
            (void)aim_h5_h5_get_i32_scalar(gss, "block_count", &nblk);
            (void)aim_h5_h5_get_i32_scalar(gss, "dimension", &dim);
            size_t ns = 0, nk = 0, kstr = 0, nm = 0;
            int32_t *st_idx = aim_h5_h5_read_i32_all(gss, "state_index", NULL, NULL, &ns);
            char *kinds = aim_h5_h5_read_str_arr(gss, "kind", &nk, &kstr);
            double *mats = aim_h5_h5_read_f64_all(gss, "matrices", NULL, NULL, &nm);
            size_t n2 = 0;
            if (nblk > 0 && kinds && mats && ns == (size_t)nblk && nk == ns &&
                aim_h5_valid_indices(st_idx, ns, idx_base, INT32_MAX) &&
                aim_h5_block_size(nm / ns, dim, 2, &n2) && nm == ns * n2) {
                aim_h5_sbuf_printf(&sb, "<State Specific 1-RDMs>\n");
                for (int32_t b = 0; b < nblk; ++b) {
                    aim_h5_sbuf_printf(&sb, "<RDM Block>\n %d %s\n",
                                      (int)(st_idx[b] + idx_shift), kinds + (size_t)b * kstr);
                    const double *m = mats + (size_t)b * n2;
                    for (size_t i = 0; i < n2; ++i) {
                        aim_h5_sbuf_printf(&sb, " %.17e%s", m[i], (i % 5u == 4u || i + 1u == n2) ? "\n" : "");
                    }
                    aim_h5_sbuf_printf(&sb, "</RDM Block>\n");
                }
                aim_h5_sbuf_printf(&sb, "</State Specific 1-RDMs>\n");
            } else if (nblk != 0 || ns || nk || nm) ok = 0;
            free(st_idx); free(kinds); free(mats);
            H5Gclose(gss);
        }

        hid_t ga2 = aim_h5_h5_group_open_opt(g_rdm, "active_2rdm");
        if (ga2 >= 0) {
            int32_t n_act = 0, nblk = 0;
            (void)aim_h5_h5_get_i32_scalar(ga2, "n_active", &n_act);
            (void)aim_h5_h5_get_i32_scalar(ga2, "block_count", &nblk);
            aim_h5_sbuf_printf(&sb, "<Active 2-RDMs>\n %d\n", (int)n_act);
            if (n_act > 0) {
                size_t na_sz = 0, ns_sz = 0, nt_sz = 0;
                int32_t *aidx = aim_h5_h5_read_i32_all(ga2, "active_mo_indices", NULL, NULL, &na_sz);
                int32_t *st_idx = aim_h5_h5_read_i32_all(ga2, "state_index", NULL, NULL, &ns_sz);
                double *tens = aim_h5_h5_read_f64_all(ga2, "tensors", NULL, NULL, &nt_sz);
                size_t n4 = 0;
                if (na_sz == (size_t)n_act && aim_h5_valid_indices(aidx, na_sz, idx_base, INT32_MAX)) {
                    for (size_t u = 0; u < na_sz; ++u) {
                        aim_h5_sbuf_printf(&sb, " %d%s", (int)(aidx[u] + idx_shift), (u + 1u == na_sz) ? "\n" : "");
                    }
                }
                else ok = 0;
                if (nblk > 0 && tens && ns_sz == (size_t)nblk && aim_h5_valid_indices(st_idx, ns_sz, idx_base, INT32_MAX) &&
                    aim_h5_block_size(nt_sz / ns_sz, n_act, 4, &n4) && nt_sz == ns_sz * n4) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        aim_h5_sbuf_printf(&sb, "<2RDM Block>\n %d\n", (int)(st_idx[b] + idx_shift));
                        const double *t = tens + (size_t)b * n4;
                        for (size_t i = 0; i < n4; ++i) {
                            aim_h5_sbuf_printf(&sb, " %.17e%s", t[i], (i % 5u == 4u || i + 1u == n4) ? "\n" : "");
                        }
                        aim_h5_sbuf_printf(&sb, "</2RDM Block>\n");
                    }
                }
                else if (nblk != 0 || ns_sz || nt_sz) ok = 0;
                free(aidx); free(st_idx); free(tens);
            }
            aim_h5_sbuf_printf(&sb, "</Active 2-RDMs>\n");
            /* the record of the pair block of a spinor state is the spinor one: the scalar image has none of its own */
            if (!has_image && !aim_h5_emit_pair_provenance(&sb, ga2)) ok = 0;
            H5Gclose(ga2);
        }
    }
    if (has_image) {
        aim_h5_sbuf_printf(&sb, "<AIM Spin-Free Image>\n %s %d\n</AIM Spin-Free Image>\n", image_kind, (int)image_ordinal);
    }

    aim_h5_emit_fields_to_sbuf(&sb, g_fld);
    if (g_mc >= 0) {
        if (!aim_h5_emit_multicomp_to_sbuf(&sb, g_mc)) ok = 0;
    }
    if (ok && !aim_h5_emit_species_active_spaces(&sb, g_sys)) ok = 0;
    if (ok && !aim_h5_emit_import_record(&sb, g_sys)) ok = 0;

    /* Four-component sections */
    if (ok && is_spinor) {
        aim_h5_sbuf_printf(&sb, "<Relativistic 4c and X2C Spinor Blocks>\n");
        char ham[64] = "";
        if (g_sys >= 0) (void)aim_h5_h5_get_str_scalar(g_sys, "relativistic_hamiltonian", ham, sizeof(ham));
        if (!ham[0]) snprintf(ham, sizeof(ham), "%s", is_4c ? "4C" : "2C");
        /* Older files kept an inline speed in the Hamiltonian string. Validate
         * both representations before publishing the canonical two-token tag. */
        char metadata[320], label[64];
        if (g_sys >= 0 && aim_h5_h5_link_exists(g_sys, "c_au")) {
            snprintf(metadata, sizeof(metadata), "<Relativistic Hamiltonian>%s</Relativistic Hamiltonian>"
                     "<Speed of Light au>%.17g</Speed of Light au>", ham, c_au);
        } else {
            snprintf(metadata, sizeof(metadata), "<Relativistic Hamiltonian>%s</Relativistic Hamiltonian>", ham);
        }
        if (aim_wfx_hamiltonian_c_light(metadata, &c_au) != AIM_OK) ok = 0;
        aim_wfx_hamiltonian(metadata, label, sizeof(label));
        aim_h5_sbuf_printf(&sb, "<Relativistic Hamiltonian>\n %s %.17e\n</Relativistic Hamiltonian>\n", label, c_au);
        if (g_sys >= 0) (void)aim_h5_emit_native_operator(g_sys, n_atoms, &sb);
        if (g_geom >= 0) {
            char nmod[64] = {0};
            if (aim_h5_h5_get_str_scalar(g_geom, "nuclear_charge_model", nmod, sizeof(nmod))) {
                aim_h5_sbuf_printf(&sb, "<Nuclear Charge Distribution>\n %s\n</Nuclear Charge Distribution>\n", nmod);
            }
            size_t ng = 0;
            double *gnu = aim_h5_h5_read_f64_all(g_geom, "nuclear_gaussian_exponents", NULL, NULL, &ng);
            if (gnu && ng == (size_t)n_atoms) aim_h5_emit_real_list(&sb, "Nuclear Gaussian Exponents", ng, gnu);
            free(gnu);
        }

        int32_t n_prim_s = 0, *sc1 = NULL, *st = NULL, *slxyz = NULL;
        double *se = NULL;
        if (g_bas >= 0 && aim_h5_h5_link_exists(g_bas, "electronic_small")) {
            if (!aim_h5_synth_unrolled_prims(g_bas, "electronic_small", idx_base, n_atoms, &n_prim_s, &sc1, &st, &slxyz, &se, NULL)) {
                ok = 0;
            }
        }
        aim_h5_sbuf_printf(&sb, "<Small Component Primitive Count>\n %d\n</Small Component Primitive Count>\n", (int)n_prim_s);
        if (ok && n_prim_s > 0) {
            aim_h5_emit_int_list(&sb, "Small Component Primitive Centers", (size_t)n_prim_s, sc1);
            aim_h5_emit_int_list(&sb, "Small Component Primitive Types", (size_t)n_prim_s, st);
            aim_h5_emit_real_list(&sb, "Small Component Primitive Exponents", (size_t)n_prim_s, se);
            aim_h5_emit_lxyz_list(&sb, "Small Component Primitive Exponents Lx Ly Lz", (size_t)n_prim_s, slxyz);
        }
        if (ok && !aim_h5_emit_basis_shell_archive(&sb, g_bas, "electronic_small",
                                                    "AIM Small Basis Shell", n_atoms)) ok = 0;
        free(sc1); free(st); free(slxyz); free(se);

        if (ok && g_orb >= 0) {
            int32_t n_spinors = 0, n_kp = 0;
            (void)aim_h5_h5_get_i32_scalar(g_orb, "n_spinors", &n_spinors);
            (void)aim_h5_h5_get_i32_scalar(g_orb, "n_kramers_pairs", &n_kp);
            if (n_kp <= 0 && n_spinors > 0) n_kp = n_spinors / 2;
            aim_h5_sbuf_printf(&sb, "<Kramers Spinor Count>\n %d\n</Kramers Spinor Count>\n", (int)n_spinors);
            aim_h5_sbuf_printf(&sb, "<Kramers Pair Spinor Count>\n %d\n</Kramers Pair Spinor Count>\n", (int)n_kp);
            hid_t gspb = aim_h5_h5_group_open_opt(g_orb, "spinor_basis");
            if (gspb >= 0 && n_spinors > 0) {
                size_t n1 = 0, n2 = 0, n3 = 0, n4 = 0, n5 = 0, nla = 0, nsa = 0;
                int32_t *pi = aim_h5_h5_read_i32_all(gspb, "pair_index", NULL, NULL, &n1);
                int32_t *kp = aim_h5_h5_read_i32_all(gspb, "kramers_partner", NULL, NULL, &n2);
                double *se_v = aim_h5_h5_read_f64_all(gspb, "energies_hartree", NULL, NULL, &n3);
                double *so_v = aim_h5_h5_read_f64_all(gspb, "occupations", NULL, NULL, &n4);
                int32_t *sc_v = aim_h5_h5_read_i32_all(gspb, "shell_class", NULL, NULL, &n5);
                double *lab = aim_h5_h5_read_f64_all(gspb, "large_alpha_beta_re_im", NULL, NULL, &nla);
                double *sab = (n_prim_s > 0) ? aim_h5_h5_read_f64_all(gspb, "small_alpha_beta_re_im", NULL, NULL, &nsa) : NULL;
                if (lab && (uint64_t)n_spinors * (uint64_t)n_prim * 4u == nla &&
                    (!pi || (n1 == (size_t)n_spinors && aim_h5_valid_indices(pi, n1, idx_base, INT32_MAX))) &&
                    (n_prim_s == 0 || (sab && (uint64_t)n_spinors * (uint64_t)n_prim_s * 4u == nsa))) {
                    aim_h5_sbuf_printf(&sb, "<Quaternion Kramers Spinor Basis>\n");
                    for (int32_t s = 0; s < n_spinors; ++s) {
                        int32_t pi1 = (pi && n1 == (size_t)n_spinors) ? (pi[s] + idx_shift) : (s / 2 + 1);
                        int32_t kp1 = (kp && n2 == (size_t)n_spinors) ? kp[s] : ((s % 2 == 0) ? 1 : -1);
                        double ev = (se_v && n3 == (size_t)n_spinors) ? se_v[s] : 0.0;
                        double ov = (so_v && n4 == (size_t)n_spinors) ? so_v[s] : 0.0;
                        int32_t scv = (sc_v && n5 == (size_t)n_spinors) ? sc_v[s] : 0;
                        aim_h5_sbuf_printf(&sb, "<Spinor Number>\n %d\n</Spinor Number>\n", (int)(s + 1));
                        aim_h5_sbuf_printf(&sb, " %d %d %.17e %.17e %d\n", (int)pi1, (int)kp1, ev, ov, (int)scv);
                        aim_h5_sbuf_printf(&sb, "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                        const double *sl = lab + (size_t)s * (size_t)n_prim * 4u;
                        for (int32_t i = 0; i < n_prim; ++i) {
                            aim_h5_sbuf_printf(&sb, " %.17e %.17e %.17e %.17e\n",
                                              sl[4 * i + 0], sl[4 * i + 1], sl[4 * i + 2], sl[4 * i + 3]);
                        }
                        aim_h5_sbuf_printf(&sb, "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                        if (n_prim_s > 0 && sab) {
                            aim_h5_sbuf_printf(&sb, "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                            const double *ss = sab + (size_t)s * (size_t)n_prim_s * 4u;
                            for (int32_t i = 0; i < n_prim_s; ++i) {
                                aim_h5_sbuf_printf(&sb, " %.17e %.17e %.17e %.17e\n",
                                                  ss[4 * (size_t)i + 0], ss[4 * (size_t)i + 1], ss[4 * (size_t)i + 2], ss[4 * (size_t)i + 3]);
                            }
                            aim_h5_sbuf_printf(&sb, "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
                        }
                    }
                    aim_h5_sbuf_printf(&sb, "</Quaternion Kramers Spinor Basis>\n");
                } else {
                    ok = 0;
                }
                free(pi); free(kp); free(se_v); free(so_v); free(sc_v); free(lab); free(sab);
            } else {
                ok = 0;
            }
            if (gspb >= 0) H5Gclose(gspb);
        }

        if (ok && g_rdm >= 0) {
            static const struct { const char *ds; const char *tag; } ptags[] = {
                { "kr_sa_gasscf_convergence_wfx", "KR-SA-GASSCF Convergence" },
                { "gas_subspace_wfx", "GAS Subspace Specification" },
                { "state_ensemble_wfx", "State Ensemble Metadata" },
                { "cosci_trdm_provenance_wfx", "COSCI TRDM Density Provenance" }
            };
            for (size_t it = 0; it < sizeof(ptags) / sizeof(ptags[0]); ++it) {
                if (aim_h5_h5_link_exists(g_rdm, ptags[it].ds)) {
                    size_t nl = 0;
                    uint8_t *raw = aim_h5_h5_read_u8_all(g_rdm, ptags[it].ds, &nl);
                    if (raw && nl > 0) {
                        aim_h5_sbuf_printf(&sb, "<%s>\n", ptags[it].tag);
                        aim_h5_sbuf_append_n(&sb, (const char *)raw, nl);
                        aim_h5_sbuf_printf(&sb, "\n</%s>\n", ptags[it].tag);
                    }
                    free(raw);
                }
            }

            hid_t gk1 = aim_h5_h5_group_open_opt(g_rdm, "kramers_1rdm");
            if (gk1 >= 0) {
                int32_t nblk = 0;
                (void)aim_h5_h5_get_i32_scalar(gk1, "block_count", &nblk);
                size_t ns = 0, nk = 0, kstr = 0, nd = 0, nr = 0, ni = 0;
                int32_t *st_idx = aim_h5_h5_read_i32_all(gk1, "state_index", NULL, NULL, &ns);
                char *kinds = aim_h5_h5_read_str_arr(gk1, "kind", &nk, &kstr);
                int32_t *dims = aim_h5_h5_read_i32_all(gk1, "dimension", NULL, NULL, &nd);
                double *re = aim_h5_h5_read_f64_all(gk1, "re", NULL, NULL, &nr);
                double *im = aim_h5_h5_read_f64_all(gk1, "im", NULL, NULL, &ni);
                if (nblk > 0 && kinds && dims && re && im && ns == (size_t)nblk && nk == ns && nd == ns && nr == ni &&
                    aim_h5_valid_indices(st_idx, ns, idx_base, INT32_MAX)) {
                    size_t off = 0;
                    aim_h5_sbuf_printf(&sb, "<Kramers State Specific Spinor 1-RDMs>\n");
                    for (int32_t b = 0; b < nblk; ++b) {
                        int32_t d = dims[b];
                        size_t n2 = 0;
                        if (!aim_h5_block_size(nr - off, d, 2, &n2)) { ok = 0; break; }
                        aim_h5_sbuf_printf(&sb, "<KRDM Block>\n %d %s %d\n",
                                          (int)(st_idx[b] + idx_shift), kinds + (size_t)b * kstr, (int)d);
                        aim_h5_emit_real_list(&sb, "Real Part", n2, re + off);
                        aim_h5_emit_real_list(&sb, "Imag Part", n2, im + off);
                        aim_h5_sbuf_printf(&sb, "</KRDM Block>\n");
                        off += n2;
                    }
                    if (off != nr) ok = 0;
                    aim_h5_sbuf_printf(&sb, "</Kramers State Specific Spinor 1-RDMs>\n");
                } else if (nblk != 0 || ns || nk || nd || nr || ni) ok = 0;
                free(st_idx); free(kinds); free(dims); free(re); free(im);
                H5Gclose(gk1);
            }

            if (ok && aim_h5_h5_link_exists(g_rdm, "kramers_transition_1rdm_wfx")) {
                size_t nl = 0;
                uint8_t *raw = aim_h5_h5_read_u8_all(g_rdm, "kramers_transition_1rdm_wfx", &nl);
                if (raw && nl > 0) {
                    aim_h5_sbuf_printf(&sb, "<Kramers Transition Spinor 1-RDMs>\n");
                    aim_h5_sbuf_append_n(&sb, (const char *)raw, nl);
                    aim_h5_sbuf_printf(&sb, "\n</Kramers Transition Spinor 1-RDMs>\n");
                }
                free(raw);
            }

            hid_t gk2 = aim_h5_h5_group_open_opt(g_rdm, "kramers_active_2rdm");
            if (gk2 >= 0) {
                int32_t n_roots = 0, n_act = 0, n_sp_h = 0, nblk = 0;
                (void)aim_h5_h5_get_i32_scalar(gk2, "n_roots", &n_roots);
                (void)aim_h5_h5_get_i32_scalar(gk2, "n_active", &n_act);
                (void)aim_h5_h5_get_i32_scalar(gk2, "n_spinors", &n_sp_h);
                (void)aim_h5_h5_get_i32_scalar(gk2, "block_count", &nblk);
                if (n_act > 0 && nblk > 0) {
                    size_t nm = 0, ns = 0, nk = 0, kstr = 0, nr = 0, ni = 0;
                    int32_t *amap = aim_h5_h5_read_i32_all(gk2, "active_spinor_map", NULL, NULL, &nm);
                    int32_t *st_idx = aim_h5_h5_read_i32_all(gk2, "state_index", NULL, NULL, &ns);
                    char *kinds = aim_h5_h5_read_str_arr(gk2, "kind", &nk, &kstr);
                    double *kre = aim_h5_h5_read_f64_all(gk2, "re", NULL, NULL, &nr);
                    double *kim = aim_h5_h5_read_f64_all(gk2, "im", NULL, NULL, &ni);
                    size_t n4 = 0;
                    if (kinds && kre && kim && nm == (size_t)n_act && ns == (size_t)nblk && nk == ns && nr == ni &&
                        aim_h5_valid_indices(amap, nm, idx_base, n_sp_h) &&
                        aim_h5_valid_indices(st_idx, ns, idx_base, INT32_MAX) &&
                        aim_h5_block_size(nr / ns, n_act, 4, &n4) && nr == ns * n4) {
                        aim_h5_sbuf_printf(&sb, "<Kramers State Specific Active 2-RDMs>\n %d %d %d\n",
                                          (int)n_roots, (int)n_act, (int)n_sp_h);
                        aim_h5_sbuf_printf(&sb, "<Active Spinor Map>\n");
                        for (int32_t u = 0; u < n_act; ++u) {
                            aim_h5_sbuf_printf(&sb, " %d%s", (int)(amap[u] + idx_shift), (u + 1 == n_act) ? "\n" : "");
                        }
                        aim_h5_sbuf_printf(&sb, "</Active Spinor Map>\n");
                        for (int32_t b = 0; b < nblk; ++b) {
                            aim_h5_sbuf_printf(&sb, "<K2RDM Block>\n %d %s %d\n",
                                              (int)(st_idx[b] + idx_shift), kinds + (size_t)b * kstr, (int)n_act);
                            aim_h5_emit_real_list(&sb, "Real Part", n4, kre + (size_t)b * n4);
                            aim_h5_emit_real_list(&sb, "Imag Part", n4, kim + (size_t)b * n4);
                            aim_h5_sbuf_printf(&sb, "</K2RDM Block>\n");
                        }
                        aim_h5_sbuf_printf(&sb, "</Kramers State Specific Active 2-RDMs>\n");
                    } else {
                        ok = 0;
                    }
                    free(amap); free(st_idx); free(kinds); free(kre); free(kim);
                }
                H5Gclose(gk2);
            }
        }
        aim_h5_sbuf_printf(&sb, "</Relativistic 4c and X2C Spinor Blocks>\n");
        if (ok && g_rdm >= 0) {
            hid_t gk2p = aim_h5_h5_group_open_opt(g_rdm, "kramers_active_2rdm");
            if (gk2p >= 0) {
                if (!aim_h5_emit_pair_provenance(&sb, gk2p)) ok = 0;
                H5Gclose(gk2p);
            }
        }
    }

    free(Z); free(xyz); free(atn); free(ctr1); free(ptyp); free(plxyz); free(pexp);
    free(occ); free(coef_re); free(coef_im); free(ene);

done_synth:
    if (ok) ok = aim_h5_emit_trajectory(&sb, mol, g_rdm, g_orb, n_prim, &has_trajectory);
    if (ok && g_rdm >= 0 && !has_trajectory) ok = aim_h5_rdm_emit_archive(&sb, g_rdm, g_orb, n_prim);
    if (g_mc   >= 0) H5Gclose(g_mc);
    if (g_fld  >= 0) H5Gclose(g_fld);
    if (g_rdm  >= 0) H5Gclose(g_rdm);
    if (g_orb  >= 0) H5Gclose(g_orb);
    if (g_bas  >= 0) H5Gclose(g_bas);
    if (g_sys  >= 0) H5Gclose(g_sys);
    if (g_geom >= 0) H5Gclose(g_geom);
    if (close_mol && mol >= 0 && mol != fid) H5Gclose(mol);
    H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (ok && include_aim_results) {
        ok = aim_h5_append_aim_results_to_sbuf(h5_path, &sb);
    }
    if (ok) {
        aim_h5_sbuf_printf(&sb, "<End of WFX File>\n");
    }

    if (!ok || sb.oom || !sb.data) {
        aim_h5_sbuf_free(&sb);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    if (len_out) *len_out = sb.len;
    return sb.data;
}

AIM_INTERNAL char *aim_h5_read_as_wfx_buf(const char *h5_path, size_t *len_out, int32_t *status_out)
{
    return aim_h5_read_as_wfx_buf_ex(h5_path, 0, len_out, status_out);
}

int32_t aim_wfx_augment_from_h5(
    const char *in_wfx_path, const char *h5_path, const char *out_wfx_path)
{
    if (!in_wfx_path || !*in_wfx_path || !h5_path || !*h5_path || !out_wfx_path || !*out_wfx_path) {
        return AIM_ERR_ARG;
    }
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    size_t raw_len = 0;
    int32_t rc = AIM_OK;
    char *raw_buf = aim_wfx_read_raw_file_buf(in_wfx_path, &raw_len, &rc);
    if (!raw_buf) return rc != AIM_OK ? rc : AIM_ERR_IO;

    size_t base_len = aim_wfx_strip_result_sections(raw_buf, raw_len);
    aim_h5_sbuf sb = {NULL, 0, 0, 0};
    aim_h5_sbuf_append_n(&sb, raw_buf, base_len);
    free(raw_buf);
    if (base_len > 0) aim_h5_sbuf_printf(&sb, "\n");
    int ok = aim_h5_append_aim_results_to_sbuf(h5_path, &sb);
    aim_h5_sbuf_printf(&sb, "<End of WFX File>\n");
    if (!ok || sb.oom || !sb.data) {
        aim_h5_sbuf_free(&sb);
        return AIM_ERR_NOMEM;
    }

    char *tmp_path = NULL;
    int32_t status = aim_h5_reserve_sibling(out_wfx_path, ".wfx", &tmp_path);
    if (status != AIM_OK) { aim_h5_sbuf_free(&sb); return status; }
    FILE *fp = fopen(tmp_path, "wb");
    if (!fp) {
        remove(tmp_path); free(tmp_path);
        aim_h5_sbuf_free(&sb);
        return AIM_ERR_IO;
    }
    size_t nw = fwrite(sb.data, 1, sb.len, fp);
    int ferr = ferror(fp);
    if (fclose(fp) != 0) ferr = 1;
    size_t want_len = sb.len;
    aim_h5_sbuf_free(&sb);
    if (ferr || nw != want_len || aim_h5_replace_file(tmp_path, out_wfx_path) != AIM_OK) {
        (void)remove(tmp_path); free(tmp_path);
        return AIM_ERR_IO;
    }
    free(tmp_path);
    return AIM_OK;
}

int32_t aim_h5_to_wfx(const char *h5_path, const char *wfx_path)
{
    if (!h5_path || !*h5_path || !wfx_path || !*wfx_path) return AIM_ERR_ARG;
    size_t len = 0;
    int32_t rc = AIM_OK;
    char *buf = aim_h5_read_as_wfx_buf_ex(h5_path, 1, &len, &rc);
    if (!buf) return rc != AIM_OK ? rc : AIM_ERR_IO;
    if (aim_h5_file_has_magic(wfx_path)) { free(buf); return AIM_ERR_UNSUPPORTED; }
    char *stage = NULL;
    rc = aim_h5_reserve_sibling(wfx_path, ".wfx", &stage);
    if (rc == AIM_OK) {
        FILE *fp = fopen(stage, "wb");
        if (!fp) rc = AIM_ERR_IO;
        else {
            if (fwrite(buf, 1, len, fp) != len) rc = AIM_ERR_IO;
            if (fclose(fp) != 0) rc = AIM_ERR_IO;
        }
        if (rc == AIM_OK) rc = aim_h5_replace_file(stage, wfx_path);
        if (rc != AIM_OK) remove(stage);
    }
    free(stage); free(buf);
    return rc;
}

int32_t aim_h5_extract_molecule_wfx(
    const char *h5_path, const char *mol_id, const char *wfx_out_path)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfx_out_path || !*wfx_out_path) return AIM_ERR_ARG;
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) return AIM_ERR_ARG;
    }
    char spec[1400];
    int n = snprintf(spec, sizeof(spec), "%s#%s", h5_path, mol_id);
    if (n < 0 || (size_t)n >= sizeof(spec)) return AIM_ERR_RANGE;
    return aim_h5_to_wfx(spec, wfx_out_path);
}

aim_wfn *aim_h5_load_molecule(
    const char *h5_path, const char *mol_id, double *ortho_err_out, int32_t *status_out)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    for (const char *p = mol_id; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) {
            if (status_out) *status_out = AIM_ERR_ARG;
            return NULL;
        }
    }
    char spec[1400];
    int n = snprintf(spec, sizeof(spec), "%s#%s", h5_path, mol_id);
    if (n < 0 || (size_t)n >= sizeof(spec)) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    return aim_wfn_load_file(spec, NULL, ortho_err_out, NULL, status_out);
}

#endif /* AIM_HAVE_HDF5 */
