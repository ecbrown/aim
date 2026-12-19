/*
 * aim_rdm.c — Species-labelled dense reduced-density-matrix archive
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim/rdm.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

struct aim_rdm_archive {
    aim_rdm_state *states;
    size_t state_count;
    size_t state_capacity;
    aim_rdm_record *records;
    size_t record_count;
    size_t record_capacity;
    aim_rdm_wfx_link *wfx_links;
    size_t wfx_link_count;
    size_t wfx_link_capacity;
    aim_rdm_coverage *coverages;
    size_t coverage_count;
    size_t coverage_capacity;
    char **basis_roots;
    uint64_t *basis_root_functions;
    size_t basis_root_count;
    size_t basis_root_capacity;
    size_t basis_root_function_capacity;
    aim_rdm_basis_map *basis_maps;
    size_t basis_map_count;
    size_t basis_map_capacity;
    char *wfx_orbital_basis_id;
};

static int aim_rdm_string_valid(const char *value, int required)
{
    return value != NULL ? (!required || value[0] != '\0') : !required;
}

static char *aim_rdm_string_copy(const char *value)
{
    size_t length;
    char *copy;
    if (value == NULL) return NULL;
    length = strlen(value);
    if (length == SIZE_MAX) return NULL;
    copy = (char *)malloc(length + 1u);
    if (copy == NULL) return NULL;
    memcpy(copy, value, length + 1u);
    return copy;
}

static void aim_rdm_state_clear(aim_rdm_state *state)
{
    if (state == NULL) return;
    free((void *)state->producer);
    free((void *)state->method);
    free((void *)state->symmetry);
    free((void *)state->spin_sector);
    free((void *)state->label);
    free((void *)state->ensemble_label);
    free((void *)state->data_status);
    memset(state, 0, sizeof(*state));
}

static void aim_rdm_record_clear(aim_rdm_record *record)
{
    size_t i;
    if (record == NULL) return;
    for (i = 0u; i < record->n_axes; ++i) {
        if (record->species_by_axis != NULL) free((void *)record->species_by_axis[i]);
        if (record->basis_by_axis != NULL) free((void *)record->basis_by_axis[i]);
        if (record->spin_component_by_axis != NULL) free((void *)record->spin_component_by_axis[i]);
    }
    free((void *)record->species_by_axis);
    free((void *)record->basis_by_axis);
    free((void *)record->spin_component_by_axis);
    free((void *)record->dimensions);
    free((void *)record->real_values);
    free((void *)record->imag_values);
    free((void *)record->density_kind);
    free((void *)record->normalization);
    free((void *)record->basis_scope);
    free((void *)record->representation);
    free((void *)record->index_convention);
    free((void *)record->source_index_convention);
    free((void *)record->source_axis_permutation);
    free((void *)record->metric_convention);
    free((void *)record->label);
    memset(record, 0, sizeof(*record));
}

static void aim_rdm_wfx_link_clear(aim_rdm_wfx_link *link)
{
    if (link == NULL) return;
    free((void *)link->density_kind);
    free((void *)link->storage);
    memset(link, 0, sizeof(*link));
}

static void aim_rdm_coverage_clear(aim_rdm_coverage *coverage)
{
    size_t i;
    if (coverage == NULL) return;
    if (coverage->species_by_leg != NULL) {
        for (i = 0u; i < coverage->species_count; ++i)
            free((void *)coverage->species_by_leg[i]);
    }
    free((void *)coverage->species_by_leg);
    free((void *)coverage->density_kind);
    free((void *)coverage->status);
    free((void *)coverage->reason);
    memset(coverage, 0, sizeof(*coverage));
}

static void aim_rdm_basis_map_clear(aim_rdm_basis_map *map)
{
    if (map == NULL) return;
    free((void *)map->basis_id);
    free((void *)map->parent_basis_id);
    free((void *)map->coefficients_real);
    free((void *)map->coefficients_imag);
    free((void *)map->active_to_parent);
    memset(map, 0, sizeof(*map));
}

static int32_t aim_rdm_state_clone(const aim_rdm_state *source, aim_rdm_state *destination)
{
    aim_rdm_state copy;
    memset(&copy, 0, sizeof(copy));
    copy = *source;
    copy.producer = NULL;
    copy.method = NULL;
    copy.symmetry = NULL;
    copy.spin_sector = NULL;
    copy.label = NULL;
    copy.ensemble_label = NULL;
    copy.data_status = NULL;
    copy.producer = aim_rdm_string_copy(source->producer);
    copy.method = aim_rdm_string_copy(source->method);
    if (source->symmetry != NULL) copy.symmetry = aim_rdm_string_copy(source->symmetry);
    if (source->spin_sector != NULL) copy.spin_sector = aim_rdm_string_copy(source->spin_sector);
    if (source->label != NULL) copy.label = aim_rdm_string_copy(source->label);
    if (source->ensemble_label != NULL) copy.ensemble_label = aim_rdm_string_copy(source->ensemble_label);
    if (source->data_status != NULL) copy.data_status = aim_rdm_string_copy(source->data_status);
    if ((source->producer != NULL && copy.producer == NULL) ||
        (source->method != NULL && copy.method == NULL) ||
        (source->symmetry != NULL && copy.symmetry == NULL) ||
        (source->spin_sector != NULL && copy.spin_sector == NULL) ||
        (source->label != NULL && copy.label == NULL) ||
        (source->ensemble_label != NULL && copy.ensemble_label == NULL) ||
        (source->data_status != NULL && copy.data_status == NULL)) {
        aim_rdm_state_clear(&copy);
        return AIM_ERR_NOMEM;
    }
    *destination = copy;
    return AIM_OK;
}

static int32_t aim_rdm_wfx_link_clone(const aim_rdm_wfx_link *source, aim_rdm_wfx_link *destination)
{
    aim_rdm_wfx_link copy;
    memset(&copy, 0, sizeof(copy));
    copy = *source;
    copy.density_kind = NULL;
    copy.storage = NULL;
    copy.density_kind = aim_rdm_string_copy(source->density_kind);
    copy.storage = aim_rdm_string_copy(source->storage);
    if (copy.density_kind == NULL || copy.storage == NULL) {
        aim_rdm_wfx_link_clear(&copy);
        return AIM_ERR_NOMEM;
    }
    *destination = copy;
    return AIM_OK;
}

static int32_t aim_rdm_coverage_clone(const aim_rdm_coverage *source, aim_rdm_coverage *destination)
{
    aim_rdm_coverage copy;
    const char **species = NULL;
    size_t i;
    memset(&copy, 0, sizeof(copy));
    copy = *source;
    copy.species_by_leg = NULL;
    copy.density_kind = NULL;
    copy.status = NULL;
    copy.reason = NULL;
    if (source->species_count > 0u) {
        if (source->species_count > SIZE_MAX / sizeof(*species)) return AIM_ERR_RANGE;
        species = (const char **)calloc(source->species_count, sizeof(*species));
        if (species == NULL) return AIM_ERR_NOMEM;
        for (i = 0u; i < source->species_count; ++i) {
            species[i] = aim_rdm_string_copy(source->species_by_leg[i]);
            if (species[i] == NULL) {
                while (i > 0u) free((void *)species[--i]);
                free(species);
                return AIM_ERR_NOMEM;
            }
        }
        copy.species_by_leg = species;
    }
    copy.density_kind = aim_rdm_string_copy(source->density_kind);
    copy.status = aim_rdm_string_copy(source->status);
    if (source->reason != NULL) copy.reason = aim_rdm_string_copy(source->reason);
    if (copy.density_kind == NULL || copy.status == NULL ||
        (source->reason != NULL && copy.reason == NULL)) {
        aim_rdm_coverage_clear(&copy);
        return AIM_ERR_NOMEM;
    }
    *destination = copy;
    return AIM_OK;
}

static int32_t aim_rdm_basis_map_clone(const aim_rdm_basis_map *source, aim_rdm_basis_map *destination)
{
    aim_rdm_basis_map copy;
    size_t n_values;
    memset(&copy, 0, sizeof(copy));
    copy = *source;
    copy.basis_id = NULL;
    copy.parent_basis_id = NULL;
    copy.coefficients_real = NULL;
    copy.coefficients_imag = NULL;
    copy.active_to_parent = NULL;
    if (source->n_parent_functions > (uint64_t)SIZE_MAX || source->n_functions > (uint64_t)SIZE_MAX ||
        source->n_parent_functions == 0u || source->n_functions == 0u ||
        (size_t)source->n_parent_functions > SIZE_MAX / (size_t)source->n_functions) return AIM_ERR_RANGE;
    n_values = (size_t)source->n_parent_functions * (size_t)source->n_functions;
    if (n_values > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    copy.basis_id = aim_rdm_string_copy(source->basis_id);
    copy.parent_basis_id = aim_rdm_string_copy(source->parent_basis_id);
    copy.coefficients_real = (const double *)malloc(n_values * sizeof(double));
    if (source->coefficients_imag != NULL)
        copy.coefficients_imag = (const double *)malloc(n_values * sizeof(double));
    if (source->active_to_parent != NULL) {
        if ((size_t)source->n_functions > SIZE_MAX / sizeof(uint64_t)) {
            aim_rdm_basis_map_clear(&copy);
            return AIM_ERR_RANGE;
        }
        copy.active_to_parent = (const uint64_t *)malloc((size_t)source->n_functions * sizeof(uint64_t));
    }
    if (copy.basis_id == NULL || copy.parent_basis_id == NULL || copy.coefficients_real == NULL ||
        (source->coefficients_imag != NULL && copy.coefficients_imag == NULL) ||
        (source->active_to_parent != NULL && copy.active_to_parent == NULL)) {
        aim_rdm_basis_map_clear(&copy);
        return AIM_ERR_NOMEM;
    }
    memcpy((void *)copy.coefficients_real, source->coefficients_real, n_values * sizeof(double));
    if (source->coefficients_imag != NULL)
        memcpy((void *)copy.coefficients_imag, source->coefficients_imag, n_values * sizeof(double));
    if (source->active_to_parent != NULL)
        memcpy((void *)copy.active_to_parent, source->active_to_parent,
               (size_t)source->n_functions * sizeof(uint64_t));
    *destination = copy;
    return AIM_OK;
}

static int32_t aim_rdm_record_clone(const aim_rdm_record *source, aim_rdm_record *destination)
{
    aim_rdm_record copy;
    const char **species = NULL;
    const char **basis = NULL;
    const char **spin = NULL;
    size_t i;
    memset(&copy, 0, sizeof(copy));
    copy = *source;
    copy.species_by_axis = NULL;
    copy.basis_by_axis = NULL;
    copy.spin_component_by_axis = NULL;
    copy.dimensions = NULL;
    copy.real_values = NULL;
    copy.imag_values = NULL;
    copy.density_kind = NULL;
    copy.normalization = NULL;
    copy.basis_scope = NULL;
    copy.representation = NULL;
    copy.index_convention = NULL;
    copy.source_index_convention = NULL;
    copy.source_axis_permutation = NULL;
    copy.metric_convention = NULL;
    copy.label = NULL;

    if (source->n_axes > 0u) {
        if (source->n_axes > SIZE_MAX / sizeof(*species) ||
            source->n_axes > SIZE_MAX / sizeof(*copy.dimensions)) return AIM_ERR_RANGE;
        species = (const char **)calloc(source->n_axes, sizeof(*species));
        basis = (const char **)calloc(source->n_axes, sizeof(*basis));
        spin = (const char **)calloc(source->n_axes, sizeof(*spin));
        copy.dimensions = (const uint64_t *)malloc(source->n_axes * sizeof(*copy.dimensions));
        if (species == NULL || basis == NULL || spin == NULL || copy.dimensions == NULL) {
            free((void *)species);
            free((void *)basis);
            free((void *)spin);
            free((void *)copy.dimensions);
            return AIM_ERR_NOMEM;
        }
        copy.species_by_axis = species;
        copy.basis_by_axis = basis;
        copy.spin_component_by_axis = spin;
        for (i = 0u; i < source->n_axes; ++i) {
            species[i] = aim_rdm_string_copy(source->species_by_axis[i]);
            basis[i] = aim_rdm_string_copy(source->basis_by_axis[i]);
            if (source->spin_component_by_axis[i] != NULL)
                spin[i] = aim_rdm_string_copy(source->spin_component_by_axis[i]);
            if (species[i] == NULL || basis[i] == NULL ||
                (source->spin_component_by_axis[i] != NULL && spin[i] == NULL)) {
                copy.n_axes = source->n_axes;
                aim_rdm_record_clear(&copy);
                return AIM_ERR_NOMEM;
            }
        }
        memcpy((void *)copy.dimensions, source->dimensions,
               source->n_axes * sizeof(*copy.dimensions));
    }

    if (source->value_count > SIZE_MAX / sizeof(double)) {
        copy.n_axes = source->n_axes;
        aim_rdm_record_clear(&copy);
        return AIM_ERR_RANGE;
    }
    copy.real_values = (const double *)malloc(source->value_count * sizeof(double));
    if (copy.real_values == NULL) {
        copy.n_axes = source->n_axes;
        aim_rdm_record_clear(&copy);
        return AIM_ERR_NOMEM;
    }
    memcpy((void *)copy.real_values, source->real_values, source->value_count * sizeof(double));
    if (source->imag_values != NULL) {
        copy.imag_values = (const double *)malloc(source->value_count * sizeof(double));
        if (copy.imag_values == NULL) {
            copy.n_axes = source->n_axes;
            aim_rdm_record_clear(&copy);
            return AIM_ERR_NOMEM;
        }
        memcpy((void *)copy.imag_values, source->imag_values,
               source->value_count * sizeof(double));
    }
    copy.density_kind = aim_rdm_string_copy(source->density_kind);
    copy.normalization = aim_rdm_string_copy(source->normalization);
    copy.basis_scope = aim_rdm_string_copy(source->basis_scope);
    copy.representation = aim_rdm_string_copy(source->representation);
    copy.index_convention = aim_rdm_string_copy(source->index_convention);
    if (source->source_index_convention != NULL)
        copy.source_index_convention = aim_rdm_string_copy(source->source_index_convention);
    if (source->source_axis_permutation != NULL) {
        if (source->n_axes > SIZE_MAX / sizeof(*copy.source_axis_permutation)) {
            copy.n_axes = source->n_axes;
            aim_rdm_record_clear(&copy);
            return AIM_ERR_RANGE;
        }
        copy.source_axis_permutation = (const uint64_t *)malloc(
            source->n_axes * sizeof(*copy.source_axis_permutation));
        if (copy.source_axis_permutation != NULL)
            memcpy((void *)copy.source_axis_permutation, source->source_axis_permutation,
                   source->n_axes * sizeof(*copy.source_axis_permutation));
    }
    copy.metric_convention = aim_rdm_string_copy(source->metric_convention);
    if (source->label != NULL) copy.label = aim_rdm_string_copy(source->label);
    if (copy.density_kind == NULL || copy.normalization == NULL || copy.basis_scope == NULL ||
        copy.representation == NULL || copy.index_convention == NULL ||
        (source->source_index_convention != NULL && copy.source_index_convention == NULL) ||
        (source->source_axis_permutation != NULL && copy.source_axis_permutation == NULL) ||
        copy.metric_convention == NULL || (source->label != NULL && copy.label == NULL)) {
        copy.n_axes = source->n_axes;
        aim_rdm_record_clear(&copy);
        return AIM_ERR_NOMEM;
    }
    *destination = copy;
    return AIM_OK;
}

static int32_t aim_rdm_reserve(void *array, size_t capacity, size_t needed, size_t item_size,
                               void **grown_array, size_t *grown_capacity)
{
    size_t next;
    void *grown;
    if (grown_array == NULL || grown_capacity == NULL) return AIM_ERR_ARG;
    *grown_array = array;
    *grown_capacity = capacity;
    if (needed <= capacity) return AIM_OK;
    if (item_size == 0u || needed > SIZE_MAX / item_size) return AIM_ERR_RANGE;
    next = capacity == 0u ? 4u : capacity;
    while (next < needed) {
        if (next > SIZE_MAX / 2u) {
            next = needed;
            break;
        }
        next *= 2u;
    }
    if (next > SIZE_MAX / item_size) next = needed;
    if (next > SIZE_MAX / item_size) return AIM_ERR_RANGE;
    grown = realloc(array, next * item_size);
    if (grown == NULL) return AIM_ERR_NOMEM;
    *grown_array = grown;
    *grown_capacity = next;
    return AIM_OK;
}

static int aim_rdm_same_axis_tag(const char *left, const char *right)
{
    if (left == NULL || right == NULL) return left == right;
    return strcmp(left, right) == 0;
}

static int aim_rdm_close_complex(double ar, double ai, double br, double bi, double tolerance)
{
    double scale = 1.0;
    double value;
    value = ar < 0.0 ? -ar : ar;
    if (value > scale) scale = value;
    value = ai < 0.0 ? -ai : ai;
    if (value > scale) scale = value;
    value = br < 0.0 ? -br : br;
    if (value > scale) scale = value;
    value = bi < 0.0 ? -bi : bi;
    if (value > scale) scale = value;
    return (ar / scale - br / scale <= tolerance && br / scale - ar / scale <= tolerance &&
            ai / scale - bi / scale <= tolerance && bi / scale - ai / scale <= tolerance);
}

static int32_t aim_rdm_compute_orthonormal_trace(const aim_rdm_record *record,
                                                 double *trace_real, double *trace_imag)
{
    size_t rank = (size_t)record->rank;
    size_t pair_count = 1u;
    size_t *strides = NULL;
    size_t *coordinates = NULL;
    size_t axis;
    size_t term;
    double real_sum = 0.0;
    double imag_sum = 0.0;

    for (axis = 0u; axis < rank; ++axis) {
        uint64_t extent = record->dimensions[axis];
        if (extent > (uint64_t)SIZE_MAX) return AIM_ERR_RANGE;
        if (pair_count > SIZE_MAX / (size_t)extent) return AIM_ERR_RANGE;
        pair_count *= (size_t)extent;
    }
    if (record->n_axes > SIZE_MAX / sizeof(*strides)) return AIM_ERR_RANGE;
    if (record->n_axes > 0u) {
        strides = (size_t *)malloc(record->n_axes * sizeof(*strides));
        coordinates = (size_t *)malloc(record->n_axes * sizeof(*coordinates));
        if (strides == NULL || coordinates == NULL) {
            free(strides);
            free(coordinates);
            return AIM_ERR_NOMEM;
        }
        strides[record->n_axes - 1u] = 1u;
        for (axis = record->n_axes - 1u; axis > 0u; --axis) {
            size_t extent = (size_t)record->dimensions[axis];
            if (strides[axis] > SIZE_MAX / extent) {
                free(strides);
                free(coordinates);
                return AIM_ERR_RANGE;
            }
            strides[axis - 1u] = strides[axis] * extent;
        }
    }
    for (term = 0u; term < pair_count; ++term) {
        size_t remainder = term;
        size_t offset = 0u;
        for (axis = rank; axis > 0u; --axis) {
            size_t bra_axis = axis - 1u;
            size_t extent = (size_t)record->dimensions[bra_axis];
            size_t coordinate = remainder % extent;
            remainder /= extent;
            coordinates[bra_axis] = coordinate;
            coordinates[rank + bra_axis] = coordinate;
        }
        for (axis = 0u; axis < record->n_axes; ++axis)
            offset += coordinates[axis] * strides[axis];
        real_sum += record->real_values[offset];
        if (record->imag_values != NULL) imag_sum += record->imag_values[offset];
        if (!isfinite(real_sum) || !isfinite(imag_sum)) {
            free(strides);
            free(coordinates);
            return AIM_ERR_RANGE;
        }
    }
    free(strides);
    free(coordinates);
    *trace_real = real_sum;
    *trace_imag = imag_sum;
    return AIM_OK;
}

static int32_t aim_rdm_validate_state(const aim_rdm_state *state)
{
    if (state == NULL || state->state_id < 0 ||
        !aim_rdm_string_valid(state->producer, 0) || !aim_rdm_string_valid(state->method, 0) ||
        !aim_rdm_string_valid(state->symmetry, 0) || !aim_rdm_string_valid(state->spin_sector, 0) ||
        !aim_rdm_string_valid(state->label, 0) || !aim_rdm_string_valid(state->ensemble_label, 0) ||
        !aim_rdm_string_valid(state->data_status, 0))
        return AIM_ERR_ARG;
    if ((state->has_native_root != 0 && state->has_native_root != 1) ||
        (state->root_resolved != 0 && state->root_resolved != 1) ||
        (state->has_ensemble_id != 0 && state->has_ensemble_id != 1) ||
        (state->has_energy != 0 && state->has_energy != 1) ||
        (state->has_ensemble_weight != 0 && state->has_ensemble_weight != 1) ||
        (state->has_multiplicity != 0 && state->has_multiplicity != 1) ||
        (state->has_spin_projection != 0 && state->has_spin_projection != 1) ||
        (state->has_ensemble_member != 0 && state->has_ensemble_member != 1) ||
        (state->ensemble_member != 0 && state->ensemble_member != 1) ||
        (state->ensemble_member && !state->has_ensemble_member) ||
        (state->has_ensemble_member && state->ensemble_member && !state->has_ensemble_id) ||
        (state->has_ensemble_id && (!state->has_ensemble_member || !state->ensemble_member)) ||
        (state->has_ensemble_weight && (!state->has_ensemble_member || !state->ensemble_member)) ||
        (state->solved != 0 && state->solved != 1) ||
        (state->converged != 0 && state->converged != 1) ||
        (state->selected != 0 && state->selected != 1) ||
        (state->converged && !state->solved) ||
        (state->has_multiplicity && state->multiplicity < 1) ||
        (state->root_index_base != 0 && state->root_index_base != 1) ||
        (state->root_resolved && !state->has_native_root) ||
        (state->has_native_root && state->native_root < state->root_index_base)) return AIM_ERR_ARG;
    if ((state->has_energy && !isfinite(state->energy)) ||
        (state->has_spin_projection && !isfinite(state->spin_projection)) ||
        (state->has_ensemble_weight &&
         (!isfinite(state->ensemble_weight) || state->ensemble_weight < 0.0))) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int aim_rdm_state_exists(const aim_rdm_archive *archive, int64_t state_id)
{
    size_t i;
    for (i = 0u; i < archive->state_count; ++i)
        if (archive->states[i].state_id == state_id) return 1;
    return 0;
}

static int aim_rdm_basis_root_exists(const aim_rdm_archive *archive, const char *basis_id)
{
    for (size_t i = 0u; i < archive->basis_root_count; ++i)
        if (strcmp(archive->basis_roots[i], basis_id) == 0) return 1;
    return 0;
}

static int aim_rdm_basis_function_count(const aim_rdm_archive *archive,
                                        const char *basis_id, uint64_t *n_functions)
{
    for (size_t i = 0u; i < archive->basis_root_count; ++i) {
        if (strcmp(archive->basis_roots[i], basis_id) == 0) {
            *n_functions = archive->basis_root_functions[i];
            return 1;
        }
    }
    for (size_t i = 0u; i < archive->basis_map_count; ++i) {
        if (strcmp(archive->basis_maps[i].basis_id, basis_id) == 0) {
            *n_functions = archive->basis_maps[i].n_functions;
            return 1;
        }
    }
    return 0;
}

static const aim_rdm_basis_map *aim_rdm_basis_map_find(const aim_rdm_archive *archive, const char *basis_id)
{
    for (size_t i = 0u; i < archive->basis_map_count; ++i)
        if (strcmp(archive->basis_maps[i].basis_id, basis_id) == 0) return &archive->basis_maps[i];
    return NULL;
}

static int aim_rdm_record_matches_coverage(const aim_rdm_record *record, const aim_rdm_coverage *coverage)
{
    if (record->bra_state_id != coverage->state_id || record->ket_state_id != coverage->state_id ||
        record->rank != coverage->rank || strcmp(record->density_kind, coverage->density_kind) != 0 ||
        record->n_axes < (size_t)coverage->rank) return 0;
    for (size_t leg = 0u; leg < coverage->species_count; ++leg) {
        if (strcmp(record->species_by_axis[leg], coverage->species_by_leg[leg]) != 0 ||
            strcmp(record->species_by_axis[(size_t)coverage->rank + leg],
                   coverage->species_by_leg[leg]) != 0) return 0;
    }
    return 1;
}

static int aim_rdm_coverage_status_known(const char *status)
{
    return status != NULL &&
        (strcmp(status, AIM_RDM_COVERAGE_AVAILABLE) == 0 ||
         strcmp(status, AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY) == 0 ||
         strcmp(status, AIM_RDM_COVERAGE_APPROXIMATE) == 0 ||
         strcmp(status, AIM_RDM_COVERAGE_UNAVAILABLE) == 0 ||
         strcmp(status, AIM_RDM_COVERAGE_NOT_EXPORTED) == 0 ||
         strcmp(status, AIM_RDM_COVERAGE_NOT_APPLICABLE) == 0);
}

static int aim_rdm_coverage_status_has_tensor(const char *status)
{
    return strcmp(status, AIM_RDM_COVERAGE_AVAILABLE) == 0 ||
           strcmp(status, AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY) == 0 ||
           strcmp(status, AIM_RDM_COVERAGE_APPROXIMATE) == 0;
}

static int aim_rdm_compare_u64(const void *left, const void *right)
{
    uint64_t a = *(const uint64_t *)left, b = *(const uint64_t *)right;
    return (a > b) - (a < b);
}

static int32_t aim_rdm_coverage_record_consistent(const aim_rdm_coverage *coverage,
                                                  const aim_rdm_record *record)
{
    if (!aim_rdm_record_matches_coverage(record, coverage)) return AIM_OK;
    if (!aim_rdm_coverage_status_has_tensor(coverage->status)) return AIM_ERR_ARG;
    if (strcmp(coverage->status, AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY) == 0 &&
        strcmp(record->basis_scope, "active_space") != 0) return AIM_ERR_ARG;
    if (strcmp(coverage->status, AIM_RDM_COVERAGE_AVAILABLE) == 0 &&
        strcmp(record->basis_scope, "active_space") == 0) return AIM_ERR_ARG;
    return AIM_OK;
}

static int32_t aim_rdm_validate_record(const aim_rdm_archive *archive,
                                       const aim_rdm_record *record,
                                       aim_rdm_record *normalized)
{
    size_t expected_axes;
    size_t expected_values = 1u;
    size_t i;
    int can_compute_trace = 1;
    int32_t status;

    if (record == NULL || normalized == NULL) return AIM_ERR_ARG;
    *normalized = *record;
    if (!aim_rdm_state_exists(archive, record->bra_state_id) ||
        !aim_rdm_state_exists(archive, record->ket_state_id)) return AIM_ERR_ARG;
    for (i = 0u; i < archive->coverage_count; ++i) {
        status = aim_rdm_coverage_record_consistent(&archive->coverages[i], record);
        if (status != AIM_OK) return status;
    }
    if (record->rank > (uint64_t)(SIZE_MAX / 2u)) return AIM_ERR_RANGE;
    expected_axes = (size_t)record->rank * 2u;
    if (record->n_axes != expected_axes) return AIM_ERR_ARG;
    if (record->n_axes > 0u && (record->species_by_axis == NULL ||
        record->basis_by_axis == NULL || record->spin_component_by_axis == NULL ||
        record->dimensions == NULL)) return AIM_ERR_ARG;
    if (record->value_count == 0u || record->real_values == NULL) return AIM_ERR_ARG;
    if (record->value_count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (!aim_rdm_string_valid(record->density_kind, 1) ||
        !aim_rdm_string_valid(record->normalization, 1) ||
        !aim_rdm_string_valid(record->basis_scope, 1) ||
        !aim_rdm_string_valid(record->representation, 1) ||
        !aim_rdm_string_valid(record->index_convention, 1) ||
        !aim_rdm_string_valid(record->metric_convention, 1) ||
        !aim_rdm_string_valid(record->source_index_convention, 0) ||
        !aim_rdm_string_valid(record->label, 0)) return AIM_ERR_ARG;
    if (strcmp(record->index_convention, AIM_RDM_INDEX_CANONICAL_V1) != 0) return AIM_ERR_ARG;
    if (record->n_axes == 0u) {
        if (record->source_axis_permutation != NULL) return AIM_ERR_ARG;
    } else if ((record->source_index_convention == NULL) !=
               (record->source_axis_permutation == NULL)) return AIM_ERR_ARG;
    if ((record->has_trace != 0 && record->has_trace != 1) ||
        (record->has_expected_trace != 0 && record->has_expected_trace != 1) ||
        (record->trace_verified != 0 && record->trace_verified != 1)) return AIM_ERR_ARG;
    if (!isfinite(record->trace_tolerance) || record->trace_tolerance < 0.0) return AIM_ERR_RANGE;
    if (record->has_trace && (!isfinite(record->trace_real) || !isfinite(record->trace_imag)))
        return AIM_ERR_RANGE;
    if (record->has_expected_trace &&
        (!isfinite(record->expected_trace_real) || !isfinite(record->expected_trace_imag)))
        return AIM_ERR_RANGE;
    if (record->trace_verified && !record->has_trace) return AIM_ERR_ARG;

    for (i = 0u; i < record->n_axes; ++i) {
        uint64_t extent = record->dimensions[i];
        uint64_t basis_n_functions = 0u;
        if (!aim_rdm_string_valid(record->species_by_axis[i], 1) ||
            !aim_rdm_string_valid(record->basis_by_axis[i], 1) ||
            !aim_rdm_string_valid(record->spin_component_by_axis[i], 0)) return AIM_ERR_ARG;
        const aim_rdm_basis_map *map = aim_rdm_basis_map_find(archive, record->basis_by_axis[i]);
        if (map == NULL && !aim_rdm_basis_root_exists(archive, record->basis_by_axis[i])) return AIM_ERR_ARG;
        if (!aim_rdm_basis_function_count(archive, record->basis_by_axis[i], &basis_n_functions) ||
            extent != basis_n_functions) return AIM_ERR_ARG;
        if (map != NULL && map->state_id >= 0) {
            int64_t expected_state = i < (size_t)record->rank ? record->bra_state_id : record->ket_state_id;
            if (map->state_id != expected_state) return AIM_ERR_ARG;
        }
        if (extent == 0u) return AIM_ERR_ARG;
        if (extent > (uint64_t)SIZE_MAX) return AIM_ERR_RANGE;
        if (expected_values > SIZE_MAX / (size_t)extent) return AIM_ERR_RANGE;
        expected_values *= (size_t)extent;
    }
    for (i = 0u; i < (size_t)record->rank; ++i) {
        if (!aim_rdm_same_axis_tag(record->species_by_axis[i],
                                   record->species_by_axis[(size_t)record->rank + i]))
            return AIM_ERR_ARG;
    }
    if (record->value_count != expected_values) return AIM_ERR_ARG;
    if (record->source_axis_permutation != NULL) {
        unsigned char *seen;
        if (record->n_axes == 0u) return AIM_ERR_ARG;
        seen = (unsigned char *)calloc(record->n_axes, sizeof(*seen));
        if (seen == NULL) return AIM_ERR_NOMEM;
        for (i = 0u; i < record->n_axes; ++i) {
            uint64_t source_axis = record->source_axis_permutation[i];
            if (source_axis >= (uint64_t)record->n_axes || seen[(size_t)source_axis]) {
                free(seen);
                return AIM_ERR_ARG;
            }
            seen[(size_t)source_axis] = 1u;
        }
        free(seen);
    }
    for (i = 0u; i < record->value_count; ++i) {
        if (!isfinite(record->real_values[i]) ||
            (record->imag_values != NULL && !isfinite(record->imag_values[i]))) return AIM_ERR_RANGE;
    }

    if (record->bra_state_id != record->ket_state_id ||
        strcmp(record->metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0)
        can_compute_trace = 0;
    for (i = 0u; i < (size_t)record->rank && can_compute_trace; ++i) {
        size_t paired = (size_t)record->rank + i;
        if (record->dimensions[i] != record->dimensions[paired] ||
            !aim_rdm_same_axis_tag(record->species_by_axis[i], record->species_by_axis[paired]) ||
            !aim_rdm_same_axis_tag(record->basis_by_axis[i], record->basis_by_axis[paired]) ||
            !aim_rdm_same_axis_tag(record->spin_component_by_axis[i],
                                   record->spin_component_by_axis[paired])) can_compute_trace = 0;
    }
    if (can_compute_trace) {
        double computed_real;
        double computed_imag;
        status = aim_rdm_compute_orthonormal_trace(record, &computed_real, &computed_imag);
        if (status != AIM_OK) return status;
        if (record->has_trace &&
            !aim_rdm_close_complex(record->trace_real, record->trace_imag,
                                   computed_real, computed_imag, record->trace_tolerance))
            return AIM_ERR_RANGE;
        if (record->has_expected_trace &&
            !aim_rdm_close_complex(record->expected_trace_real, record->expected_trace_imag,
                                   computed_real, computed_imag, record->trace_tolerance))
            return AIM_ERR_RANGE;
        normalized->has_trace = 1;
        normalized->trace_real = computed_real;
        normalized->trace_imag = computed_imag;
        normalized->trace_verified = 1;
    } else {
        if (!record->has_trace || !record->trace_verified) return AIM_ERR_ARG;
        if (record->has_expected_trace &&
            !aim_rdm_close_complex(record->trace_real, record->trace_imag,
                                   record->expected_trace_real, record->expected_trace_imag,
                                   record->trace_tolerance)) return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

int32_t aim_rdm_archive_create(aim_rdm_archive **out)
{
    aim_rdm_archive *archive;
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    archive = (aim_rdm_archive *)calloc(1u, sizeof(*archive));
    if (archive == NULL) return AIM_ERR_NOMEM;
    *out = archive;
    return AIM_OK;
}

void aim_rdm_archive_destroy(aim_rdm_archive *archive)
{
    size_t i;
    if (archive == NULL) return;
    for (i = 0u; i < archive->state_count; ++i) aim_rdm_state_clear(&archive->states[i]);
    for (i = 0u; i < archive->record_count; ++i) aim_rdm_record_clear(&archive->records[i]);
    for (i = 0u; i < archive->wfx_link_count; ++i) aim_rdm_wfx_link_clear(&archive->wfx_links[i]);
    for (i = 0u; i < archive->coverage_count; ++i) aim_rdm_coverage_clear(&archive->coverages[i]);
    for (i = 0u; i < archive->basis_root_count; ++i) free(archive->basis_roots[i]);
    for (i = 0u; i < archive->basis_map_count; ++i) aim_rdm_basis_map_clear(&archive->basis_maps[i]);
    free(archive->states);
    free(archive->records);
    free(archive->wfx_links);
    free(archive->coverages);
    free(archive->basis_roots);
    free(archive->basis_root_functions);
    free(archive->basis_maps);
    free(archive->wfx_orbital_basis_id);
    free(archive);
}

int32_t aim_rdm_archive_add_state(aim_rdm_archive *archive, const aim_rdm_state *state)
{
    aim_rdm_state copy;
    void *grown_states;
    size_t grown_capacity;
    size_t i;
    int32_t status;
    if (archive == NULL) return AIM_ERR_ARG;
    status = aim_rdm_validate_state(state);
    if (status != AIM_OK) return status;
    for (i = 0u; i < archive->state_count; ++i) {
        if (archive->states[i].state_id == state->state_id) return AIM_ERR_ARG;
        if (state->selected && archive->states[i].selected) return AIM_ERR_ARG;
    }
    if (archive->state_count == SIZE_MAX) return AIM_ERR_RANGE;
    memset(&copy, 0, sizeof(copy));
    status = aim_rdm_state_clone(state, &copy);
    if (status != AIM_OK) return status;
    status = aim_rdm_reserve(archive->states, archive->state_capacity,
                             archive->state_count + 1u, sizeof(*archive->states),
                             &grown_states, &grown_capacity);
    if (status != AIM_OK) {
        aim_rdm_state_clear(&copy);
        return status;
    }
    archive->states = (aim_rdm_state *)grown_states;
    archive->state_capacity = grown_capacity;
    archive->states[archive->state_count++] = copy;
    return AIM_OK;
}

int32_t aim_rdm_archive_add_record(aim_rdm_archive *archive, const aim_rdm_record *record)
{
    aim_rdm_record normalized;
    aim_rdm_record copy;
    void *grown_records;
    size_t grown_capacity;
    size_t i;
    int32_t status;
    if (archive == NULL || record == NULL || record->record_id < 0) return AIM_ERR_ARG;
    for (i = 0u; i < archive->record_count; ++i)
        if (archive->records[i].record_id == record->record_id) return AIM_ERR_ARG;
    if (archive->record_count == SIZE_MAX) return AIM_ERR_RANGE;
    memset(&normalized, 0, sizeof(normalized));
    status = aim_rdm_validate_record(archive, record, &normalized);
    if (status != AIM_OK) return status;
    memset(&copy, 0, sizeof(copy));
    status = aim_rdm_record_clone(&normalized, &copy);
    if (status != AIM_OK) return status;
    status = aim_rdm_reserve(archive->records, archive->record_capacity,
                             archive->record_count + 1u, sizeof(*archive->records),
                             &grown_records, &grown_capacity);
    if (status != AIM_OK) {
        aim_rdm_record_clear(&copy);
        return status;
    }
    archive->records = (aim_rdm_record *)grown_records;
    archive->record_capacity = grown_capacity;
    archive->records[archive->record_count++] = copy;
    return AIM_OK;
}

static const aim_rdm_record *aim_rdm_find_record(const aim_rdm_archive *archive, int64_t record_id)
{
    for (size_t i = 0u; i < archive->record_count; ++i)
        if (archive->records[i].record_id == record_id) return &archive->records[i];
    return NULL;
}

int32_t aim_rdm_archive_select_state(aim_rdm_archive *archive, int64_t state_id)
{
    if (!archive || state_id < 0) return AIM_ERR_ARG;
    int found = 0;
    for (size_t i = 0u; i < archive->state_count; ++i) {
        if (archive->states[i].state_id == state_id) found = 1;
    }
    if (!found) return AIM_ERR_UNSUPPORTED;
    for (size_t i = 0u; i < archive->state_count; ++i)
        archive->states[i].selected = archive->states[i].state_id == state_id;
    size_t kept = 0u;
    for (size_t i = 0u; i < archive->wfx_link_count; ++i) {
        aim_rdm_wfx_link *link = &archive->wfx_links[i];
        if (strcmp(link->storage, "PRIMARY_ORBITALS") == 0 && link->state_id != state_id) {
            aim_rdm_wfx_link_clear(link);
            continue;
        }
        if (kept != i) {
            archive->wfx_links[kept] = *link;
            memset(link, 0, sizeof(*link));
        }
        ++kept;
    }
    archive->wfx_link_count = kept;
    return AIM_OK;
}

int32_t aim_rdm_archive_add_basis_root(aim_rdm_archive *archive, const aim_rdm_basis_root *root)
{
    char *copy;
    void *grown;
    size_t capacity;
    int32_t status;
    if (!archive || !root || !aim_rdm_string_valid(root->basis_id, 1) || root->n_functions == 0u ||
        root->n_functions > (uint64_t)SIZE_MAX) return AIM_ERR_ARG;
    for (size_t i = 0u; i < archive->basis_root_count; ++i)
        if (strcmp(archive->basis_roots[i], root->basis_id) == 0) return AIM_ERR_ARG;
    if (aim_rdm_basis_map_find(archive, root->basis_id) != NULL) return AIM_ERR_ARG;
    copy = aim_rdm_string_copy(root->basis_id);
    if (copy == NULL) return AIM_ERR_NOMEM;
    if (archive->basis_root_count == SIZE_MAX) { free(copy); return AIM_ERR_RANGE; }
    capacity = archive->basis_root_capacity;
    grown = archive->basis_roots;
    status = aim_rdm_reserve(archive->basis_roots, archive->basis_root_capacity,
                             archive->basis_root_count + 1u, sizeof(*archive->basis_roots), &grown, &capacity);
    if (status != AIM_OK) { free(copy); return status; }
    archive->basis_roots = (char **)grown;
    archive->basis_root_capacity = capacity;
    void *grown_functions = archive->basis_root_functions;
    size_t function_capacity = archive->basis_root_function_capacity;
    status = aim_rdm_reserve(archive->basis_root_functions, archive->basis_root_function_capacity,
                             archive->basis_root_count + 1u, sizeof(*archive->basis_root_functions),
                             &grown_functions, &function_capacity);
    if (status != AIM_OK) { free(copy); return status; }
    archive->basis_root_functions = (uint64_t *)grown_functions;
    archive->basis_root_function_capacity = function_capacity;
    archive->basis_roots[archive->basis_root_count] = copy;
    archive->basis_root_functions[archive->basis_root_count] = root->n_functions;
    ++archive->basis_root_count;
    return AIM_OK;
}

int32_t aim_rdm_archive_add_basis_map(aim_rdm_archive *archive, const aim_rdm_basis_map *map)
{
    aim_rdm_basis_map copy;
    const aim_rdm_basis_map *parent_map;
    void *grown;
    size_t capacity, n_values;
    int32_t status;
    if (!archive || !map || !aim_rdm_string_valid(map->basis_id, 1) ||
        !aim_rdm_string_valid(map->parent_basis_id, 1) || map->state_id < -1 ||
        map->n_parent_functions == 0u || map->n_functions == 0u ||
        map->n_parent_functions > (uint64_t)SIZE_MAX || map->n_functions > (uint64_t)SIZE_MAX ||
        !map->coefficients_real) return AIM_ERR_ARG;
    if (map->state_id >= 0 && !aim_rdm_state_exists(archive, map->state_id)) return AIM_ERR_ARG;
    if (aim_rdm_basis_root_exists(archive, map->basis_id) || aim_rdm_basis_map_find(archive, map->basis_id))
        return AIM_ERR_ARG;
    parent_map = aim_rdm_basis_map_find(archive, map->parent_basis_id);
    if (parent_map == NULL && !aim_rdm_basis_root_exists(archive, map->parent_basis_id)) return AIM_ERR_ARG;
    if (parent_map && (parent_map->n_functions != map->n_parent_functions ||
        (parent_map->state_id >= 0 && parent_map->state_id != map->state_id))) return AIM_ERR_ARG;
    if (parent_map == NULL) {
        for (size_t i = 0u; i < archive->basis_root_count; ++i) {
            if (strcmp(archive->basis_roots[i], map->parent_basis_id) == 0 &&
                archive->basis_root_functions[i] != map->n_parent_functions) return AIM_ERR_ARG;
        }
    }
    if (map->n_parent_functions > (uint64_t)(SIZE_MAX / (size_t)map->n_functions)) return AIM_ERR_RANGE;
    n_values = (size_t)map->n_parent_functions * (size_t)map->n_functions;
    if (n_values > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    for (size_t i = 0u; i < n_values; ++i) {
        if (!isfinite(map->coefficients_real[i]) ||
            (map->coefficients_imag && !isfinite(map->coefficients_imag[i]))) return AIM_ERR_RANGE;
    }
    if (map->active_to_parent) {
        if (map->n_functions > map->n_parent_functions ||
            map->n_functions > (uint64_t)(SIZE_MAX / sizeof(uint64_t))) return AIM_ERR_ARG;
        uint64_t *sorted = (uint64_t *)malloc((size_t)map->n_functions * sizeof(uint64_t));
        if (!sorted) return AIM_ERR_NOMEM;
        for (size_t i = 0u; i < (size_t)map->n_functions; ++i) {
            if (map->active_to_parent[i] >= map->n_parent_functions) { free(sorted); return AIM_ERR_ARG; }
            sorted[i] = map->active_to_parent[i];
        }
        qsort(sorted, (size_t)map->n_functions, sizeof(uint64_t), aim_rdm_compare_u64);
        for (size_t i = 1u; i < (size_t)map->n_functions; ++i) {
            if (sorted[i] == sorted[i - 1u]) { free(sorted); return AIM_ERR_ARG; }
        }
        free(sorted);
    }
    memset(&copy, 0, sizeof(copy));
    status = aim_rdm_basis_map_clone(map, &copy);
    if (status != AIM_OK) return status;
    if (archive->basis_map_count == SIZE_MAX) { aim_rdm_basis_map_clear(&copy); return AIM_ERR_RANGE; }
    capacity = archive->basis_map_capacity;
    grown = archive->basis_maps;
    status = aim_rdm_reserve(archive->basis_maps, archive->basis_map_capacity,
                             archive->basis_map_count + 1u, sizeof(*archive->basis_maps), &grown, &capacity);
    if (status != AIM_OK) { aim_rdm_basis_map_clear(&copy); return status; }
    archive->basis_maps = (aim_rdm_basis_map *)grown;
    archive->basis_map_capacity = capacity;
    archive->basis_maps[archive->basis_map_count++] = copy;
    return AIM_OK;
}

int32_t aim_rdm_archive_set_wfx_orbital_basis_id(aim_rdm_archive *archive, const char *basis_id)
{
    if (archive == NULL) return AIM_ERR_ARG;
    if (basis_id == NULL) {
        free(archive->wfx_orbital_basis_id);
        archive->wfx_orbital_basis_id = NULL;
        return AIM_OK;
    }
    if (!aim_rdm_string_valid(basis_id, 1)) return AIM_ERR_ARG;
    int found = aim_rdm_basis_map_find(archive, basis_id) != NULL;
    if (!found) return AIM_ERR_ARG;
    char *copy = aim_rdm_string_copy(basis_id);
    if (copy == NULL) return AIM_ERR_NOMEM;
    free(archive->wfx_orbital_basis_id);
    archive->wfx_orbital_basis_id = copy;
    return AIM_OK;
}

int32_t aim_rdm_archive_get_wfx_orbital_basis_id(const aim_rdm_archive *archive, const char **basis_id_out)
{
    if (archive == NULL || basis_id_out == NULL) return AIM_ERR_ARG;
    *basis_id_out = archive->wfx_orbital_basis_id;
    return archive->wfx_orbital_basis_id ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

int32_t aim_rdm_archive_add_wfx_link(aim_rdm_archive *archive, const aim_rdm_wfx_link *link)
{
    aim_rdm_wfx_link copy;
    const aim_rdm_record *record = NULL;
    void *grown;
    size_t capacity;
    int32_t status;
    if (!archive || !link || link->state_id < 0 || link->record_id < -1 || link->rank == 0u ||
        link->rank > (uint64_t)(SIZE_MAX / 2u) || link->wfx_ordinal < 1 ||
        !aim_rdm_string_valid(link->density_kind, 1) || !aim_rdm_string_valid(link->storage, 1)) return AIM_ERR_ARG;
    if (!aim_rdm_state_exists(archive, link->state_id)) return AIM_ERR_ARG;
    if (link->record_id >= 0) {
        record = aim_rdm_find_record(archive, link->record_id);
        if (!record || record->rank != link->rank || strcmp(record->density_kind, link->density_kind) != 0 ||
            (record->bra_state_id != link->state_id && record->ket_state_id != link->state_id)) return AIM_ERR_ARG;
    }
    if (strcmp(link->storage, "RDM_BLOCK") == 0) {
        if (link->record_id < 0 || !record) return AIM_ERR_ARG;
    } else if (strcmp(link->storage, "PRIMARY_ORBITALS") == 0) {
        int selected = 0;
        for (size_t i = 0u; i < archive->state_count; ++i)
            if (archive->states[i].state_id == link->state_id) selected = archive->states[i].selected;
        if (link->record_id != -1 || link->rank != 1u || link->wfx_ordinal != 1 ||
            strcmp(link->density_kind, "PRIMARY_ORBITALS") != 0 || !selected) return AIM_ERR_ARG;
    } else if (strcmp(link->storage, "METADATA_ONLY") == 0) {
        if (link->record_id != -1) return AIM_ERR_ARG;
    } else {
        return AIM_ERR_ARG;
    }
    for (size_t i = 0u; i < archive->wfx_link_count; ++i) {
        const aim_rdm_wfx_link *existing = &archive->wfx_links[i];
        if (existing->state_id == link->state_id && existing->rank == link->rank &&
            existing->wfx_ordinal == link->wfx_ordinal &&
            strcmp(existing->density_kind, link->density_kind) == 0 &&
            strcmp(existing->storage, link->storage) == 0) return AIM_ERR_ARG;
    }
    memset(&copy, 0, sizeof(copy));
    status = aim_rdm_wfx_link_clone(link, &copy);
    if (status != AIM_OK) return status;
    capacity = archive->wfx_link_capacity;
    grown = archive->wfx_links;
    if (archive->wfx_link_count == SIZE_MAX) {
        aim_rdm_wfx_link_clear(&copy);
        return AIM_ERR_RANGE;
    }
    status = aim_rdm_reserve(archive->wfx_links, archive->wfx_link_capacity,
                             archive->wfx_link_count + 1u, sizeof(*archive->wfx_links), &grown, &capacity);
    if (status != AIM_OK) {
        aim_rdm_wfx_link_clear(&copy);
        return status;
    }
    archive->wfx_links = (aim_rdm_wfx_link *)grown;
    archive->wfx_link_capacity = capacity;
    archive->wfx_links[archive->wfx_link_count++] = copy;
    return AIM_OK;
}

int32_t aim_rdm_archive_add_coverage(aim_rdm_archive *archive, const aim_rdm_coverage *coverage)
{
    aim_rdm_coverage copy;
    void *grown;
    size_t capacity, matching_records = 0u;
    int32_t status;
    if (!archive || !coverage || coverage->state_id < 0 || coverage->rank == 0u ||
        coverage->rank > (uint64_t)SIZE_MAX || coverage->species_count != (size_t)coverage->rank ||
        coverage->species_count > SIZE_MAX / sizeof(const char *) || !coverage->species_by_leg ||
        !aim_rdm_string_valid(coverage->density_kind, 1) || !aim_rdm_coverage_status_known(coverage->status) ||
        !aim_rdm_string_valid(coverage->reason, 0)) return AIM_ERR_ARG;
    if (!aim_rdm_state_exists(archive, coverage->state_id)) return AIM_ERR_ARG;
    for (size_t leg = 0u; leg < coverage->species_count; ++leg)
        if (!aim_rdm_string_valid(coverage->species_by_leg[leg], 1)) return AIM_ERR_ARG;
    for (size_t i = 0u; i < archive->coverage_count; ++i) {
        const aim_rdm_coverage *existing = &archive->coverages[i];
        int same = existing->state_id == coverage->state_id && existing->rank == coverage->rank &&
                   existing->species_count == coverage->species_count &&
                   strcmp(existing->density_kind, coverage->density_kind) == 0;
        for (size_t leg = 0u; same && leg < coverage->species_count; ++leg)
            same = strcmp(existing->species_by_leg[leg], coverage->species_by_leg[leg]) == 0;
        if (same) return AIM_ERR_ARG;
    }
    for (size_t i = 0u; i < archive->record_count; ++i) {
        const aim_rdm_record *record = &archive->records[i];
        if (!aim_rdm_record_matches_coverage(record, coverage)) continue;
        ++matching_records;
        status = aim_rdm_coverage_record_consistent(coverage, record);
        if (status != AIM_OK) return status;
    }
    if (aim_rdm_coverage_status_has_tensor(coverage->status) != (matching_records > 0u)) return AIM_ERR_ARG;
    memset(&copy, 0, sizeof(copy));
    status = aim_rdm_coverage_clone(coverage, &copy);
    if (status != AIM_OK) return status;
    capacity = archive->coverage_capacity;
    grown = archive->coverages;
    if (archive->coverage_count == SIZE_MAX) {
        aim_rdm_coverage_clear(&copy);
        return AIM_ERR_RANGE;
    }
    status = aim_rdm_reserve(archive->coverages, archive->coverage_capacity,
                             archive->coverage_count + 1u, sizeof(*archive->coverages), &grown, &capacity);
    if (status != AIM_OK) {
        aim_rdm_coverage_clear(&copy);
        return status;
    }
    archive->coverages = (aim_rdm_coverage *)grown;
    archive->coverage_capacity = capacity;
    archive->coverages[archive->coverage_count++] = copy;
    return AIM_OK;
}

size_t aim_rdm_archive_state_count(const aim_rdm_archive *archive)
{
    return archive == NULL ? 0u : archive->state_count;
}

size_t aim_rdm_archive_record_count(const aim_rdm_archive *archive)
{
    return archive == NULL ? 0u : archive->record_count;
}

size_t aim_rdm_archive_wfx_link_count(const aim_rdm_archive *archive)
{
    return archive == NULL ? 0u : archive->wfx_link_count;
}

size_t aim_rdm_archive_basis_root_count(const aim_rdm_archive *archive)
{
    return archive == NULL ? 0u : archive->basis_root_count;
}

size_t aim_rdm_archive_basis_map_count(const aim_rdm_archive *archive)
{
    return archive == NULL ? 0u : archive->basis_map_count;
}

size_t aim_rdm_archive_coverage_count(const aim_rdm_archive *archive)
{
    return archive == NULL ? 0u : archive->coverage_count;
}

int32_t aim_rdm_archive_state_info(const aim_rdm_archive *archive, size_t index, aim_rdm_state *out)
{
    if (archive == NULL || out == NULL) return AIM_ERR_ARG;
    if (index >= archive->state_count) return AIM_ERR_RANGE;
    *out = archive->states[index];
    return AIM_OK;
}

int32_t aim_rdm_archive_record_info(const aim_rdm_archive *archive, size_t index, aim_rdm_record *out)
{
    if (archive == NULL || out == NULL) return AIM_ERR_ARG;
    if (index >= archive->record_count) return AIM_ERR_RANGE;
    *out = archive->records[index];
    return AIM_OK;
}

int32_t aim_rdm_archive_wfx_link_info(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link *out)
{
    if (archive == NULL || out == NULL) return AIM_ERR_ARG;
    if (index >= archive->wfx_link_count) return AIM_ERR_RANGE;
    *out = archive->wfx_links[index];
    return AIM_OK;
}

int32_t aim_rdm_archive_basis_root_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_root *out)
{
    if (archive == NULL || out == NULL) return AIM_ERR_ARG;
    if (index >= archive->basis_root_count) return AIM_ERR_RANGE;
    out->basis_id = archive->basis_roots[index];
    out->n_functions = archive->basis_root_functions[index];
    return AIM_OK;
}

int32_t aim_rdm_archive_basis_map_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map *out)
{
    if (archive == NULL || out == NULL) return AIM_ERR_ARG;
    if (index >= archive->basis_map_count) return AIM_ERR_RANGE;
    *out = archive->basis_maps[index];
    return AIM_OK;
}

int32_t aim_rdm_archive_coverage_info(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage *out)
{
    if (archive == NULL || out == NULL) return AIM_ERR_ARG;
    if (index >= archive->coverage_count) return AIM_ERR_RANGE;
    *out = archive->coverages[index];
    return AIM_OK;
}

int32_t aim_rdm_archive_state_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_state **out)
{
    aim_rdm_state *copy;
    int32_t status;
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    if (archive == NULL) return AIM_ERR_ARG;
    if (index >= archive->state_count) return AIM_ERR_RANGE;
    copy = (aim_rdm_state *)malloc(sizeof(*copy));
    if (copy == NULL) return AIM_ERR_NOMEM;
    status = aim_rdm_state_clone(&archive->states[index], copy);
    if (status != AIM_OK) {
        free(copy);
        return status;
    }
    *out = copy;
    return AIM_OK;
}

int32_t aim_rdm_archive_record_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_record **out)
{
    aim_rdm_record *copy;
    int32_t status;
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    if (archive == NULL) return AIM_ERR_ARG;
    if (index >= archive->record_count) return AIM_ERR_RANGE;
    copy = (aim_rdm_record *)malloc(sizeof(*copy));
    if (copy == NULL) return AIM_ERR_NOMEM;
    status = aim_rdm_record_clone(&archive->records[index], copy);
    if (status != AIM_OK) {
        free(copy);
        return status;
    }
    *out = copy;
    return AIM_OK;
}

void aim_rdm_state_copy_destroy(aim_rdm_state *copy)
{
    if (copy == NULL) return;
    aim_rdm_state_clear(copy);
    free(copy);
}

void aim_rdm_record_copy_destroy(aim_rdm_record *copy)
{
    if (copy == NULL) return;
    aim_rdm_record_clear(copy);
    free(copy);
}

int32_t aim_rdm_archive_wfx_link_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link **out)
{
    aim_rdm_wfx_link *copy;
    int32_t status;
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    if (archive == NULL) return AIM_ERR_ARG;
    if (index >= archive->wfx_link_count) return AIM_ERR_RANGE;
    copy = (aim_rdm_wfx_link *)malloc(sizeof(*copy));
    if (copy == NULL) return AIM_ERR_NOMEM;
    status = aim_rdm_wfx_link_clone(&archive->wfx_links[index], copy);
    if (status != AIM_OK) { free(copy); return status; }
    *out = copy;
    return AIM_OK;
}

int32_t aim_rdm_archive_coverage_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage **out)
{
    aim_rdm_coverage *copy;
    int32_t status;
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    if (archive == NULL) return AIM_ERR_ARG;
    if (index >= archive->coverage_count) return AIM_ERR_RANGE;
    copy = (aim_rdm_coverage *)malloc(sizeof(*copy));
    if (copy == NULL) return AIM_ERR_NOMEM;
    status = aim_rdm_coverage_clone(&archive->coverages[index], copy);
    if (status != AIM_OK) { free(copy); return status; }
    *out = copy;
    return AIM_OK;
}

int32_t aim_rdm_archive_basis_map_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map **out)
{
    aim_rdm_basis_map *copy;
    int32_t status;
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    if (archive == NULL) return AIM_ERR_ARG;
    if (index >= archive->basis_map_count) return AIM_ERR_RANGE;
    copy = (aim_rdm_basis_map *)malloc(sizeof(*copy));
    if (copy == NULL) return AIM_ERR_NOMEM;
    status = aim_rdm_basis_map_clone(&archive->basis_maps[index], copy);
    if (status != AIM_OK) { free(copy); return status; }
    *out = copy;
    return AIM_OK;
}

void aim_rdm_wfx_link_copy_destroy(aim_rdm_wfx_link *copy)
{
    if (copy == NULL) return;
    aim_rdm_wfx_link_clear(copy);
    free(copy);
}

void aim_rdm_coverage_copy_destroy(aim_rdm_coverage *copy)
{
    if (copy == NULL) return;
    aim_rdm_coverage_clear(copy);
    free(copy);
}

void aim_rdm_basis_map_copy_destroy(aim_rdm_basis_map *copy)
{
    if (copy == NULL) return;
    aim_rdm_basis_map_clear(copy);
    free(copy);
}

int32_t aim_rdm_archive_clone(const aim_rdm_archive *archive, aim_rdm_archive **out)
{
    aim_rdm_archive *copy = NULL;
    int32_t status;
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    if (archive == NULL) return AIM_ERR_ARG;
    status = aim_rdm_archive_create(&copy);
    for (size_t i = 0u; status == AIM_OK && i < archive->state_count; ++i)
        status = aim_rdm_archive_add_state(copy, &archive->states[i]);
    for (size_t i = 0u; status == AIM_OK && i < archive->basis_root_count; ++i) {
        aim_rdm_basis_root root = {archive->basis_roots[i], archive->basis_root_functions[i]};
        status = aim_rdm_archive_add_basis_root(copy, &root);
    }
    for (size_t i = 0u; status == AIM_OK && i < archive->basis_map_count; ++i)
        status = aim_rdm_archive_add_basis_map(copy, &archive->basis_maps[i]);
    if (status == AIM_OK && archive->wfx_orbital_basis_id)
        status = aim_rdm_archive_set_wfx_orbital_basis_id(copy, archive->wfx_orbital_basis_id);
    for (size_t i = 0u; status == AIM_OK && i < archive->record_count; ++i)
        status = aim_rdm_archive_add_record(copy, &archive->records[i]);
    for (size_t i = 0u; status == AIM_OK && i < archive->wfx_link_count; ++i)
        status = aim_rdm_archive_add_wfx_link(copy, &archive->wfx_links[i]);
    for (size_t i = 0u; status == AIM_OK && i < archive->coverage_count; ++i)
        status = aim_rdm_archive_add_coverage(copy, &archive->coverages[i]);
    if (status != AIM_OK) {
        aim_rdm_archive_destroy(copy);
        return status;
    }
    *out = copy;
    return AIM_OK;
}
