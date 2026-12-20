/*
 * aim_local_sym_domain.c -- bounded spatial domains closed under a certified finite point group
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <stdint.h>

typedef struct aim_local_sym_domain_key {
    int32_t site;
    int32_t space;
} aim_local_sym_domain_key;

typedef struct aim_local_sym_site_pair {
    int32_t a;
    int32_t b;
    double distance2;
} aim_local_sym_site_pair;

typedef struct aim_local_sym_edge {
    size_t a;
    size_t b;
} aim_local_sym_edge;

typedef struct aim_local_sym_cell {
    int64_t x;
    int64_t y;
    int64_t z;
    size_t head;
    size_t tail;
    uint8_t used;
} aim_local_sym_cell;

typedef struct aim_local_sym_order_item {
    size_t domain;
    double xyz[3];
} aim_local_sym_order_item;

struct aim_local_sym_domain_plan {
    size_t n_sites;
    size_t n_orbitals;
    size_t n_domains;
    size_t n_edges;
    size_t n_operations;
    int32_t *orbital_domain;
    int32_t *domain_image;
    int32_t *domain_orbit;
    size_t *domain_order;
    size_t *edge_domain_a;
    size_t *edge_domain_b;
    double *domain_support_radius;
    double *domain_coefficient_tail;
    int64_t *domain_site_ptr;
    int64_t *domain_site;
    int64_t *domain_ao_ptr;
    int64_t *domain_ao;
    int32_t *orbital_basin_hint;
};

static int aim_local_sym_key_compare(const void *left_ptr, const void *right_ptr)
{
    const aim_local_sym_domain_key *left = (const aim_local_sym_domain_key *)left_ptr;
    const aim_local_sym_domain_key *right = (const aim_local_sym_domain_key *)right_ptr;
    if (left->site != right->site) return (left->site > right->site) - (left->site < right->site);
    return (left->space > right->space) - (left->space < right->space);
}

static int aim_local_sym_site_pair_compare(const void *left_ptr, const void *right_ptr)
{
    const aim_local_sym_site_pair *left = (const aim_local_sym_site_pair *)left_ptr;
    const aim_local_sym_site_pair *right = (const aim_local_sym_site_pair *)right_ptr;
    if (left->a != right->a) return (left->a > right->a) - (left->a < right->a);
    return (left->b > right->b) - (left->b < right->b);
}

static int aim_local_sym_edge_compare(const void *left_ptr, const void *right_ptr)
{
    const aim_local_sym_edge *left = (const aim_local_sym_edge *)left_ptr;
    const aim_local_sym_edge *right = (const aim_local_sym_edge *)right_ptr;
    if (left->a != right->a) return (left->a > right->a) - (left->a < right->a);
    return (left->b > right->b) - (left->b < right->b);
}

static int aim_local_sym_i32_compare(const void *left_ptr, const void *right_ptr)
{
    int32_t left = *(const int32_t *)left_ptr;
    int32_t right = *(const int32_t *)right_ptr;
    return (left > right) - (left < right);
}

static int aim_local_sym_i64_compare(const void *left_ptr, const void *right_ptr)
{
    int64_t left = *(const int64_t *)left_ptr;
    int64_t right = *(const int64_t *)right_ptr;
    return (left > right) - (left < right);
}

static int aim_local_sym_order_compare(const void *left_ptr, const void *right_ptr)
{
    const aim_local_sym_order_item *left = (const aim_local_sym_order_item *)left_ptr;
    const aim_local_sym_order_item *right = (const aim_local_sym_order_item *)right_ptr;
    for (int axis = 0; axis < 3; ++axis) {
        if (left->xyz[axis] < right->xyz[axis]) return -1;
        if (left->xyz[axis] > right->xyz[axis]) return 1;
    }
    return (left->domain > right->domain) - (left->domain < right->domain);
}

static int aim_local_sym_i64_contains(const int64_t *values, int64_t begin, int64_t end, int64_t value)
{
    int64_t low = begin, high = end;
    while (low < high) {
        int64_t mid = low + (high - low) / 2;
        if (values[mid] < value) low = mid + 1;
        else high = mid;
    }
    return low < end && values[low] == value;
}

static int aim_local_sym_size_mul(size_t a, size_t b, size_t *out)
{
    if (!out || (b != 0u && a > SIZE_MAX / b)) return 0;
    *out = a * b;
    return 1;
}

static int aim_local_sym_size_add(size_t a, size_t b, size_t *out)
{
    if (!out || a > SIZE_MAX - b) return 0;
    *out = a + b;
    return 1;
}

static double aim_local_sym_radius_with_slack(double radius, double tolerance)
{
    return radius + 2.0 * sqrt(3.0) * tolerance;
}

static int32_t aim_local_sym_find(int32_t *parent, int32_t value)
{
    int32_t root = value;
    while (parent[root] != root) root = parent[root];
    while (parent[value] != value) {
        int32_t next = parent[value];
        parent[value] = root;
        value = next;
    }
    return root;
}

static void aim_local_sym_union(int32_t *parent, int32_t left, int32_t right)
{
    int32_t a = aim_local_sym_find(parent, left);
    int32_t b = aim_local_sym_find(parent, right);
    if (a == b) return;
    if (a < b) parent[b] = a;
    else parent[a] = b;
}

static int32_t aim_local_sym_key_find(const aim_local_sym_domain_key *keys, size_t n_keys, int32_t site, int32_t space)
{
    size_t low = 0u, high = n_keys;
    while (low < high) {
        size_t mid = low + (high - low) / 2u;
        if (keys[mid].site < site || (keys[mid].site == site && keys[mid].space < space)) low = mid + 1u;
        else high = mid;
    }
    if (low < n_keys && keys[low].site == site && keys[low].space == space) return (int32_t)low;
    return -1;
}

static int aim_local_sym_coefficients_valid(const aim_local_sym_domain_input *input)
{
    if (!input || input->coefficient_nnz < 0 || !input->coefficient_row_ptr ||
        (input->coefficient_nnz > 0 && (!input->coefficient_col || !input->coefficient_real))) return 0;
    if (input->coefficient_row_ptr[0] != 0 || input->coefficient_row_ptr[input->n_ao] != input->coefficient_nnz) return 0;
    for (int32_t ao = 0; ao < input->n_ao; ++ao) {
        int64_t begin = input->coefficient_row_ptr[ao];
        int64_t end = input->coefficient_row_ptr[ao + 1];
        if (begin < 0 || end < begin || end > input->coefficient_nnz) return 0;
        int64_t previous = -1;
        for (int64_t k = begin; k < end; ++k) {
            if (input->coefficient_col[k] < 0 || input->coefficient_col[k] >= input->n_orbitals ||
                input->coefficient_col[k] <= previous || !isfinite(input->coefficient_real[k]) ||
                (input->coefficient_imag && !isfinite(input->coefficient_imag[k]))) return 0;
            previous = input->coefficient_col[k];
        }
    }
    return 1;
}

static uint64_t aim_local_sym_hash_cell(int64_t x, int64_t y, int64_t z)
{
    uint64_t h = UINT64_C(1469598103934665603);
    h = (h ^ (uint64_t)x) * UINT64_C(1099511628211);
    h = (h ^ (uint64_t)y) * UINT64_C(1099511628211);
    h = (h ^ (uint64_t)z) * UINT64_C(1099511628211);
    h ^= h >> 30;
    h *= UINT64_C(0xbf58476d1ce4e5b9);
    h ^= h >> 27;
    h *= UINT64_C(0x94d049bb133111eb);
    return h ^ (h >> 31);
}

static size_t aim_local_sym_cell_find(
    const aim_local_sym_cell *cells, size_t capacity, int64_t x, int64_t y, int64_t z)
{
    size_t slot = (size_t)aim_local_sym_hash_cell(x, y, z) & (capacity - 1u);
    for (size_t probes = 0u; probes < capacity; ++probes) {
        if (!cells[slot].used) return SIZE_MAX;
        if (cells[slot].x == x && cells[slot].y == y && cells[slot].z == z) return slot;
        slot = (slot + 1u) & (capacity - 1u);
    }
    return SIZE_MAX;
}

static int32_t aim_local_sym_site_pairs_build(
    const aim_local_sym_domain_input *input,
    const aim_local_sym_domain_options *options,
    aim_local_sym_site_pair **pairs_out,
    size_t *n_pairs_out)
{
    *pairs_out = NULL;
    *n_pairs_out = 0u;
    double radius = aim_local_sym_radius_with_slack(options->maximum_support_radius, options->operation_tolerance);
    double neighbor_radius = aim_local_sym_radius_with_slack(options->neighbor_radius, options->operation_tolerance);
    double basin_radius = aim_local_sym_radius_with_slack(options->basin_neighbor_radius, options->operation_tolerance);
    if (neighbor_radius > radius) radius = neighbor_radius;
    if (basin_radius > radius) radius = basin_radius;
    if (radius <= 0.0 || input->n_sites < 2) return AIM_OK;
    size_t cell_capacity = 1u;
    size_t target = 0u;
    if (!aim_local_sym_size_mul((size_t)input->n_sites, 2u, &target)) return AIM_ERR_RANGE;
    while (cell_capacity < target) {
        if (cell_capacity > SIZE_MAX / 2u) return AIM_ERR_RANGE;
        cell_capacity *= 2u;
    }
    aim_local_sym_cell *cells = (aim_local_sym_cell *)calloc(cell_capacity, sizeof(*cells));
    size_t *next_site = (size_t *)malloc((size_t)input->n_sites * sizeof(*next_site));
    int64_t *cell_x = (int64_t *)malloc((size_t)input->n_sites * sizeof(*cell_x));
    int64_t *cell_y = (int64_t *)malloc((size_t)input->n_sites * sizeof(*cell_y));
    int64_t *cell_z = (int64_t *)malloc((size_t)input->n_sites * sizeof(*cell_z));
    if (!cells || !next_site || !cell_x || !cell_y || !cell_z) {
        free(cells); free(next_site); free(cell_x); free(cell_y); free(cell_z);
        return AIM_ERR_NOMEM;
    }
    for (size_t i = 0u; i < cell_capacity; ++i) cells[i].head = cells[i].tail = SIZE_MAX;
    double minimum[3] = {input->site_xyz[0], input->site_xyz[1], input->site_xyz[2]};
    for (int32_t site = 1; site < input->n_sites; ++site)
        for (int axis = 0; axis < 3; ++axis)
            if (input->site_xyz[3 * (size_t)site + (size_t)axis] < minimum[axis])
                minimum[axis] = input->site_xyz[3 * (size_t)site + (size_t)axis];
    for (int32_t site = 0; site < input->n_sites; ++site) {
        int64_t coordinate[3];
        for (int axis = 0; axis < 3; ++axis) {
            double scaled = floor((input->site_xyz[3 * (size_t)site + (size_t)axis] - minimum[axis]) / radius);
            if (!isfinite(scaled) || scaled < 0.0 || scaled > (double)(INT64_MAX - 2)) {
                free(cells); free(next_site); free(cell_x); free(cell_y); free(cell_z);
                return AIM_ERR_RANGE;
            }
            coordinate[axis] = (int64_t)scaled;
        }
        cell_x[site] = coordinate[0]; cell_y[site] = coordinate[1]; cell_z[site] = coordinate[2];
        size_t slot = (size_t)aim_local_sym_hash_cell(coordinate[0], coordinate[1], coordinate[2]) & (cell_capacity - 1u);
        while (cells[slot].used &&
               (cells[slot].x != coordinate[0] || cells[slot].y != coordinate[1] || cells[slot].z != coordinate[2]))
            slot = (slot + 1u) & (cell_capacity - 1u);
        if (!cells[slot].used) {
            cells[slot].used = 1u;
            cells[slot].x = coordinate[0]; cells[slot].y = coordinate[1]; cells[slot].z = coordinate[2];
        }
        next_site[site] = SIZE_MAX;
        if (cells[slot].tail == SIZE_MAX) cells[slot].head = (size_t)site;
        else next_site[cells[slot].tail] = (size_t)site;
        cells[slot].tail = (size_t)site;
    }
    aim_local_sym_site_pair *pairs = NULL;
    size_t count = 0u, capacity = 0u;
    double radius2 = radius * radius;
    for (int32_t site = 0; site < input->n_sites; ++site) {
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    int64_t cx = cell_x[site] + dx, cy = cell_y[site] + dy, cz = cell_z[site] + dz;
                    size_t slot = aim_local_sym_cell_find(cells, cell_capacity, cx, cy, cz);
                    if (slot == SIZE_MAX) continue;
                    for (size_t other = cells[slot].head; other != SIZE_MAX; other = next_site[other]) {
                        if (other <= (size_t)site) continue;
                        double distance2 = 0.0;
                        for (int axis = 0; axis < 3; ++axis) {
                            double delta = input->site_xyz[3 * other + (size_t)axis] -
                                           input->site_xyz[3 * (size_t)site + (size_t)axis];
                            distance2 += delta * delta;
                        }
                        if (distance2 > radius2 * (1.0 + 8.0 * DBL_EPSILON)) continue;
                        if (count >= options->maximum_site_neighbor_pairs) {
                            free(pairs); free(cells); free(next_site); free(cell_x); free(cell_y); free(cell_z);
                            return AIM_ERR_RANGE;
                        }
                        if (count == capacity) {
                            size_t new_capacity = capacity ? capacity * 2u : 64u;
                            if (new_capacity < capacity || new_capacity > options->maximum_site_neighbor_pairs)
                                new_capacity = options->maximum_site_neighbor_pairs;
                            if (new_capacity <= capacity) {
                                free(pairs); free(cells); free(next_site); free(cell_x); free(cell_y); free(cell_z);
                                return AIM_ERR_RANGE;
                            }
                            if (new_capacity > SIZE_MAX / sizeof(*pairs)) {
                                free(pairs); free(cells); free(next_site); free(cell_x); free(cell_y); free(cell_z);
                                return AIM_ERR_RANGE;
                            }
                            aim_local_sym_site_pair *grown = (aim_local_sym_site_pair *)realloc(pairs, new_capacity * sizeof(*pairs));
                            if (!grown) {
                                free(pairs); free(cells); free(next_site); free(cell_x); free(cell_y); free(cell_z);
                                return AIM_ERR_NOMEM;
                            }
                            pairs = grown;
                            capacity = new_capacity;
                        }
                        pairs[count].a = site;
                        pairs[count].b = (int32_t)other;
                        pairs[count].distance2 = distance2;
                        ++count;
                    }
                }
            }
        }
    }
    free(cells); free(next_site); free(cell_x); free(cell_y); free(cell_z);
    if (count > 1u) qsort(pairs, count, sizeof(*pairs), aim_local_sym_site_pair_compare);
    *pairs_out = pairs;
    *n_pairs_out = count;
    return AIM_OK;
}

static int32_t aim_local_sym_validate_group_sites(
    const aim_local_sym_domain_input *input, double tolerance, int32_t *identity_out, double *residual_out)
{
    const aim_sym_group *group = input->group;
    if (!group || !group->ops || group->n_ops < 1 || group->n_ops > AIM_SYM_MAX_OPS || !input->group_mul ||
        !input->site_image || !input->site_xyz || !identity_out || !residual_out ||
        !isfinite(group->op_tol) || group->op_tol < 0.0) return AIM_ERR_ARG;
    if (group->is_axial_exact) return AIM_ERR_UNSUPPORTED;
    int32_t n_ops = group->n_ops;
    int32_t identity = -1;
    for (int32_t op = 0; op < n_ops; ++op) {
        if (group->ops[op].is_identity) {
            if (identity >= 0) return AIM_ERR_ARG;
            identity = op;
        }
    }
    if (identity < 0) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n_ops; ++i) {
        for (int axis = 0; axis < 3; ++axis)
            if (!isfinite(group->com[axis]) || !isfinite(group->ops[i].t[axis])) return AIM_ERR_ARG;
        for (int element = 0; element < 9; ++element)
            if (!isfinite(group->ops[i].R[element])) return AIM_ERR_ARG;
        if (input->group_mul[(size_t)i * (size_t)n_ops + (size_t)identity] != i ||
            input->group_mul[(size_t)identity * (size_t)n_ops + (size_t)i] != i) return AIM_ERR_ARG;
        int32_t inv = group->ops[i].inv_op;
        if (inv < 0 || inv >= n_ops || input->group_mul[(size_t)i * (size_t)n_ops + (size_t)inv] != identity ||
            input->group_mul[(size_t)inv * (size_t)n_ops + (size_t)i] != identity) return AIM_ERR_ARG;
        for (int32_t j = 0; j < n_ops; ++j) {
            int32_t product = input->group_mul[(size_t)i * (size_t)n_ops + (size_t)j];
            if (product < 0 || product >= n_ops) return AIM_ERR_ARG;
            double worst = 0.0;
            for (int row = 0; row < 3; ++row) {
                for (int col = 0; col < 3; ++col) {
                    double value = 0.0;
                    for (int k = 0; k < 3; ++k)
                        value += group->ops[i].R[3 * row + k] * group->ops[j].R[3 * k + col];
                    double delta = fabs(value - group->ops[product].R[3 * row + col]);
                    if (delta > worst) worst = delta;
                }
                double translated = group->ops[i].t[row];
                for (int k = 0; k < 3; ++k) translated += group->ops[i].R[3 * row + k] * group->ops[j].t[k];
                double delta = fabs(translated - group->ops[product].t[row]);
                if (delta > worst) worst = delta;
            }
            if (worst > fmax(group->op_tol, 16.0 * DBL_EPSILON)) return AIM_ERR_PRECISION;
        }
    }
    uint8_t *seen = (uint8_t *)malloc((size_t)input->n_sites * sizeof(*seen));
    if (!seen) return AIM_ERR_NOMEM;
    double maximum = 0.0;
    for (int32_t op = 0; op < n_ops; ++op) {
        memset(seen, 0, (size_t)input->n_sites * sizeof(*seen));
        for (int32_t site = 0; site < input->n_sites; ++site) {
            int32_t image = input->site_image[(size_t)op * (size_t)input->n_sites + (size_t)site];
            if (image < 0 || image >= input->n_sites || seen[image]) { free(seen); return AIM_ERR_ARG; }
            if (op == identity && image != site) { free(seen); return AIM_ERR_ARG; }
            seen[image] = 1u;
            double expected[3];
            for (int row = 0; row < 3; ++row) {
                expected[row] = group->com[row] + group->ops[op].t[row];
                for (int col = 0; col < 3; ++col)
                    expected[row] += group->ops[op].R[3 * row + col] *
                                     (input->site_xyz[3 * (size_t)site + (size_t)col] - group->com[col]);
            }
            for (int axis = 0; axis < 3; ++axis) {
                double defect = fabs(expected[axis] - input->site_xyz[3 * (size_t)image + (size_t)axis]);
                if (defect > maximum) maximum = defect;
            }
        }
    }
    free(seen);
    if (maximum > tolerance) return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < n_ops; ++i) {
        for (int32_t j = 0; j < n_ops; ++j) {
            int32_t product = input->group_mul[(size_t)i * (size_t)n_ops + (size_t)j];
            for (int32_t site = 0; site < input->n_sites; ++site) {
                int32_t after_j = input->site_image[(size_t)j * (size_t)input->n_sites + (size_t)site];
                int32_t after_i_j = input->site_image[(size_t)i * (size_t)input->n_sites + (size_t)after_j];
                if (after_i_j != input->site_image[(size_t)product * (size_t)input->n_sites + (size_t)site])
                    return AIM_ERR_UNSUPPORTED;
            }
        }
    }
    *identity_out = identity;
    *residual_out = maximum;
    return AIM_OK;
}

static int aim_local_sym_edge_push(
    aim_local_sym_edge **edges, size_t *count, size_t *capacity, size_t limit, size_t a, size_t b)
{
    if (a == b) return 1;
    if (a > b) { size_t swap = a; a = b; b = swap; }
    if (*count >= limit) return 0;
    if (*count == *capacity) {
        size_t next = *capacity ? *capacity * 2u : 64u;
        if (next < *capacity) return 0;
        if (next > limit) next = limit;
        if (next <= *capacity) return 0;
        if (next > SIZE_MAX / sizeof(**edges)) return 0;
        aim_local_sym_edge *grown = (aim_local_sym_edge *)realloc(*edges, next * sizeof(**edges));
        if (!grown) return -1;
        *edges = grown;
        *capacity = next;
    }
    (*edges)[*count].a = a;
    (*edges)[*count].b = b;
    ++*count;
    return 1;
}

static size_t aim_local_sym_edges_unique(aim_local_sym_edge *edges, size_t count)
{
    if (count == 0u) return 0u;
    qsort(edges, count, sizeof(*edges), aim_local_sym_edge_compare);
    size_t out = 1u;
    for (size_t i = 1u; i < count; ++i) {
        if (edges[i].a == edges[out - 1u].a && edges[i].b == edges[out - 1u].b) continue;
        edges[out++] = edges[i];
    }
    return out;
}

static int aim_local_sym_edge_has(const aim_local_sym_edge *edges, size_t count, size_t a, size_t b)
{
    if (a > b) { size_t swap = a; a = b; b = swap; }
    size_t low = 0u, high = count;
    while (low < high) {
        size_t mid = low + (high - low) / 2u;
        if (edges[mid].a < a || (edges[mid].a == a && edges[mid].b < b)) low = mid + 1u;
        else high = mid;
    }
    return low < count && edges[low].a == a && edges[low].b == b;
}

static int32_t aim_local_sym_adjacency_build(
    int32_t n_sites,
    const aim_local_sym_site_pair *pairs,
    size_t n_pairs,
    int64_t **ptr_out,
    int32_t **site_out,
    double **distance2_out)
{
    *ptr_out = NULL; *site_out = NULL; *distance2_out = NULL;
    int64_t *ptr = (int64_t *)calloc((size_t)n_sites + 1u, sizeof(*ptr));
    if (!ptr) return AIM_ERR_NOMEM;
    for (int32_t site = 0; site < n_sites; ++site) ptr[(size_t)site + 1u] = 1;
    for (size_t i = 0u; i < n_pairs; ++i) {
        if (ptr[(size_t)pairs[i].a + 1u] == INT64_MAX || ptr[(size_t)pairs[i].b + 1u] == INT64_MAX) {
            free(ptr); return AIM_ERR_RANGE;
        }
        ++ptr[(size_t)pairs[i].a + 1u];
        ++ptr[(size_t)pairs[i].b + 1u];
    }
    for (int32_t site = 0; site < n_sites; ++site) {
        if (ptr[(size_t)site + 1u] > INT64_MAX - ptr[(size_t)site]) { free(ptr); return AIM_ERR_RANGE; }
        ptr[(size_t)site + 1u] += ptr[(size_t)site];
    }
    int64_t total = ptr[n_sites];
    if ((uint64_t)total > (uint64_t)(SIZE_MAX / sizeof(int32_t)) ||
        (uint64_t)total > (uint64_t)(SIZE_MAX / sizeof(double))) {
        free(ptr); return AIM_ERR_RANGE;
    }
    int32_t *neighbors = total ? (int32_t *)malloc((size_t)total * sizeof(*neighbors)) : NULL;
    double *distance2 = total ? (double *)malloc((size_t)total * sizeof(*distance2)) : NULL;
    int64_t *next = (int64_t *)malloc((size_t)n_sites * sizeof(*next));
    if ((total && (!neighbors || !distance2)) || !next) {
        free(ptr); free(neighbors); free(distance2); free(next); return AIM_ERR_NOMEM;
    }
    for (int32_t site = 0; site < n_sites; ++site) next[site] = ptr[site];
    for (int32_t site = 0; site < n_sites; ++site) {
        int64_t out = next[site]++;
        neighbors[out] = site;
        distance2[out] = 0.0;
    }
    for (size_t i = 0u; i < n_pairs; ++i) {
        int64_t out_a = next[pairs[i].a]++, out_b = next[pairs[i].b]++;
        neighbors[out_a] = pairs[i].b; distance2[out_a] = pairs[i].distance2;
        neighbors[out_b] = pairs[i].a; distance2[out_b] = pairs[i].distance2;
    }
    free(next);
    *ptr_out = ptr; *site_out = neighbors; *distance2_out = distance2;
    return AIM_OK;
}

static int32_t aim_local_sym_orbital_csc_build(
    const aim_local_sym_domain_input *input,
    int64_t **ptr_out,
    int32_t **ao_site_out,
    double **real_out,
    double **imag_out)
{
    *ptr_out = NULL; *ao_site_out = NULL; *real_out = NULL; *imag_out = NULL;
    if ((uint64_t)input->coefficient_nnz > (uint64_t)(SIZE_MAX / sizeof(int32_t)) ||
        (uint64_t)input->coefficient_nnz > (uint64_t)(SIZE_MAX / sizeof(double))) return AIM_ERR_RANGE;
    size_t ptr_count = (size_t)input->n_orbitals + 1u;
    int64_t *ptr = (int64_t *)calloc(ptr_count, sizeof(*ptr));
    int32_t *sites = input->coefficient_nnz ? (int32_t *)malloc((size_t)input->coefficient_nnz * sizeof(*sites)) : NULL;
    double *real = input->coefficient_nnz ? (double *)malloc((size_t)input->coefficient_nnz * sizeof(*real)) : NULL;
    double *imag = input->coefficient_nnz ? (double *)calloc((size_t)input->coefficient_nnz, sizeof(*imag)) : NULL;
    int64_t *next = input->n_orbitals ? (int64_t *)malloc((size_t)input->n_orbitals * sizeof(*next)) : NULL;
    if (!ptr || (input->coefficient_nnz && (!sites || !real || !imag)) || (input->n_orbitals && !next)) {
        free(ptr); free(sites); free(real); free(imag); free(next); return AIM_ERR_NOMEM;
    }
    for (int32_t ao = 0; ao < input->n_ao; ++ao)
        for (int64_t k = input->coefficient_row_ptr[ao]; k < input->coefficient_row_ptr[ao + 1]; ++k)
            ++ptr[(size_t)input->coefficient_col[k] + 1u];
    for (int32_t orbital = 0; orbital < input->n_orbitals; ++orbital)
        ptr[(size_t)orbital + 1u] += ptr[(size_t)orbital];
    if (input->n_orbitals) memcpy(next, ptr, (size_t)input->n_orbitals * sizeof(*next));
    for (int32_t ao = 0; ao < input->n_ao; ++ao) {
        for (int64_t k = input->coefficient_row_ptr[ao]; k < input->coefficient_row_ptr[ao + 1]; ++k) {
            int32_t orbital = (int32_t)input->coefficient_col[k];
            int64_t out = next[orbital]++;
            sites[out] = input->ao_site[ao];
            real[out] = input->coefficient_real[k];
            if (input->coefficient_imag) imag[out] = input->coefficient_imag[k];
        }
    }
    free(next);
    *ptr_out = ptr; *ao_site_out = sites; *real_out = real; *imag_out = imag;
    return AIM_OK;
}

static double aim_local_sym_domain_tail(
    size_t domain,
    double radius,
    double operation_tolerance,
    const int64_t *orbital_ao_ptr,
    const int32_t *orbital_ao_site,
    const double *orbital_ao_real,
    const double *orbital_ao_imag,
    const int32_t *domain_seed_ptr,
    const int32_t *domain_seed_site,
    const int64_t *site_ptr,
    const int32_t *site_neighbor,
    const double *site_distance2,
    uint32_t *site_mark,
    uint32_t mark_id,
    const int32_t *domain_orbital_ptr,
    const int32_t *domain_orbital)
{
    const double radius_eff = aim_local_sym_radius_with_slack(radius, operation_tolerance);
    const double radius2 = radius_eff * radius_eff * (1.0 + 8.0 * DBL_EPSILON);
    for (int64_t seed = domain_seed_ptr[domain]; seed < domain_seed_ptr[domain + 1u]; ++seed) {
        int32_t site = domain_seed_site[seed];
        for (int64_t k = site_ptr[site]; k < site_ptr[(size_t)site + 1u]; ++k)
            if (site_distance2[k] <= radius2) site_mark[site_neighbor[k]] = mark_id;
    }
    double worst = 0.0;
    for (int32_t oi = domain_orbital_ptr[domain]; oi < domain_orbital_ptr[domain + 1u]; ++oi) {
        int32_t orbital = domain_orbital[oi];
        double omitted2 = 0.0;
        for (int64_t k = orbital_ao_ptr[orbital]; k < orbital_ao_ptr[(size_t)orbital + 1u]; ++k) {
            int32_t site = orbital_ao_site[k];
            if (site_mark[site] == mark_id) continue;
            double re = orbital_ao_real[k], im = orbital_ao_imag[k];
            omitted2 += re * re + im * im;
        }
        double tail = sqrt(fmax(0.0, omitted2));
        if (tail > worst) worst = tail;
    }
    return worst;
}

static int32_t aim_local_sym_domain_sites_build(
    const aim_local_sym_domain_input *input,
    const aim_local_sym_domain_options *options,
    const int32_t *domain_seed_ptr,
    const int32_t *domain_seed_site,
    const double *domain_radius,
    const int64_t *site_ptr,
    const int32_t *site_neighbor,
    const double *site_distance2,
    const int64_t *site_ao_ptr,
    const int32_t *site_ao,
    aim_local_sym_domain_plan *plan,
    aim_local_sym_domain_report *report)
{
    plan->domain_site_ptr = (int64_t *)calloc(plan->n_domains + 1u, sizeof(*plan->domain_site_ptr));
    plan->domain_ao_ptr = (int64_t *)calloc(plan->n_domains + 1u, sizeof(*plan->domain_ao_ptr));
    if (!plan->domain_site_ptr || !plan->domain_ao_ptr) return AIM_ERR_NOMEM;
    uint32_t *mark = (uint32_t *)calloc((size_t)input->n_sites, sizeof(*mark));
    if (!mark) return AIM_ERR_NOMEM;
    int32_t *list = (int32_t *)malloc((size_t)input->n_sites * sizeof(*list));
    if (!list) { free(mark); return AIM_ERR_NOMEM; }
    size_t site_total = 0u, ao_total = 0u;
    for (size_t domain = 0u; domain < plan->n_domains; ++domain) {
        uint32_t mark_id = (uint32_t)domain + 1u;
        if (mark_id == 0u) { free(mark); free(list); return AIM_ERR_RANGE; }
        size_t n_list = 0u;
        double support_radius = aim_local_sym_radius_with_slack(domain_radius[domain], options->operation_tolerance);
        double radius2 = support_radius * support_radius * (1.0 + 8.0 * DBL_EPSILON);
        for (int32_t seed = domain_seed_ptr[domain]; seed < domain_seed_ptr[domain + 1u]; ++seed) {
            int32_t site = domain_seed_site[seed];
            for (int64_t k = site_ptr[site]; k < site_ptr[(size_t)site + 1u]; ++k) {
                int32_t candidate = site_neighbor[k];
                if (site_distance2[k] > radius2 || mark[candidate] == mark_id) continue;
                mark[candidate] = mark_id;
                list[n_list++] = candidate;
            }
        }
        if (n_list > options->maximum_domain_sites) {
            report->maximum_domain_sites = n_list;
            report->first_unresolved_domain = (int32_t)domain;
            report->unresolved_support_radius = domain_radius[domain];
            report->unresolved_coefficient_tail = plan->domain_coefficient_tail[domain];
            free(mark); free(list); return AIM_ERR_RANGE;
        }
        qsort(list, n_list, sizeof(*list), aim_local_sym_i32_compare);
        if (n_list > (size_t)(INT64_MAX - site_total)) { free(mark); free(list); return AIM_ERR_RANGE; }
        plan->domain_site_ptr[domain] = (int64_t)site_total;
        for (size_t i = 0u; i < n_list; ++i) {
            int32_t site = list[i];
            site_total++;
            size_t n_ao_site = (size_t)(site_ao_ptr[(size_t)site + 1u] - site_ao_ptr[site]);
            if (ao_total > (size_t)INT64_MAX - n_ao_site) { free(mark); free(list); return AIM_ERR_RANGE; }
            ao_total += n_ao_site;
        }
        if (ao_total - (size_t)plan->domain_ao_ptr[domain] > options->maximum_domain_aos) {
            report->maximum_domain_aos = ao_total - (size_t)plan->domain_ao_ptr[domain];
            report->first_unresolved_domain = (int32_t)domain;
            report->unresolved_support_radius = domain_radius[domain];
            report->unresolved_coefficient_tail = plan->domain_coefficient_tail[domain];
            free(mark); free(list); return AIM_ERR_RANGE;
        }
        plan->domain_ao_ptr[domain + 1u] = (int64_t)ao_total;
        plan->domain_site_ptr[domain + 1u] = (int64_t)site_total;
    }
    free(mark);
    if (site_total > SIZE_MAX / sizeof(*plan->domain_site) || ao_total > SIZE_MAX / sizeof(*plan->domain_ao)) {
        free(list); return AIM_ERR_RANGE;
    }
    plan->domain_site = site_total ? (int64_t *)malloc(site_total * sizeof(*plan->domain_site)) : NULL;
    plan->domain_ao = ao_total ? (int64_t *)malloc(ao_total * sizeof(*plan->domain_ao)) : NULL;
    if ((site_total && !plan->domain_site) || (ao_total && !plan->domain_ao)) { free(list); return AIM_ERR_NOMEM; }
    mark = (uint32_t *)calloc((size_t)input->n_sites, sizeof(*mark));
    if (!mark) { free(list); return AIM_ERR_NOMEM; }
    size_t site_cursor = 0u, ao_cursor = 0u;
    for (size_t domain = 0u; domain < plan->n_domains; ++domain) {
        uint32_t mark_id = (uint32_t)domain + 1u;
        size_t n_list = 0u;
        double support_radius = aim_local_sym_radius_with_slack(domain_radius[domain], options->operation_tolerance);
        double radius2 = support_radius * support_radius * (1.0 + 8.0 * DBL_EPSILON);
        for (int32_t seed = domain_seed_ptr[domain]; seed < domain_seed_ptr[domain + 1u]; ++seed) {
            int32_t site = domain_seed_site[seed];
            for (int64_t k = site_ptr[site]; k < site_ptr[(size_t)site + 1u]; ++k) {
                int32_t candidate = site_neighbor[k];
                if (site_distance2[k] > radius2 || mark[candidate] == mark_id) continue;
                mark[candidate] = mark_id;
                list[n_list++] = candidate;
            }
        }
        qsort(list, n_list, sizeof(*list), aim_local_sym_i32_compare);
        for (size_t i = 0u; i < n_list; ++i) {
            int32_t site = list[i];
            plan->domain_site[site_cursor++] = site;
            for (int64_t k = site_ao_ptr[site]; k < site_ao_ptr[(size_t)site + 1u]; ++k)
                plan->domain_ao[ao_cursor++] = site_ao[k];
        }
        size_t domain_ao_count = ao_cursor - (size_t)plan->domain_ao_ptr[domain];
        if (domain_ao_count > 1u)
            qsort(plan->domain_ao + plan->domain_ao_ptr[domain], domain_ao_count,
                  sizeof(*plan->domain_ao), aim_local_sym_i64_compare);
    }
    free(mark); free(list);
    if (site_cursor != site_total || ao_cursor != ao_total) return AIM_ERR_PRECISION;
    report->maximum_domain_sites = 0u;
    report->maximum_domain_aos = 0u;
    for (size_t domain = 0u; domain < plan->n_domains; ++domain) {
        size_t ns = (size_t)(plan->domain_site_ptr[domain + 1u] - plan->domain_site_ptr[domain]);
        size_t na = (size_t)(plan->domain_ao_ptr[domain + 1u] - plan->domain_ao_ptr[domain]);
        if (ns > report->maximum_domain_sites) report->maximum_domain_sites = ns;
        if (na > report->maximum_domain_aos) report->maximum_domain_aos = na;
    }
    (void)input;
    return AIM_OK;
}

static void aim_local_sym_domain_plan_clear(aim_local_sym_domain_plan *plan)
{
    if (!plan) return;
    free(plan->orbital_domain);
    free(plan->domain_image);
    free(plan->domain_orbit);
    free(plan->domain_order);
    free(plan->edge_domain_a);
    free(plan->edge_domain_b);
    free(plan->domain_support_radius);
    free(plan->domain_coefficient_tail);
    free(plan->domain_site_ptr);
    free(plan->domain_site);
    free(plan->domain_ao_ptr);
    free(plan->domain_ao);
    free(plan->orbital_basin_hint);
    free(plan);
}

AIM_INTERNAL int32_t aim_local_sym_domain_plan_create(
    const aim_local_sym_domain_input *input,
    const aim_local_sym_domain_options *options,
    aim_local_sym_domain_plan **plan_out,
    aim_local_sym_domain_report *report_out)
{
    if (plan_out) *plan_out = NULL;
    if (report_out) {
        memset(report_out, 0, sizeof(*report_out));
        report_out->first_unresolved_domain = -1;
    }
    if (!input || !options || !plan_out || !report_out || !input->group ||
        input->n_sites < 1 || input->n_ao < 1 || input->n_orbitals < 1 || !input->site_xyz ||
        !input->orbital_site || !input->ao_site || !input->orbital_space ||
        !aim_local_sym_coefficients_valid(input) ||
        options->neighbor_radius < 0.0 || !isfinite(options->neighbor_radius) ||
        options->basin_neighbor_radius < 0.0 || !isfinite(options->basin_neighbor_radius) ||
        options->initial_support_radius < 0.0 || !isfinite(options->initial_support_radius) ||
        options->maximum_support_radius < options->initial_support_radius ||
        !isfinite(options->maximum_support_radius) || options->support_extension_step <= 0.0 ||
        !isfinite(options->support_extension_step) || options->coefficient_tail_tolerance < 0.0 ||
        !isfinite(options->coefficient_tail_tolerance) || options->operation_tolerance < 0.0 ||
        !isfinite(options->operation_tolerance) || options->maximum_support_extensions == 0u ||
        options->maximum_site_neighbor_pairs == 0u ||
        options->maximum_edges == 0u || options->maximum_site_degree == 0u ||
        options->maximum_domain_degree == 0u || options->maximum_domain_orbitals == 0u ||
        options->maximum_domain_sites == 0u || options->maximum_domain_aos == 0u) return AIM_ERR_ARG;
    if (input->group->n_ops < 1 || input->group->n_ops > AIM_SYM_MAX_OPS) return AIM_ERR_RANGE;
    if (input->basin_label) {
        if (input->n_basins <= 0 || !input->basin_image) return AIM_ERR_ARG;
    } else if (input->n_basins != 0 || input->basin_image) return AIM_ERR_ARG;

    aim_local_sym_domain_plan *plan = NULL;
    aim_local_sym_domain_report report;
    memset(&report, 0, sizeof(report));
    report.first_unresolved_domain = -1;
    aim_local_sym_domain_key *keys = NULL;
    int32_t *key_for_orbital = NULL, *parent = NULL, *root_to_domain = NULL, *key_domain = NULL;
    int32_t *domain_orbital_count = NULL, *domain_orbital_ptr = NULL, *domain_orbital = NULL;
    int32_t *domain_key_count = NULL, *domain_key_ptr = NULL, *domain_key = NULL;
    int32_t *domain_seed_count = NULL, *domain_seed_ptr = NULL, *domain_seed_site = NULL;
    int32_t *site_domain_count = NULL, *site_domain_ptr = NULL, *site_domain = NULL;
    int64_t *site_ptr = NULL, *orbital_ao_ptr = NULL, *site_ao_ptr = NULL;
    int32_t *site_neighbor = NULL, *orbital_ao_site = NULL, *site_ao = NULL;
    double *site_distance2 = NULL, *orbital_ao_real = NULL, *orbital_ao_imag = NULL;
    double *domain_radius = NULL, *orbit_radius = NULL, *tail = NULL;
    uint8_t *target_seen = NULL, *orbit_needs_extend = NULL;
    uint32_t *site_mark = NULL;
    aim_local_sym_site_pair *site_pairs = NULL;
    aim_local_sym_edge *edges = NULL;
    size_t n_site_pairs = 0u, edge_count = 0u, edge_capacity = 0u;
    int32_t n_ops = input->group->n_ops, identity = -1;
    double group_residual = 0.0;
    size_t op_site_count = 0u, op_table_count = 0u, op_basin_count = 0u;
    if (!aim_local_sym_size_mul((size_t)n_ops, (size_t)input->n_sites, &op_site_count) ||
        !aim_local_sym_size_mul((size_t)n_ops, (size_t)n_ops, &op_table_count) ||
        (input->basin_label && !aim_local_sym_size_mul((size_t)n_ops, (size_t)input->n_basins, &op_basin_count)) ||
        op_site_count > SIZE_MAX / sizeof(*input->site_image) ||
        op_table_count > SIZE_MAX / sizeof(*input->group_mul) ||
        op_basin_count > SIZE_MAX / sizeof(*input->basin_image) ||
        (size_t)input->n_sites > SIZE_MAX / sizeof(double[3]) ||
        (size_t)input->n_orbitals > SIZE_MAX / sizeof(int64_t) ||
        (size_t)input->n_ao > SIZE_MAX / sizeof(int64_t)) return AIM_ERR_RANGE;
    int32_t rc = aim_local_sym_validate_group_sites(input, options->operation_tolerance, &identity, &group_residual);
    if (rc != AIM_OK) goto cleanup;
    report.exact_finite_group = 1;
    report.maximum_operation_residual = group_residual;

    for (int32_t site = 0; site < input->n_sites; ++site) {
        for (int axis = 0; axis < 3; ++axis)
            if (!isfinite(input->site_xyz[3 * (size_t)site + (size_t)axis])) { rc = AIM_ERR_ARG; goto cleanup; }
    }
    for (int32_t orbital = 0; orbital < input->n_orbitals; ++orbital) {
        int32_t site = input->orbital_site[orbital];
        if (site < 0 || site >= input->n_sites) { rc = AIM_ERR_ARG; goto cleanup; }
    }
    for (int32_t ao = 0; ao < input->n_ao; ++ao) {
        int32_t site = input->ao_site[ao];
        if (site < 0 || site >= input->n_sites) { rc = AIM_ERR_ARG; goto cleanup; }
    }
    if (input->basin_label) {
        uint8_t *basin_seen = (uint8_t *)malloc((size_t)input->n_basins * sizeof(*basin_seen));
        if (!basin_seen) { rc = AIM_ERR_NOMEM; goto cleanup; }
        for (int32_t op = 0; op < n_ops; ++op) {
            memset(basin_seen, 0, (size_t)input->n_basins * sizeof(*basin_seen));
            for (int32_t basin = 0; basin < input->n_basins; ++basin) {
                int32_t image = input->basin_image[(size_t)op * (size_t)input->n_basins + (size_t)basin];
                if (image < 0 || image >= input->n_basins || basin_seen[image]) {
                    free(basin_seen); rc = AIM_ERR_ARG; goto cleanup;
                }
                basin_seen[image] = 1u;
            }
            for (int32_t site = 0; site < input->n_sites; ++site) {
                int32_t basin = input->basin_label[site];
                int32_t image_site = input->site_image[(size_t)op * (size_t)input->n_sites + (size_t)site];
                if (basin < -1 || basin >= input->n_basins ||
                    (basin < 0 && input->basin_label[image_site] != -1) ||
                    (basin >= 0 && input->basin_label[image_site] !=
                     input->basin_image[(size_t)op * (size_t)input->n_basins + (size_t)basin])) {
                    free(basin_seen); rc = AIM_ERR_UNSUPPORTED; goto cleanup;
                }
            }
        }
        free(basin_seen);
        report.basin_guidance_used = options->basin_neighbor_radius > options->neighbor_radius;
    }

    size_t n_orbitals = (size_t)input->n_orbitals;
    size_t n_sites = (size_t)input->n_sites;
    size_t n_ao = (size_t)input->n_ao;
    size_t n_ops_size = (size_t)n_ops;
    keys = (aim_local_sym_domain_key *)malloc(n_orbitals * sizeof(*keys));
    key_for_orbital = (int32_t *)malloc(n_orbitals * sizeof(*key_for_orbital));
    if (!keys || !key_for_orbital) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t orbital = 0u; orbital < n_orbitals; ++orbital) {
        keys[orbital].site = input->orbital_site[orbital];
        keys[orbital].space = input->orbital_space[orbital];
    }
    qsort(keys, n_orbitals, sizeof(*keys), aim_local_sym_key_compare);
    size_t n_keys = 0u;
    for (size_t i = 0u; i < n_orbitals; ++i) {
        if (n_keys == 0u || keys[i].site != keys[n_keys - 1u].site || keys[i].space != keys[n_keys - 1u].space)
            keys[n_keys++] = keys[i];
    }
    if (n_keys > (size_t)INT32_MAX) { rc = AIM_ERR_RANGE; goto cleanup; }
    for (size_t orbital = 0u; orbital < n_orbitals; ++orbital) {
        int32_t key = aim_local_sym_key_find(keys, n_keys, input->orbital_site[orbital], input->orbital_space[orbital]);
        if (key < 0) { rc = AIM_ERR_PRECISION; goto cleanup; }
        key_for_orbital[orbital] = key;
    }
    parent = (int32_t *)malloc(n_keys * sizeof(*parent));
    root_to_domain = (int32_t *)malloc(n_keys * sizeof(*root_to_domain));
    key_domain = (int32_t *)malloc(n_keys * sizeof(*key_domain));
    if (!parent || !root_to_domain || !key_domain) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t key = 0u; key < n_keys; ++key) { parent[key] = (int32_t)key; root_to_domain[key] = -1; }
    if (input->kramers_partner) {
        for (size_t orbital = 0u; orbital < n_orbitals; ++orbital) {
            int64_t partner = input->kramers_partner[orbital];
            if (partner < -1 || partner >= input->n_orbitals || partner == (int64_t)orbital) { rc = AIM_ERR_ARG; goto cleanup; }
            if (partner < 0) continue;
            if (input->kramers_partner[partner] != (int64_t)orbital ||
                input->orbital_space[orbital] != input->orbital_space[partner]) { rc = AIM_ERR_UNSUPPORTED; goto cleanup; }
            int32_t left = key_for_orbital[orbital], right = key_for_orbital[partner];
            if (aim_local_sym_find(parent, left) != aim_local_sym_find(parent, right)) {
                aim_local_sym_union(parent, left, right);
                ++report.n_kramers_domain_merges;
            }
        }
    }
    size_t n_domains = 0u;
    for (size_t key = 0u; key < n_keys; ++key) {
        int32_t root = aim_local_sym_find(parent, (int32_t)key);
        if (root_to_domain[root] < 0) root_to_domain[root] = (int32_t)n_domains++;
        key_domain[key] = root_to_domain[root];
    }
    if (n_domains == 0u || n_domains > n_orbitals || n_domains > (size_t)INT32_MAX) { rc = AIM_ERR_PRECISION; goto cleanup; }
    size_t image_count = 0u;
    if (!aim_local_sym_size_mul(n_ops_size, n_domains, &image_count) ||
        image_count > SIZE_MAX / sizeof(*plan->domain_image)) { rc = AIM_ERR_RANGE; goto cleanup; }
    plan = (aim_local_sym_domain_plan *)calloc(1u, sizeof(*plan));
    if (!plan) { rc = AIM_ERR_NOMEM; goto cleanup; }
    plan->n_sites = n_sites; plan->n_orbitals = n_orbitals; plan->n_domains = n_domains;
    plan->n_operations = n_ops_size;
    plan->orbital_domain = (int32_t *)malloc(n_orbitals * sizeof(*plan->orbital_domain));
    plan->domain_image = (int32_t *)malloc(image_count * sizeof(*plan->domain_image));
    plan->domain_orbit = (int32_t *)malloc(n_domains * sizeof(*plan->domain_orbit));
    plan->domain_order = (size_t *)malloc(n_domains * sizeof(*plan->domain_order));
    plan->domain_support_radius = (double *)malloc(n_domains * sizeof(*plan->domain_support_radius));
    plan->domain_coefficient_tail = (double *)calloc(n_domains, sizeof(*plan->domain_coefficient_tail));
    plan->orbital_basin_hint = (int32_t *)malloc(n_orbitals * sizeof(*plan->orbital_basin_hint));
    domain_orbital_count = (int32_t *)calloc(n_domains, sizeof(*domain_orbital_count));
    domain_key_count = (int32_t *)calloc(n_domains, sizeof(*domain_key_count));
    if (!plan->orbital_domain || !plan->domain_image || !plan->domain_orbit || !plan->domain_order ||
        !plan->domain_support_radius || !plan->domain_coefficient_tail || !plan->orbital_basin_hint ||
        !domain_orbital_count || !domain_key_count) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t orbital = 0u; orbital < n_orbitals; ++orbital) {
        int32_t domain = key_domain[key_for_orbital[orbital]];
        plan->orbital_domain[orbital] = domain;
        ++domain_orbital_count[domain];
        plan->orbital_basin_hint[orbital] = input->basin_label ? input->basin_label[input->orbital_site[orbital]] : -1;
    }
    for (size_t key = 0u; key < n_keys; ++key) ++domain_key_count[key_domain[key]];
    domain_orbital_ptr = (int32_t *)calloc(n_domains + 1u, sizeof(*domain_orbital_ptr));
    domain_key_ptr = (int32_t *)calloc(n_domains + 1u, sizeof(*domain_key_ptr));
    domain_seed_count = (int32_t *)calloc(n_domains, sizeof(*domain_seed_count));
    domain_seed_ptr = (int32_t *)calloc(n_domains + 1u, sizeof(*domain_seed_ptr));
    if (!domain_orbital_ptr || !domain_key_ptr || !domain_seed_count || !domain_seed_ptr) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        if ((size_t)domain_orbital_count[domain] > options->maximum_domain_orbitals) {
            report.maximum_domain_orbitals = (size_t)domain_orbital_count[domain]; rc = AIM_ERR_RANGE; goto cleanup;
        }
        if ((size_t)domain_orbital_count[domain] > report.maximum_domain_orbitals)
            report.maximum_domain_orbitals = (size_t)domain_orbital_count[domain];
        if (domain_orbital_ptr[domain] > INT32_MAX - domain_orbital_count[domain] ||
            domain_key_ptr[domain] > INT32_MAX - domain_key_count[domain]) { rc = AIM_ERR_RANGE; goto cleanup; }
        domain_orbital_ptr[domain + 1u] = domain_orbital_ptr[domain] + domain_orbital_count[domain];
        domain_key_ptr[domain + 1u] = domain_key_ptr[domain] + domain_key_count[domain];
    }
    domain_orbital = n_orbitals ? (int32_t *)malloc(n_orbitals * sizeof(*domain_orbital)) : NULL;
    domain_key = n_keys ? (int32_t *)malloc(n_keys * sizeof(*domain_key)) : NULL;
    if ((n_orbitals && !domain_orbital) || (n_keys && !domain_key)) { rc = AIM_ERR_NOMEM; goto cleanup; }
    int32_t *orb_next = (int32_t *)malloc(n_domains * sizeof(*orb_next));
    int32_t *key_next = (int32_t *)malloc(n_domains * sizeof(*key_next));
    if (!orb_next || !key_next) { free(orb_next); free(key_next); rc = AIM_ERR_NOMEM; goto cleanup; }
    memcpy(orb_next, domain_orbital_ptr, n_domains * sizeof(*orb_next));
    memcpy(key_next, domain_key_ptr, n_domains * sizeof(*key_next));
    for (size_t orbital = 0u; orbital < n_orbitals; ++orbital)
        domain_orbital[orb_next[plan->orbital_domain[orbital]]++] = (int32_t)orbital;
    for (size_t key = 0u; key < n_keys; ++key)
        domain_key[key_next[key_domain[key]]++] = (int32_t)key;
    free(orb_next); free(key_next);
    for (size_t domain = 0u; domain < n_domains; ++domain)
        domain_seed_count[domain] = domain_key_count[domain];
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        if (domain_seed_ptr[domain] > INT32_MAX - domain_seed_count[domain]) { rc = AIM_ERR_RANGE; goto cleanup; }
        domain_seed_ptr[domain + 1u] = domain_seed_ptr[domain] + domain_seed_count[domain];
    }
    domain_seed_site = n_keys ? (int32_t *)malloc(n_keys * sizeof(*domain_seed_site)) : NULL;
    if (n_keys && !domain_seed_site) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        for (int32_t k = domain_key_ptr[domain]; k < domain_key_ptr[domain + 1u]; ++k)
            domain_seed_site[domain_seed_ptr[domain] + (k - domain_key_ptr[domain])] = keys[domain_key[k]].site;
    }
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        for (int32_t i = domain_seed_ptr[domain] + 1; i < domain_seed_ptr[domain + 1u]; ++i) {
            int32_t value = domain_seed_site[i]; int32_t j = i;
            while (j > domain_seed_ptr[domain] && domain_seed_site[j - 1] > value) {
                domain_seed_site[j] = domain_seed_site[j - 1]; --j;
            }
            domain_seed_site[j] = value;
        }
    }

    target_seen = (uint8_t *)calloc(n_domains, sizeof(*target_seen));
    int32_t *orbit_parent = (int32_t *)malloc(n_domains * sizeof(*orbit_parent));
    if (!target_seen || !orbit_parent) { free(orbit_parent); rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t domain = 0u; domain < n_domains; ++domain) orbit_parent[domain] = (int32_t)domain;
    for (int32_t op = 0; op < n_ops; ++op) {
        memset(target_seen, 0, n_domains * sizeof(*target_seen));
        for (size_t domain = 0u; domain < n_domains; ++domain) {
            int32_t target_domain = -1;
            for (int32_t k = domain_key_ptr[domain]; k < domain_key_ptr[domain + 1u]; ++k) {
                int32_t key = domain_key[k];
                int32_t target_site = input->site_image[(size_t)op * n_sites + (size_t)keys[key].site];
                int32_t target_key = aim_local_sym_key_find(keys, n_keys, target_site, keys[key].space);
                if (target_key < 0) { free(orbit_parent); rc = AIM_ERR_UNSUPPORTED; goto cleanup; }
                int32_t candidate = key_domain[target_key];
                if (target_domain < 0) target_domain = candidate;
                else if (target_domain != candidate) { free(orbit_parent); rc = AIM_ERR_UNSUPPORTED; goto cleanup; }
            }
            if (target_domain < 0 || target_seen[target_domain] ||
                domain_orbital_count[domain] != domain_orbital_count[target_domain]) {
                free(orbit_parent); rc = AIM_ERR_UNSUPPORTED; goto cleanup;
            }
            target_seen[target_domain] = 1u;
            plan->domain_image[(size_t)op * n_domains + domain] = target_domain;
            aim_local_sym_union(orbit_parent, (int32_t)domain, target_domain);
        }
    }
    for (int32_t i = 0; i < n_ops; ++i) {
        for (int32_t j = 0; j < n_ops; ++j) {
            int32_t product = input->group_mul[(size_t)i * n_ops_size + (size_t)j];
            for (size_t domain = 0u; domain < n_domains; ++domain) {
                int32_t after_j = plan->domain_image[(size_t)j * n_domains + domain];
                int32_t after_i_j = plan->domain_image[(size_t)i * n_domains + (size_t)after_j];
                if (after_i_j != plan->domain_image[(size_t)product * n_domains + domain]) {
                    free(orbit_parent); rc = AIM_ERR_UNSUPPORTED; goto cleanup;
                }
            }
        }
    }
    uint8_t *orbit_seen = (uint8_t *)calloc(n_domains, sizeof(*orbit_seen));
    int32_t *orbit_compact = (int32_t *)malloc(n_domains * sizeof(*orbit_compact));
    if (!orbit_seen || !orbit_compact) { free(orbit_seen); free(orbit_compact); free(orbit_parent); rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t domain = 0u; domain < n_domains; ++domain) orbit_compact[domain] = -1;
    size_t n_orbits = 0u;
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        int32_t root = aim_local_sym_find(orbit_parent, (int32_t)domain);
        if (orbit_compact[root] < 0) orbit_compact[root] = (int32_t)n_orbits++;
        plan->domain_orbit[domain] = orbit_compact[root];
    }
    for (size_t domain = 0u; domain < n_domains; ++domain) orbit_seen[plan->domain_orbit[domain]] = 1u;
    free(orbit_seen); free(orbit_compact); free(orbit_parent); free(target_seen);
    target_seen = NULL;
    report.n_domains = n_domains;
    report.n_domain_orbits = n_orbits;
    report.exact_domain_permutations = 1;

    rc = aim_local_sym_site_pairs_build(input, options, &site_pairs, &n_site_pairs);
    if (rc != AIM_OK) goto cleanup;
    report.n_site_neighbor_pairs = n_site_pairs;
    rc = aim_local_sym_adjacency_build(input->n_sites, site_pairs, n_site_pairs, &site_ptr, &site_neighbor, &site_distance2);
    if (rc != AIM_OK) goto cleanup;

    rc = aim_local_sym_orbital_csc_build(input, &orbital_ao_ptr, &orbital_ao_site, &orbital_ao_real, &orbital_ao_imag);
    if (rc != AIM_OK) goto cleanup;
    site_ao_ptr = (int64_t *)calloc(n_sites + 1u, sizeof(*site_ao_ptr));
    if (!site_ao_ptr) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t ao = 0u; ao < n_ao; ++ao) ++site_ao_ptr[(size_t)input->ao_site[ao] + 1u];
    for (size_t site = 0u; site < n_sites; ++site) site_ao_ptr[site + 1u] += site_ao_ptr[site];
    site_ao = (int32_t *)malloc(n_ao * sizeof(*site_ao));
    int64_t *site_ao_next = (int64_t *)malloc(n_sites * sizeof(*site_ao_next));
    if (!site_ao || !site_ao_next) { free(site_ao_next); rc = AIM_ERR_NOMEM; goto cleanup; }
    memcpy(site_ao_next, site_ao_ptr, n_sites * sizeof(*site_ao_next));
    for (int32_t ao = 0; ao < input->n_ao; ++ao) site_ao[site_ao_next[input->ao_site[ao]]++] = ao;
    free(site_ao_next);
    for (int32_t op = 0; op < n_ops; ++op) {
        for (int32_t site = 0; site < input->n_sites; ++site) {
            int32_t image = input->site_image[(size_t)op * n_sites + (size_t)site];
            if (site_ao_ptr[(size_t)site + 1u] - site_ao_ptr[site] !=
                site_ao_ptr[(size_t)image + 1u] - site_ao_ptr[image]) { rc = AIM_ERR_UNSUPPORTED; goto cleanup; }
        }
    }

    domain_radius = (double *)malloc(n_domains * sizeof(*domain_radius));
    orbit_radius = (double *)malloc(n_orbits * sizeof(*orbit_radius));
    tail = (double *)malloc(n_domains * sizeof(*tail));
    orbit_needs_extend = (uint8_t *)malloc(n_orbits * sizeof(*orbit_needs_extend));
    site_mark = (uint32_t *)calloc(n_sites, sizeof(*site_mark));
    if (!domain_radius || !orbit_radius || !tail || !orbit_needs_extend || !site_mark) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t orbit = 0u; orbit < n_orbits; ++orbit) orbit_radius[orbit] = options->initial_support_radius;
    for (size_t domain = 0u; domain < n_domains; ++domain)
        domain_radius[domain] = orbit_radius[plan->domain_orbit[domain]];
    size_t extension_guard = 0u;
    for (;;) {
        memset(orbit_needs_extend, 0, n_orbits * sizeof(*orbit_needs_extend));
        uint32_t mark_id = 1u;
        double maximum_tail = 0.0;
        for (size_t domain = 0u; domain < n_domains; ++domain) {
            if (mark_id == 0u) { memset(site_mark, 0, n_sites * sizeof(*site_mark)); mark_id = 1u; }
            tail[domain] = aim_local_sym_domain_tail(domain, domain_radius[domain], options->operation_tolerance,
                orbital_ao_ptr, orbital_ao_site, orbital_ao_real, orbital_ao_imag,
                domain_seed_ptr, domain_seed_site, site_ptr, site_neighbor, site_distance2,
                site_mark, mark_id++, domain_orbital_ptr, domain_orbital);
            if (tail[domain] > maximum_tail) maximum_tail = tail[domain];
            if (tail[domain] > options->coefficient_tail_tolerance)
                orbit_needs_extend[plan->domain_orbit[domain]] = 1u;
        }
        if (extension_guard == 0u) report.maximum_initial_coefficient_tail = maximum_tail;
        report.maximum_final_coefficient_tail = maximum_tail;
        if (maximum_tail <= options->coefficient_tail_tolerance) break;
        int changed = 0;
        for (size_t orbit = 0u; orbit < n_orbits; ++orbit) {
            if (!orbit_needs_extend[orbit]) continue;
            if (orbit_radius[orbit] < options->maximum_support_radius) changed = 1;
        }
        if (!changed) {
            report.tail_cap_reached = 1;
            for (size_t domain = 0u; domain < n_domains; ++domain) {
                if (tail[domain] > options->coefficient_tail_tolerance &&
                    (report.first_unresolved_domain < 0 || tail[domain] > report.unresolved_coefficient_tail)) {
                    report.first_unresolved_domain = (int32_t)domain;
                    report.unresolved_support_radius = domain_radius[domain];
                    report.unresolved_coefficient_tail = tail[domain];
                }
            }
            rc = AIM_ERR_UNSUPPORTED; goto cleanup;
        }
        if (extension_guard >= options->maximum_support_extensions) {
            report.tail_cap_reached = 1;
            for (size_t domain = 0u; domain < n_domains; ++domain) {
                if (tail[domain] > options->coefficient_tail_tolerance &&
                    (report.first_unresolved_domain < 0 || tail[domain] > report.unresolved_coefficient_tail)) {
                    report.first_unresolved_domain = (int32_t)domain;
                    report.unresolved_support_radius = domain_radius[domain];
                    report.unresolved_coefficient_tail = tail[domain];
                }
            }
            rc = AIM_ERR_RANGE; goto cleanup;
        }
        for (size_t orbit = 0u; orbit < n_orbits; ++orbit) {
            if (!orbit_needs_extend[orbit] || orbit_radius[orbit] >= options->maximum_support_radius) continue;
            double next_radius = orbit_radius[orbit] + options->support_extension_step;
            if (!isfinite(next_radius) || next_radius <= orbit_radius[orbit]) { rc = AIM_ERR_RANGE; goto cleanup; }
            if (next_radius > options->maximum_support_radius) next_radius = options->maximum_support_radius;
            orbit_radius[orbit] = next_radius;
            ++report.n_support_extensions;
        }
        for (size_t domain = 0u; domain < n_domains; ++domain)
            domain_radius[domain] = orbit_radius[plan->domain_orbit[domain]];
        ++extension_guard;
    }
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        plan->domain_support_radius[domain] = domain_radius[domain];
        plan->domain_coefficient_tail[domain] = tail[domain];
    }
    /* Site -> domain CSR, deduplicated per site after Kramers-domain merges. */
    site_domain_count = (int32_t *)calloc(n_sites, sizeof(*site_domain_count));
    site_domain_ptr = (int32_t *)calloc(n_sites + 1u, sizeof(*site_domain_ptr));
    site_domain = n_keys ? (int32_t *)malloc(n_keys * sizeof(*site_domain)) : NULL;
    if (!site_domain_count || !site_domain_ptr || (n_keys && !site_domain)) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t key = 0u; key < n_keys; ++key) ++site_domain_count[keys[key].site];
    for (size_t site = 0u; site < n_sites; ++site) site_domain_ptr[site + 1u] = site_domain_ptr[site] + site_domain_count[site];
    int32_t *site_domain_next = (int32_t *)malloc(n_sites * sizeof(*site_domain_next));
    if (!site_domain_next) { rc = AIM_ERR_NOMEM; goto cleanup; }
    memcpy(site_domain_next, site_domain_ptr, n_sites * sizeof(*site_domain_next));
    for (size_t key = 0u; key < n_keys; ++key) {
        int32_t site = keys[key].site;
        site_domain[site_domain_next[site]++] = key_domain[key];
    }
    free(site_domain_next);
    int32_t compact_domains = 0;
    for (size_t site = 0u; site < n_sites; ++site) {
        int32_t begin = site_domain_ptr[site], end = site_domain_ptr[site + 1u];
        qsort(site_domain + begin, (size_t)(end - begin), sizeof(*site_domain), aim_local_sym_i32_compare);
        int32_t out = begin;
        for (int32_t i = begin; i < end; ++i)
            if (out == begin || site_domain[i] != site_domain[out - 1]) site_domain[out++] = site_domain[i];
        site_domain_count[site] = out - begin;
        if (out > begin && compact_domains != begin)
            memmove(site_domain + compact_domains, site_domain + begin, (size_t)(out - begin) * sizeof(*site_domain));
        site_domain_ptr[site] = compact_domains;
        compact_domains += out - begin;
    }
    site_domain_ptr[n_sites] = compact_domains;

    size_t edge_raw_limit = 0u;
    if (!aim_local_sym_size_mul(options->maximum_edges, n_ops_size + 1u, &edge_raw_limit)) { rc = AIM_ERR_RANGE; goto cleanup; }
    double edge_radius = aim_local_sym_radius_with_slack(options->neighbor_radius, options->operation_tolerance);
    double basin_radius = aim_local_sym_radius_with_slack(options->basin_neighbor_radius, options->operation_tolerance);
    double edge_radius2 = edge_radius * edge_radius * (1.0 + 8.0 * DBL_EPSILON);
    double basin_radius2 = basin_radius * basin_radius * (1.0 + 8.0 * DBL_EPSILON);
    for (size_t site = 0u; site < n_sites; ++site) {
        int32_t begin = site_domain_ptr[site], end = site_domain_ptr[site + 1u];
        for (int32_t i = begin; i < end; ++i) {
            for (int32_t j = i + 1; j < end; ++j) {
                int pushed = aim_local_sym_edge_push(&edges, &edge_count, &edge_capacity, edge_raw_limit,
                                                     (size_t)site_domain[i], (size_t)site_domain[j]);
                if (pushed <= 0) { rc = pushed < 0 ? AIM_ERR_NOMEM : AIM_ERR_RANGE; goto cleanup; }
            }
        }
    }
    for (size_t pair = 0u; pair < n_site_pairs; ++pair) {
        int32_t left_site = site_pairs[pair].a, right_site = site_pairs[pair].b;
        int same_basin = input->basin_label && input->basin_label[left_site] >= 0 &&
                         input->basin_label[left_site] == input->basin_label[right_site];
        int normal_edge = site_pairs[pair].distance2 <= edge_radius2;
        int basin_edge = same_basin && options->basin_neighbor_radius > options->neighbor_radius &&
                         site_pairs[pair].distance2 <= basin_radius2;
        if (!normal_edge && !basin_edge) continue;
        int32_t lb = site_domain_ptr[left_site], le = site_domain_ptr[(size_t)left_site + 1u];
        int32_t rb = site_domain_ptr[right_site], re = site_domain_ptr[(size_t)right_site + 1u];
        for (int32_t i = lb; i < le; ++i) {
            for (int32_t j = rb; j < re; ++j) {
                int pushed = aim_local_sym_edge_push(&edges, &edge_count, &edge_capacity, edge_raw_limit,
                                                     (size_t)site_domain[i], (size_t)site_domain[j]);
                if (pushed <= 0) { rc = pushed < 0 ? AIM_ERR_NOMEM : AIM_ERR_RANGE; goto cleanup; }
                if (basin_edge && !normal_edge) ++report.n_basin_guided_edge_candidates;
            }
        }
    }
    size_t base_edge_count = edge_count;
    for (int32_t op = 0; op < n_ops; ++op) {
        for (size_t edge = 0u; edge < base_edge_count; ++edge) {
            size_t image_a = (size_t)plan->domain_image[(size_t)op * n_domains + edges[edge].a];
            size_t image_b = (size_t)plan->domain_image[(size_t)op * n_domains + edges[edge].b];
            int pushed = aim_local_sym_edge_push(&edges, &edge_count, &edge_capacity, edge_raw_limit, image_a, image_b);
            if (pushed <= 0) { rc = pushed < 0 ? AIM_ERR_NOMEM : AIM_ERR_RANGE; goto cleanup; }
        }
    }
    edge_count = aim_local_sym_edges_unique(edges, edge_count);
    if (edge_count > options->maximum_edges) { rc = AIM_ERR_RANGE; goto cleanup; }
    size_t *degree = (size_t *)calloc(n_domains, sizeof(*degree));
    if (!degree) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t edge = 0u; edge < edge_count; ++edge) {
        ++degree[edges[edge].a]; ++degree[edges[edge].b];
    }
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        if (degree[domain] > report.maximum_domain_degree) report.maximum_domain_degree = degree[domain];
    }
    free(degree);
    if (report.maximum_domain_degree > options->maximum_domain_degree) { rc = AIM_ERR_RANGE; goto cleanup; }
    for (int32_t op = 0; op < n_ops; ++op) {
        for (size_t edge = 0u; edge < edge_count; ++edge) {
            size_t image_a = (size_t)plan->domain_image[(size_t)op * n_domains + edges[edge].a];
            size_t image_b = (size_t)plan->domain_image[(size_t)op * n_domains + edges[edge].b];
            if (!aim_local_sym_edge_has(edges, edge_count, image_a, image_b)) { rc = AIM_ERR_PRECISION; goto cleanup; }
        }
    }
    plan->n_edges = edge_count;
    plan->edge_domain_a = edge_count ? (size_t *)malloc(edge_count * sizeof(*plan->edge_domain_a)) : NULL;
    plan->edge_domain_b = edge_count ? (size_t *)malloc(edge_count * sizeof(*plan->edge_domain_b)) : NULL;
    if (edge_count && (!plan->edge_domain_a || !plan->edge_domain_b)) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t edge = 0u; edge < edge_count; ++edge) {
        plan->edge_domain_a[edge] = edges[edge].a;
        plan->edge_domain_b[edge] = edges[edge].b;
    }
    report.n_edges = edge_count;
    report.graph_closed_under_group = 1;

    aim_local_sym_order_item *order_items = (aim_local_sym_order_item *)calloc(n_domains, sizeof(*order_items));
    if (!order_items) { rc = AIM_ERR_NOMEM; goto cleanup; }
    for (size_t domain = 0u; domain < n_domains; ++domain) {
        order_items[domain].domain = domain;
        double count = 0.0;
        for (int32_t k = domain_key_ptr[domain]; k < domain_key_ptr[domain + 1u]; ++k) {
            int32_t site = keys[domain_key[k]].site;
            for (int axis = 0; axis < 3; ++axis)
                order_items[domain].xyz[axis] += input->site_xyz[3 * (size_t)site + (size_t)axis];
            count += 1.0;
        }
        if (count > 0.0) for (int axis = 0; axis < 3; ++axis) order_items[domain].xyz[axis] /= count;
    }
    qsort(order_items, n_domains, sizeof(*order_items), aim_local_sym_order_compare);
    for (size_t rank = 0u; rank < n_domains; ++rank) plan->domain_order[rank] = order_items[rank].domain;
    free(order_items);

    rc = aim_local_sym_domain_sites_build(input, options, domain_seed_ptr, domain_seed_site, domain_radius,
        site_ptr, site_neighbor, site_distance2, site_ao_ptr, site_ao, plan, &report);
    if (rc != AIM_OK) goto cleanup;
    /* Mapped spatial supports must match their image domains. A finite sampled operation cannot stand in for a continuous axial group. */
    for (int32_t op = 0; op < n_ops; ++op) {
        for (size_t domain = 0u; domain < n_domains; ++domain) {
            size_t target_domain = (size_t)plan->domain_image[(size_t)op * n_domains + domain];
            size_t source_sites = (size_t)(plan->domain_site_ptr[domain + 1u] - plan->domain_site_ptr[domain]);
            size_t target_sites = (size_t)(plan->domain_site_ptr[target_domain + 1u] - plan->domain_site_ptr[target_domain]);
            if (source_sites != target_sites) { rc = AIM_ERR_UNSUPPORTED; goto cleanup; }
            for (int64_t k = plan->domain_site_ptr[domain]; k < plan->domain_site_ptr[domain + 1u]; ++k) {
                int32_t source_site = (int32_t)plan->domain_site[k];
                int32_t image_site = input->site_image[(size_t)op * n_sites + (size_t)source_site];
                if (!aim_local_sym_i64_contains(plan->domain_site, plan->domain_site_ptr[target_domain],
                                                plan->domain_site_ptr[target_domain + 1u], image_site)) {
                    rc = AIM_ERR_UNSUPPORTED; goto cleanup;
                }
            }
            size_t source_aos = (size_t)(plan->domain_ao_ptr[domain + 1u] - plan->domain_ao_ptr[domain]);
            size_t target_aos = (size_t)(plan->domain_ao_ptr[target_domain + 1u] - plan->domain_ao_ptr[target_domain]);
            if (source_aos != target_aos) { rc = AIM_ERR_UNSUPPORTED; goto cleanup; }
        }
    }
    report.n_domains = n_domains;
    report.n_domain_orbits = n_orbits;
    report.maximum_site_degree = 0u;
    for (int32_t site = 0; site < input->n_sites; ++site) {
        size_t degree_site = (size_t)(site_ptr[(size_t)site + 1u] - site_ptr[site] - 1);
        if (degree_site > report.maximum_site_degree) report.maximum_site_degree = degree_site;
    }
    if (report.maximum_site_degree > options->maximum_site_degree) { rc = AIM_ERR_RANGE; goto cleanup; }
    report.exact_domain_permutations = 1;
    report.graph_closed_under_group = 1;
    *report_out = report;
    *plan_out = plan;
    plan = NULL;
    rc = AIM_OK;

cleanup:
    free(keys); free(key_for_orbital); free(parent); free(root_to_domain); free(key_domain);
    free(domain_orbital_count); free(domain_orbital_ptr); free(domain_orbital); free(domain_key_count);
    free(domain_key_ptr); free(domain_key); free(domain_seed_count); free(domain_seed_ptr); free(domain_seed_site);
    free(site_domain_count); free(site_domain_ptr); free(site_domain); free(site_ptr); free(site_neighbor);
    free(site_distance2); free(orbital_ao_ptr); free(orbital_ao_site); free(orbital_ao_real); free(orbital_ao_imag);
    free(site_ao_ptr); free(site_ao); free(domain_radius); free(orbit_radius); free(tail); free(target_seen);
    free(orbit_needs_extend); free(site_mark); free(site_pairs); free(edges);
    if (plan) aim_local_sym_domain_plan_clear(plan);
    if (rc != AIM_OK) *report_out = report;
    (void)identity;
    return rc;
}

AIM_INTERNAL void aim_local_sym_domain_plan_destroy(aim_local_sym_domain_plan *plan)
{
    aim_local_sym_domain_plan_clear(plan);
}

AIM_INTERNAL int32_t aim_local_sym_domain_plan_view(
    const aim_local_sym_domain_plan *plan, aim_local_sym_domain_view *view_out)
{
    if (!plan || !view_out) return AIM_ERR_ARG;
    memset(view_out, 0, sizeof(*view_out));
    view_out->n_domains = plan->n_domains;
    view_out->n_edges = plan->n_edges;
    view_out->n_operations = plan->n_operations;
    view_out->orbital_domain = plan->orbital_domain;
    view_out->domain_image = plan->domain_image;
    view_out->domain_orbit = plan->domain_orbit;
    view_out->domain_order = plan->domain_order;
    view_out->edge_domain_a = plan->edge_domain_a;
    view_out->edge_domain_b = plan->edge_domain_b;
    view_out->domain_support_radius = plan->domain_support_radius;
    view_out->domain_coefficient_tail = plan->domain_coefficient_tail;
    view_out->domain_site_ptr = plan->domain_site_ptr;
    view_out->domain_site = plan->domain_site;
    view_out->domain_ao_ptr = plan->domain_ao_ptr;
    view_out->domain_ao = plan->domain_ao;
    view_out->orbital_basin_hint = plan->orbital_basin_hint;
    return AIM_OK;
}
