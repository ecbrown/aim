/*
 * test_local_sym_domain.c -- exact spatial graph parity and finite-group domain closure
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition, ...) \
    do { if (!(condition)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static void local_options(aim_local_sym_domain_options *options)
{
    memset(options, 0, sizeof(*options));
    options->neighbor_radius = 1.01;
    options->initial_support_radius = 0.25;
    options->maximum_support_radius = 1.25;
    options->support_extension_step = 0.5;
    options->coefficient_tail_tolerance = 1e-12;
    options->operation_tolerance = 1e-10;
    options->maximum_support_extensions = 8u;
    options->maximum_site_neighbor_pairs = 64u;
    options->maximum_edges = 64u;
    options->maximum_site_degree = 16u;
    options->maximum_domain_degree = 16u;
    options->maximum_domain_orbitals = 8u;
    options->maximum_domain_sites = 8u;
    options->maximum_domain_aos = 16u;
}

static int test_c2_adaptive_and_kramers(void)
{
    aim_sym_op operations[2];
    memset(operations, 0, sizeof(operations));
    operations[0].R[0] = operations[0].R[4] = operations[0].R[8] = 1.0;
    operations[0].is_identity = 1;
    operations[0].inv_op = 0;
    operations[1].R[0] = operations[1].R[4] = -1.0;
    operations[1].R[8] = 1.0;
    operations[1].inv_op = 1;
    aim_sym_group group;
    memset(&group, 0, sizeof(group));
    group.n_ops = 2;
    group.op_tol = 1e-12;
    group.ops = operations;

    const double xyz[12] = {1.0, 0.0, 0.0, -1.0, 0.0, 0.0,
                            1.0, 1.0, 0.0, -1.0, -1.0, 0.0};
    const int32_t site_image[8] = {0, 1, 2, 3, 1, 0, 3, 2};
    const int32_t mul[4] = {0, 1, 1, 0};
    const int32_t orb_site[4] = {0, 1, 2, 3};
    const int32_t ao_site[4] = {0, 1, 2, 3};
    const int32_t space[4] = {0, 0, 1, 1};
    const int64_t row_ptr[5] = {0, 1, 2, 4, 6};
    const int64_t col[6] = {0, 1, 0, 2, 1, 3};
    const double coeff[6] = {0.8, 0.8, 0.6, 1.0, 0.6, 1.0};
    aim_local_sym_domain_input input;
    memset(&input, 0, sizeof(input));
    input.group = &group;
    input.group_mul = mul;
    input.n_sites = 4;
    input.n_ao = 4;
    input.n_orbitals = 4;
    input.site_xyz = xyz;
    input.orbital_site = orb_site;
    input.ao_site = ao_site;
    input.orbital_space = space;
    input.coefficient_nnz = 6;
    input.coefficient_row_ptr = row_ptr;
    input.coefficient_col = col;
    input.coefficient_real = coeff;
    input.site_image = site_image;
    aim_local_sym_domain_options options;
    local_options(&options);

    aim_local_sym_domain_plan *plan = NULL;
    aim_local_sym_domain_report report;
    CHECK(aim_local_sym_domain_plan_create(&input, &options, &plan, &report) == AIM_OK,
          "build C2-local domains with an adaptive AO tail");
    aim_local_sym_domain_view view;
    CHECK(aim_local_sym_domain_plan_view(plan, &view) == AIM_OK, "read the C2-local domain plan");
    CHECK(view.n_domains == 4u && report.n_domain_orbits == 2u && report.exact_domain_permutations,
          "C2 operations permute two separate equivalent domain pairs");
    CHECK(view.domain_image[4u + 0u] == 1 && view.domain_image[4u + 1u] == 0 &&
          view.domain_image[4u + 2u] == 3 && view.domain_image[4u + 3u] == 2,
          "C2 domain image map is the exact site permutation");
    size_t reference_edges = 0u;
    for (size_t a = 0u; a < 4u; ++a) {
        for (size_t b = a + 1u; b < 4u; ++b) {
            double dx = xyz[3u * a] - xyz[3u * b];
            double dy = xyz[3u * a + 1u] - xyz[3u * b + 1u];
            double dz = xyz[3u * a + 2u] - xyz[3u * b + 2u];
            if (dx * dx + dy * dy + dz * dz > options.neighbor_radius * options.neighbor_radius) continue;
            size_t da = (size_t)view.orbital_domain[a], db = (size_t)view.orbital_domain[b];
            if (da > db) { size_t swap = da; da = db; db = swap; }
            int found = 0;
            for (size_t edge = 0u; edge < view.n_edges; ++edge)
                if (view.edge_domain_a[edge] == da && view.edge_domain_b[edge] == db) found = 1;
            CHECK(found, "cell-list neighbor edge matches the all-pairs reference");
            ++reference_edges;
        }
    }
    CHECK(reference_edges == view.n_edges && view.n_edges == 2u,
          "cell-list graph has exactly the small all-pairs edge set");
    CHECK(report.maximum_initial_coefficient_tail > 0.59 && report.maximum_final_coefficient_tail < 1e-12 &&
          report.n_support_extensions == 2u && fabs(view.domain_support_radius[0] - view.domain_support_radius[1]) < 1e-15,
          "adaptive support extends a whole symmetry orbit by equal radius and removes its coefficient tail");
    CHECK(view.domain_site_ptr[1] - view.domain_site_ptr[0] == 2 &&
          view.domain_site[view.domain_site_ptr[0]] == 0 && view.domain_site[view.domain_site_ptr[0] + 1] == 2,
          "AO support sites follow the localized coefficient and bounded spatial neighborhood");
    aim_local_sym_domain_plan_destroy(plan);

    options.maximum_support_radius = options.initial_support_radius;
    plan = NULL;
    CHECK(aim_local_sym_domain_plan_create(&input, &options, &plan, &report) == AIM_ERR_UNSUPPORTED && plan == NULL &&
          report.tail_cap_reached && report.first_unresolved_domain >= 0 && report.unresolved_coefficient_tail > 0.59,
          "an unresolved localization tail reports its domain and radius instead of returning false closure");
    options.maximum_support_radius = 1.25;

    const int32_t basin_label[4] = {0, 1, 0, 1};
    const int32_t basin_image[4] = {0, 1, 1, 0};
    input.basin_label = basin_label;
    input.n_basins = 2;
    input.basin_image = basin_image;
    options.neighbor_radius = 0.5;
    options.basin_neighbor_radius = 1.1;
    plan = NULL;
    CHECK(aim_local_sym_domain_plan_create(&input, &options, &plan, &report) == AIM_OK,
          "build a same-basin guided local graph under exact basin images");
    CHECK(aim_local_sym_domain_plan_view(plan, &view) == AIM_OK && view.n_edges == 2u &&
          report.basin_guidance_used && report.n_basin_guided_edge_candidates == 2u &&
          view.orbital_basin_hint[0] == 0 && view.orbital_basin_hint[1] == 1,
          "AIM basin hints add the group-closed extended neighbor edges");
    aim_local_sym_domain_plan_destroy(plan);

    const int64_t kramers[4] = {1, 0, -1, -1};
    input.kramers_partner = kramers;
    options.initial_support_radius = 0.25;
    options.neighbor_radius = 1.01;
    options.basin_neighbor_radius = 0.0;
    input.basin_label = NULL;
    input.n_basins = 0;
    input.basin_image = NULL;
    plan = NULL;
    CHECK(aim_local_sym_domain_plan_create(&input, &options, &plan, &report) == AIM_OK,
          "build Kramers-closed local domains");
    CHECK(aim_local_sym_domain_plan_view(plan, &view) == AIM_OK && view.n_domains == 3u &&
          report.n_kramers_domain_merges == 1u && view.orbital_domain[0] == view.orbital_domain[1],
          "Kramers partners share a support domain while other spatial images stay distinct");
    CHECK(view.domain_image[3u + 0u] == 0 && view.domain_image[3u + 1u] == 2 &&
          view.domain_image[3u + 2u] == 1,
          "Kramers quotient domains still carry a complete group permutation");
    aim_local_sym_domain_plan_destroy(plan);
    return 0;
}

static int test_d3_nonabelian_domain_orbit(void)
{
    aim_sym_op operations[6];
    memset(operations, 0, sizeof(operations));
    const double root3half = 0.86602540378443864676;
    for (int32_t op = 0; op < 6; ++op) {
        int32_t a = op % 3;
        int32_t reflection = op / 3;
        double angle = (2.0 * 3.14159265358979323846 * (double)a) / 3.0;
        double c = cos(angle), s = sin(angle);
        operations[op].R[0] = c;
        operations[op].R[1] = reflection ? s : -s;
        operations[op].R[3] = s;
        operations[op].R[4] = reflection ? -c : c;
        operations[op].R[8] = 1.0;
        operations[op].is_identity = op == 0;
        operations[op].inv_op = reflection ? op : (a == 1 ? 2 : (a == 2 ? 1 : 0));
    }
    aim_sym_group group;
    memset(&group, 0, sizeof(group));
    group.n_ops = 6;
    group.op_tol = 1e-10;
    group.ops = operations;
    const double xyz[9] = {1.0, 0.0, 0.0, -0.5, root3half, 0.0, -0.5, -root3half, 0.0};
    int32_t mul[36], image[18];
    for (int32_t i = 0; i < 6; ++i) {
        int32_t a = i % 3, b = i / 3;
        for (int32_t j = 0; j < 6; ++j) {
            int32_t c = j % 3, d = j / 3;
            int32_t out_a = (a + (b ? -c : c)) % 3;
            if (out_a < 0) out_a += 3;
            int32_t out_b = (b + d) % 2;
            mul[6 * i + j] = out_a + 3 * out_b;
        }
        for (int32_t site = 0; site < 3; ++site) {
            int32_t mapped = b ? a - site : a + site;
            mapped %= 3;
            if (mapped < 0) mapped += 3;
            image[3 * i + site] = mapped;
        }
    }
    const int32_t orb_site[3] = {0, 1, 2}, ao_site[3] = {0, 1, 2}, space[3] = {0, 0, 0};
    const int64_t row_ptr[4] = {0, 1, 2, 3}, col[3] = {0, 1, 2};
    const double coeff[3] = {1.0, 1.0, 1.0};
    aim_local_sym_domain_input input;
    memset(&input, 0, sizeof(input));
    input.group = &group;
    input.group_mul = mul;
    input.n_sites = 3; input.n_ao = 3; input.n_orbitals = 3;
    input.site_xyz = xyz; input.orbital_site = orb_site; input.ao_site = ao_site; input.orbital_space = space;
    input.coefficient_nnz = 3; input.coefficient_row_ptr = row_ptr; input.coefficient_col = col;
    input.coefficient_real = coeff; input.site_image = image;
    aim_local_sym_domain_options options;
    local_options(&options);
    options.neighbor_radius = 1.8;
    options.initial_support_radius = 0.0;
    options.maximum_support_radius = 0.0;
    options.support_extension_step = 0.25;
    aim_local_sym_domain_plan *plan = NULL;
    aim_local_sym_domain_report report;
    CHECK(aim_local_sym_domain_plan_create(&input, &options, &plan, &report) == AIM_OK,
          "build full D3 domains without Abelianizing the operation set");
    aim_local_sym_domain_view view;
    CHECK(aim_local_sym_domain_plan_view(plan, &view) == AIM_OK && view.n_domains == 3u &&
          report.n_domain_orbits == 1u && report.exact_domain_permutations,
          "one D3 orbit retains three separate local domains");
    CHECK(view.n_edges == 3u && report.graph_closed_under_group,
          "the triangular neighbor graph is closed under all six D3 operations");
    for (size_t op = 0u; op < 6u; ++op) {
        for (size_t domain = 0u; domain < 3u; ++domain) {
            int32_t image_domain = view.domain_image[op * 3u + domain];
            CHECK(image_domain >= 0 && image_domain < 3,
                  "every non-Abelian operation maps each local domain to one exact image domain");
        }
    }
    aim_local_sym_domain_plan_destroy(plan);
    return 0;
}

int main(void)
{
    if (test_c2_adaptive_and_kramers() != 0) return 1;
    if (test_d3_nonabelian_domain_orbit() != 0) return 1;
    puts("localized symmetry-domain tests passed");
    return 0;
}
