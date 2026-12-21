/*
 * test_h5_graph_refine.c — Early /aim/molecular_graph, Subset Refine, Cartesian/Angular IAS,
 *                          Cartesian NO/Field Grid & Cube Export, Symmetric .aimh5<->.wfx<->.json,
 *                          and Pure-C17 Scene (.js, .json, .svg, ECMA-363 .u3d) Verification.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#  include <process.h>
#  define AIM_T_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_T_PID() ((int)getpid())
#endif

#ifdef AIM_HAVE_HDF5
#  include <hdf5.h>

static int read_ias_points(hid_t group, const char *dataset, double *out)
{
    hid_t d = H5Dopen2(group, dataset, H5P_DEFAULT);
    if (d < 0) return 0;
    hid_t space = H5Dget_space(d);
    hsize_t dims[2] = {0};
    int ok = space >= 0 && H5Sget_simple_extent_ndims(space) == 2 &&
             H5Sget_simple_extent_dims(space, dims, NULL) == 2 && dims[0] == 768 && dims[1] == 3 &&
             H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0;
    if (space >= 0) H5Sclose(space);
    H5Dclose(d);
    return ok;
}

static int check_ias(const char *path, const double *origin)
{
    hid_t f = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) return 0;
    hid_t g = H5Gopen2(f, "/molecules/root/aim/ias", H5P_DEFAULT);
    double xyz[768 * 3], ang[768 * 3], normals[768 * 3];
    int ok = g >= 0 && read_ias_points(g, "ias_xyz", xyz) &&
             read_ias_points(g, "ias_theta_phi_r", ang) && read_ias_points(g, "ias_normals_xyz", normals);
    for (size_t q = 0; ok && q < 768; ++q) {
        const double *p = xyz + 3u * q, *a = ang + 3u * q, *n = normals + 3u * q;
        const double rxy = a[2] * sin(a[0]);
        ok = hypot(hypot(n[0], n[1]), n[2]) > 0.0 &&
             fabs(p[0] - origin[0] - rxy * cos(a[1])) < 1e-12 &&
             fabs(p[1] - origin[1] - rxy * sin(a[1])) < 1e-12 &&
             fabs(p[2] - origin[2] - a[2] * cos(a[0])) < 1e-12;
    }
    if (g >= 0) H5Gclose(g);
    H5Fclose(f);
    return ok;
}

struct graph_write_fault {
    const char *path, *backup;
    int state;
};

static void hide_graph_file(const aim_progress_event *event, void *user)
{
    struct graph_write_fault *fault = user;
    if (strcmp(event->phase, "paths") != 0) return;
    if (event->step_done == 0 && fault->state == 0 && rename(fault->path, fault->backup) == 0) {
        fault->state = 1;
    } else if (event->step_done == 1 && fault->state == 1 && rename(fault->backup, fault->path) == 0) {
        fault->state = 2;
    }
}
#endif

static uint32_t scene_le32(const unsigned char *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static uint64_t scene_le64(const unsigned char *p)
{
    return (uint64_t)scene_le32(p) | ((uint64_t)scene_le32(p + 4) << 32);
}

typedef struct scene_u3d_block {
    uint32_t type;
    uint32_t data_size;
    uint32_t metadata_size;
    size_t data_offset;
    size_t next_offset;
} scene_u3d_block;

typedef struct scene_u3d_node {
    char name[64];
    char parent[64];
    char resource[64];
    int kind; /* 1=GroupNode, 2=ModelNode */
} scene_u3d_node;

typedef struct scene_u3d_resource {
    char name[64];
    uint32_t n_positions;
    uint32_t n_faces;
    int has_base;
    int has_continuation;
} scene_u3d_resource;

typedef struct scene_u3d_expected_component {
    char name[64];
    char resource[64];
    char parent[64];
    uint32_t n_positions;
    uint32_t n_faces;
} scene_u3d_expected_component;

static int scene_u3d_block_at(const unsigned char *data, size_t size, size_t offset, scene_u3d_block *block)
{
    if (offset > size || size - offset < 12u) return 0;
    block->type = scene_le32(data + offset);
    block->data_size = scene_le32(data + offset + 4u);
    block->metadata_size = scene_le32(data + offset + 8u);
    block->data_offset = offset + 12u;
    const size_t data_padding = (4u - (block->data_size & 3u)) & 3u;
    const size_t metadata_padding = (4u - (block->metadata_size & 3u)) & 3u;
    if ((size_t)block->data_size > size - block->data_offset || data_padding > size - block->data_offset - block->data_size) return 0;
    size_t metadata_offset = block->data_offset + (size_t)block->data_size + data_padding;
    if ((size_t)block->metadata_size > size - metadata_offset || metadata_padding > size - metadata_offset - block->metadata_size) return 0;
    block->next_offset = metadata_offset + (size_t)block->metadata_size + metadata_padding;
    return 1;
}

static int scene_u3d_read_string(const unsigned char *data, size_t end, size_t *offset, char *out, size_t out_size)
{
    if (*offset > end || end - *offset < 2u) return 0;
    uint16_t length = (uint16_t)((uint16_t)data[*offset] | ((uint16_t)data[*offset + 1u] << 8));
    *offset += 2u;
    if ((size_t)length >= out_size || (size_t)length > end - *offset) return 0;
    memcpy(out, data + *offset, length);
    out[length] = '\0';
    *offset += length;
    return 1;
}

static scene_u3d_resource *scene_u3d_find_resource(scene_u3d_resource *resources, size_t count, const char *name)
{
    for (size_t i = 0; i < count; ++i) if (strcmp(resources[i].name, name) == 0) return &resources[i];
    return NULL;
}

static scene_u3d_node *scene_u3d_find_node(scene_u3d_node *nodes, size_t count, const char *name)
{
    for (size_t i = 0; i < count; ++i) if (strcmp(nodes[i].name, name) == 0) return &nodes[i];
    return NULL;
}

static int scene_u3d_expected_init(scene_u3d_expected_component *item, const char *name, const char *resource,
                                   const char *parent)
{
    int n = snprintf(item->name, sizeof(item->name), "%s", name);
    int r = snprintf(item->resource, sizeof(item->resource), "%s", resource);
    int p = snprintf(item->parent, sizeof(item->parent), "%s", parent);
    return n >= 0 && (size_t)n < sizeof(item->name) && r >= 0 && (size_t)r < sizeof(item->resource) &&
           p >= 0 && (size_t)p < sizeof(item->parent);
}

static int scene_u3d_expected_add(scene_u3d_expected_component *item, uint32_t positions, uint32_t faces)
{
    if (positions > UINT32_MAX - item->n_positions || faces > UINT32_MAX - item->n_faces) return 0;
    item->n_positions += positions;
    item->n_faces += faces;
    return 1;
}

static int scene_u3d_check_u3d(const char *path, const aim_scene *scene)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    int ok = 0;
    unsigned char *data = NULL;
    scene_u3d_node *nodes = NULL;
    scene_u3d_resource *resources = NULL;
    scene_u3d_expected_component *expected = NULL;
    size_t size = 0, top_blocks = 0, node_count = 0, resource_count = 0;
    if (fseek(fp, 0, SEEK_END) != 0) goto done;
    long file_length = ftell(fp);
    if (file_length < 44 || fseek(fp, 0, SEEK_SET) != 0) goto done;
    size = (size_t)file_length;
    data = (unsigned char *)malloc(size);
    if (!data || fread(data, 1, size, fp) != size) goto done;
    if (scene_le32(data) != 0x00443355u || scene_le32(data + 4u) != 32u || scene_le32(data + 8u) != 0u ||
        data[12] != 0xffu || data[13] != 0xffu || scene_le32(data + 16u) != 12u ||
        scene_le64(data + 24u) != (uint64_t)size || scene_le32(data + 32u) != 106u) goto done;
    uint32_t declaration_size = scene_le32(data + 20u);
    if (declaration_size < 44u || declaration_size > size || (declaration_size & 3u)) goto done;
    for (size_t offset = 0; offset < size;) {
        scene_u3d_block block;
        if (!scene_u3d_block_at(data, size, offset, &block) || block.metadata_size != 0u) goto done;
        ++top_blocks;
        offset = block.next_offset;
        if (offset == size) break;
    }
    if (!top_blocks || scene_le32(data) != 0x00443355u) goto done;
    nodes = (scene_u3d_node *)calloc(top_blocks, sizeof(*nodes));
    resources = (scene_u3d_resource *)calloc(top_blocks, sizeof(*resources));
    if (!nodes || !resources) goto done;
    for (size_t offset = 0; offset < declaration_size;) {
        scene_u3d_block outer;
        if (!scene_u3d_block_at(data, declaration_size, offset, &outer) || outer.metadata_size != 0u) goto done;
        if (offset == 0) {
            if (outer.type != 0x00443355u || outer.next_offset != 44u) goto done;
            offset = outer.next_offset;
            continue;
        }
        if (outer.type != 0xffffff14u) goto done;
        size_t p = outer.data_offset, end = outer.data_offset + outer.data_size;
        char chain_name[64];
        if (!scene_u3d_read_string(data, end, &p, chain_name, sizeof(chain_name)) || end - p < 8u) goto done;
        uint32_t chain_type = scene_le32(data + p); p += 4u;
        uint32_t attributes = scene_le32(data + p); p += 4u;
        if (attributes != 0u) goto done;
        while ((p - outer.data_offset) & 3u) {
            if (p >= end || data[p++] != 0u) goto done;
        }
        if (end - p < 4u || scene_le32(data + p) != 1u) goto done;
        p += 4u;
        scene_u3d_block inner;
        if (!scene_u3d_block_at(data, end, p, &inner) || inner.next_offset != end || inner.metadata_size != 0u) goto done;
        size_t q = inner.data_offset, inner_end = inner.data_offset + inner.data_size;
        if (inner.type == 0xffffff21u || inner.type == 0xffffff22u || inner.type == 0xffffff23u ||
            inner.type == 0xffffff24u) {
            if (chain_type != 0u || node_count >= top_blocks) goto done;
            scene_u3d_node *node = &nodes[node_count];
            if (!scene_u3d_read_string(data, inner_end, &q, node->name, sizeof(node->name)) || inner_end - q < 4u) goto done;
            uint32_t nparents = scene_le32(data + q); q += 4u;
            if (nparents != 1u || !scene_u3d_read_string(data, inner_end, &q, node->parent, sizeof(node->parent)) ||
                inner_end - q < 64u) goto done;
            q += 64u;
            if (inner.type == 0xffffff22u) {
                node->kind = 2;
                if (!scene_u3d_read_string(data, inner_end, &q, node->resource, sizeof(node->resource)) ||
                    inner_end - q != 4u || scene_le32(data + q) != 3u) goto done;
            } else if (inner.type == 0xffffff21u) {
                node->kind = 1;
                if (q != inner_end) goto done;
            } else {
                if (strcmp(chain_name, node->name) != 0) goto done;
                offset = outer.next_offset;
                continue;
            }
            if (strcmp(chain_name, node->name) != 0 || scene_u3d_find_node(nodes, node_count, node->name)) goto done;
            ++node_count;
        } else if (inner.type == 0xffffff31u) {
            if (chain_type != 1u || resource_count >= top_blocks) goto done;
            char resource_name[64];
            if (!scene_u3d_read_string(data, inner_end, &q, resource_name, sizeof(resource_name)) ||
                scene_u3d_find_resource(resources, resource_count, resource_name)) goto done;
            scene_u3d_resource *resource = &resources[resource_count++];
            (void)snprintf(resource->name, sizeof(resource->name), "%s", resource_name);
            resource->has_base = 1;
            if (strcmp(chain_name, resource_name) != 0) goto done;
        } else {
            if (chain_type != 0u || strcmp(chain_name, "") == 0) goto done;
        }
        offset = outer.next_offset;
    }
    for (size_t offset = declaration_size; offset < size;) {
        scene_u3d_block outer;
        if (!scene_u3d_block_at(data, size, offset, &outer) || outer.metadata_size != 0u) goto done;
        if (outer.type == 0xffffff15u) {
            if (outer.data_size != 4u || scene_le32(data + outer.data_offset) != 1u) goto done;
        } else if (outer.type == 0xffffff3bu) {
            size_t p = outer.data_offset, end = outer.data_offset + outer.data_size;
            char resource_name[64];
            if (!scene_u3d_read_string(data, end, &p, resource_name, sizeof(resource_name)) || end - p < 28u) goto done;
            scene_u3d_resource *resource = scene_u3d_find_resource(resources, resource_count, resource_name);
            if (!resource || resource->has_continuation || scene_le32(data + p) != 0u) goto done;
            p += 4u;
            uint32_t nfaces = scene_le32(data + p); p += 4u;
            uint32_t npositions = scene_le32(data + p); p += 4u;
            if (!nfaces || !npositions) goto done;
            for (int k = 0; k < 4; ++k) {
                if (scene_le32(data + p) != 0u) goto done;
                p += 4u;
            }
            uint64_t required = (uint64_t)npositions * 12u + (uint64_t)nfaces * 16u;
            if (required != (uint64_t)(end - p)) goto done;
            for (uint32_t i = 0; i < npositions; ++i) {
                for (int axis = 0; axis < 3; ++axis) {
                    uint32_t bits = scene_le32(data + p);
                    float value;
                    memcpy(&value, &bits, sizeof(value));
                    if (!isfinite(value)) goto done;
                    p += 4u;
                }
            }
            for (uint32_t i = 0; i < nfaces; ++i) {
                if (scene_le32(data + p) != 0u || scene_le32(data + p + 4u) >= npositions ||
                    scene_le32(data + p + 8u) >= npositions || scene_le32(data + p + 12u) >= npositions) goto done;
                p += 16u;
            }
            resource->n_positions = npositions;
            resource->n_faces = nfaces;
            resource->has_continuation = 1;
        } else {
            goto done;
        }
        offset = outer.next_offset;
    }
    for (size_t i = 0; i < node_count; ++i) {
        const scene_u3d_node *node = &nodes[i];
        if (node->parent[0] && (!scene_u3d_find_node(nodes, node_count, node->parent) ||
                                scene_u3d_find_node(nodes, node_count, node->parent)->kind != 1)) goto done;
        if (node->kind == 2) {
            scene_u3d_resource *resource = scene_u3d_find_resource(resources, resource_count, node->resource);
            if (!resource || !resource->has_base || !resource->has_continuation) goto done;
        }
    }
    for (size_t i = 0; i < resource_count; ++i) if (!resources[i].has_continuation) goto done;
    if (!scene) {
        ok = size == 44u && declaration_size == 44u && node_count == 0u && resource_count == 0u;
        goto done;
    }
    const size_t fixed_count = 7u;
    if ((size_t)scene->n_basin_attractors > SIZE_MAX - fixed_count ||
        (size_t)scene->n_meshes > SIZE_MAX - fixed_count - (size_t)scene->n_basin_attractors) goto done;
    const size_t basin_start = fixed_count;
    const size_t ias_start = basin_start + (size_t)scene->n_basin_attractors;
    const size_t expected_count = ias_start + (size_t)scene->n_meshes;
    if (expected_count > SIZE_MAX / sizeof(*expected)) goto done;
    expected = (scene_u3d_expected_component *)calloc(expected_count, sizeof(*expected));
    if (!expected) goto done;
    static const char *names[7] = {"Nuclei", "CriticalPoints", "BondPaths", "GradientFlow", "Contours",
                                   "FiniteLaplacianCandidates", "CertifiedSymmetryPlanes"};
    static const char *resources_names[7] = {"NucleiMesh", "CriticalPointsMesh", "BondPathsMesh", "GradientFlowMesh",
                                             "ContoursMesh", "FiniteLaplacianCandidateMesh", "SymmetryPlaneMesh"};
    for (size_t i = 0; i < fixed_count; ++i) {
        if (!scene_u3d_expected_init(&expected[i], names[i], resources_names[i], "MolecularGraph")) goto done;
    }
    for (int32_t i = 0; i < scene->n_basin_attractors; ++i) {
        char node_name[48], resource_name[48];
        (void)snprintf(node_name, sizeof(node_name), "Basin Section %d", i + 1);
        (void)snprintf(resource_name, sizeof(resource_name), "BasinSection%d", i + 1);
        if (!scene_u3d_expected_init(&expected[basin_start + (size_t)i], node_name, resource_name, "BasinSections2D")) goto done;
    }
    for (int32_t i = 0; i < scene->n_meshes; ++i) {
        char node_name[48], resource_name[48];
        (void)snprintf(node_name, sizeof(node_name), "IAS Surface %d", i + 1);
        (void)snprintf(resource_name, sizeof(resource_name), "IASMesh%d", i + 1);
        if (!scene_u3d_expected_init(&expected[ias_start + (size_t)i], node_name, resource_name, "IAS")) goto done;
    }
    for (int32_t i = 0; i < scene->n_atoms; ++i) if (!scene_u3d_expected_add(&expected[0], 6u, 8u)) goto done;
    for (int32_t i = 0; i < scene->n_cps; ++i) {
        const aim_scene_cp *cp = &scene->cps[i];
        int overlap = 0;
        if (cp->signature == -3) {
            for (int32_t atom = 0; atom < scene->n_atoms; ++atom) {
                double dx = cp->xyz[0] - scene->atom_xyz[3 * atom];
                double dy = cp->xyz[1] - scene->atom_xyz[3 * atom + 1];
                double dz = cp->xyz[2] - scene->atom_xyz[3 * atom + 2];
                if (hypot(hypot(dx, dy), dz) < 0.12) { overlap = 1; break; }
            }
        }
        if (!overlap && !scene_u3d_expected_add(&expected[1], 6u, 8u)) goto done;
    }
    for (int32_t i = 0; i < scene->n_lines; ++i) {
        const aim_scene_polyline *line = &scene->lines[i];
        size_t index = line->kind == AIM_SCENE_LINE_BOND_PATH   ? 2u
                       : line->kind == AIM_SCENE_LINE_GRAD_FLOW ? 3u
                                                                : 4u;
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double *p = scene->line_pts_xyz + 3 * (line->pt_offset + k - 1);
            if (p[0] == p[3] && p[1] == p[4] && p[2] == p[5]) continue;
            if (!scene_u3d_expected_add(&expected[index], 8u, 8u)) goto done;
        }
    }
    for (int32_t i = 0; i < scene->n_lone_pair_candidates; ++i) {
        if (!scene_u3d_expected_add(&expected[5], 6u, 8u)) goto done;
    }
    for (int32_t i = 0; i < scene->n_symmetry_planes; ++i) {
        if (!scene_u3d_expected_add(&expected[6], 4u, 2u)) goto done;
    }
    for (int32_t section_index = 0; section_index < scene->n_basin_sections; ++section_index) {
        const aim_scene_basin_section *section = &scene->basin_sections[section_index];
        for (int32_t row = 0; row + 1 < section->rows; ++row) {
            for (int32_t column = 0; column + 1 < section->columns; ++column) {
                size_t i00 = (size_t)row * (size_t)section->columns + (size_t)column;
                int32_t owner = section->owners[i00];
                if (owner < 0 || section->owners[i00 + 1u] != owner ||
                    section->owners[i00 + (size_t)section->columns] != owner ||
                    section->owners[i00 + (size_t)section->columns + 1u] != owner) continue;
                if (!scene_u3d_expected_add(&expected[basin_start + (size_t)owner], 4u, 2u)) goto done;
            }
        }
    }
    for (int32_t i = 0; i < scene->n_meshes; ++i) {
        if (!scene_u3d_expected_add(&expected[ias_start + (size_t)i], (uint32_t)scene->meshes[i].n_verts,
                                    (uint32_t)scene->meshes[i].n_tris)) goto done;
    }
    size_t expected_models = 0, expected_resources = 0, expected_groups = 0;
    int has_geometry = 0, has_basins = 0, has_ias = 0;
    for (size_t i = 0; i < expected_count; ++i) {
        if (!expected[i].n_faces) continue;
        has_geometry = 1;
        ++expected_models;
        ++expected_resources;
        if (i >= basin_start && i < ias_start) has_basins = 1;
        if (i >= ias_start) has_ias = 1;
        scene_u3d_node *node = scene_u3d_find_node(nodes, node_count, expected[i].name);
        scene_u3d_resource *resource = scene_u3d_find_resource(resources, resource_count, expected[i].resource);
        if (!node || node->kind != 2 || strcmp(node->resource, expected[i].resource) != 0 ||
            strcmp(node->parent, expected[i].parent) != 0 || !resource || resource->n_positions != expected[i].n_positions ||
            resource->n_faces != expected[i].n_faces) goto done;
    }
    if (has_geometry) {
        expected_groups = 1u + (size_t)has_basins + (size_t)has_ias;
        scene_u3d_node *root = scene_u3d_find_node(nodes, node_count, "MolecularGraph");
        if (!root || root->kind != 1 || root->parent[0]) goto done;
        if (has_basins) {
            scene_u3d_node *group = scene_u3d_find_node(nodes, node_count, "BasinSections2D");
            if (!group || group->kind != 1 || strcmp(group->parent, "MolecularGraph") != 0) goto done;
        }
        if (has_ias) {
            scene_u3d_node *group = scene_u3d_find_node(nodes, node_count, "IAS");
            if (!group || group->kind != 1 || strcmp(group->parent, "MolecularGraph") != 0) goto done;
        }
    }
    ok = node_count == expected_models + expected_groups && resource_count == expected_resources;
done:
    free(data);
    free(nodes);
    free(resources);
    free(expected);
    fclose(fp);
    return ok;
}

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static int same_file_bytes(const char *left, const char *right)
{
    FILE *a = fopen(left, "rb"), *b = fopen(right, "rb");
    int equal = a && b;
    if (equal) {
        int ca, cb;
        do {
            ca = fgetc(a);
            cb = fgetc(b);
        } while (ca == cb && ca != EOF);
        equal = ca == cb && !ferror(a) && !ferror(b);
    }
    if (a) fclose(a);
    if (b) fclose(b);
    return equal;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create context")) return 1;

    /* Compact 3-AO polar LiH GTO so full workflow (graph, subset refine, grid, convert, scenes) runs fast */
    const double z_lih[2] = {3.0, 1.0};
    const double xyz_lih[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.0};
    const int32_t sh_at[3] = {0, 0, 1};
    const int32_t sh_l[3]  = {0, 0, 0};
    const int32_t sh_np[3] = {1, 1, 1};
    const double exps[3]   = {7.90, 0.55, 0.42};
    const double cfs[3]    = {1.0,  1.0,  1.0};
    const double occ[2]    = {2.0,  2.0};
    const double C_mo[6]   = {0.99, 0.01, 0.0, -0.22, 0.45, 0.87};

    aim_wfn *w0 = aim_wfn_create_gto(2, z_lih, xyz_lih, 3, sh_at, sh_l, sh_np, exps, cfs, 0, 1, 2, occ, C_mo);
    if (!expect(w0 != NULL, "seed wfn")) return 1;
    double S[9];
    aim_md_int1e(w0, S, NULL, NULL);
    aim_wfn_destroy(w0);

    double Co[6];
    memcpy(Co, C_mo, sizeof(Co));
    for (int m = 0; m < 2; ++m) {
        if (m == 1) {
            double ov = 0.0;
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) ov += Co[i] * S[3 * i + j] * Co[3 + j];
            for (int i = 0; i < 3; ++i) Co[3 + i] -= ov * Co[i];
        }
        double n2 = 0.0;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) n2 += Co[3 * m + i] * S[3 * i + j] * Co[3 * m + j];
        double inv = 1.0 / sqrt(n2);
        for (int i = 0; i < 3; ++i) Co[3 * m + i] *= inv;
    }
    aim_wfn *wfn = aim_wfn_create_gto(2, z_lih, xyz_lih, 3, sh_at, sh_l, sh_np, exps, cfs, 0, 1, 2, occ, Co);
    if (!expect(wfn != NULL && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK, "create normalized LiH")) return 1;

    /* 1. Pure-C17 Scene Trace & Exporters (.json, .js, .svg, binary ECMA-363 .u3d) */
    aim_scene sc;
    if (!expect(aim_scene_build(ctx, wfn, "LiH Scene", AIM_SCENE_ALL_WITH_BASINS_AND_SYMMETRY_AND_LONE_PAIRS, &sc) == AIM_OK &&
                sc.n_atoms == 2 && sc.n_cps >= 3 && sc.n_lines >= 2 && sc.n_meshes >= 1,
                "build complete AIM scene with CPs, bond paths, flow lines, IAS mesh & contours")) {
        return 1;
    }
    int32_t n_contours = 0, max_contour_pts = 0;
    double max_contour_step = 0.0;
    for (int32_t i = 0; i < sc.n_lines; ++i) {
        const aim_scene_polyline *line = &sc.lines[i];
        if (line->kind != AIM_SCENE_LINE_CONTOUR) continue;
        ++n_contours;
        if (line->n_pts > max_contour_pts) max_contour_pts = line->n_pts;
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double *a = sc.line_pts_xyz + 3 * (line->pt_offset + k - 1);
            const double *b = a + 3;
            const double step = hypot(hypot(b[0] - a[0], b[1] - a[1]), b[2] - a[2]);
            if (step > max_contour_step) max_contour_step = step;
        }
    }
    if (!expect(n_contours > 0 && max_contour_pts > 20 && max_contour_step < 0.08,
                "scene contours are stitched and resolve the 193-point plane grid")) {
        aim_scene_free(&sc);
        return 1;
    }
    const int pid = AIM_T_PID();
    char p_js[512], p_json[512], p_svg[512], p_u3d[512];
    snprintf(p_js, sizeof(p_js), "%s/scene_%d.js", AIM_BINARY_DIR, pid);
    snprintf(p_json, sizeof(p_json), "%s/scene_%d.json", AIM_BINARY_DIR, pid);
    snprintf(p_svg, sizeof(p_svg), "%s/scene_%d.svg", AIM_BINARY_DIR, pid);
    snprintf(p_u3d, sizeof(p_u3d), "%s/scene_%d.u3d", AIM_BINARY_DIR, pid);
    if (!expect(aim_scene_export_web_js(&sc, "lih", 0, p_js) == AIM_OK &&
                aim_scene_export_json(&sc, p_json) == AIM_OK &&
                aim_scene_export_svg(&sc, p_svg) == AIM_OK &&
                aim_scene_export_u3d(&sc, p_u3d) == AIM_OK,
                "export .js, .json, .svg, and .u3d scene assets")) {
        return 1;
    }
    if (!expect(scene_u3d_check_u3d(p_u3d, &sc), "parse signed U3D header, named layers, and every triangle index")) {
        return 1;
    }
    aim_scene invalid = sc;
    invalid.total_line_pts = 0;
    if (!expect(aim_scene_export_json(&invalid, p_json) == AIM_ERR_ARG &&
                    aim_scene_export_web_js(&invalid, "lih", 1, p_js) == AIM_ERR_ARG &&
                    aim_scene_export_svg(&invalid, p_svg) == AIM_ERR_ARG &&
                    aim_scene_export_u3d(&invalid, p_u3d) == AIM_ERR_ARG && scene_u3d_check_u3d(p_u3d, &sc),
                "reject out-of-bounds line indices before opening outputs")) {
        return 1;
    }
    aim_scene empty = {0};
    if (!expect(aim_scene_export_u3d(&empty, p_u3d) == AIM_OK && scene_u3d_check_u3d(p_u3d, NULL),
                "empty U3D scene contains no invented geometry")) {
        return 1;
    }
    remove(p_js); remove(p_json); remove(p_svg); remove(p_u3d);
    aim_scene_free(&sc);

    /* Structured-only files remain readable without a native image or HDF5. */
    char legacy[512];
    snprintf(legacy, sizeof(legacy), "%s/structured_%d.json", AIM_BINARY_DIR, pid);
    const double norm = pow(2.0 / acos(-1.0), 0.75);
    for (int complex_mo = 0; complex_mo <= 1; ++complex_mo) {
        FILE *legacy_fp = fopen(legacy, "wb");
        if (!expect(legacy_fp != NULL, "open structured JSON")) return 1;
        fprintf(legacy_fp, "{\"format\":\"aim.container.v1\",\"geometry\":{\"n_atoms\":1,"
                "\"atomic_Z\":[1],\"atom_xyz\":[[0,0,0]]},\"wavefunction\":{\"n_prims\":1,"
                "\"n_mo\":1,\"prim_center\":[0],\"prim_lxyz\":[[0,0,0]],\"prim_exponents\":[1],"
                "\"mo_occ\":[1],\"mo_prim_coeffs\":[%.17g]", complex_mo ? 0.6 * norm : norm);
        if (complex_mo) fprintf(legacy_fp, ",\"mo_prim_coeffs_im\":[%.17g]", 0.8 * norm);
        fputs("}}", legacy_fp);
        if (fclose(legacy_fp) != 0) return 1;
        int32_t native_format = AIM_FMT_UNKNOWN;
        aim_wfn *from_json = aim_wfn_load_file(legacy, &native_format, NULL, NULL, NULL);
        double origin[3] = {0.0}, rho_legacy = 0.0;
        if (!expect(from_json && native_format == AIM_FMT_JSON &&
                    aim_eval_density_batch(ctx, from_json, 1, origin, 0, 0, &rho_legacy,
                        NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                    fabs(rho_legacy - norm * norm) < 1e-13, "load structured-only JSON and reproduce 1s density")) return 1;
        aim_wfn_destroy(from_json);
    }
    remove(legacy);

    if (aim_has_hdf5()) {
        char h5p[512], wfxp[512], jsp[512], h5_back[512], cubep[512];
        snprintf(h5p, sizeof(h5p), "%s/graph_ref_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(wfxp, sizeof(wfxp), "%s/graph_ref_%d.wfx", AIM_BINARY_DIR, pid);
        snprintf(jsp, sizeof(jsp), "%s/graph_ref_%d.json", AIM_BINARY_DIR, pid);
        snprintf(h5_back, sizeof(h5_back), "%s/graph_ref_back_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(cubep, sizeof(cubep), "%s/grid_rho_%d.cube", AIM_BINARY_DIR, pid);
        remove(h5p); remove(wfxp); remove(jsp); remove(h5_back); remove(cubep);

        if (!expect(aim_h5_project_create(h5p, "LiH Graph/Refine") == AIM_OK &&
                    aim_h5_add_wfn_molecule(h5p, "root", wfn, "LiH") == AIM_OK,
                    "create aimh5 container")) {
            return 1;
        }

        /* 2. Early molecular graph phase (graph_only = 1 -> zero basins computed yet, but graph present) */
        aim_h5_project_options opt;
        memset(&opt, 0, sizeof(opt));
        opt.compute_bie = AIM_H5_BIE_OFF;
        opt.graph_only = 1;
        opt.store_cartesian_ias = 1;
        opt.scale_factor = 1.0;
        int32_t ncps = 0, nat = 0;
        if (!expect(aim_h5_run_project_ext(ctx, h5p, &opt, &ncps, &nat) == AIM_OK && ncps >= 3 && nat == 0,
                    "graph_only persists early /aim/molecular_graph before basins")) {
            return 1;
        }
        int32_t g_cps = 0, g_bonds = 0, bpairs[16] = {0}, bcp_idx[8] = {0};
        if (!expect(aim_h5_read_molecular_graph(h5p, &g_cps, &g_bonds, 8, bpairs, bcp_idx) == AIM_OK &&
                    g_cps >= 3 && g_bonds == 1,
                    "read early /aim/molecular_graph bond edge")) {
            return 1;
        }

#ifdef AIM_HAVE_HDF5
        if (!expect(bpairs[0] >= 0 && bpairs[0] < 2 && check_ias(h5p, xyz_lih + 3 * bpairs[0]),
                    "IAS spherical coordinates reconstruct all 768 Cartesian points")) return 1;
        struct graph_write_fault fault = {h5p, wfxp, 0};
        aim_ctx_set_progress(ctx, hide_graph_file, &fault);
        int32_t graph_rc = aim_h5_run_project_ext(ctx, h5p, &opt, &ncps, &nat);
        aim_ctx_set_progress(ctx, NULL, NULL);
        if (!expect(fault.state == 2 && graph_rc == AIM_ERR_IO,
                    "graph write failure reaches the caller even when the status file is writable")) return 1;
#endif

        /* 3. Subset basin refinement (only basin #2 -> 1-based index 2) + Cartesian & angular IAS + C1 flag */
        int32_t sel[1] = {2};
        opt.graph_only = 0;
        opt.compute_bie = AIM_H5_BIE_AUTO;
        opt.force_c1_symmetry = 1;
        opt.n_selected_basins = 1;
        opt.selected_basins = sel;
        opt.scale_factor = 0.7;
        if (!expect(aim_h5_run_project_ext(ctx, h5p, &opt, &ncps, &nat) == AIM_OK && nat == 1,
                    "subset basin refinement computed exactly 1 selected basin")) {
            return 1;
        }

        /* 4. Post-processing finer Cartesian grid generation (.cube + HDF5 /aim/grids/rho_grid) */
        if (!expect(aim_h5_generate_grid(ctx, h5p, "rho_grid", "rho", 0.55, cubep) == AIM_OK,
                    "generate post-processing rho grid and Gaussian .cube")) {
            return 1;
        }

        /* 5. Symmetric 3-way container conversion: .aimh5 -> .json -> .aimh5 -> .wfx */
        if (!expect(aim_convert_container(h5p, jsp) == AIM_OK &&
                    aim_convert_container(jsp, h5_back) == AIM_OK && same_file_bytes(h5p, h5_back) &&
                    aim_convert_container(h5_back, wfxp) == AIM_OK,
                    "symmetric .aimh5 -> .json -> .aimh5 -> .wfx round-trip")) {
            return 1;
        }
        int32_t nb_back = 0, hi_back = 0;
        aim_atom_result at_back[2];
        if (!expect(aim_h5_read_basins(h5_back, &nb_back, &hi_back, 2, at_back, NULL) == AIM_OK &&
                    nb_back == 1 && at_back[0].N > 0.5,
                    "re-imported JSON->aimh5 preserves basin data")) {
            return 1;
        }

        remove(h5p); remove(wfxp); remove(jsp); remove(h5_back); remove(cubep);
    } else {
        aim_test_skip("test_h5_graph_refine: the aimh5 graph, refine, grid and codec checks need HDF5 (libaim built without it)");
    }

    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    printf("PASS: Scene exporters (.js/.json/.svg/.u3d), early molecular_graph, subset refine, grid, & 3-way codec verified.\n");
    return aim_test_status(0);
}
