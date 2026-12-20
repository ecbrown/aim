/*
 * test_bie_partition_cli.c - what the command line says of the partition of the basin energies.
 *
 *   * aim run and aim inspect print a BIE line next to the molecule line, with the partition; the JSON summary has
 *     bie_partition (and null without energies); aim verify --audit has it among its tokens;
 *   * aim refine --basins gives the punctured-Maxwell partition and says so, and notes when that is not the partition the
 *     table had, whose rows it replaces and cannot be compared with (helium and a hydride, both partitions).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "bie_partition_fixtures.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(_WIN32)
#  include <sys/wait.h>
#  include <unistd.h>
#else
#  include <process.h>
#  define popen _popen
#  define pclose _pclose
#  define getpid _getpid
#endif

static int g_failures = 0;
#define CHECK(cond, msg) \
    do { if (!(cond)) { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); ++g_failures; } } while (0)

static int run_capture(const char *cmd, char *buf, size_t cap)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        const size_t got = fread(buf + used, 1u, cap - 1u - used, fp);
        if (got == 0) break;
        used += got;
    }
    buf[used] = '\0';
    const int st = pclose(fp);
#if !defined(_WIN32)
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#else
    return st;
#endif
}

static int read_file(const char *path, char *buf, size_t cap)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    const size_t got = fread(buf, 1u, cap - 1u, fp);
    buf[got] = '\0';
    fclose(fp);
    return 1;
}

int main(void)
{
    if (!aim_has_hdf5()) {
        printf("bie_partition_cli: HDF5 is not available; nothing to test\n");
        return 0;
    }
    const char *bin = AIM_CLI_BIN_PATH;
    const int pid = (int)getpid();
    char wfx[1024], ray[1024], top[1024], selected[1024], off[1024], js_ray[1024], js_off[1024];
    char cmd[4096], out[65536], file[65536];
    snprintf(wfx, sizeof(wfx), "%s/bpcli_%d.wfx", AIM_BINARY_DIR, pid);
    snprintf(ray, sizeof(ray), "%s/bpcli_%d_ray.aimh5", AIM_BINARY_DIR, pid);
    snprintf(top, sizeof(top), "%s/bpcli_%d_top.aimh5", AIM_BINARY_DIR, pid);
    snprintf(selected, sizeof(selected), "%s/bpcli_%d_selected_top.aimh5", AIM_BINARY_DIR, pid);
    snprintf(off, sizeof(off), "%s/bpcli_%d_off.aimh5", AIM_BINARY_DIR, pid);
    snprintf(js_ray, sizeof(js_ray), "%s/bpcli_%d_ray.json", AIM_BINARY_DIR, pid);
    snprintf(js_off, sizeof(js_off), "%s/bpcli_%d_off.json", AIM_BINARY_DIR, pid);
    CHECK(bp_write_he_hydride(wfx), "write the helium and hydride fixture");

    /* the default of two atoms, a maximum on each: the punctured-Maxwell partition */
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --ints 1 --cpus 2 -q --json \"%s\" 2>&1",
             bin, wfx, ray, js_ray);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "has_bie=1") != NULL &&
          strstr(out, "BIE root") != NULL && strstr(out, "partition=punctured_maxwell_ray") != NULL &&
          strstr(out, "are not comparable") != NULL, "aim run names the partition");
    CHECK(read_file(js_ray, file, sizeof(file)) && strstr(file, "\"bie_partition\": \"punctured_maxwell_ray\"") != NULL &&
          strstr(file, "\"bie_partition_inferred\": 0") != NULL, "the JSON summary has bie_partition");
    snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\" 2>&1", bin, ray);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "partition=punctured_maxwell_ray") != NULL,
          "aim inspect names the partition");
    snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", bin, ray);
    (void)run_capture(cmd, out, sizeof(out));
    CHECK(strstr(out, " bie_partition=punctured_maxwell_ray ") != NULL && strstr(out, "energy_closure=passed") != NULL,
          "the audit names the partition; the closure of the sum is that of every partition");

    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --bie-partition "
                               "topological_component_sum --ints 1 --cpus 2 -q 2>&1",
             bin, wfx, selected);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "partition=topological_component_sum") != NULL,
          "aim run honors an explicit component-sum partition request");

    /* pin the component-sum comparison explicitly; refining its table gives the ray integrator's */
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --ints 1 --cpus 2 -q "
                               "--density-cutoff 1e-12 --bie-partition topological_component_sum 2>&1", bin, wfx, top);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "partition=topological_component_sum") != NULL,
          "a density cutoff: the component sum");
    snprintf(cmd, sizeof(cmd), "\"%s\" refine \"%s\" --basins 1,2 --bie on --cpus 2 -q 2>&1", bin, top);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "partition=punctured_maxwell_ray)") != NULL &&
          strstr(out, "NOTE: the partition of the energies changed from topological_component_sum to "
                      "punctured_maxwell_ray") != NULL, "aim refine says which partition it gives, and that it changed");
    snprintf(cmd, sizeof(cmd), "\"%s\" refine \"%s\" --basins 1,2 --bie on --cpus 2 -q 2>&1", bin, top);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "partition=punctured_maxwell_ray)") != NULL &&
          strstr(out, "NOTE:") == NULL, "refining a table that is already the ray integrator's changes nothing to note");

    /* without energies there is no partition */
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie off --ints 0 --cpus 2 -q --json \"%s\" 2>&1",
             bin, wfx, off, js_off);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "partition=") == NULL, "no energies, no partition line");
    CHECK(read_file(js_off, file, sizeof(file)) && strstr(file, "\"bie_partition\": null") != NULL,
          "and the JSON summary says null");

    (void)remove(wfx); (void)remove(ray); (void)remove(top); (void)remove(selected); (void)remove(off);
    (void)remove(js_ray); (void)remove(js_off);
    if (g_failures) {
        fprintf(stderr, "bie_partition_cli: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("bie_partition_cli: all checks passed\n");
    return 0;
}
