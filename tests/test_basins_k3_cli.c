/*
 * test_basins_k3_cli.c - what the command line reports of CONVENTIONS.md K3.
 *
 *   * A nucleus without an attractor of its own lies in another basin: `aim run` names the multi-nuclear basin on the
 *     terminal and in the JSON summary, and `aim verify --audit` finds the energy of the molecule in the sum over the
 *     basins (blocker B26).
 *   * A nucleus on the zero-flux surface between two basins: `aim run` reports it as unassigned on the terminal and in
 *     the JSON summary, and the run is a warning.
 *   * `aim inspect` names the multi-nuclear basin too.
 *   * `aim verify --audit` does not call a nucleus of a system without electrons an empty basin that carries energy.
 *   * `aim refine --basins` asks for the proton alone: the basin that holds it is refined too, and the table names the
 *     multi-nuclear basin, with the proton's row empty.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "basins_k3_fixtures.h"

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
        printf("basins_k3_cli: HDF5 is not available; nothing to test\n");
        return 0;
    }
    const char *bin = AIM_CLI_BIN_PATH;
    const int pid = (int)getpid();
    char wfx[1024], h5[1024], js[1024], cmd[4096], out[65536], file[65536];

    /* a nucleus without an attractor of its own */
    snprintf(wfx, sizeof(wfx), "%s/k3cli_%d_shoulder.wfx", AIM_BINARY_DIR, pid);
    snprintf(h5, sizeof(h5), "%s/k3cli_%d_shoulder.aimh5", AIM_BINARY_DIR, pid);
    snprintf(js, sizeof(js), "%s/k3cli_%d_shoulder.json", AIM_BINARY_DIR, pid);
    CHECK(k3_write_shoulder_proton(wfx), "write the shoulder-proton fixture");
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --bie-partition "
                               "topological_component_sum --ints 1 --cpus 2 -q --json \"%s\" 2>&1",
             bin, wfx, h5, js);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim run completes");
    CHECK(strstr(out, "MULTINUCLEAR basin 1 (He1+H2)") != NULL, "the terminal names the multi-nuclear basin");
    CHECK(strstr(out, "H2 has no maximum of its own (rho=") != NULL &&
          strstr(out, "an exact density would have one, so the missing maximum is an artifact of the basis") != NULL,
          "the line says the missing maximum is an artifact of the basis, by the cusp condition");
    CHECK(strstr(out, "atoms= 2") != NULL && strstr(out, "has_bie=1") != NULL, "the molecule line");
    CHECK(read_file(js, file, sizeof(file)) && strstr(file, "\"status\": \"completed\"") != NULL,
          "a nucleus held by another basin is not a warning");
    CHECK(strstr(file, "\"n_basins\": 1") != NULL && strstr(file, "\"multinuclear_basins\": [{\"basin\": 1, \"name\": \"He1+H2\", "
                        "\"nuclei\": [1, 2], \"nuclear_charge\": 3,") != NULL, "the JSON summary names the multi-nuclear basin");
    CHECK(strstr(file, "\"unassigned_nuclei\": []") != NULL, "no nucleus is unassigned");
    CHECK(strstr(file, "\"held\": [{\"nucleus\": 2, \"rho\": ") != NULL &&
          strstr(file, "\"exact_density_has_maximum\": true}]}") != NULL,
          "the JSON summary gives the cusp test at the held nucleus");
    snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\" 2>&1", bin, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "MULTINUCLEAR basin 1 (He1+H2)") != NULL,
          "aim inspect names the multi-nuclear basin");
    /* The fixture is synthetic: it has no host energy manifest, so no term is compared with a host's and the audit says
     * partial (passed needs every term checked and nothing unresolved), with the energy closed over the basins and
     * exit 0. */
    snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", bin, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "energy_closure=passed") != NULL &&
          strstr(out, "unresolved=host_energy_manifest_absent status=partial") != NULL &&
          strstr(out, "MULTINUCLEAR basin 1 (He1+H2)") != NULL,
          "the audit closes the energy over the basins and names the multi-nuclear basin");

    /* An empty basin that carries energy, as the files of earlier versions have it (the nucleus of the held row with
     * its own nuclear repulsion), fails the audit: K3 puts that energy on the basin that holds the nucleus. */
    {
        aim_atom_result rows[2];
        aim_basin_error errs[2];
        int32_t n_rows = 0, has_bie = 0;
        memset(rows, 0, sizeof(rows));
        memset(errs, 0, sizeof(errs));
        CHECK(aim_h5_read_basins(h5, &n_rows, &has_bie, 2, rows, errs) == AIM_OK && n_rows == 2,
              "read the rows to rewrite them in the old arrangement");
        const double v_nn = 2.0 * 1.0 / 1.5;
        rows[0].V_BIE -= v_nn; rows[0].E_BIE -= v_nn; rows[0].nuclear_charge = 2.0; rows[0].q = 2.0 - rows[0].N;
        rows[1].V_BIE = v_nn; rows[1].E_BIE = v_nn; rows[1].nuclear_charge = 1.0; rows[1].q = 1.0;
        rows[1].host_basin = 0;
        CHECK(aim_h5_write_basins(h5, 2, rows, errs, 1) == AIM_OK, "rewrite the rows");
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", bin, h5);
        CHECK(run_capture(cmd, out, sizeof(out)) != 0 && strstr(out, "empty_basin_energy=1") != NULL &&
              strstr(out, "status=failed") != NULL, "the audit fails when an empty basin carries energy");
    }
    (void)remove(wfx); (void)remove(h5); (void)remove(js);

    /* a nucleus on a zero-flux surface */
    {
        char wfx_s[1024], h5_s[1024], js_s[1024];
        snprintf(wfx_s, sizeof(wfx_s), "%s/k3cli_%d_surface.wfx", AIM_BINARY_DIR, pid);
        snprintf(h5_s, sizeof(h5_s), "%s/k3cli_%d_surface.aimh5", AIM_BINARY_DIR, pid);
        snprintf(js_s, sizeof(js_s), "%s/k3cli_%d_surface.json", AIM_BINARY_DIR, pid);
        CHECK(k3_write_surface_proton(wfx_s), "write the surface-proton fixture");
        snprintf(cmd, sizeof(cmd),
                 "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --bie-partition "
                 "topological_component_sum --ints 1 --cpus 2 -q --json \"%s\" 2>&1",
                 bin, wfx_s, h5_s, js_s);
        (void)run_capture(cmd, out, sizeof(out));
        CHECK(strstr(out, "UNASSIGNED nucleus 3 lies on a zero-flux surface") != NULL &&
              strstr(out, "MULTINUCLEAR") == NULL, "the terminal reports the nucleus on the surface as unassigned");
        CHECK(read_file(js_s, file, sizeof(file)) && strstr(file, "\"status\": \"completed_with_warning\"") != NULL,
              "a nucleus on a zero-flux surface is a warning");
        CHECK(strstr(file, "\"unassigned_nuclei\": [3]") != NULL && strstr(file, "\"multinuclear_basins\": []") != NULL &&
              strstr(file, "\"n_basins\": 2") != NULL, "the JSON summary lists the unassigned nucleus and two basins");
        (void)remove(wfx_s); (void)remove(h5_s); (void)remove(js_s);
    }

    /* no electron: no basin, and the nuclear repulsion on the nuclei is no finding */
    {
        char wfx_b[1024], h5_b[1024];
        snprintf(wfx_b, sizeof(wfx_b), "%s/k3cli_%d_bare.wfx", AIM_BINARY_DIR, pid);
        snprintf(h5_b, sizeof(h5_b), "%s/k3cli_%d_bare.aimh5", AIM_BINARY_DIR, pid);
        CHECK(k3_write_bare_protons(wfx_b), "write the bare-proton fixture");
        snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --bie-partition "
                                   "topological_component_sum --ints 1 --cpus 2 -q 2>&1",
                 bin, wfx_b, h5_b);
        (void)run_capture(cmd, out, sizeof(out));
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", bin, h5_b);
        (void)run_capture(cmd, out, sizeof(out));
        CHECK(strstr(out, "electrons=0") != NULL && strstr(out, "empty_basin_energy") == NULL,
              "bare nuclei are not empty basins that carry energy");
        (void)remove(wfx_b); (void)remove(h5_b);
    }

    /* the refinement of selected basins */
    {
        char wfx_p[1024], h5_p[1024];
        snprintf(wfx_p, sizeof(wfx_p), "%s/k3cli_%d_pair.wfx", AIM_BINARY_DIR, pid);
        snprintf(h5_p, sizeof(h5_p), "%s/k3cli_%d_pair.aimh5", AIM_BINARY_DIR, pid);
        CHECK(k3_write_shoulder_pair(wfx_p), "write the shoulder-pair fixture");
        snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --bie-partition "
                                   "topological_component_sum --ints 1 --cpus 2 -q 2>&1",
                 bin, wfx_p, h5_p);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "MULTINUCLEAR basin 1 (He1+H2)") != NULL,
              "aim run on the pair names the multi-nuclear basin");
        snprintf(cmd, sizeof(cmd), "\"%s\" refine \"%s\" --basins 2 --bie on --cpus 2 -q 2>&1", bin, h5_p);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "basins=2") != NULL,
              "aim refine --basins 2: the proton and the basin that holds it");
        snprintf(cmd, sizeof(cmd), "\"%s\" verify \"%s\" 2>&1", bin, h5_p);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "MULTINUCLEAR basin 2 (He1+H2)") != NULL &&
              strstr(out, "atoms= 2") != NULL, "the refined table names the multi-nuclear basin");
        (void)remove(wfx_p); (void)remove(h5_p);
    }

    if (g_failures) {
        fprintf(stderr, "basins_k3_cli: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("basins_k3_cli: all checks passed\n");
    return 0;
}
