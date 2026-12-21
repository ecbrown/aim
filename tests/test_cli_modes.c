/*
 * test_cli_modes.c — CLI Integration Verification: Cost Alert, --cpus, Compute Seed .wfx,
 *                    3-Way Container Convert, Early Graph/Refine/Grid/Scene,
 *                    MCP JSON-RPC 2.0 Server, & HTTP Property Server (aim serve).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(_WIN32)
#  include <arpa/inet.h>
#  include <signal.h>
#  include <time.h>
#  include <netinet/in.h>
#  include <sys/socket.h>
#  include <sys/wait.h>
#  include <unistd.h>
#else
#  define popen _popen
#  define pclose _pclose
#endif

#ifndef AIM_CLI_NAME
#  define AIM_CLI_NAME "aim"
#endif

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static int run_cmd_capture(const char *cmd, char *buf, size_t cap)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        size_t nr = fread(buf + used, 1u, cap - 1u - used, fp);
        if (nr == 0) break;
        used += nr;
    }
    buf[used] = '\0';
    int st = pclose(fp);
#if !defined(_WIN32)
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#else
    return st;
#endif
}

#if !defined(_WIN32)
/* The standard error of a command that the test redirected to a file, on the standard error of the test, up to 8 KiB: a
 * step that fails would otherwise say only its name, and what a sanitizer or the command itself wrote (the report of a leak at
 * exit changes the exit status of a command that printed its result) is in the file. */
static void show_stderr_of(const char *what, int status, const char *path)
{
    char buf[8192];
    FILE *f = fopen(path, "rb");
    const size_t n = f ? fread(buf, 1u, sizeof(buf) - 1u, f) : 0u;
    if (f) fclose(f);
    buf[n] = '\0';
    fprintf(stderr, "---- %s: exit status %d, standard error (%zu bytes shown):\n%s%s----\n", what, status, n, buf,
            (n > 0 && buf[n - 1u] != '\n') ? "\n" : "");
}
#endif

#if !defined(_WIN32) && !defined(AIM_ENABLE_LEGACY_LITERATURE)
/* 1 when the first 4 KiB of the text file at path contain needle */
static int file_contains(const char *path, const char *needle)
{
    char buf[4096];
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    const size_t n = fread(buf, 1u, sizeof(buf) - 1u, f);
    fclose(f);
    buf[n] = '\0';
    return strstr(buf, needle) != NULL;
}
#endif

#if !defined(_WIN32)
static int same_h2_partition(const char *reference, const char *candidate)
{
    aim_cp a[8] = {0}, b[8] = {0};
    aim_atom_result atoms_a[2] = {{0}}, atoms_b[2] = {{0}};
    int32_t na = 0, nb = 0;
    if (aim_h5_read_topology(reference, &na, 8, a, NULL) != AIM_OK ||
        aim_h5_read_topology(candidate, &nb, 8, b, NULL) != AIM_OK || na != 3 || nb != na)
        return 0;
    for (int32_t k = 0; k < na; ++k) {
        if (a[k].signature != b[k].signature || a[k].rank != b[k].rank ||
            a[k].rho != b[k].rho || memcmp(a[k].xyz, b[k].xyz, sizeof(a[k].xyz)) != 0)
            return 0;
    }
    if (aim_h5_read_basins(reference, &na, NULL, 2, atoms_a, NULL) != AIM_OK ||
        aim_h5_read_basins(candidate, &nb, NULL, 2, atoms_b, NULL) != AIM_OK || na != 2 || nb != na)
        return 0;
    for (int32_t k = 0; k < na; ++k)
        if (atoms_a[k].N != atoms_b[k].N || atoms_a[k].atom_index != atoms_b[k].atom_index) return 0;

    int32_t pa = 0, pb = 0, xa = 0, xb = 0;
    if (aim_h5_read_traced_paths(reference, &pa, &xa, 0, NULL, 0, NULL, NULL, NULL) != AIM_OK ||
        aim_h5_read_traced_paths(candidate, &pb, &xb, 0, NULL, 0, NULL, NULL, NULL) != AIM_OK ||
        pa < 1 || xa < 1 || pb != pa || xb != xa ||
        (size_t)pa > SIZE_MAX / sizeof(aim_h5_traced_path_meta) ||
        (size_t)xa > SIZE_MAX / (3u * sizeof(double)))
        return 0;
    aim_h5_traced_path_meta *paths_a = calloc((size_t)pa, sizeof(*paths_a));
    aim_h5_traced_path_meta *paths_b = calloc((size_t)pb, sizeof(*paths_b));
    double *points_a = malloc(3u * (size_t)xa * sizeof(*points_a));
    double *points_b = malloc(3u * (size_t)xb * sizeof(*points_b));
    int same = paths_a && paths_b && points_a && points_b &&
               aim_h5_read_traced_paths(reference, &pa, &xa, pa, paths_a, (size_t)xa, points_a, NULL, NULL) == AIM_OK &&
               aim_h5_read_traced_paths(candidate, &pb, &xb, pb, paths_b, (size_t)xb, points_b, NULL, NULL) == AIM_OK &&
               pa == pb && xa == xb &&
               memcmp(points_a, points_b, 3u * (size_t)xa * sizeof(*points_a)) == 0;
    for (int32_t k = 0; same && k < pa; ++k) {
        same = paths_a[k].path_kind == paths_b[k].path_kind &&
               paths_a[k].source_cp_index == paths_b[k].source_cp_index &&
               paths_a[k].terminus_cp_index == paths_b[k].terminus_cp_index &&
               paths_a[k].n_points == paths_b[k].n_points &&
               paths_a[k].point_offset == paths_b[k].point_offset;
    }
    free(paths_a);
    free(paths_b);
    free(points_a);
    free(points_b);
    return same;
}
#endif

int main(void)
{
    const char *aim_bin = AIM_CLI_BIN_PATH;
    char cmd[4096];
    char out[65536];

    /* 1. Version & drivers discovery */
    snprintf(cmd, sizeof(cmd), "\"%s\" --version", aim_bin);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 && strstr(out, AIM_CLI_NAME " ") != NULL, "aim --version")) {
        return 1;
    }
    snprintf(cmd, sizeof(cmd), "\"%s\" drivers", aim_bin);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "internal") != NULL, "aim drivers lists internal")) {
        return 1;
    }

#if !defined(_WIN32)
    int pid = (int)getpid();
    char seed_wfx[512], out_h5[512], out_json[512], out_wfx[512], out_cube[512], out_js[512], err_log[512];
    snprintf(seed_wfx, sizeof(seed_wfx), "%s/cli_seed_%d.wfx", AIM_BINARY_DIR, pid);
    snprintf(out_h5,   sizeof(out_h5),   "%s/cli_out_%d.aimh5", AIM_BINARY_DIR, pid);
    snprintf(out_json, sizeof(out_json), "%s/cli_out_%d.json", AIM_BINARY_DIR, pid);
    snprintf(out_wfx,  sizeof(out_wfx),  "%s/cli_back_%d.wfx", AIM_BINARY_DIR, pid);
    snprintf(out_cube, sizeof(out_cube), "%s/cli_grid_%d.cube", AIM_BINARY_DIR, pid);
    snprintf(out_js,   sizeof(out_js),   "%s/cli_scene_%d.js", AIM_BINARY_DIR, pid);
    snprintf(err_log,  sizeof(err_log),  "%s/cli_err_%d.log", AIM_BINARY_DIR, pid);

    /* Minimal geometry-only seed WFX for H2 */
    FILE *fs = fopen(seed_wfx, "wb");
    if (!expect(fs != NULL, "write seed.wfx")) return 1;
    fputs("<Title>\n  Seed H2\n</Title>\n"
          "<Number of Nuclei>\n  2\n</Number of Nuclei>\n"
          "<Net Charge>\n  0\n</Net Charge>\n"
          "<Electronic Spin Multiplicity>\n  1\n</Electronic Spin Multiplicity>\n"
          "<Nuclear Names>\n  H1\n  H2\n</Nuclear Names>\n"
          "<Atomic Numbers>\n  1\n  1\n</Atomic Numbers>\n"
          "<Nuclear Cartesian Coordinates>\n  0.0 0.0 -0.7\n  0.0 0.0 0.7\n</Nuclear Cartesian Coordinates>\n",
          fs);
    fclose(fs);

    snprintf(cmd, sizeof(cmd), "\"%s\" fci h2+ --field 0,0 2>\"%s\"", aim_bin, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 2, "reject incomplete field vector")) return 1;
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --selector misspelled 2>\"%s\"", aim_bin, seed_wfx, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 2, "reject unavailable density selector")) return 1;
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --selector noether_current 2>\"%s\"", aim_bin, seed_wfx, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 2, "reject a current diagnostic as a basin selector")) return 1;
    snprintf(cmd, sizeof(cmd), "\"%s\" compute \"%s\" --driver dirac --wfx \"%s\" 2>\"%s\"",
             aim_bin, seed_wfx, out_wfx, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0, "never substitute internal SCF for explicit DIRAC")) return 1;

    snprintf(cmd, sizeof(cmd), "\"%s\" compute \"%s\" --out \"%s\" --mult 2 2>\"%s\"",
             aim_bin, seed_wfx, seed_wfx, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 2, "reject unrecognized compute option")) return 1;
    snprintf(cmd, sizeof(cmd), "\"%s\" compute \"%s\" --out 2>\"%s\"", aim_bin, seed_wfx, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 2, "reject missing compute output path")) return 1;
#ifndef AIM_ENABLE_LEGACY_LITERATURE
    /* The wall of the literature comparisons. Without AIM_ENABLE_LEGACY_LITERATURE the library has no legacy API (c_legacy_wall
     * can assert only that it says so), and the one refusal there is to see is this: the command line names the option and
     * exits 2 for every command that takes the flag. A build with the option runs these commands. */
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --legacy all 2>\"%s\"", aim_bin, seed_wfx, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 2 && file_contains(err_log, "-DAIM_ENABLE_LEGACY_LITERATURE=ON"),
                "refuse --legacy on run without the legacy wall opened at build time")) return 1;
    snprintf(cmd, sizeof(cmd), "\"%s\" polarizability --legacy keith-response \"%s\" 2>\"%s\"", aim_bin, seed_wfx, err_log);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 2 && file_contains(err_log, "-DAIM_ENABLE_LEGACY_LITERATURE=ON"),
                "refuse --legacy on polarizability without the legacy wall opened at build time")) return 1;
#endif

    char invalid_spin[512];
    snprintf(invalid_spin, sizeof(invalid_spin), "%s/cli_spin_%d.xyz", AIM_BINARY_DIR, pid);
    fs = fopen(invalid_spin, "wb");
    if (!expect(fs != NULL, "write invalid-spin geometry")) return 1;
    fputs("1\nmult=1\nH 0 0 0\n", fs);
    fclose(fs);
    snprintf(cmd, sizeof(cmd), "\"%s\" compute \"%s\" --cpus 1 --wfx \"%s\" 2>\"%s\"",
             aim_bin, invalid_spin, out_wfx, err_log);
    int rejected_compute = run_cmd_capture(cmd, out, sizeof(out)) != 0;
    snprintf(cmd, sizeof(cmd), "\"%s\" fci \"%s\" --eto 2>\"%s\"", aim_bin, invalid_spin, err_log);
    int rejected_eto = run_cmd_capture(cmd, out, sizeof(out)) != 0;
    remove(invalid_spin);
    if (!expect(rejected_compute && rejected_eto, "reject neutral singlet H in both compute and ETO FCI")) return 1;

    /* 2. Seed-WFX compute (with --cpus 2, --graph-only first, checking cost/progress output) */
    if (aim_has_hdf5()) {
        if (!expect(aim_wfx_to_h5(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", out_h5) == AIM_OK,
                    "import raw LiH wavefunction")) return 1;
        snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\"", aim_bin, out_h5);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "atoms=2") &&
                    strstr(out, "nelec=4.0000"), "inspect HDF5 before topology analysis")) return 1;
        remove(out_h5);
        snprintf(cmd, sizeof(cmd),
                 "\"%s\" compute \"%s\" --driver internal --cpus 2 --graph-only --aimh5 \"%s\" 2>\"%s\"",
                 aim_bin, seed_wfx, out_h5, err_log);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "GRAPH") != NULL,
                    "aim compute --graph-only")) {
            return 1;
        }
        char auto_h5[512], transformed_h5[512];
        snprintf(auto_h5, sizeof(auto_h5), "%s/cli_auto_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(transformed_h5, sizeof(transformed_h5), "%s/cli_transform_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(cmd, sizeof(cmd), "\"%s\" run --in-aimh5 \"%s\" --out-aimh5 \"%s\" --bie off --ints 0 --cpus 2 -q",
                 aim_bin, out_h5, auto_h5);
        int auto_ok = run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                      strstr(out, "SELECTOR requested=auto effective=rho") != NULL;
        snprintf(cmd, sizeof(cmd), "\"%s\" run --in-aimh5 \"%s\" --out-aimh5 \"%s\" --selector f_of_rho"
                 " --diagnostic noether_current --diagnostic-boundary stationary --bie off --ints 0 --cpus 2 -q",
                 aim_bin, out_h5, transformed_h5);
        int transformed_ok = run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                             strstr(out, "SELECTOR requested=f_of_rho effective=rho") &&
                             strstr(out, "descriptor=ln1p_rho") && strstr(out, "group=/aim/diagnostics");
        int same_partition = auto_ok && transformed_ok && same_h2_partition(auto_h5, transformed_h5);
        remove(auto_h5);
        remove(transformed_h5);
        if (!expect(same_partition, "increasing density descriptor and current diagnostics preserve the partition"))
            return 1;

        snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\""
                 " --selector J0_space --bie off --cpus 2 -q",
                 aim_bin, AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", transformed_h5);
        int spinor_ok = run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                        strstr(out, "SELECTOR requested=J0_space effective=J0_space") &&
                        strstr(out, "tier=yellow") && strstr(out, "M1=open") &&
                        strstr(out, "representation=dirac_4c");
        remove(transformed_h5);
        if (!expect(spinor_ok, "four-component slice reports the provisional M1 mark")) return 1;

        /* 3. Inspect & refine subset basin #1 & verify computational cost notice on stderr */
        snprintf(cmd, sizeof(cmd),
                 "\"%s\" refine \"%s\" --basins 1 --coarser --c1 --cpus 2 2>\"%s\"",
                 aim_bin, out_h5, err_log);
        const int refine_status = run_cmd_capture(cmd, out, sizeof(out));
        if (!expect(refine_status == 0 && strstr(out, "REFINED") != NULL, "aim refine --basins 1 --coarser --c1")) {
            show_stderr_of("aim refine --basins 1 --coarser --c1", refine_status, err_log);
            return 1;
        }
        {
            FILE *fe = fopen(err_log, "rb");
            char eb[4096] = {0};
            size_t en = fe ? fread(eb, 1u, sizeof(eb) - 1u, fe) : 0u;
            if (fe) fclose(fe);
            eb[en] = '\0';
            if (!expect(strstr(eb, "COMPUTATIONAL COST") != NULL, "prominent computational cost alert displayed")) {
                return 1;
            }
            if (!expect(strstr(eb, AIM_CLI_NAME " scene <input.wfx> --df exact --format svg --out graph.svg") != NULL &&
                        strstr(eb, AIM_CLI_NAME " refine <file.aimh5> --basins 1,2 --coarser") != NULL,
                        "cost alert gives valid graph-only and selective-refinement commands")) {
                return 1;
            }
        }

        /* 4. Post-processing grid, scene JS, & 3-way conversion (.aimh5 -> .json -> .wfx) */
        snprintf(cmd, sizeof(cmd), "\"%s\" grid \"%s\" --field rho --spacing 0.7 --cube \"%s\"", aim_bin, out_h5, out_cube);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0, "aim grid --cube")) return 1;

        snprintf(cmd, sizeof(cmd), "\"%s\" scene \"%s\" --format js --out \"%s\"", aim_bin, out_h5, out_js);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0, "aim scene --format js")) return 1;

        snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\"", aim_bin, out_h5, out_json);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0, "aim convert .aimh5 -> .json")) return 1;

        snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\"", aim_bin, out_json, out_wfx);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0, "aim convert .json -> .wfx")) return 1;

        /* 5. MCP stdio JSON-RPC 2.0 server test */
        snprintf(cmd, sizeof(cmd),
                 "printf '{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"initialize\"}\\n"
                 "{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"tools/list\"}\\n"
                 "{\"jsonrpc\":\"2.0\",\"id\":3,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_inspect\",\"arguments\":{\"path\":\"%s\"}}}\\n' | \"%s\" mcp",
                 out_h5, aim_bin);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                    strstr(out, "\"protocolVersion\"") != NULL &&
                    strstr(out, "\"aim_inspect\"") != NULL &&
                    strstr(out, "\"n_atoms\"") != NULL,
                    "aim mcp initialize + tools/list + aim_inspect")) {
            return 1;
        }

        /* Protocol and tool errors retain the corresponding request ID. */
        snprintf(cmd, sizeof(cmd),
                 "printf '%%s\\n' "
                 "'{\"jsonrpc\":\"2.0\",\"id\":\"absent\",\"method\":\"tools/call\",\"params\":{\"name\":\"absent\",\"arguments\":{\"path\":\"%s\"}}}' "
                 "'{\"jsonrpc\":\"2.0\",\"id\":4,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_inspect\",\"arguments\":{}}}' "
                 "'{\"jsonrpc\":\"2.0\",\"id\":5,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_gasscf\",\"arguments\":{\"path\":\"%s\"}}}' "
                 "| \"%s\" mcp", out_h5, out_h5, aim_bin);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                    strstr(out, "\"id\":\"absent\",\"error\":{\"code\":-32602") &&
                    strstr(out, "\"id\":4,\"error\":{\"code\":-32602") &&
                    strstr(out, "\"id\":5,\"result\"") && strstr(out, "\"n_active_orb\":"),
                    "MCP unknown tool, missing path, and active-space calculation")) return 1;

        /* Each --once listener must finish the response even for a request
         * split across multiple writes. Check both the status and body. */
        static const struct { const char *request, *status, *field; } cases[] = {
            {"GET /summary", "200 OK", "\"n_atoms\""},
            {"GET /selectors", "200 OK", "\"n_selectors\""},
            {"GET /unknown", "404 Not Found", "\"error\""},
            {"POST /summary", "405 Method Not Allowed", "\"error\""}
        };
        for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
            int port = 24000 + (pid % 10000);
            pid_t child = fork();
            if (child < 0) return 1;
            if (child == 0) {
                char pstr[32];
                snprintf(pstr, sizeof(pstr), "%d", port);
                execl(aim_bin, aim_bin, "serve", "--port", pstr, "--once", "--file", out_h5, (char *)NULL);
                _exit(1);
            }
            struct sockaddr_in sa = {0};
            sa.sin_family = AF_INET;
            sa.sin_port = htons((uint16_t)port);
            (void)inet_pton(AF_INET, "127.0.0.1", &sa.sin_addr);
            int connected = 0;
            char hbuf[8192] = {0};
            for (int tries = 0; tries < 40 && !connected; ++tries) {
                struct timespec delay = {0, 50000000L};
                (void)nanosleep(&delay, NULL);
                int fd = socket(AF_INET, SOCK_STREAM, 0);
                if (fd < 0) continue;
                if (connect(fd, (struct sockaddr *)&sa, sizeof(sa)) == 0) {
                    static const char suffix[] = " HTTP/1.1\r\nHost: localhost\r\nConnection: close\r\n\r\n";
                    size_t n = strlen(cases[i].request);
                    if (send(fd, cases[i].request, n, 0) == (ssize_t)n &&
                        send(fd, suffix, sizeof(suffix) - 1, 0) == (ssize_t)(sizeof(suffix) - 1)) {
                        size_t used = 0;
                        while (used < sizeof(hbuf) - 1) {
                            ssize_t nr = recv(fd, hbuf + used, sizeof(hbuf) - 1 - used, 0);
                            if (nr <= 0) break;
                            used += (size_t)nr;
                        }
                        hbuf[used] = '\0';
                    }
                    connected = 1;
                }
                close(fd);
            }
            int cst = 0;
            if (!connected) (void)kill(child, SIGTERM);
            if (waitpid(child, &cst, 0) != child) return 1;
            char *body = strstr(hbuf, "\r\n\r\n");
            const char *content_length = strstr(hbuf, "Content-Length: ");
            if (!expect(connected && WIFEXITED(cst) && WEXITSTATUS(cst) == 0 &&
                        strstr(hbuf, cases[i].status) && body && strstr(body, cases[i].field) &&
                        content_length && strtoul(content_length + strlen("Content-Length: "), NULL, 10) == strlen(body + 4),
                        cases[i].request)) return 1;
        }

        /* Opposite boundary residuals preserve whole-molecule sums. The
         * per-basin identity must also retain the sign L = K - G. */
        aim_atom_result basins[2] = {{0}};
        aim_basin_error errors[2] = {{0}};
        const int32_t nbasins = 2;
        for (int i = 0; i < nbasins; ++i) {
            basins[i].atom_index = i;
            basins[i].nuclear_charge = 1.0;
            basins[i].center[2] = i == 0 ? -0.7 : 0.7;
            basins[i].N = 1.0;
            basins[i].q = basins[i].nuclear_charge - basins[i].N;
            basins[i].L = i == 0 ? 0.002 : -0.002;
            basins[i].G = 0.5;
            basins[i].K = basins[i].G + basins[i].L;
            basins[i].reserved_energy = NAN;
            basins[i].V_BIE = basins[i].E_BIE = basins[i].lambda_loc = NAN;
            errors[i].n_points = 1;
        }
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>\"%s\"", aim_bin, out_h5, err_log);
        if (!expect(aim_h5_write_basins(out_h5, nbasins, basins, errors, 0) == AIM_OK &&
                    run_cmd_capture(cmd, out, sizeof(out)) == 0, "consistent per-basin kinetic identity")) return 1;
        basins[0].K += 0.125;
        basins[1].K -= 0.125;
        if (!expect(aim_h5_write_basins(out_h5, nbasins, basins, errors, 0) == AIM_OK &&
                    run_cmd_capture(cmd, out, sizeof(out)) != 0,
                    "reject cancelling per-basin kinetic residuals")) return 1;
        basins[0].K = basins[0].G + basins[0].L;
        basins[1].K = basins[1].G + basins[1].L;
        basins[0].N = -1.0;
        basins[1].N = 3.0;
        for (int i = 0; i < nbasins; ++i) basins[i].q = basins[i].nuclear_charge - basins[i].N;
        if (!expect(aim_h5_write_basins(out_h5, nbasins, basins, errors, 0) == AIM_OK &&
                    run_cmd_capture(cmd, out, sizeof(out)) != 0,
                    "reject negative basin population with correct molecular total")) return 1;
        aim_wfn *h2 = aim_wfn_load_file(out_h5, NULL, NULL, NULL, NULL);
        aim_energy_breakdown ref;
        int32_t ref_status = h2 ? aim_recompute_total_energy(NULL, h2, NULL, &ref) : AIM_ERR_PARSE;
        aim_wfn_destroy(h2);
        if (!expect(ref_status == AIM_OK, "contract isolated H2 energy")) return 1;
        /* The native total handed to --qc-energy is not AIM's own number: it is the restricted Hartree-Fock energy of this
         * H2 (z = -0.7 and +0.7 bohr) in the compact basis of the SCF driver, from PySCF 2.15.1 (the reference of
         * examples/example_keith_bader_revisited.c, ref[0]). The first residual of the contract, AIM's molecular energy
         * against the native one, is then a comparison of two programs; the regional energies below are AIM's, set by hand. */
        static const double k_h2_pyscf_rhf = -1.132363703058;
        if (!expect(fabs(ref.e_total - k_h2_pyscf_rhf) < 1e-8,
                    "AIM's molecular H2 energy agrees with the independent PySCF restricted Hartree-Fock total")) return 1;
        for (int i = 0; i < nbasins; ++i) {
            basins[i].N = 1.0;
            basins[i].q = 0.0;
            basins[i].E_BIE = ref.e_total / 2.0;
            basins[i].V_BIE = basins[i].E_BIE - basins[i].G;
        }
        if (!expect(aim_h5_write_basins(out_h5, nbasins, basins, errors, 1) == AIM_OK &&
                    run_cmd_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "energy_closure=passed"),
                    "verify both H2 regional and molecular energies")) return 1;
        char qc_cmd[4096];
        const char *qc_format = "\"%s\" verify --qc-energy %s %.17g 1e-8 1e-8 1e-8 \"%s\" 2>\"%s\"";
        snprintf(qc_cmd, sizeof(qc_cmd), qc_format, aim_bin, "nonrelativistic_coulomb", k_h2_pyscf_rhf, out_h5, err_log);
        if (!expect(run_cmd_capture(qc_cmd, out, sizeof(out)) == 0 && strstr(out, "qc_energy=passed") &&
                    strstr(out, "dE_mol_native=") && strstr(out, "dE_reg_mol=") && strstr(out, "dE_reg_native="),
                    "report all three native and AIM residuals")) return 1;
        snprintf(qc_cmd, sizeof(qc_cmd), qc_format, aim_bin, "DC", k_h2_pyscf_rhf, out_h5, err_log);
        if (!expect(run_cmd_capture(qc_cmd, out, sizeof(out)) != 0 && strstr(out, "reason=operator_mismatch"),
                    "refuse a different Hamiltonian even when energies coincide")) return 1;
        for (int i = 0; i < nbasins; ++i) {
            basins[i].E_BIE += 0.125;
            basins[i].V_BIE += 0.125;
        }
        snprintf(qc_cmd, sizeof(qc_cmd), qc_format, aim_bin, "nonrelativistic_coulomb", k_h2_pyscf_rhf + 0.25, out_h5, err_log);
        /* The native total is another program's number, so its residuals are not exact zeros and the printed text is not
         * "+0": the three are read back and compared with what the shifted energies imply, to the 1e-8 of the contract. */
        int refused = aim_h5_write_basins(out_h5, nbasins, basins, errors, 1) == AIM_OK &&
                      run_cmd_capture(qc_cmd, out, sizeof(out)) != 0 && strstr(out, "qc_energy=failed") != NULL;
        const char *f_mn = strstr(out, "dE_mol_native="), *f_rm = strstr(out, "dE_reg_mol="), *f_rn = strstr(out, "dE_reg_native=");
        const double d_mn = f_mn ? strtod(f_mn + strlen("dE_mol_native="), NULL) : NAN;
        const double d_rm = f_rm ? strtod(f_rm + strlen("dE_reg_mol="), NULL) : NAN;
        const double d_rn = f_rn ? strtod(f_rn + strlen("dE_reg_native="), NULL) : NAN;
        if (!expect(refused && fabs(d_mn + 0.25) < 1e-8 && fabs(d_rm - 0.25) < 1e-8 && fabs(d_rn) < 1e-8,
                    "refuse cancellation of both intermediate residuals")) return 1;
        for (int i = 0; i < nbasins; ++i) {
            basins[i].E_BIE = ref.e_total / 2.0;
            basins[i].V_BIE = basins[i].E_BIE - basins[i].G;
        }
        basins[0].V_BIE += 0.1;
        basins[1].V_BIE -= 0.1;
        if (!expect(aim_h5_write_basins(out_h5, nbasins, basins, errors, 1) == AIM_OK &&
                    run_cmd_capture(cmd, out, sizeof(out)) != 0,
                    "reject incorrect individual BIE components despite total energy closure")) return 1;

        /* 6. Cartoon (df_only) CLI flow: --cartoon run, stripped-orbital scene/grid, & verify refusal */
        char cartoon_h5[512], stripped_h5[512], cartoon_scene[512];
        snprintf(cartoon_h5,    sizeof(cartoon_h5),    "%s/cli_cartoon_%d.aimh5",  AIM_BINARY_DIR, pid);
        snprintf(stripped_h5,   sizeof(stripped_h5),   "%s/cli_stripped_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(cartoon_scene, sizeof(cartoon_scene), "%s/cli_cartoon_%d.json",   AIM_BINARY_DIR, pid);
        (void)remove(cartoon_h5); (void)remove(stripped_h5); (void)remove(cartoon_scene);

        snprintf(cmd, sizeof(cmd),
                 "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --cartoon --bie on --bie-partition "
                 "topological_component_sum --cpus 2 2>\"%s\"",
                 aim_bin, AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", cartoon_h5, err_log);
        int32_t c_mode = -1, c_rg = -1;
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                    aim_h5_read_eval_mode(cartoon_h5, &c_mode, &c_rg) == AIM_OK &&
                    c_mode == AIM_DF_MODE_ONLY && c_rg == 0,
                    "aim run --cartoon stamps df_only / research_grade=0")) {
            return 1;
        }
        {
            double dc_c = 0.0, pt_c = 0.0, sf_c = 0.0;
            int32_t dcov_c = -1, ptov_c = -1;
            if (!expect(aim_h5_read_project_tolerances(cartoon_h5, &dc_c, &pt_c, &sf_c, &dcov_c, &ptov_c) == AIM_OK &&
                        fabs(dc_c - 1e-4) < 1e-15 && fabs(pt_c - 5e-3) < 1e-15 &&
                        fabs(sf_c - 1.0) < 1e-15 && dcov_c == 0 && ptov_c == 0,
                        "aim run --cartoon records df_only default tolerances")) {
                return 1;
            }
        }
        {
            FILE *fc = fopen(err_log, "rb");
            char eb[4096] = {0};
            size_t en = fc ? fread(eb, 1u, sizeof(eb) - 1u, fc) : 0u;
            if (fc) fclose(fc);
            eb[en] = '\0';
            if (!expect(strstr(eb, "CARTOON MODE") != NULL && strstr(eb, "df_only") != NULL,
                        "aim run --cartoon emits non-research notice on stderr")) {
                return 1;
            }
        }

        aim_gaussian_df *cli_gdf = aim_h5_load_gaussian_df(cartoon_h5, NULL);
        if (!expect(cli_gdf != NULL &&
                    aim_h5_write_gaussian_df(stripped_h5, cli_gdf) == AIM_OK &&
                    aim_wfn_load_file(stripped_h5, NULL, NULL, NULL, NULL) == NULL,
                    "write standalone stripped-orbital .aimh5")) {
            aim_gaussian_df_destroy(cli_gdf);
            return 1;
        }
        aim_gaussian_df_destroy(cli_gdf);

        snprintf(cmd, sizeof(cmd), "\"%s\" scene \"%s\" --format json --out \"%s\"",
                 aim_bin, stripped_h5, cartoon_scene);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0, "aim scene on stripped df_only .aimh5")) {
            return 1;
        }
        {
            FILE *fj = fopen(cartoon_scene, "rb");
            char jb[16384] = {0};
            size_t jn = fj ? fread(jb, 1u, sizeof(jb) - 1u, fj) : 0u;
            if (fj) fclose(fj);
            jb[jn] = '\0';
            if (!expect(strstr(jb, "\"eval_mode\": \"df_only\"") != NULL &&
                        strstr(jb, "\"research_grade\": 0") != NULL,
                        "scene JSON records df_only and research_grade=0")) {
                return 1;
            }
        }

        snprintf(cmd, sizeof(cmd), "\"%s\" grid \"%s\" --field elf --spacing 0.9", aim_bin, stripped_h5);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0, "aim grid elf on stripped df_only .aimh5")) {
            return 1;
        }

        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>\"%s\"", aim_bin, cartoon_h5, err_log);
        if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0 &&
                    strstr(out, "reason=non_research_df_only") != NULL,
                    "aim verify --audit refuses df_only")) {
            return 1;
        }

        snprintf(qc_cmd, sizeof(qc_cmd), qc_format, aim_bin, "nonrelativistic_coulomb", -7.98, cartoon_h5, err_log);
        if (!expect(run_cmd_capture(qc_cmd, out, sizeof(out)) != 0 &&
                    strstr(out, "reason=non_research_df_only") != NULL,
                    "aim verify --qc-energy refuses df_only")) {
            return 1;
        }

        /* Explicit CLI tolerance and scale overrides on aim refine & aim run */
        {
            double dc_ov = 0.0, pt_ov = 0.0, sf_ov = 0.0;
            int32_t dcov = 0, ptov = 0;
            snprintf(cmd, sizeof(cmd),
                     "\"%s\" refine \"%s\" --density-cutoff 2.5e-4 --pop-tol=1.25e-2 --scale=0.75 --bie off --cpus 2 -q",
                     aim_bin, stripped_h5);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                        aim_h5_read_project_tolerances(stripped_h5, &dc_ov, &pt_ov, &sf_ov, &dcov, &ptov) == AIM_OK &&
                        fabs(dc_ov - 2.5e-4) < 1e-15 && fabs(pt_ov - 1.25e-2) < 1e-15 &&
                        fabs(sf_ov - 0.75) < 1e-15 && dcov == 1 && ptov == 1,
                        "aim refine --density-cutoff/--pop-tol/--scale override persisted")) {
                return 1;
            }

            snprintf(cmd, sizeof(cmd),
                     "\"%s\" run --in-h5 \"%s\" --out-aimh5 \"%s\" --density-cutoff=3e-4 --population-tolerance 9e-3 --coarser --bie off --cpus 2 -q",
                     aim_bin, stripped_h5, stripped_h5);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                        aim_h5_read_project_tolerances(stripped_h5, &dc_ov, &pt_ov, &sf_ov, &dcov, &ptov) == AIM_OK &&
                        fabs(dc_ov - 3e-4) < 1e-15 && fabs(pt_ov - 9e-3) < 1e-15 &&
                        fabs(sf_ov - 0.6) < 1e-15 && dcov == 1 && ptov == 1,
                        "aim run --density-cutoff/--population-tolerance/--coarser override persisted")) {
                return 1;
            }

            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --density-cutoff 0 -q 2>\"%s\"",
                     aim_bin, stripped_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0,
                        "aim run rejects non-positive --density-cutoff")) {
                return 1;
            }
            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --pop-tol -1 -q 2>\"%s\"",
                     aim_bin, stripped_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0,
                        "aim run rejects negative --pop-tol")) {
                return 1;
            }
        }

        /* Explicit CLI DF fit-construction flags (--df-max-l, --df-tau, --df-no-tier2, etc.) */
        {
            char df_opt_h5[512], df_opt_json[512], df_polish_h5[512], df_scene2[512];
            snprintf(df_opt_h5,    sizeof(df_opt_h5),    "%s/cli_df_opt_%d.aimh5",    AIM_BINARY_DIR, pid);
            snprintf(df_opt_json,  sizeof(df_opt_json),  "%s/cli_df_opt_%d.json",     AIM_BINARY_DIR, pid);
            snprintf(df_polish_h5, sizeof(df_polish_h5), "%s/cli_df_polish_%d.aimh5", AIM_BINARY_DIR, pid);
            snprintf(df_scene2,    sizeof(df_scene2),    "%s/cli_df_scene_%d.json",   AIM_BINARY_DIR, pid);
            (void)remove(df_opt_h5); (void)remove(df_opt_json); (void)remove(df_polish_h5); (void)remove(df_scene2);

            snprintf(cmd, sizeof(cmd),
                     "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --cartoon"
                     " --df-max-l 2 --df-aux-lindep=1e-5 --df-metric-lindep 1e-9"
                     " --df-tau=0.4 --df-xc-tol 1e-6 --df-tier2-tol=1e-6"
                     " --df-validate-samples 16 --bie off --coarser --json \"%s\" --cpus 2 -q",
                     aim_bin, AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", df_opt_h5, df_opt_json);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0,
                        "aim run --cartoon with explicit --df-* construction options")) {
                return 1;
            }
            aim_gaussian_df *gdf_c = aim_h5_load_gaussian_df(df_opt_h5, NULL);
            aim_gaussian_df_options gopt_c;
            if (!expect(gdf_c != NULL && aim_gaussian_df_get_options(gdf_c, &gopt_c) == AIM_OK &&
                        gopt_c.max_l_aux == 2 && gopt_c.disable_tier2 == 0 && gopt_c.validate_samples == 16 &&
                        fabs(gopt_c.aux_lindep - 1e-5) < 1e-15 && fabs(gopt_c.metric_lindep - 1e-9) < 1e-18 &&
                        fabs(gopt_c.sobolev_tau_bohr2 - 0.4) < 1e-15 && fabs(gopt_c.xc_eig_tol - 1e-6) < 1e-15 &&
                        fabs(gopt_c.tier2_occ_tol - 1e-6) < 1e-15,
                        "aim run persists all 8 --df-* options into .aimh5")) {
                aim_gaussian_df_destroy(gdf_c);
                return 1;
            }
            aim_gaussian_df_destroy(gdf_c);

            FILE *fjo = fopen(df_opt_json, "rb");
            char jobuf[16384] = {0};
            size_t jolen = fjo ? fread(jobuf, 1u, sizeof(jobuf) - 1u, fjo) : 0u;
            if (fjo) fclose(fjo);
            jobuf[jolen] = '\0';
            if (!expect(strstr(jobuf, "\"df_options\": {") != NULL &&
                        strstr(jobuf, "\"max_l_aux\": 2") != NULL &&
                        strstr(jobuf, "\"sobolev_tau_bohr2\": 0.4") != NULL &&
                        strstr(jobuf, "\"validate_samples\": 16") != NULL,
                        "aim run --json emits df_options object")) {
                return 1;
            }

            /* Implicit df_polish with --df-tau on <64-AO molecule via aim graph must NOT auto-bypass DF */
            snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\"",
                     aim_bin, AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", df_polish_h5);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0,
                        "convert lih wfx->aimh5 for aim graph --df-tau test")) {
                return 1;
            }
            snprintf(cmd, sizeof(cmd),
                     "\"%s\" graph \"%s\" --df-tau 0.35 --cpus 2",
                     aim_bin, df_polish_h5);
            int32_t pm_mode = -1, pm_rg = -1;
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                        aim_h5_read_eval_mode(df_polish_h5, &pm_mode, &pm_rg) == AIM_OK &&
                        pm_mode == AIM_DF_MODE_POLISH && pm_rg == 1,
                        "aim graph explicit --df-tau prevents implicit df_polish small-system bypass")) {
                return 1;
            }
            aim_gaussian_df *gdf_p = aim_h5_load_gaussian_df(df_polish_h5, NULL);
            aim_gaussian_df_options gopt_p;
            if (!expect(gdf_p != NULL && aim_gaussian_df_get_options(gdf_p, &gopt_p) == AIM_OK &&
                        fabs(gopt_p.sobolev_tau_bohr2 - 0.35) < 1e-15,
                        "df_polish persists explicit --df-tau")) {
                aim_gaussian_df_destroy(gdf_p);
                return 1;
            }
            aim_gaussian_df_destroy(gdf_p);

            snprintf(cmd, sizeof(cmd),
                     "\"%s\" grid \"%s\" --cartoon --field rho --name cached_df_rho --spacing 0.9",
                     aim_bin, df_opt_h5);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0,
                        "aim grid --cartoon reuses cached /aim/gaussian_df")) {
                return 1;
            }
            snprintf(cmd, sizeof(cmd),
                     "\"%s\" scene \"%s\" --cartoon --format json --out \"%s\"",
                     aim_bin, df_opt_h5, df_scene2);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0,
                        "aim scene --cartoon on unstripped .aimh5 reuses cached DF")) {
                return 1;
            }
            aim_gaussian_df *gdf_cached = aim_h5_load_gaussian_df(df_opt_h5, NULL);
            aim_gaussian_df_options gopt_cached;
            if (!expect(gdf_cached != NULL &&
                        aim_gaussian_df_get_options(gdf_cached, &gopt_cached) == AIM_OK &&
                        gopt_cached.max_l_aux == 2 && gopt_cached.disable_tier2 == 0,
                        "cached DF grid/scene preserves original max_l=2 without refit")) {
                aim_gaussian_df_destroy(gdf_cached);
                return 1;
            }
            aim_gaussian_df_destroy(gdf_cached);

            /* --df-no-tier2 across refine (--bie auto drops BIE cleanly), grid (elf fails, rho ok), scene */
            snprintf(cmd, sizeof(cmd),
                     "\"%s\" refine \"%s\" --cartoon --df-no-tier2 --bie auto --cpus 2 -q",
                     aim_bin, df_opt_h5);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0,
                        "aim refine --cartoon --df-no-tier2 --bie auto succeeds")) {
                return 1;
            }
            int32_t df_n_basins = 0, df_has_bie = -1;
            char df_partition[48] = {0};
            aim_h5_bie_status_record df_bie_status;
            if (!expect(aim_h5_read_basins(df_opt_h5, &df_n_basins, &df_has_bie, 0, NULL, NULL) == AIM_OK &&
                        df_n_basins > 0 && df_has_bie == 0 &&
                        aim_h5_read_bie_partition(df_opt_h5, df_partition, sizeof(df_partition), NULL) ==
                            AIM_ERR_UNSUPPORTED &&
                        aim_h5_read_bie_status(df_opt_h5, &df_bie_status) == AIM_OK &&
                        strcmp(df_bie_status.status, "unavailable") == 0 &&
                        strcmp(df_bie_status.reason, "density_fit_only") == 0,
                        "DF-only AUTO records unavailable canonical BIE without comparison rows")) {
                return 1;
            }
            aim_gaussian_df *gdf_nt = aim_h5_load_gaussian_df(df_opt_h5, NULL);
            aim_gaussian_df_report rep_nt;
            aim_gaussian_df_options opt_nt;
            if (!expect(gdf_nt != NULL &&
                        aim_gaussian_df_get_report(gdf_nt, &rep_nt) == AIM_OK &&
                        aim_gaussian_df_get_options(gdf_nt, &opt_nt) == AIM_OK &&
                        rep_nt.n_tier2_modes == 0 && opt_nt.disable_tier2 == 1,
                        "aim refine --df-no-tier2 records disable_tier2=1 and n_tier2_modes=0")) {
                aim_gaussian_df_destroy(gdf_nt);
                return 1;
            }
            aim_gaussian_df_destroy(gdf_nt);

            snprintf(cmd, sizeof(cmd),
                     "\"%s\" grid \"%s\" --cartoon --df-no-tier2 --field elf --spacing 0.9 2>\"%s\"",
                     aim_bin, df_opt_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0,
                        "aim grid --cartoon --df-no-tier2 refuses elf")) {
                return 1;
            }
            snprintf(cmd, sizeof(cmd),
                     "\"%s\" grid \"%s\" --cartoon --df-no-tier2 --field rho --name df_rho --spacing 0.9",
                     aim_bin, df_opt_h5);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0,
                        "aim grid --cartoon --df-no-tier2 --field rho succeeds")) {
                return 1;
            }
            snprintf(cmd, sizeof(cmd),
                     "\"%s\" scene \"%s\" --cartoon --df-max-l=8 --df-tau 0.5 --format json --out \"%s\"",
                     aim_bin, AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", df_scene2);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0,
                        "aim scene --cartoon --df-max-l=8 --df-tau 0.5 succeeds")) {
                return 1;
            }

            /* Reject invalid --df-* arguments and refit flags on stripped DF container */
            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --df-max-l 17 -q 2>\"%s\"",
                     aim_bin, df_opt_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0, "reject --df-max-l 17")) return 1;
            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --df-aux-lindep 1.0 -q 2>\"%s\"",
                     aim_bin, df_opt_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0, "reject --df-aux-lindep 1.0")) return 1;
            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --df-tau 0 -q 2>\"%s\"",
                     aim_bin, df_opt_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0, "reject --df-tau 0")) return 1;
            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --df-tier2 invalid -q 2>\"%s\"",
                     aim_bin, df_opt_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0, "reject --df-tier2 invalid")) return 1;
            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --df-tau 0.5 -q 2>\"%s\"",
                     aim_bin, stripped_h5, err_log);
            if (!expect(run_cmd_capture(cmd, out, sizeof(out)) != 0,
                        "reject --df-tau refit option on stripped DF-only .aimh5")) {
                return 1;
            }

            (void)remove(df_opt_h5); (void)remove(df_opt_json); (void)remove(df_polish_h5); (void)remove(df_scene2);
        }

        (void)remove(cartoon_h5); (void)remove(stripped_h5); (void)remove(cartoon_scene);
    } else {
        aim_test_skip("test_cli_modes: every .aimh5 behaviour of the CLI (compute, graph, refine, grid, scene, convert, DF modes) needs HDF5");
    }

    remove(seed_wfx); remove(out_h5); remove(out_json); remove(out_wfx);
    remove(out_cube); remove(out_js); remove(err_log);
#else
    aim_test_skip("test_cli_modes: the CLI process checks are not run on Windows");
#endif

    /* Parameter registry CLI inspection, overrides, and strict validation */
    snprintf(cmd, sizeof(cmd), "\"%s\" params", aim_bin);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                strstr(out, "basin.max_radial_panels") != NULL &&
                strstr(out, "--max-radial-panels") != NULL,
                "aim params lists documented parameter registry")) {
        return 1;
    }
    snprintf(cmd, sizeof(cmd), "\"%s\" params --domain df --json", aim_bin);
    if (!expect(run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                strstr(out, "\"key\": \"df.max_l\"") != NULL &&
                strstr(out, "\"max\": 16") != NULL,
                "aim params --domain df --json emits schema JSON")) {
        return 1;
    }
#if !defined(_WIN32)
    if (aim_has_hdf5()) {
        char p_h5[512];
        snprintf(p_h5, sizeof(p_h5), "%s/cli_params_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(cmd, sizeof(cmd),
                 "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --max-l 16 --set basin.max_radial_panels=64 --bie off --ints 0 --cpus 2 -q",
                 aim_bin, AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", p_h5);
        int prun = run_cmd_capture(cmd, out, sizeof(out)) == 0 &&
                   strstr(out, "MOL root") != NULL;
        (void)remove(p_h5);
        if (!expect(prun, "aim run accepts --max-l 16 and --set basin.max_radial_panels=64")) return 1;

        snprintf(cmd, sizeof(cmd),
                 "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --set quad.max_radial_panels=3.5 -q 2>\"%s\"",
                 aim_bin, AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", p_h5, err_log);
        int rfloat = run_cmd_capture(cmd, out, sizeof(out)) == 2;
        snprintf(cmd, sizeof(cmd),
                 "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --quad-max-radial-panels -1 -q 2>\"%s\"",
                 aim_bin, AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", p_h5, err_log);
        int rneg = run_cmd_capture(cmd, out, sizeof(out)) == 2;
        (void)remove(p_h5);
        (void)remove(err_log);
        if (!expect(rfloat && rneg, "aim run rejects float and negative integer counts with exit 2")) return 1;
    } else {
        aim_test_skip("test_cli_modes: the aim run parameter-rejection checks need HDF5");
    }
#endif

    printf("PASS: Full-flex CLI modes (drivers, params, compute, --cpus, graph/refine/grid/scene/convert, mcp, serve) verified.\n");
    return aim_test_status(0);
}
