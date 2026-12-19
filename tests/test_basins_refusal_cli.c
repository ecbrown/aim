/*
 * test_basins_refusal_cli.c - a density with no isolated attractor is refused with a named reason on the terminal, in
 * the JSON summary (status "refused") and in the file, with exit status 2, never as a molecule of N = 0
 * (CONVENTIONS.md K3, blocker B25).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "basins_refusal_fixture.h"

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
        printf("basins_refusal_cli: HDF5 is not available; nothing to test\n");
        return 0;
    }
    const char *bin = AIM_CLI_BIN_PATH;
    const int pid = (int)getpid();
    char wfx[1024], h5[1024], js[1024], cmd[4096], out[65536], file[65536];

    snprintf(wfx, sizeof(wfx), "%s/refcli_%d_pshell.wfx", AIM_BINARY_DIR, pid);
    snprintf(h5, sizeof(h5), "%s/refcli_%d_pshell.aimh5", AIM_BINARY_DIR, pid);
    snprintf(js, sizeof(js), "%s/refcli_%d_pshell.json", AIM_BINARY_DIR, pid);
    CHECK(k3_write_p_shell(wfx), "write the p-shell fixture");
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --cpus 2 -q --json \"%s\" 2>&1",
             bin, wfx, h5, js);
    CHECK(run_capture(cmd, out, sizeof(out)) == 2, "a refused run exits with status 2");
    CHECK(strstr(out, "REFUSED [no_isolated_attractor]") != NULL && strstr(out, "no isolated attractor") != NULL &&
          strstr(out, "degenerate maximum manifold") != NULL, "the terminal names the reason");
    CHECK(strstr(out, "basins=none") != NULL, "the terminal does not report a molecule of N = 0");
    CHECK(read_file(js, file, sizeof(file)) && strstr(file, "\"status\": \"refused\"") != NULL &&
          strstr(file, "\"code\": \"no_isolated_attractor\"") != NULL &&
          strstr(file, "degenerate maximum manifold") != NULL && strstr(file, "\"sum_N\": null") != NULL,
          "the JSON summary says refused, with the code and the reason, and no population");
    char code[64] = {0}, reason[1024] = {0};
    CHECK(aim_h5_read_project_refusal(h5, code, sizeof(code), reason, sizeof(reason), NULL) == AIM_OK &&
          strcmp(code, "no_isolated_attractor") == 0 && strstr(reason, "degenerate maximum manifold") != NULL,
          "the file says refused");
    (void)remove(wfx); (void)remove(h5); (void)remove(js);


    if (g_failures) {
        fprintf(stderr, "basins_refusal_cli: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("basins_refusal_cli: all checks passed\n");
    return 0;
}
