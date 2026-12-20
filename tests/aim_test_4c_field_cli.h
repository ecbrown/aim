/*
 * aim_test_4c_field_cli.h — CLI audit capture shared by the 4c field tests
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TEST_4C_FIELD_CLI_H
#define AIM_TEST_4C_FIELD_CLI_H

#include <stdio.h>

#ifndef AIM_CLI_BIN_PATH
#  define AIM_CLI_BIN_PATH ""
#endif

#if !defined(_WIN32)
#  include <sys/wait.h>
#else
#  define popen _popen
#  define pclose _pclose
#endif

static int aim_test_4c_verify_audit(const char *path, char *buf, size_t cap)
{
    if (!buf || !cap) return -1;
    buf[0] = '\0';
    char cmd[4096];
    const int n = snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, path);
    if (n < 0 || (size_t)n >= sizeof(cmd)) return -1;
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        const size_t got = fread(buf + used, 1u, cap - 1u - used, fp);
        if (got == 0) break;
        used += got;
    }
    buf[used] = '\0';
    const int complete = fgetc(fp) == EOF && !ferror(fp);
    const int status = pclose(fp);
    if (!complete || status == -1) return -1;
#if !defined(_WIN32)
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
#else
    return status;
#endif
}

#endif
