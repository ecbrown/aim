/*
 * test_cli_bundle_args.c -- `aim bundle` reads the BIE and integrals argument of every molecule strictly.
 *
 * The BIE mode is off|on|auto (or 0|1|2) and the integrals mode is 0|1|2. Anything else, a typo, a number out of
 * range or text after the number, is a usage error (exit 2) that names the argument and leaves no bundle behind.
 * Before this check the arguments went through atoi, so "banana" silently became 0 and switched the basin
 * interaction energies off with exit 0.
 *
 * The program drives the installed command line (AIM_CLI_BIN_PATH); the command line is not part of the hosted
 * bundle, so there is no hosted twin of this test.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "aim_test_skip.h"

#if !defined(_WIN32)
#  include <sys/wait.h>
#else
#  define popen _popen
#  define pclose _pclose
#endif

#ifndef AIM_CLI_BIN_PATH
#  error "AIM_CLI_BIN_PATH names the command line under test"
#endif
#ifndef AIM_BINARY_DIR
#  error "AIM_BINARY_DIR names the scratch directory"
#endif

#define OUT_CAP 65536u

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

/* Runs cmd with stderr folded into stdout; returns the exit status (-1 when it could not run) */
static int run_capture(const char *cmd, char *out, size_t cap)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        size_t nr = fread(out + used, 1u, cap - 1u - used, fp);
        if (nr == 0) break;
        used += nr;
    }
    out[used] = '\0';
    char sink[512];
    while (fread(sink, 1u, sizeof(sink), fp) > 0) { /* drain so the child never blocks on a full pipe */ }
    int st = pclose(fp);
#if !defined(_WIN32)
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#else
    return st;
#endif
}

static int file_exists(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    fclose(fp);
    return 1;
}

/* One 1s Gaussian on a helium nucleus: a loadable file that the project run finishes in a fraction of a second */
static int write_helium_wfx(const char *path)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fprintf(fp,
        "<Title>\n Bundle Argument Test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 0.5\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Molecular Orbital Primitive Coefficients>\n<End of WFX File>\n", 4.23777208123757632e-01 /* (1/pi)^(3/4) */);
    int ok = !ferror(fp);
    if (fclose(fp) != 0) ok = 0;
    return ok;
}

/* `bundle` with one molecule, m1, and the two mode arguments as given */
static int bundle_one(const char *out_path, const char *wfx, const char *bie, const char *ints,
                      char *out, size_t cap)
{
    char cmd[2048];
    int n = snprintf(cmd, sizeof(cmd), "\"%s\" bundle \"%s\" title m1 \"%s\" \"%s\" \"%s\" 2>&1",
                     AIM_CLI_BIN_PATH, out_path, wfx, bie, ints);
    if (n < 0 || (size_t)n >= sizeof(cmd)) return -1;
    return run_capture(cmd, out, cap);
}

/* A mode argument that is not documented is refused with exit 2, the argument is named, and no file is created */
static int check_refused(const char *label, const char *bie, const char *ints, const char *offender,
                         const char *wfx, const char *out_path, char *out, size_t cap)
{
    (void)remove(out_path);
    int rc = bundle_one(out_path, wfx, bie, ints, out, cap);
    char msg[512];
    (void)snprintf(msg, sizeof(msg), "%s: exit status %d, expected the usage error 2", label, rc);
    int ok = expect(rc == 2, msg);
    (void)snprintf(msg, sizeof(msg), "%s: the message does not name the argument '%s'", label, offender);
    ok = expect(offender[0] == '\0' || strstr(out, offender) != NULL, msg) && ok;
    (void)snprintf(msg, sizeof(msg), "%s: a bundle file was left behind", label);
    ok = expect(!file_exists(out_path), msg) && ok;
    (void)remove(out_path);
    return ok;
}

int main(void)
{
#ifndef AIM_BUNDLE_HDF5_ENABLED
    {
        aim_test_skip("aim bundle output needs HDF5 (libaim built without HDF5)");
        return aim_test_status(0);
    }
#endif
    const char *wfx = AIM_BINARY_DIR "/cli_bundle_args_he.wfx";
    const char *bundle = AIM_BINARY_DIR "/cli_bundle_args.aimh5";
    char *out = (char *)malloc(OUT_CAP);
    if (!out) return 1;
    int ok = expect(write_helium_wfx(wfx), "write the helium fixture");
    (void)remove(bundle);

    /* the BIE argument: a typo, a number out of range, text after a number, a fraction, nothing at all */
    static const char *const bad_bie[] = {"banana", "3", "-1", "1x", "0.5", "", "2147483648", "ON"};
    for (size_t i = 0; ok && i < sizeof(bad_bie) / sizeof(bad_bie[0]); ++i) {
        char label[256];
        (void)snprintf(label, sizeof(label), "BIE argument '%s'", bad_bie[i]);
        ok = check_refused(label, bad_bie[i], "0", bad_bie[i], wfx, bundle, out, OUT_CAP);
    }
    /* the integrals argument: the same kinds of mistakes, and values atoi would have wrapped or truncated */
    static const char *const bad_ints[] = {"banana", "3", "-1", "2x", "1.5", "", "2147483648", "4294967297", "0x1"};
    for (size_t i = 0; ok && i < sizeof(bad_ints) / sizeof(bad_ints[0]); ++i) {
        char label[256];
        (void)snprintf(label, sizeof(label), "integrals argument '%s'", bad_ints[i]);
        ok = check_refused(label, "off", bad_ints[i], bad_ints[i], wfx, bundle, out, OUT_CAP);
    }

    /* a typo in the second molecule is found before the first one is run or written */
    if (ok) {
        char cmd[2048];
        (void)remove(bundle);
        int n = snprintf(cmd, sizeof(cmd), "\"%s\" bundle \"%s\" title m1 \"%s\" off 0 m2 \"%s\" 1 banana 2>&1",
                         AIM_CLI_BIN_PATH, bundle, wfx, wfx);
        int rc = (n > 0 && (size_t)n < sizeof(cmd)) ? run_capture(cmd, out, OUT_CAP) : -1;
        ok = expect(rc == 2, "a bad argument of the second molecule is a usage error") &&
             expect(strstr(out, "banana") != NULL && strstr(out, "m2") != NULL,
                    "the message names the second molecule and its argument") &&
             expect(!file_exists(bundle), "nothing is written when the second molecule's argument is bad");
        (void)remove(bundle);
    }

    /* the documented spellings still work and the BIE mode takes effect: off computes none, on and auto do */
    static const struct { const char *bie, *ints, *expect_bie; } good[] = {
        {"off", "0", "has_bie=0"}, {"0", "1", "has_bie=0"}, {"on", "2", "has_bie=1"},
        {"1", "0", "has_bie=1"}, {"auto", "1", "has_bie=1"}, {"2", "2", "has_bie=1"}};
    for (size_t i = 0; ok && i < sizeof(good) / sizeof(good[0]); ++i) {
        char label[256];
        (void)remove(bundle);
        int rc = bundle_one(bundle, wfx, good[i].bie, good[i].ints, out, OUT_CAP);
        (void)snprintf(label, sizeof(label), "valid arguments %s %s run (exit %d)", good[i].bie, good[i].ints, rc);
        ok = expect(rc == 0 && strstr(out, "BUNDLE") != NULL, label);
        (void)snprintf(label, sizeof(label), "valid arguments %s %s report %s", good[i].bie, good[i].ints,
                       good[i].expect_bie);
        ok = expect(strstr(out, good[i].expect_bie) != NULL, label) && ok;
        (void)remove(bundle);
    }

    (void)remove(wfx);
    free(out);
    if (!ok) return 1;
    printf("PASS: test_cli_bundle_args (BIE and integrals arguments of aim bundle refused unless documented).\n");
    return 0;
}
