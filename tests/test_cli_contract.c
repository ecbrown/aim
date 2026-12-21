/*
 * test_cli_contract.c — What a host runner may rely on in the aim CLI and in the status codes (HOST_SYNC_SPEC.md,
 * "The CLI and result contract")
 *
 *   - the numeric values of the library status codes, as constants of the public header;
 *   - the process exit status: 0 success, 1 the command ran and failed, 2 usage or a refused request;
 *   - the pre-0.0.2 flags --iqa, --no-iqa and --iqa-curvature are refused by every subcommand with exit status 2 and a
 *     message that says "use --bie", before any work is done;
 *   - aim verify --audit ends its line with status=passed, status=partial or status=failed, and exits non-zero
 *     exactly when the status is failed;
 *   - the keys of the run summary written by aim run --json.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(_WIN32)
#  include <sys/stat.h>
#  include <sys/types.h>
#  include <sys/wait.h>
#  include <unistd.h>
#endif

#ifndef AIM_CLI_BIN_PATH
#  define AIM_CLI_BIN_PATH "aim"
#endif
#ifndef AIM_CLI_NAME
#  define AIM_CLI_NAME "aim"
#endif

/* ---- the numeric values of the library status codes (a bridge compares against these numbers) ---- */
_Static_assert(AIM_OK == 0, "AIM_OK is 0");
_Static_assert(AIM_ERR_ARG == -1, "AIM_ERR_ARG is -1");
_Static_assert(AIM_ERR_NOMEM == -2, "AIM_ERR_NOMEM is -2");
_Static_assert(AIM_ERR_RANGE == -3, "AIM_ERR_RANGE is -3");
_Static_assert(AIM_ERR_IO == -4, "AIM_ERR_IO is -4");
_Static_assert(AIM_ERR_PARSE == -5, "AIM_ERR_PARSE is -5");
_Static_assert(AIM_ERR_CONVERGE == -6, "AIM_ERR_CONVERGE is -6");
_Static_assert(AIM_ERR_UNSUPPORTED == -8, "AIM_ERR_UNSUPPORTED is -8 (-7 is not assigned)");
_Static_assert(AIM_ERR_PRECISION == -9, "AIM_ERR_PRECISION is -9");
_Static_assert(AIM_ERR_LEGACY_WALLED == -10, "AIM_ERR_LEGACY_WALLED is -10");

#if defined(_WIN32)

int main(void)
{
    printf("SKIP: the CLI contract test needs a POSIX shell.\n");
    return 0;
}

#else

static int failures = 0;

#define CHECK(cond, msg)                                         \
    do {                                                         \
        if (!(cond)) {                                           \
            fprintf(stderr, "FAIL: %s\n", msg);                  \
            ++failures;                                          \
        }                                                        \
    } while (0)

enum { PATH_CAP = 1024 };

#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static void fmt(char *dst, size_t cap, const char *format, ...)
{
    va_list ap;
    va_start(ap, format);
    (void)vsnprintf(dst, cap, format, ap);
    va_end(ap);
}

static int run_capture(const char *cmd, char *buf, size_t cap)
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
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
}

static int exists(const char *path)
{
    struct stat st;
    return stat(path, &st) == 0;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fputs(text, fp) >= 0;
    if (fclose(fp) != 0) ok = 0;
    return ok;
}

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long size = ftell(fp);
    if (size < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *text = (char *)malloc((size_t)size + 1u);
    if (!text) { fclose(fp); return NULL; }
    size_t got = fread(text, 1u, (size_t)size, fp);
    fclose(fp);
    text[got] = '\0';
    return text;
}

/* A hydrogen atom, STO-3G: one electron, one attractor; aim run of it takes a fraction of a second. */
static const char *const H_ATOM_WFX =
    "<Title>\n H atom STO-3G\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
    "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 3\n</Number of Primitives>\n"
    "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
    "<Net Charge>\n 0.000000000000000e+00\n</Net Charge>\n<Number of Electrons>\n 1\n</Number of Electrons>\n"
    "<Nuclear Charges>\n 1.000000000000000e+00\n</Nuclear Charges>\n"
    "<Nuclear Cartesian Coordinates>\n 0.000000000000000e+00 0.000000000000000e+00 0.000000000000000e+00\n"
    "</Nuclear Cartesian Coordinates>\n"
    "<Primitive Centers>\n 1 1 1\n</Primitive Centers>\n<Primitive Types>\n 1 1 1\n</Primitive Types>\n"
    "<Primitive Exponents>\n 3.425250910000000e+00 6.239137300000000e-01 1.688554000000000e-01\n"
    "</Primitive Exponents>\n"
    "<Molecular Orbital Occupation Numbers>\n 1.000000000000000e+00\n</Molecular Orbital Occupation Numbers>\n"
    "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n"
    " 2.769343609526476e-01 2.678388517525271e-01 8.347366961692530e-02\n"
    "</Molecular Orbital Primitive Coefficients>\n<End of WFX File>\n";

/* the top-level keys of the run summary that aim run --json writes (HOST_SYNC_SPEC.md) */
static const char *const RUN_SUMMARY_KEYS[] = {
    "engine_version", "status", "run_rc", "bie_requested", "ints_requested", "ints_effective", "in_wfx", "in_h5",
    "out_h5", "out_wfx", "selector", "diagnostics_requested", "diagnostics_h5_group", "libver", "n_cps",
    "counts_nbrc", "euler", "n_atoms", "n_unconverged_basins", "sum_N", "sum_L", "sum_G", "sum_K", "has_bie",
    "is_4c", "sum_E_BIE", "n_traced_paths", "n_path_points", "has_approx_density", "has_integrals", "eval_mode",
    "research_grade", "scale_factor", "density_cutoff", "population_tolerance", "density_cutoff_override",
    "population_tolerance_override", "df_options", "wall_sec"};

int main(void)
{
    const char *aim_bin = AIM_CLI_BIN_PATH;
    char dir[512], seed[PATH_CAP], container[PATH_CAP], summary[PATH_CAP], missing[PATH_CAP];
    char xyz[PATH_CAP], scf_wfx[PATH_CAP], cmd[8192], out[65536];
    const int pid = (int)getpid();
    fmt(dir, sizeof(dir), "%s/cli_contract_%d", AIM_BINARY_DIR, pid);
    if (mkdir(dir, 0777) != 0) {
        fprintf(stderr, "FAIL: cannot create %s\n", dir);
        return 1;
    }
    fmt(seed, sizeof(seed), "%s/h.wfx", dir);
    fmt(container, sizeof(container), "%s/h.aimh5", dir);
    fmt(summary, sizeof(summary), "%s/h.json", dir);
    fmt(missing, sizeof(missing), "%s/absent.wfx", dir);
    fmt(xyz, sizeof(xyz), "%s/h2.xyz", dir);
    fmt(scf_wfx, sizeof(scf_wfx), "%s/h2_cc-pvdz.wfx", dir);
    CHECK(write_text(seed, H_ATOM_WFX), "write the seed wavefunction");

    /* ---- exit status: 0 success, 2 usage ---- */
    fmt(cmd, sizeof(cmd), "\"%s\" --version 2>&1", aim_bin);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 &&
              strncmp(out, AIM_CLI_NAME " " AIM_VERSION_STRING " (hdf5=", sizeof(AIM_CLI_NAME " " AIM_VERSION_STRING " (hdf5=") - 1u) == 0,
          "aim --version exits 0 and names the version, all of its parts");
    fmt(cmd, sizeof(cmd), "\"%s\" nosuchcommand 2>&1", aim_bin);
    CHECK(run_capture(cmd, out, sizeof(out)) == 2, "an unknown subcommand exits 2");
    fmt(cmd, sizeof(cmd), "\"%s\" 2>&1", aim_bin);
    CHECK(run_capture(cmd, out, sizeof(out)) == 2, "no subcommand exits 2");
    fmt(cmd, sizeof(cmd), "\"%s\" verify 2>&1", aim_bin);
    CHECK(run_capture(cmd, out, sizeof(out)) == 2, "aim verify without a target exits 2");
    fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --nosuchoption 2>&1", aim_bin, seed);
    CHECK(run_capture(cmd, out, sizeof(out)) == 2, "an unknown option exits 2");

    /* ---- --iqa and its relatives: exit 2, "use --bie", before any work, in every subcommand ---- */
    static const char *const old_flags[] = {"--iqa on", "--iqa=on", "--no-iqa", "--iqa-curvature"};
    static const char *const commands[] = {"run", "scf", "compute", "refine", "grid", "graph", "verify", "energy", "scene"};
    for (size_t c = 0; c < sizeof(commands) / sizeof(commands[0]); ++c) {
        for (size_t f = 0; f < sizeof(old_flags) / sizeof(old_flags[0]); ++f) {
            char msg[160];
            fmt(cmd, sizeof(cmd), "\"%s\" %s \"%s\" %s 2>&1", aim_bin, commands[c], seed, old_flags[f]);
            const int rc = run_capture(cmd, out, sizeof(out));
            fmt(msg, sizeof(msg), "aim %s %s exits 2 and says use --bie", commands[c], old_flags[f]);
            CHECK(rc == 2 && strstr(out, "use --bie") != NULL, msg);
        }
    }
    fmt(cmd, sizeof(cmd), "\"%s\" corpus --no-iqa 2>&1", aim_bin);
    CHECK(run_capture(cmd, out, sizeof(out)) == 2 && strstr(out, "use --bie") != NULL,
          "aim corpus --no-iqa exits 2 and says use --bie");
    CHECK(!exists(container), "a refused --iqa run writes nothing");
    /* the new spelling is not refused as such: it fails only for the reason of its own (here: no such input) */
    fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --bie off 2>&1", aim_bin, missing);
    (void)run_capture(cmd, out, sizeof(out));
    CHECK(strstr(out, "use --bie") == NULL, "--bie is not refused");

    /* A named-basis scalar SCF writes a lossless contracted-basis archive in WFX. */
    static const char H2_XYZ[] = "2\nunits=bohr\nH 0 0 -0.7\nH 0 0 0.7\n";
    CHECK(write_text(xyz, H2_XYZ), "write H2 geometry for the named-basis SCF CLI");
    fmt(cmd, sizeof(cmd), "\"%s\" scf \"%s\" --basis cc-pvdz --charge 0 --mult 1 --state-target full-group --wfx \"%s\" --cpus 1 2>&1",
        aim_bin, xyz, scf_wfx);
    int scf_rc = run_capture(cmd, out, sizeof(out));
    CHECK(scf_rc == 0 && exists(scf_wfx) && strstr(out, "basis=cc-pvdz") &&
          strstr(out, "state-target=full-group") && strstr(out, "E="),
          "aim scf solves the named-basis full-group H2 target and reports its native energy");
    char *scf_text = read_text(scf_wfx);
    CHECK(scf_text && strstr(scf_text, "<Model>\n RHF\n</Model>") &&
          strstr(scf_text, "<AIM Basis Shell Record Count>"),
          "aim scf exports determinant model and the exact contracted shell archive");
    free(scf_text);

    if (aim_has_hdf5()) {
        /* ---- exit status 1: the command ran and failed ---- */
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --bie off --ints 0 --cpus 2 -q 2>&1", aim_bin, missing);
        CHECK(run_capture(cmd, out, sizeof(out)) == 1, "aim run of an input that does not exist exits 1");
        fmt(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", aim_bin, missing);
        CHECK(run_capture(cmd, out, sizeof(out)) == 1, "aim verify --audit of a file that does not exist exits 1");

        /* ---- a run that completes: exit 0, run_rc and status in the summary, and every documented key ---- */
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --bie off --ints 0 --cpus 2 -q --json \"%s\" 2>&1", aim_bin, seed, summary);
        int rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(container), "aim run completes with exit 0");
        CHECK(strstr(out, "(run_rc=0 ") != NULL, "the FILE line carries run_rc");
        char *json = read_text(summary);
        CHECK(json != NULL, "aim run --json writes the summary");
        if (json) {
            for (size_t k = 0; k < sizeof(RUN_SUMMARY_KEYS) / sizeof(RUN_SUMMARY_KEYS[0]); ++k) {
                char needle[96], msg[160];
                fmt(needle, sizeof(needle), "\"%s\":", RUN_SUMMARY_KEYS[k]);
                fmt(msg, sizeof(msg), "the run summary has the key %s", RUN_SUMMARY_KEYS[k]);
                CHECK(strstr(json, needle) != NULL, msg);
            }
            CHECK(strstr(json, "\"status\": \"completed\"") != NULL && strstr(json, "\"run_rc\": 0,") != NULL,
                  "a converged run says status completed and run_rc 0");
            CHECK(strstr(json, "\"engine_version\": \"" AIM_VERSION_STRING "\"") != NULL,
                  "the run summary names the engine version, with the four parts of a patch release");
            free(json);
        }

        /* ---- aim verify --audit: the status token, and the exit status that goes with it ---- */
        fmt(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", aim_bin, container);
        rc = run_capture(cmd, out, sizeof(out));
        const char *audit = strstr(out, "  AUDIT ");
        const char *audit_end = audit ? strchr(audit, '\n') : NULL;
        const char *status = audit ? strstr(audit, " status=") : NULL;
        const int status_in_audit = status && audit_end && status < audit_end;
        const int is_passed = status_in_audit && strncmp(status, " status=passed\n", 15) == 0;
        const int is_partial = status_in_audit && strncmp(status, " status=partial\n", 16) == 0;
        const int is_failed = status_in_audit && strncmp(status, " status=failed\n", 15) == 0;
        CHECK(is_passed || is_partial || is_failed, "the audit line ends with status=passed, partial or failed");
        CHECK(audit != NULL, "the audit line starts with AUDIT");
        CHECK(rc == (is_failed ? 1 : 0), "aim verify --audit exits non-zero exactly when the status is failed");
        fmt(cmd, sizeof(cmd), "\"%s\" verify \"%s\" 2>&1", aim_bin, container);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "  MOL ") != NULL,
              "aim verify without --audit prints the MOL line and exits 0");
        /* a file that is not an AIM container is a failure of the command, not a usage error */
        fmt(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", aim_bin, seed);
        CHECK(run_capture(cmd, out, sizeof(out)) != 0, "aim verify --audit of a bare WFX without topology does not pass silently");
    }

    (void)remove(container);
    (void)remove(summary);
    (void)remove(seed);
    (void)remove(scf_wfx);
    (void)remove(xyz);
    (void)rmdir(dir);
    if (failures) {
        fprintf(stderr, "%d check(s) failed\n", failures);
        return 1;
    }
    printf("PASS: CLI exit statuses, --iqa refusal, audit status token and run summary keys, and the status code values.\n");
    return 0;
}

#endif
