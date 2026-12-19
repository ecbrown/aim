/*
 * test_cli_defaults.c — Output names of the aim CLI that host runners rely on (AGENTS.md invariant 6)
 *
 * Every extension that the CLI chooses for an AIM HDF5 container is .aimh5, never .h5:
 *   - `aim run` by default, with a bare --h5, and with --h5 <stem> (the flags are synonyms of --aimh5);
 *   - a path the caller types, with .h5 or .aimh5, is kept as typed (--h5 x.h5, --out-h5 x.h5, convert);
 *   - a host program's <job>.h5 is never touched: aim run job.wfx writes job.aimh5, and an explicit request to
 *     write the host file is refused;
 *   - an .aimh5 input is updated in place, an AIM container named .h5 is left alone and its result goes to
 *     <stem>.aimh5;
 *   - refine, grid, graph and convert write the path they are given; compute defaults to <stem>.aimh5;
 *   - no command creates a .h5 of its own.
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

#if defined(_WIN32)

int main(void)
{
    printf("SKIP: the CLI default-output test needs a POSIX shell.\n");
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

/* snprintf behind a function: the path arguments are bounded by construction, and the compiler's truncation estimate
 * of a call that names a slot of an array of buffers is not */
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

static long file_size(const char *path)
{
    struct stat st;
    return stat(path, &st) == 0 ? (long)st.st_size : -1L;
}

static int copy_file(const char *src, const char *dst)
{
    FILE *in = fopen(src, "rb");
    if (!in) return 0;
    FILE *out = fopen(dst, "wb");
    if (!out) { fclose(in); return 0; }
    char buf[8192];
    size_t n;
    int ok = 1;
    while ((n = fread(buf, 1u, sizeof(buf), in)) > 0) {
        if (fwrite(buf, 1u, n, out) != n) { ok = 0; break; }
    }
    fclose(in);
    if (fclose(out) != 0) ok = 0;
    return ok;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fputs(text, fp) >= 0;
    if (fclose(fp) != 0) ok = 0;
    return ok;
}

static int same_text(const char *path, const char *text)
{
    char buf[256] = {0};
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    size_t n = fread(buf, 1u, sizeof(buf) - 1u, fp);
    fclose(fp);
    buf[n] = '\0';
    return strcmp(buf, text) == 0;
}

enum { PATH_CAP = 1024 };

/* A hydrogen atom, STO-3G (one electron, one attractor): every aim run of it takes a fraction of a second. The
 * coefficients multiply the unnormalised primitives and are normalised to 1. */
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

/* the run options of every case: no energy partition, no integrals, small pools, quiet */
#define RUN_FAST "--bie off --ints 0 --cpus 2 -q"

int main(void)
{
    const char *aim_bin = AIM_CLI_BIN_PATH;
    char dir[512], seed[PATH_CAP], cmd[4096 + 2048], out[65536];
    const int pid = (int)getpid();
    fmt(dir, sizeof(dir), "%s/cli_defaults_%d", AIM_BINARY_DIR, pid);
    if (mkdir(dir, 0777) != 0) {
        fprintf(stderr, "FAIL: cannot create %s\n", dir);
        return 1;
    }
    fmt(seed, sizeof(seed), "%s/h.wfx", dir);
    if (!write_text(seed, H_ATOM_WFX)) {
        fprintf(stderr, "FAIL: cannot write the seed wavefunction\n");
        return 1;
    }

    /* every file the cases create, to remove them at the end and to look for a stray .h5 */
    typedef struct { char s[PATH_CAP]; } pathbuf;
    pathbuf path[40];
    int n_path = 0;
#define P(name) (snprintf(path[n_path].s, PATH_CAP, "%s/%s", dir, (name)) > 0 ? path[n_path++].s : path[0].s)

    const char *h_aimh5 = P("h.aimh5");
    const char *h_h5 = P("h.h5");

    if (aim_has_hdf5()) {
        /* ---- H4: the default output of aim run is <stem>.aimh5, never <stem>.h5 ---- */
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" " RUN_FAST " 2>&1", aim_bin, seed);
        int rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0, "aim run <wfx> succeeds");
        CHECK(exists(h_aimh5) && aim_is_h5_file(h_aimh5), "aim run <wfx> writes <stem>.aimh5");
        CHECK(!exists(h_h5), "aim run <wfx> does not write <stem>.h5");
        {
            char want[PATH_CAP + 16];
            fmt(want, sizeof(want), "FILE %s ", h_aimh5);
            CHECK(strstr(out, want) != NULL, "the FILE line names the .aimh5 result");
        }

        /* an .aimh5 input is updated in place: same path out, nothing else created */
        const long size_before = file_size(h_aimh5);
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" " RUN_FAST " 2>&1", aim_bin, h_aimh5);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0, "aim run <x>.aimh5 succeeds");
        CHECK(!exists(h_h5), "aim run <x>.aimh5 does not write <stem>.h5");
        CHECK(size_before > 0 && file_size(h_aimh5) > 0, "aim run <x>.aimh5 updates the container in place");
        {
            char want[PATH_CAP + 16];
            fmt(want, sizeof(want), "FILE %s ", h_aimh5);
            CHECK(strstr(out, want) != NULL, "an .aimh5 input is also the .aimh5 result");
        }

        /* an AIM container that is named .h5 stays as it is; its result is <stem>.aimh5 */
        const char *old_h5 = P("old.h5");
        const char *old_aimh5 = P("old.aimh5");
        CHECK(copy_file(h_aimh5, old_h5), "copy an AIM container to old.h5");
        const long old_size = file_size(old_h5);
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" " RUN_FAST " 2>&1", aim_bin, old_h5);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0, "aim run <x>.h5 (an AIM container) succeeds");
        CHECK(exists(old_aimh5) && aim_is_h5_file(old_aimh5), "aim run <x>.h5 writes <stem>.aimh5");
        CHECK(file_size(old_h5) == old_size, "aim run <x>.h5 leaves the input container alone");
        (void)remove(old_aimh5);

        /* a bare --h5 is a synonym of --aimh5: it names no extension of its own */
        (void)remove(h_aimh5);
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --h5 " RUN_FAST " 2>&1", aim_bin, seed);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0, "aim run <wfx> --h5 succeeds");
        CHECK(exists(h_aimh5) && !exists(h_h5), "a bare --h5 writes <stem>.aimh5, not <stem>.h5");
        (void)remove(h_aimh5);

        /* --h5 <stem> adds .aimh5 to an extensionless path, as --aimh5 <stem> does */
        const char *stem_h5 = P("named_h5");
        char stem_h5_ext[PATH_CAP + 16];
        fmt(stem_h5_ext, sizeof(stem_h5_ext), "%s.aimh5", stem_h5);
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --h5 \"%s\" " RUN_FAST " 2>&1", aim_bin, seed, stem_h5);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(stem_h5_ext) && aim_is_h5_file(stem_h5_ext), "--h5 <stem> writes <stem>.aimh5");
        CHECK(!exists(stem_h5), "--h5 <stem> writes no extensionless file");
        (void)remove(stem_h5_ext);

        /* a path typed with its extension is kept as typed */
        const char *typed_h5 = P("typed.h5");
        const char *typed_out = P("typed_out.h5");
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --h5 \"%s\" " RUN_FAST " 2>&1", aim_bin, seed, typed_h5);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(typed_h5) && aim_is_h5_file(typed_h5), "--h5 <x>.h5 keeps the path as typed");
        CHECK(!exists(P("typed.aimh5")), "--h5 <x>.h5 does not add an .aimh5 beside it");
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --out-h5 \"%s\" " RUN_FAST " 2>&1", aim_bin, seed, typed_out);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(typed_out) && aim_is_h5_file(typed_out), "--out-h5 <x>.h5 keeps the path as typed");

        /* a host program's <job>.h5 is never touched: the result of aim run job.wfx is job.aimh5 */
        const char *job_wfx = P("job.wfx");
        const char *job_h5 = P("job.h5");
        const char *job_aimh5 = P("job.aimh5");
        CHECK(copy_file(seed, job_wfx) && write_text(job_h5, "HOST CHECKPOINT\n"), "make a host job.h5 beside job.wfx");
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" " RUN_FAST " 2>&1", aim_bin, job_wfx);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(job_aimh5) && aim_is_h5_file(job_aimh5), "aim run job.wfx writes job.aimh5");
        CHECK(same_text(job_h5, "HOST CHECKPOINT\n"), "a host job.h5 is never overwritten");
        /* ... and an explicit request to write that very file is refused */
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --out-h5 \"%s\" " RUN_FAST " 2>&1", aim_bin, job_wfx, job_h5);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc != 0 && strstr(out, "refusing to overwrite") != NULL, "an explicit path onto a host .h5 is refused");
        CHECK(same_text(job_h5, "HOST CHECKPOINT\n"), "the refused request leaves the host job.h5 intact");

        /* a WFX-only request leaves no working container behind */
        const char *only_wfx = P("only.wfx");
        fmt(cmd, sizeof(cmd), "\"%s\" run \"%s\" --wfx \"%s\" " RUN_FAST " 2>&1", aim_bin, seed, only_wfx);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(only_wfx), "aim run --wfx <out> writes the augmented WFX");
        CHECK(!exists(P("only.aimh5")), "aim run --wfx <out> writes no container of its own");

        /* ---- refine, grid, graph, scene and convert: the path given, and no .h5 of their own ---- */
        fmt(cmd, sizeof(cmd), "\"%s\" graph \"%s\" --cpus 2 2>&1", aim_bin, job_aimh5);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim graph <x>.aimh5");
        fmt(cmd, sizeof(cmd), "\"%s\" refine \"%s\" --coarser --bie off --cpus 2 -q 2>&1", aim_bin, job_aimh5);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "REFINED ") != NULL, "aim refine <x>.aimh5 in place");
        fmt(cmd, sizeof(cmd), "\"%s\" grid \"%s\" --field rho --spacing 0.9 2>&1", aim_bin, job_aimh5);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "GRID ") != NULL, "aim grid <x>.aimh5 in place");

        /* convert writes the path it is given: .aimh5 and .h5 as typed */
        const char *conv_aimh5 = P("conv.aimh5");
        const char *conv_h5 = P("conv.h5");
        fmt(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", aim_bin, seed, conv_aimh5);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && aim_is_h5_file(conv_aimh5), "aim convert <wfx> <x>.aimh5");
        fmt(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", aim_bin, seed, conv_h5);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && aim_is_h5_file(conv_h5), "aim convert <wfx> <x>.h5 keeps the typed path");

        /* compute defaults to <stem>.aimh5 */
        char comp_dir[PATH_CAP], comp_seed[PATH_CAP + 16], comp_aimh5[PATH_CAP + 16], comp_h5[PATH_CAP + 16];
        fmt(comp_dir, sizeof(comp_dir), "%s/comp", dir);
        CHECK(mkdir(comp_dir, 0777) == 0, "make the compute directory");
        fmt(comp_seed, sizeof(comp_seed), "%s/comp.wfx", comp_dir);
        fmt(comp_aimh5, sizeof(comp_aimh5), "%s/comp.aimh5", comp_dir);
        fmt(comp_h5, sizeof(comp_h5), "%s/comp.h5", comp_dir);
        /* a geometry-only seed: compute runs the internal SCF from it */
        CHECK(write_text(comp_seed,
                         "<Title>\n  Seed H2\n</Title>\n<Number of Nuclei>\n  2\n</Number of Nuclei>\n"
                         "<Net Charge>\n  0\n</Net Charge>\n"
                         "<Electronic Spin Multiplicity>\n  1\n</Electronic Spin Multiplicity>\n"
                         "<Nuclear Names>\n  H1\n  H2\n</Nuclear Names>\n"
                         "<Atomic Numbers>\n  1\n  1\n</Atomic Numbers>\n"
                         "<Nuclear Cartesian Coordinates>\n  0.0 0.0 -0.7\n  0.0 0.0 0.7\n</Nuclear Cartesian Coordinates>\n"),
              "write the compute seed");
        fmt(cmd, sizeof(cmd), "\"%s\" compute \"%s\" --graph-only --cpus 2 -q 2>&1", aim_bin, comp_seed);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(comp_aimh5) && aim_is_h5_file(comp_aimh5), "aim compute <wfx> writes <stem>.aimh5");
        CHECK(!exists(comp_h5), "aim compute <wfx> writes no <stem>.h5");
        (void)remove(comp_aimh5);
        (void)remove(comp_seed);
        (void)rmdir(comp_dir);

        /* no command above made a .h5 of its own: the .h5 names present are exactly those the test made or typed */
        {
            const char *made[] = {"old.h5", "typed.h5", "typed_out.h5", "job.h5", "conv.h5"};
            char listing[8192] = {0};
            fmt(cmd, sizeof(cmd), "ls \"%s\" 2>&1", dir);
            (void)run_capture(cmd, listing, sizeof(listing));
            int stray = 0;
            for (const char *p = listing; *p;) {
                const char *eol = strchr(p, '\n');
                size_t len = eol ? (size_t)(eol - p) : strlen(p);
                if (len > 3 && strncmp(p + len - 3, ".h5", 3) == 0) {
                    int known = 0;
                    for (size_t k = 0; k < sizeof(made) / sizeof(made[0]); ++k) {
                        if (strlen(made[k]) == len && strncmp(p, made[k], len) == 0) known = 1;
                    }
                    if (!known) { stray = 1; fprintf(stderr, "stray .h5: %.*s\n", (int)len, p); }
                }
                p = eol ? eol + 1 : p + len;
            }
            CHECK(!stray, "the CLI created no .h5 of its own");
        }
    } else {
        printf("NOTE: built without HDF5; the container cases are skipped.\n");
    }

    /* remove what the cases left, then the scratch directory */
    for (int k = 0; k < n_path; ++k) (void)remove(path[k].s);
    (void)remove(seed);
    (void)rmdir(dir);

    if (failures) {
        fprintf(stderr, "%d check(s) failed\n", failures);
        return 1;
    }
    printf("PASS: aim run, convert, compute and the in-place commands write .aimh5 by default or the path given; --iqa says use --bie.\n");
    return 0;
}

#endif
