/*
 * test_sym_cli.c -- the command line of the symmetry state: --symmetry auto|report|off, --c1 as the alias of off, the
 * one summary line that every run prints, and /aim/symmetry of the file it writes.
 *
 *   water (native RHF) through `aim run` in the three modes: the line says the group, the operations used and found,
 *   the certificate and its tolerance with where it came from; report and off compute in C1 and say so; --c1 gives the
 *   line of off; --c1 with --symmetry auto is refused; `aim refine` prints the line too; --sym-state-tol is named as the
 *   source of the tolerance.
 *
 *   benzene whose WFX declares no SCF convergence (the declaration cut out of the file): `aim graph` prints the summary line
 *   with C2h for the D6h frame, and after it the NOTICE [SYMMETRY] line that names both groups, the missing declaration and the
 *   --sym-state-tol that certifies D6h; that option, given to the same command, certifies D6h and prints no notice.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if !defined(_WIN32)
#  include <sys/wait.h>
#endif

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static int run_to_log(const char *cmd, const char *log)
{
    char full[4096];
    snprintf(full, sizeof(full), "%s 2>\"%s\"", cmd, log);
    int st = system(full);
#if !defined(_WIN32)
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#else
    return st;
#endif
}

static int read_log(const char *log, char *buf, size_t cap)
{
    FILE *fp = fopen(log, "rb");
    if (!fp) return 0;
    const size_t n = fread(buf, 1u, cap - 1u, fp);
    buf[n] = '\0';
    fclose(fp);
    return 1;
}

/* the summary line of a log: the text after "symmetry: " up to the end of that line, or NULL */
static const char *summary_of(const char *log_text, char *line, size_t cap)
{
    const char *p = strstr(log_text, "symmetry: ");
    if (!p) return NULL;
    p += strlen("symmetry: ");
    size_t n = 0;
    while (p[n] && p[n] != '\n' && n + 1u < cap) { line[n] = p[n]; ++n; }
    line[n] = '\0';
    return line;
}

int main(void)
{
    const char *bin = AIM_CLI_BIN_PATH;
    const int cpus = (int)AIM_TEST_THREAD_COUNT;
    char wfx[512], h5[512], log[512], cmd[2048], text[16384], line[2048];
    snprintf(wfx, sizeof(wfx), "%s", AIM_BINARY_DIR "/test_sym_cli_water.wfx");
    snprintf(log, sizeof(log), "%s", AIM_BINARY_DIR "/test_sym_cli.log");
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "context");
        const double Z[3] = {8.0, 1.0, 1.0};
        const double xyz[9] = {0.0, 0.0, 0.22, 1.43, 0.0, -0.89, -1.43, 0.0, -0.89};
        double e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 1, &e);
        CHECK(w != NULL && aim_wfn_write_wfx3(w, wfx) == AIM_OK, "water WFX");
        aim_wfn_destroy(w);
        aim_ctx_destroy(ctx);
    }
    static const struct { const char *flags; int32_t mode; int expect_rc; const char *expect[4]; } cases[] = {
        {"--symmetry auto", 0, 0, {"C2v, 4 of 4 operations used", "certificate orbital", "state tolerance", NULL}},
        {"--symmetry report", 1, 0, {"C2v, 4 of 4 operations used", "reported only, every stage computes in C1", NULL, NULL}},
        {"--symmetry off", 2, 0, {"every stage computes in C1", "no symmetry certificate was evaluated", NULL, NULL}},
        {"--c1", 2, 0, {"every stage computes in C1", "no symmetry certificate was evaluated", NULL, NULL}},
        {"--sym-state-tol 1e-6", 0, 0, {"C2v, 4 of 4 operations used", "set by --sym-state-tol", NULL, NULL}},
    };
    char off_line[2048] = "";
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
        snprintf(h5, sizeof(h5), "%s/test_sym_cli_%zu.aimh5", AIM_BINARY_DIR, c);
        snprintf(cmd, sizeof(cmd),
                 "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie off --ints 0 --population-tolerance 1e-2 "
                 "--cpus %d -q %s", bin, wfx, h5, cpus, cases[c].flags);
        const int rc = run_to_log(cmd, log);
        CHECK(rc == cases[c].expect_rc, "aim run %s: exit code %d", cases[c].flags, rc);
        CHECK(read_log(log, text, sizeof(text)), "read the log");
        CHECK(summary_of(text, line, sizeof(line)) != NULL, "aim run %s prints the summary line:\n%s", cases[c].flags, text);
        for (int k = 0; k < 4 && cases[c].expect[k]; ++k) {
            CHECK(strstr(line, cases[c].expect[k]) != NULL, "aim run %s: the line lacks \"%s\":\n%s", cases[c].flags,
                  cases[c].expect[k], line);
        }
        /* exactly one summary line */
        const char *again = strstr(strstr(text, "symmetry: ") + 1, "symmetry: ");
        CHECK(again == NULL, "aim run %s prints the summary once", cases[c].flags);
        aim_h5_symmetry_report sr;
        CHECK(aim_h5_read_symmetry(h5, &sr) == AIM_OK, "/aim/symmetry of %s", h5);
        CHECK(sr.mode == cases[c].mode, "recorded mode %d, expected %d (%s)", (int)sr.mode, (int)cases[c].mode, cases[c].flags);
        CHECK(strcmp(sr.summary, line) == 0, "the line is the text of the file");
        if (c == 2) snprintf(off_line, sizeof(off_line), "%s", line);
        if (c == 3) CHECK(strcmp(off_line, line) == 0, "--c1 prints the line of --symmetry off");
    }
    /* contradictory flags are refused before any work */
    snprintf(h5, sizeof(h5), "%s", AIM_BINARY_DIR "/test_sym_cli_conflict.aimh5");
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie off --ints 0 --cpus %d -q --c1 --symmetry auto",
             bin, wfx, h5, cpus);
    CHECK(run_to_log(cmd, log) == 2, "--c1 with --symmetry auto is refused");
    CHECK(read_log(log, text, sizeof(text)) && strstr(text, "contradicts") != NULL, "the refusal says why:\n%s", text);
    /* refine prints the line too, in the mode it was given */
    snprintf(h5, sizeof(h5), "%s/test_sym_cli_%d.aimh5", AIM_BINARY_DIR, 1);
    snprintf(cmd, sizeof(cmd), "\"%s\" refine \"%s\" --coarser --bie off --cpus %d -q --symmetry report", bin, h5, cpus);
    CHECK(run_to_log(cmd, log) == 0, "aim refine --symmetry report");
    CHECK(read_log(log, text, sizeof(text)) && summary_of(text, line, sizeof(line)) &&
              strstr(line, "reported only") != NULL, "aim refine prints the summary line:\n%s", text);
    /* the notice: benzene from a host that declares no SCF convergence. The native SCF of this tree gives a benzene that is D6h to
     * rounding, so the near miss is made as in test_sym_state: one carbon moved by 1e-6 bohr, within a geometry tolerance of 2e-6
     * (--sym-geom-tol), so that the 24 operations are still found and 20 of them miss 1e-8 by a factor of a few tens. */
    {
        char bwfx[512], bh5[512], file[400000];
        snprintf(bwfx, sizeof(bwfx), "%s", AIM_BINARY_DIR "/test_sym_cli_benzene.wfx");
        snprintf(bh5, sizeof(bh5), "%s", AIM_BINARY_DIR "/test_sym_cli_benzene.aimh5");
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "context");
        double Z[12], xyz[36], e = 0.0;
        for (int k = 0; k < 6; ++k) {
            const double a = 2.0 * 3.14159265358979323846 * (double)k / 6.0;
            Z[k] = 6.0;
            xyz[3 * k] = 2.64 * cos(a); xyz[3 * k + 1] = 2.64 * sin(a); xyz[3 * k + 2] = 0.0;
            Z[6 + k] = 1.0;
            xyz[3 * (6 + k)] = 4.69 * cos(a); xyz[3 * (6 + k) + 1] = 4.69 * sin(a); xyz[3 * (6 + k) + 2] = 0.0;
        }
        xyz[0] += 1e-6;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 12, Z, xyz, 0, 1, &e);
        CHECK(w != NULL && aim_wfn_write_wfx3(w, bwfx) == AIM_OK, "benzene WFX");
        aim_wfn_destroy(w);
        aim_ctx_destroy(ctx);
        /* cut the declaration out of the file */
        FILE *fp = fopen(bwfx, "rb");
        CHECK(fp != NULL, "open the benzene WFX");
        const size_t got = fread(file, 1u, sizeof(file) - 1u, fp);
        file[got] = '\0';
        fclose(fp);
        CHECK(got + 1u < sizeof(file), "the benzene WFX fits the buffer");
        char *open_tag = strstr(file, "<AIM SCF Density Convergence>");
        const char close_text[] = "</AIM SCF Density Convergence>";
        char *close_tag = open_tag ? strstr(open_tag, close_text) : NULL;
        CHECK(open_tag && close_tag, "the native SCF declares its convergence in the WFX");
        close_tag += sizeof(close_text) - 1u;
        if (*close_tag == '\n') ++close_tag;
        memmove(open_tag, close_tag, strlen(close_tag) + 1u);
        fp = fopen(bwfx, "wb");
        CHECK(fp != NULL && fwrite(file, 1u, strlen(file), fp) == strlen(file) && fclose(fp) == 0, "write the benzene WFX");
        CHECK(aim_wfx_to_h5(bwfx, bh5) == AIM_OK, "benzene AIM-H5");

        snprintf(cmd, sizeof(cmd), "\"%s\" graph \"%s\" --cpus %d --sym-geom-tol 2e-6", bin, bh5, cpus);
        CHECK(run_to_log(cmd, log) == 0, "aim graph of benzene");
        CHECK(read_log(log, text, sizeof(text)) && summary_of(text, line, sizeof(line)) != NULL, "the summary line:\n%s", text);
        CHECK(strstr(line, "(the frame has D6h)") != NULL && strstr(line, "default, no SCF convergence declared") != NULL,
              "benzene without its declaration is certified for less than D6h:\n%s", line);
        const char *note = strstr(text, "NOTICE [SYMMETRY]: ");
        CHECK(note != NULL, "the notice is printed:\n%s", text);
        CHECK(note > strstr(text, "symmetry: ") && strstr(note + 1, "NOTICE [SYMMETRY]: ") == NULL, "after the summary line, once");
        aim_h5_symmetry_report sr;
        CHECK(aim_h5_read_symmetry(bh5, &sr) == AIM_OK && sr.notice[0] != '\0' && strstr(note, sr.notice) != NULL,
              "the line is the notice of the file");
        CHECK(strstr(note, "the nuclear frame has group D6h (24 operations)") != NULL &&
                  strstr(note, "the host declares no SCF convergence") != NULL && strstr(note, "certifies D6h (24 operations)") != NULL,
              "the notice names the groups, the missing declaration and the option:\n%s", note);
        /* the option it names: the same command with it certifies D6h and has nothing to notice */
        char tolbuf[32];
        snprintf(tolbuf, sizeof(tolbuf), "%.1e", sr.notice_tol);
        CHECK(strstr(note, tolbuf) != NULL, "the notice prints the tolerance %s", tolbuf);
        snprintf(cmd, sizeof(cmd), "\"%s\" graph \"%s\" --cpus %d --sym-geom-tol 2e-6 --sym-state-tol %s", bin, bh5, cpus, tolbuf);
        CHECK(run_to_log(cmd, log) == 0, "aim graph of benzene with the tolerance of the notice");
        CHECK(read_log(log, text, sizeof(text)) && summary_of(text, line, sizeof(line)) != NULL &&
                  strstr(line, "D6h, 24 of 24 operations used") != NULL && strstr(text, "NOTICE [SYMMETRY]") == NULL,
              "--sym-state-tol %s gives D6h with 24 of 24 operations and no notice:\n%s", tolbuf, text);
    }
    printf("PASS: symmetry command line\n");
    return 0;
}
