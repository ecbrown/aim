/*
 * test_verify_scratch.c -- aim verify writes its scratch only to the run's own scratch directory
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * `aim verify` on a WFX or JSON input imports it into a temporary AIM-H5 container. It used to create that file beside
 * the input and delete it afterwards: the input's directory changed (its modification time, and a failure when it was
 * read-only, with no message). The container now lives in a private directory below AIM_SCRATCH_DIR (else TMPDIR,
 * else the working directory), and nothing is written beside the input (B16, Principle 3).
 *
 * The case: a result-bearing WFX written by aim run, in a directory made read-only; aim verify --audit of it must
 * print its audit with the directory untouched, leave nothing in the scratch directory, and say so when the scratch
 * directory cannot be created. The run is converged on purpose (--pop-tol 1e-3), so that the exit status of the audit
 * says something about the scratch handling and not about the integration; a second, budget-limited run is
 * unconverged, and pins that its audit says failed (B47).
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32) || !defined(AIM_CLI_BIN_PATH)
int main(void)
{
    printf("PASS: verify scratch (POSIX command-line test only)\n");
    return 0;
}
#else
#  include <dirent.h>
#  include <sys/stat.h>
#  include <sys/wait.h>
#  include <unistd.h>

static int g_fail = 0;

#  define CHECK(cond, ...)                                       \
    do {                                                         \
        if (!(cond)) {                                           \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                        \
            fputc('\n', stderr);                                 \
            g_fail = 1;                                          \
        }                                                        \
    } while (0)

static int run_capture(const char *cmd, char *buf, size_t cap)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        const size_t nr = fread(buf + used, 1u, cap - 1u - used, fp);
        if (nr == 0) break;
        used += nr;
    }
    buf[used] = '\0';
    const int st = pclose(fp);
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
}

/* The names in a directory, sorted and joined by '/', "" for none: what appeared beside a file is visible in it */
static void listing(const char *dir, char *out, size_t cap)
{
    char names[64][256];
    size_t n = 0;
    DIR *d = opendir(dir);
    out[0] = '\0';
    if (!d) { snprintf(out, cap, "<unreadable>"); return; }
    for (struct dirent *e = readdir(d); e && n < 64u; e = readdir(d)) {
        if (strcmp(e->d_name, ".") == 0 || strcmp(e->d_name, "..") == 0) continue;
        size_t name_len = strlen(e->d_name);
        if (name_len >= sizeof(names[0])) name_len = sizeof(names[0]) - 1u;
        memcpy(names[n], e->d_name, name_len);
        names[n][name_len] = '\0';
        ++n;
    }
    closedir(d);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1u; j < n; ++j) {
            if (strcmp(names[i], names[j]) > 0) {
                char t[256];
                memcpy(t, names[i], sizeof(t));
                memcpy(names[i], names[j], sizeof(t));
                memcpy(names[j], t, sizeof(t));
            }
        }
    }
    for (size_t i = 0; i < n; ++i) {
        const size_t used = strlen(out);
        snprintf(out + used, cap - used, "%s%s", used ? "/" : "", names[i]);
    }
}

static void mtime_of(const char *path, long long *sec, long *nsec)
{
    struct stat st;
    *sec = -1;
    *nsec = 0;
    if (stat(path, &st) != 0) return;
    *sec = (long long)st.st_mtime;
#  if defined(__APPLE__) && defined(_POSIX_C_SOURCE) && !defined(_DARWIN_C_SOURCE)
    /* Under _POSIX_C_SOURCE the macOS SDK hides st_mtimespec and exposes st_mtimensec. */
    *nsec = (long)st.st_mtimensec;
#  elif defined(__APPLE__)
    *nsec = (long)st.st_mtimespec.tv_nsec;
#  elif defined(st_mtime)
    *nsec = (long)st.st_mtim.tv_nsec;
#  endif
}

static void remove_tree_files(const char *dir)
{
    DIR *d = opendir(dir);
    if (!d) return;
    for (struct dirent *e = readdir(d); e; e = readdir(d)) {
        if (strcmp(e->d_name, ".") == 0 || strcmp(e->d_name, "..") == 0) continue;
        char p[2048];
        snprintf(p, sizeof(p), "%s/%s", dir, e->d_name);
        (void)remove(p);
    }
    closedir(d);
}

int main(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("verify scratch CLI round-trip needs HDF5-backed aim run (libaim built without HDF5)");
        return aim_test_status(0);
    }
    char base[1024], input[1100], scratch[1100], work[1100], wfx[1200], h5[1200], cmd[8192], out[16384];
    snprintf(base, sizeof(base), "%s/test_verify_scratch_case", AIM_BINARY_DIR);
    snprintf(input, sizeof(input), "%s/input", base);
    snprintf(scratch, sizeof(scratch), "%s/scratch", base);
    snprintf(work, sizeof(work), "%s/work", base);
    snprintf(wfx, sizeof(wfx), "%s/lih.out.wfx", input);
    snprintf(h5, sizeof(h5), "%s/lih.aimh5", work);
    /* a previous run left the directories read-only or not */
    snprintf(cmd, sizeof(cmd), "chmod -R u+rwx \"%s\" 2>/dev/null; rm -rf \"%s\"", base, base);
    (void)system(cmd);
    snprintf(cmd, sizeof(cmd), "mkdir -p \"%s\" \"%s\" \"%s\"", input, scratch, work);
    CHECK(system(cmd) == 0, "create the case directories");

    /* A result-bearing WFX: use the component-sum comparison for the LiH fixture with a non-nuclear attractor.
     * aim run writes the input's results back into one. The run is converged: LiH leaves a
     * small raw population deficit that the requested 1e-3 tolerance accepts. The audit of a separately budget-limited
     * run must fail (B47). */
    snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s/tests/data/lih_rhf_631gs.wfx\" --pop-tol 1e-3 --bie-partition topological_component_sum --aimh5 \"%s\" --wfx \"%s\" --cpus 2 -q 2>&1",
             AIM_CLI_BIN_PATH, AIM_SOURCE_DIR, h5, wfx);
    (void)run_capture(cmd, out, sizeof(out));
    struct stat st;
    CHECK(stat(wfx, &st) == 0 && st.st_size > 0, "aim run wrote the result-bearing WFX: %s", out);
    if (g_fail) return 1;

    /* the input directory, as it is, and read-only */
    char before[1024], after[1024];
    long long sec0, sec1;
    long ns0, ns1;
    listing(input, before, sizeof(before));
    CHECK(chmod(input, 0555) == 0, "make the input directory read-only");
    mtime_of(input, &sec0, &ns0);

    snprintf(cmd, sizeof(cmd), "AIM_SCRATCH_DIR=\"%s\" \"%s\" verify --audit \"%s\" 2>&1", scratch, AIM_CLI_BIN_PATH, wfx);
    int rc = run_capture(cmd, out, sizeof(out));
    CHECK(strstr(out, "AUDIT") != NULL && rc == 0, "verify --audit of the WFX in a read-only directory: exit %d: %s", rc, out);
    listing(input, after, sizeof(after));
    mtime_of(input, &sec1, &ns1);
    CHECK(strcmp(before, after) == 0, "nothing appeared beside the input ('%s' became '%s')", before, after);
    CHECK(sec0 == sec1 && ns0 == ns1, "the input directory was not touched (%lld.%09ld -> %lld.%09ld)", sec0, ns0, sec1, ns1);
    char left[1024];
    listing(scratch, left, sizeof(left));
    CHECK(left[0] == '\0', "the scratch directory is left empty ('%s')", left);

    /* the temporary directory of the environment is the default scratch location */
    snprintf(cmd, sizeof(cmd), "env -u AIM_SCRATCH_DIR TMPDIR=\"%s\" \"%s\" verify --audit \"%s\" 2>&1", scratch, AIM_CLI_BIN_PATH, wfx);
    rc = run_capture(cmd, out, sizeof(out));
    listing(input, after, sizeof(after));
    listing(scratch, left, sizeof(left));
    CHECK(strstr(out, "AUDIT") != NULL && rc == 0 && strcmp(before, after) == 0 && left[0] == '\0',
          "TMPDIR is the default scratch location: exit %d, input '%s', scratch '%s': %s", rc, after, left, out);

    /* a scratch directory that cannot be created is named, and the input is still untouched */
    if (access(input, W_OK) != 0) { /* not for a superuser, who can write anywhere */
        snprintf(cmd, sizeof(cmd), "AIM_SCRATCH_DIR=\"%s\" \"%s\" verify --audit \"%s\" 2>&1", input, AIM_CLI_BIN_PATH, wfx);
        rc = run_capture(cmd, out, sizeof(out));
        listing(input, after, sizeof(after));
        CHECK(rc != 0 && strstr(out, "cannot create a scratch directory") != NULL && strstr(out, "AIM_SCRATCH_DIR") != NULL &&
                  strcmp(before, after) == 0,
              "an unwritable scratch directory is reported, exit %d: %s", rc, out);
    }

    /* a plain input, as a host exported it, holds no AIM result: verify says what is missing and what to run (B33) */
    {
        char plain[1200];
        snprintf(plain, sizeof(plain), "%s/plain.aimh5", work);
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s/tests/data/lih_rhf_631gs.wfx\" 2>&1", AIM_CLI_BIN_PATH, AIM_SOURCE_DIR);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc != 0 && rc != -1 && strstr(out, "holds no AIM results") != NULL && strstr(out, "critical-point topology") != NULL &&
                  strstr(out, "basin integration") != NULL && strstr(out, " run ") != NULL,
              "verify of a plain WFX says what is missing: exit %d: %s", rc, out);
        snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s/tests/data/lih_rhf_631gs.wfx\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, AIM_SOURCE_DIR, plain);
        (void)run_capture(cmd, out, sizeof(out));
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, plain);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc != 0 && rc != -1 && strstr(out, "holds no AIM results") != NULL && strstr(out, "basin integration") != NULL,
              "verify of an AIM-H5 that was converted and not run says so: exit %d: %s", rc, out);
        (void)remove(plain);
    }

    /* B47: audit a real budget-limited result and check that failure also cleans scratch.
     * The certified C2v water route retains raw estimates after the angular cap is reached. */
    {
        char wfx_unconv[1200], h5_unconv[1200];
        snprintf(wfx_unconv, sizeof(wfx_unconv), "%s/water.unconverged.wfx", work);
        snprintf(h5_unconv, sizeof(h5_unconv), "%s/water.unconverged.aimh5", work);
        snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s/tests/data/h2o_rhf_631gs.wfx\" --bie on --symmetry auto "
                 "--max-rays 1 --pop-tol 1e-4 --energy-tol 3e-3 --ints 0 --aimh5 \"%s\" --wfx \"%s\" --cpus %d -q 2>&1",
                 AIM_CLI_BIN_PATH, AIM_SOURCE_DIR, h5_unconv, wfx_unconv, AIM_TEST_THREAD_COUNT);
        (void)run_capture(cmd, out, sizeof(out));
        aim_h5_bie_status_record unresolved_status;
        CHECK(aim_h5_read_bie_status(h5_unconv, &unresolved_status) == AIM_OK &&
                  strcmp(unresolved_status.status, "convergence_unresolved") == 0 && unresolved_status.recorded == 1,
              "the capped run records its unresolved convergence");
        CHECK(stat(wfx_unconv, &st) == 0 && st.st_size > 0, "aim run wrote the WFX of the unconverged case: %s", out);
        snprintf(cmd, sizeof(cmd), "AIM_SCRATCH_DIR=\"%s\" \"%s\" verify --audit \"%s\" 2>&1", scratch, AIM_CLI_BIN_PATH, wfx_unconv);
        rc = run_capture(cmd, out, sizeof(out));
        listing(scratch, left, sizeof(left));
        CHECK(rc != 0 && rc != -1 && strstr(out, "AUDIT") != NULL &&
                  strstr(out, "bie_status=convergence_unresolved") != NULL &&
                  strstr(out, "status=failed") != NULL,
              "the audit of an unconverged run says failed and exits non-zero: exit %d: %s", rc, out);
        CHECK(left[0] == '\0', "the scratch directory is left empty after a failing audit as well ('%s')", left);
    }

    /* B35: --qc-energy takes decimal numbers; strtod read 0x1p0 as 1 */
    {
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --qc-energy NATIVE 0x1p0 1e-6 1e-6 1e-6 \"%s/no_such.aimh5\" 2>&1", AIM_CLI_BIN_PATH, work);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 2 && strstr(out, "finite native energy and three positive tolerances") != NULL,
              "a hexadecimal native energy is refused by the option parser: exit %d: %s", rc, out);
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --qc-energy NATIVE -1.0 1e-6 0x1p-20 1e-6 \"%s/no_such.aimh5\" 2>&1", AIM_CLI_BIN_PATH, work);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 2 && strstr(out, "finite native energy and three positive tolerances") != NULL,
              "a hexadecimal tolerance is refused by the option parser: exit %d: %s", rc, out);
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --qc-energy NATIVE -1.0 1e-6 1e-6 1e-6 \"%s/no_such.aimh5\" 2>&1", AIM_CLI_BIN_PATH, work);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(strstr(out, "finite native energy and three positive tolerances") == NULL,
              "decimal numbers pass the option parser: exit %d: %s", rc, out);
    }

    (void)chmod(input, 0755);
    remove_tree_files(input);
    remove_tree_files(work);
    remove_tree_files(scratch);
    (void)rmdir(input);
    (void)rmdir(work);
    (void)rmdir(scratch);
    (void)rmdir(base);
    if (g_fail) return 1;
    printf("PASS: aim verify keeps its scratch in the run's own directory\n");
    return 0;
}
#endif
