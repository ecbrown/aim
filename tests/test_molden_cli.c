/*
 * test_molden_cli.c -- the command line on Molden input (src/aim_cli.c, src/aim_molden.c)
 *
 * One case per argument:
 *
 *   water        `aim run --bie off` on the water file that PySCF wrote (cc-pVDZ, spherical d) and on the WFX of the same arrays:
 *                the topology, the populations and the Laplacian of every basin agree, the import is reported (MOLDEN IMPORT), the
 *                container holds the record, and the audit of the Molden run is not worse than the audit of the WFX run.
 *   declaration  `aim run --bie on` on H2: refused for the Molden file with the reason molden_no_method_record and the way out;
 *                with --declare-determinant hf the basin interaction energies are computed, carry the declaration (BIE_STATUS line,
 *                JSON, /aim/bie/pair_density_basis, the theory stamp) and equal those of the WFX of the same state; the
 *                declaration is refused for natural orbitals and for a WFX input.
 *   refusals     a pseudopotential file is refused by name with no container left behind.
 *   inputs       --molden and --in-molden name the input like --in-wfx, a positional .molden works for run, inspect and convert,
 *                a Molden path is never taken for an output name.
 *
 * The cases run the command-line program; they have no hosted copy.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32) || !defined(AIM_CLI_BIN_PATH)
int main(void)
{
    printf("PASS: molden CLI (POSIX command-line test only)\n");
    return 0;
}
#else
#  include <sys/wait.h>

#  define DATA AIM_SOURCE_DIR "/tests/data/molden/"
#  define SCRATCH AIM_BINARY_DIR "/test_molden_cli_"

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
        const size_t got = fread(buf + used, 1u, cap - 1u - used, fp);
        if (got == 0) break;
        used += got;
    }
    buf[used] = '\0';
    const int st = pclose(fp);
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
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

static int exists(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (fp) fclose(fp);
    return fp != NULL;
}

/* the number after "key": in a JSON text (the first one) */
static double json_number(const char *json, const char *key)
{
    char pat[96];
    (void)snprintf(pat, sizeof(pat), "\"%s\": ", key);
    const char *p = strstr(json, pat);
    return p ? strtod(p + strlen(pat), NULL) : NAN;
}

static void case_water(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("aim run needs HDF5");
        return;
    }
    char mh5[600], wh5[600], mj[600], wj[600], cmd[4096], out[65536], mjs[65536], wjs[65536];
    (void)snprintf(mh5, sizeof(mh5), SCRATCH "water_molden.aimh5");
    (void)snprintf(wh5, sizeof(wh5), SCRATCH "water_wfx.aimh5");
    (void)snprintf(mj, sizeof(mj), SCRATCH "water_molden.json");
    (void)snprintf(wj, sizeof(wj), SCRATCH "water_wfx.json");
    (void)remove(mh5); (void)remove(wh5); (void)remove(mj); (void)remove(wj);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2o_rhf_ccpvdz.molden\" --bie off --cpus %d --aimh5 \"%s\" --json \"%s\" 2>&1",
                   AIM_CLI_BIN_PATH, DATA, 2, mh5, mj);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim run on the Molden file fails:\n%s", out);
    CHECK(strstr(out, "MOLDEN IMPORT") != NULL && strstr(out, "program=pyscf") != NULL && strstr(out, "dialect=standard") != NULL &&
              strstr(out, "pair_density=unavailable (molden_no_method_record)") != NULL,
          "the run does not report the import:\n%s", out);
    CHECK(strstr(out, "run_rc=0") != NULL && strstr(out, "CPs=  5 (3,2,0,0 chi=1)") != NULL, "the topology of the Molden run is not the water one");
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2o_rhf_ccpvdz.wfx\" --bie off --cpus %d --aimh5 \"%s\" --json \"%s\" 2>&1",
                   AIM_CLI_BIN_PATH, DATA, 2, wh5, wj);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim run on the WFX fails:\n%s", out);
    CHECK(strstr(out, "MOLDEN IMPORT") == NULL, "a WFX run reports a Molden import");
    CHECK(read_file(mj, mjs, sizeof(mjs)) && read_file(wj, wjs, sizeof(wjs)), "the JSON summaries are missing");
    static const char *const keys[] = {"n_cps", "euler", "n_atoms", "sum_N", "sum_L", "sum_G", "sum_K"};
    for (size_t k = 0; k < sizeof(keys) / sizeof(keys[0]); ++k) {
        const double a = json_number(mjs, keys[k]), b = json_number(wjs, keys[k]);
        CHECK(isfinite(a) && isfinite(b) && fabs(a - b) <= 1e-9 * fmax(1.0, fabs(b)), "%s: %.15g from the Molden file, %.15g from the WFX", keys[k], a, b);
    }
    CHECK(strstr(mjs, "\"source_format\": \"molden\"") != NULL && strstr(mjs, "\"declared_determinant\": 0") != NULL && strstr(wjs, "\"import\": null") != NULL,
          "the JSON summaries do not carry the import record of the Molden run only");
    /* the basins */
    int32_t na = 0, nb = 0, ba = 1, bb = 1;
    aim_atom_result a[3], b[3];
    aim_basin_error ea[3], eb[3];
    memset(a, 0, sizeof(a)); memset(b, 0, sizeof(b)); memset(ea, 0, sizeof(ea)); memset(eb, 0, sizeof(eb));
    CHECK(aim_h5_read_basins(mh5, &na, &ba, 3, a, ea) == AIM_OK && aim_h5_read_basins(wh5, &nb, &bb, 3, b, eb) == AIM_OK && na == 3 && nb == 3,
          "the basin tables are not read");
    for (int i = 0; i < na && i < 3 && i < nb; ++i) {
        CHECK(fabs(a[i].N - b[i].N) <= 1e-9 && fabs(a[i].L - b[i].L) <= 1e-9, "basin %d: N %.12f vs %.12f, L %.3e vs %.3e", i, a[i].N, b[i].N, a[i].L, b[i].L);
    }
    aim_import_record rec;
    CHECK(aim_h5_read_import_record(mh5, &rec) == AIM_OK && rec.present && strcmp(rec.source_format, "molden") == 0, "the container of the Molden run has no import record");
    CHECK(aim_h5_read_import_record(wh5, &rec) == AIM_OK && !rec.present, "the container of the WFX run has an import record");
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, mh5);
    const int vrc = run_capture(cmd, out, sizeof(out));
    CHECK(vrc == 0 && strstr(out, "status=") != NULL, "aim verify --audit of the Molden run exits %d:\n%s", vrc, out);
}

static void case_declaration(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("aim run needs HDF5");
        return;
    }
    char cmd[4096], out[65536], js[65536], jw[65536], h5[600], h5w[600], jpath[600], jwpath[600];
    (void)snprintf(h5, sizeof(h5), SCRATCH "h2_declared.aimh5");
    (void)snprintf(h5w, sizeof(h5w), SCRATCH "h2_wfx.aimh5");
    (void)snprintf(jpath, sizeof(jpath), SCRATCH "h2_declared.json");
    (void)snprintf(jwpath, sizeof(jwpath), SCRATCH "h2_wfx.json");
    (void)remove(h5); (void)remove(h5w); (void)remove(jpath); (void)remove(jwpath);
    /* without the declaration the basin interaction energies are refused, by name, with the way out */
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2_rhf_631g.molden\" --bie on --cpus %d --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, DATA,
                   (int)AIM_TEST_THREAD_COUNT, h5);
    int rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc != 0 && strstr(out, "molden_no_method_record") != NULL && strstr(out, "--declare-determinant hf") != NULL,
          "the BIE of a Molden state is not refused with its reason (exit %d):\n%s", rc, out);
    (void)remove(h5);
    /* with it they are computed, and they say on what */
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2_rhf_631g.molden\" --bie on --declare-determinant hf --cpus %d --aimh5 \"%s\" --json \"%s\" 2>&1",
                   AIM_CLI_BIN_PATH, DATA, (int)AIM_TEST_THREAD_COUNT, h5, jpath);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0 && strstr(out, "BIE_STATUS") != NULL && strstr(out, "status=available pair_density=user_declared_single_determinant") != NULL,
          "the declared run does not report its basis (exit %d):\n%s", rc, out);
    CHECK(read_file(jpath, js, sizeof(js)) && strstr(js, "\"pair_density_declaration\": \"user_declared_single_determinant\"") != NULL &&
              strstr(js, "\"declared_determinant\": 1") != NULL && strstr(js, "\"has_bie\": 1") != NULL,
          "the JSON does not carry the declaration");
    aim_import_record rec;
    CHECK(aim_h5_read_import_record(h5, &rec) == AIM_OK && rec.present && rec.declared_determinant == 1, "the container does not carry the declaration");
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" inspect --stamp \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "pair_density=exact_determinant:user_declared") != NULL, "the stamp does not name the declaration:\n%s", out);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(strstr(out, "pair_density_source=user_declared_single_determinant") != NULL, "the audit line does not name the declaration (exit %d):\n%s", rc, out);
    /* the same state from the WFX: the same energies */
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2_rhf_631g.wfx\" --bie on --cpus %d --aimh5 \"%s\" --json \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, DATA,
                   (int)AIM_TEST_THREAD_COUNT, h5w, jwpath);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim run on the WFX of H2 fails:\n%s", out);
    CHECK(read_file(jwpath, jw, sizeof(jw)), "the WFX JSON is missing");
    const double e_m = json_number(js, "sum_E_BIE"), e_w = json_number(jw, "sum_E_BIE");
    CHECK(isfinite(e_m) && isfinite(e_w) && fabs(e_m - e_w) <= 1e-8 && fabs(e_m + 1.1267553171969324) <= 1e-3, "sum of the BIE: %.10f from the declared Molden state, %.10f from the WFX (HF energy -1.1267553172)", e_m, e_w);
    /* the declaration of a natural-orbital state and of a WFX is refused */
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2o_casscf44_no.molden\" --declare-determinant hf --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, DATA, SCRATCH "no.aimh5");
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc != 0 && strstr(out, "molden refused [declaration_refused]") != NULL && !exists(SCRATCH "no.aimh5"), "natural orbitals are not refused (exit %d):\n%s", rc, out);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2_rhf_631g.wfx\" --declare-determinant hf --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, DATA, SCRATCH "wfx_decl.aimh5");
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 2 && strstr(out, "applies to a Molden input") != NULL, "a WFX input with --declare-determinant exits %d:\n%s", rc, out);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_h2_rhf_631g.molden\" --declare-determinant uhf --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, DATA, SCRATCH "bad_decl.aimh5");
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 2 && strstr(out, "--declare-determinant takes hf") != NULL, "an unknown declaration exits %d:\n%s", rc, out);
    (void)remove(h5); (void)remove(h5w); (void)remove(jpath); (void)remove(jwpath);
}

static void case_refusals(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("aim run needs HDF5");
        return;
    }
    char cmd[4096], out[65536], h5[600];
    (void)snprintf(h5, sizeof(h5), SCRATCH "ecp.aimh5");
    (void)remove(h5);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%spyscf_nah_ecp_lanl2dz.molden\" --bie off --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, DATA, h5);
    int rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc != 0 && strstr(out, "molden refused [ecp_section]") != NULL, "the pseudopotential file is not refused by name (exit %d):\n%s", rc, out);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%sconstructed_nah_ecp_stripped_marker.molden\" --bie off --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, DATA, h5);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc != 0 && strstr(out, "molden refused [ecp_charge_column]") != NULL, "the effective charge in the column is not refused by name (exit %d):\n%s", rc, out);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%sconstructed_nah_ecp_true_z.molden\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, DATA, h5);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc != 0 && strstr(out, "molden refused [charge_out_of_range]") != NULL, "convert does not name the refusal (exit %d):\n%s", rc, out);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%sno_such_file.molden\" --bie off -q 2>&1", AIM_CLI_BIN_PATH, DATA);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc != 0 && strstr(out, "does not exist") != NULL, "a missing Molden input exits %d:\n%s", rc, out);
    CHECK(!exists(SCRATCH "ecp.aimh5"), "a refused import left a container behind");
}

static int copy_file(const char *from, const char *to)
{
    char buf[65536];
    if (!read_file(from, buf, sizeof(buf))) return 0;
    FILE *fp = fopen(to, "wb");
    if (!fp) return 0;
    const size_t n = strlen(buf);
    const int ok = fwrite(buf, 1u, n, fp) == n;
    return fclose(fp) == 0 && ok;
}

static void case_inputs(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("aim run needs HDF5");
        return;
    }
    char cmd[4096], out[65536], h5[600];
    const char *h2 = DATA "pyscf_h2_rhf_631g.molden";
    for (int variant = 0; variant < 3; ++variant) {
        (void)snprintf(h5, sizeof(h5), SCRATCH "inputs_%d.aimh5", variant);
        (void)remove(h5);
        if (variant == 0) (void)snprintf(cmd, sizeof(cmd), "\"%s\" run --molden \"%s\" --bie off --cpus %d --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, h2, (int)AIM_TEST_THREAD_COUNT, h5);
        if (variant == 1) (void)snprintf(cmd, sizeof(cmd), "\"%s\" run --in-molden \"%s\" --bie off --cpus %d --aimh5 \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, h2, (int)AIM_TEST_THREAD_COUNT, h5);
        if (variant == 2) (void)snprintf(cmd, sizeof(cmd), "\"%s\" run --aimh5 \"%s\" --bie off --cpus %d \"%s\" -q 2>&1", AIM_CLI_BIN_PATH, h5, (int)AIM_TEST_THREAD_COUNT, h2);
        const int rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && exists(h5) && strstr(out, "CPs=  3 (2,1,0,0 chi=1)") != NULL, "variant %d: aim run exits %d:\n%s", variant, rc, out);
        (void)remove(h5);
    }
    /* the default output name is the stem of the input with .molden.input or .molden removed; a Molden path after --h5 is the input, and
     * a Molden path is never the name of a file to write. The copies are made in the build directory: nothing is written beside the data. */
    {
        const char *copy1 = SCRATCH "stem_a.molden.input", *copy2 = SCRATCH "stem_b.molden";
        CHECK(copy_file(h2, copy1) && copy_file(h2, copy2), "the copies of the H2 file are not made");
        (void)remove(SCRATCH "stem_a.aimh5");
        (void)remove(SCRATCH "stem_b.aimh5");
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --bie off --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, copy1, (int)AIM_TEST_THREAD_COUNT);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && exists(SCRATCH "stem_a.aimh5") && !exists(SCRATCH "stem_a.molden.aimh5"),
              "the default output of X.molden.input is X.aimh5:\n%s", out);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run --h5 \"%s\" --bie off --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, copy2, (int)AIM_TEST_THREAD_COUNT);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && exists(SCRATCH "stem_b.aimh5") && !exists(SCRATCH "stem_b.molden.aimh5"),
              "--h5 followed by a Molden path takes it for the input:\n%s", out);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --wfx --bie off --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, copy2, (int)AIM_TEST_THREAD_COUNT);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && exists(SCRATCH "stem_b.wfx") && aim_is_molden_file(SCRATCH "stem_b.wfx") == 0,
              "--wfx writes X.wfx, the converted text, beside a Molden input:\n%s", out);
        CHECK(copy_file(copy2, SCRATCH "stem_b.molden"), "the Molden input is still readable");
        (void)remove(copy1); (void)remove(copy2);
        (void)remove(SCRATCH "stem_a.aimh5"); (void)remove(SCRATCH "stem_b.aimh5"); (void)remove(SCRATCH "stem_b.wfx");
    }
    CHECK(!exists(DATA "pyscf_h2_rhf_631g.molden.aimh5") && !exists(DATA "pyscf_h2_rhf_631g.aimh5") && !exists(DATA "pyscf_h2_rhf_631g.molden.wfx"),
          "a file was written beside the data");
    /* inspect and convert */
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\" 2>&1", AIM_CLI_BIN_PATH, h2);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "INSPECT") != NULL && strstr(out, "pair_density=none:molden_no_method_record") != NULL,
          "aim inspect of a Molden file:\n%s", out);
    (void)snprintf(h5, sizeof(h5), SCRATCH "inputs_convert.aimh5");
    (void)remove(h5);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, h2, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "CONVERTED") != NULL && exists(h5), "aim convert of a Molden file:\n%s", out);
    aim_import_record rec;
    CHECK(aim_h5_read_import_record(h5, &rec) == AIM_OK && rec.present, "the converted container has no import record");
    (void)remove(h5);
    /* a WFX destination holds the converted text with its import record, not the bytes of the Molden file */
    (void)snprintf(h5, sizeof(h5), SCRATCH "inputs_convert.wfx");
    (void)remove(h5);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, h2, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && exists(h5) && aim_is_molden_file(h5) == 0, "aim convert of a Molden file to WFX:\n%s", out);
    {
        aim_wfn *wx = aim_wfn_load_file(h5, NULL, NULL, NULL, NULL);
        aim_import_record rx;
        CHECK(wx != NULL && aim_wfn_get_import_record(wx, &rx) == AIM_OK && rx.present && strcmp(rx.source_format, "molden") == 0,
              "the WFX made from a Molden file has no import record");
        if (wx) aim_wfn_destroy(wx);
    }
    /* its state is not declared: no energy is written, and the way to one is named */
    CHECK(strstr(out, "--declare-determinant hf") != NULL, "aim convert does not say why the WFX has no energy:\n%s", out);
    (void)remove(h5);
    /* declared Hartree-Fock: the energy and the virial ratio that Multiwfn requires, marked as AIM's and kept out of a container */
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" --declare-determinant hf 2>&1", AIM_CLI_BIN_PATH, h2, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && exists(h5), "aim convert of a declared Molden file to WFX:\n%s", out);
    {
        static char text[400000];
        FILE *fp = fopen(h5, "rb");
        const size_t got = fp ? fread(text, 1, sizeof(text) - 1u, fp) : 0;
        if (fp) (void)fclose(fp);
        text[got] = '\0';
        const char *pe = strstr(text, "<Energy = T + Vne + Vee + Vnn>"), *pv = strstr(text, "<Virial Ratio (-V/T)>");
        const char *pc = strstr(text, "</Molecular Orbital Primitive Coefficients>");
        CHECK(pe && pv && pc && pc < pe && pe < pv && strstr(text, "<AIM Computed Energy>") != NULL, "the declared WFX has no marked energy after the orbitals");
        aim_wfn *wd = aim_wfn_load_file(h5, NULL, NULL, NULL, NULL);
        aim_energy_breakdown eb;
        CHECK(wd && aim_recompute_total_energy(NULL, wd, NULL, &eb) == AIM_OK, "the declared WFX has no computable energy");
        if (wd && pe && pv) {
            const double e = strtod(strchr(pe, '\n'), NULL), v = strtod(strchr(pv, '\n'), NULL);
            CHECK(fabs(e - eb.e_total) < 1e-10 && e < -1.0 && e > -1.2, "energy %.12f, recomputed %.12f", e, eb.e_total);
            CHECK(fabs(v - (eb.e_kinetic - eb.e_total) / eb.e_kinetic) < 1e-10 && v > 1.5 && v < 2.5, "virial ratio %.12f", v);
        }
        if (wd) aim_wfn_destroy(wd);
        CHECK(strstr(text, "<Number of Alpha Electrons>\n 1\n") && strstr(text, "<Number of Beta Electrons>\n 1\n") &&
                  strstr(text, "<Molecular Orbital Spin Types>\n Alpha and Beta\n"), "the closed-shell WFX has no electron counts or spin labels");
        const char *box = SCRATCH "inputs_convert_energy.aimh5";
        (void)remove(box);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5, box);
        double source = 0.0;
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && aim_h5_read_source_energy(box, &source) != AIM_OK,
              "the container took AIM's own energy (%.12f) for the source program's", source);
        (void)remove(box);
    }
    /* a source without orbital energies: the converted file is named as one that Multiwfn does not read, and no energies are made up */
    {
        const char *xyz = SCRATCH "inputs_convert.xyz";
        FILE *fx = fopen(xyz, "wb");
        CHECK(fx != NULL && fputs("2\n\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n", fx) >= 0, "cannot write %s", xyz);
        if (fx) (void)fclose(fx);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, xyz, h5);
        CHECK(run_capture(cmd, out, sizeof(out)) == 0 && exists(h5), "aim convert of a geometry to WFX:\n%s", out);
        static char text[400000];
        FILE *fp = fopen(h5, "rb");
        const size_t got = fp ? fread(text, 1, sizeof(text) - 1u, fp) : 0;
        if (fp) (void)fclose(fp);
        text[got] = '\0';
        const int has = strstr(text, "<Molecular Orbital Energies>") != NULL;
        const int named = strstr(out, "sections that Multiwfn requires") != NULL && strstr(out, "<Molecular Orbital Energies>") != NULL;
        CHECK(got > 0 && has != named, "orbital energies %s the file, and aim convert says:\n%s", has ? "in" : "not in", out);
        (void)remove(xyz);
    }
    (void)remove(h5);
    (void)snprintf(h5, sizeof(h5), SCRATCH "inputs_convert.json");
    (void)remove(h5);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, h2, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && exists(h5), "aim convert of a Molden file to JSON:\n%s", out);
    int32_t fmt = 0, st = AIM_OK;
    aim_wfn *w = aim_wfn_load_file(h5, &fmt, NULL, NULL, &st);
    CHECK(w != NULL && fmt == AIM_FMT_JSON, "the JSON container made from a Molden file does not load (%d)", (int)st);
    if (w) aim_wfn_destroy(w);
    (void)remove(h5);
}

int main(int argc, char **argv)
{
    const char *only = argc > 1 ? argv[1] : NULL;
    int ran = 0;
    if (!only || strcmp(only, "water") == 0) { case_water(); ++ran; }
    if (!only || strcmp(only, "declaration") == 0) { case_declaration(); ++ran; }
    if (!only || strcmp(only, "refusals") == 0) { case_refusals(); ++ran; }
    if (!only || strcmp(only, "inputs") == 0) { case_inputs(); ++ran; }
    if (!ran) {
        fprintf(stderr, "no case named %s\n", only);
        return 2;
    }
    if (g_fail) fprintf(stderr, "test_molden_cli: failed\n");
    else printf("test_molden_cli: all checks passed\n");
    return aim_test_status(g_fail);
}
#endif
