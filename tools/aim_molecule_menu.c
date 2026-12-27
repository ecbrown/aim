/*
 * aim_molecule_menu.c — data of the molecule menu of the analyzer page (docs/playground.html)
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * results: writes <data>/<id>.results.json, the stored results of one molecule, from the project file of an `aim run` on
 *          the Molden file of PySCF and from the WFX that `aim convert` wrote of the same file. The numbers are those of
 *          the project file; the schema is the report that the page draws.
 * index:   writes <data>/index.json from the molecule table: the molecules whose three files are present, grouped by the
 *          question in the order of the table, each file bound by its size and SHA-256.
 *
 * tools/build_molecule_menu.sh runs both.
 */

#include "aim.h"
#include "../manual/aim_manual_sha256.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { PATH_CAP = 4096, TEXT_CAP = 512, ROW_FIELDS = 5 };

/* ---------------------------------------------------------------------------------------------- small helpers */

static int fail(const char *what, const char *detail)
{
    fprintf(stderr, "aim_molecule_menu: %s%s%s\n", what, detail ? ": " : "", detail ? detail : "");
    return 0;
}

static int join_path(char out[PATH_CAP], const char *dir, const char *name, const char *suffix)
{
    int n = snprintf(out, PATH_CAP, "%s/%s%s", dir, name, suffix);
    if (n < 0 || n >= PATH_CAP) return fail("path too long", name);
    return 1;
}

static char *read_text(const char *path, size_t *len_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    long size = fseek(fp, 0, SEEK_END) == 0 ? ftell(fp) : -1;
    if (size < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *text = (char *)malloc((size_t)size + 1u);
    size_t got = text ? fread(text, 1u, (size_t)size, fp) : 0u;
    int bad = !text || got != (size_t)size || ferror(fp) != 0;
    if (fclose(fp) != 0 || bad) { free(text); return NULL; }
    text[got] = '\0';
    if (len_out) *len_out = got;
    return text;
}

static void put_string(FILE *fp, const char *s)
{
    fputc('"', fp);
    for (const unsigned char *p = (const unsigned char *)s; *p; ++p) {
        if (*p == '"' || *p == '\\') fprintf(fp, "\\%c", *p);
        else if (*p < 0x20u) fprintf(fp, "\\u%04x", (unsigned int)*p);
        else fputc(*p, fp);
    }
    fputc('"', fp);
}

static void put_number(FILE *fp, double x)
{
    if (isfinite(x)) fprintf(fp, "%.17g", x);
    else fputs("null", fp);
}

static void put_xyz(FILE *fp, const double *xyz)
{
    fputc('[', fp);
    put_number(fp, xyz[0]);
    fputc(',', fp);
    put_number(fp, xyz[1]);
    fputc(',', fp);
    put_number(fp, xyz[2]);
    fputc(']', fp);
}

static int close_output(FILE *fp, const char *path)
{
    int bad = ferror(fp) != 0;
    if (fclose(fp) != 0 || bad) return fail("cannot write", path);
    return 1;
}

/* The first value of a key in a JSON text that `aim run --json` wrote: a string without escapes, or a number. */
static const char *json_value(const char *json, const char *key)
{
    char needle[128];
    int n = snprintf(needle, sizeof(needle), "\"%s\":", key);
    if (n < 0 || n >= (int)sizeof(needle)) return NULL;
    const char *p = strstr(json, needle);
    if (!p) return NULL;
    p += n;
    while (*p == ' ') ++p;
    return p;
}

static int json_text(const char *json, const char *key, char out[TEXT_CAP])
{
    const char *p = json_value(json, key);
    if (!p || *p != '"') return 0;
    const char *end = strchr(++p, '"');
    if (!end || end - p >= TEXT_CAP) return 0;
    memcpy(out, p, (size_t)(end - p));
    out[end - p] = '\0';
    return 1;
}

static int json_number(const char *json, const char *key, double *out)
{
    const char *p = json_value(json, key);
    char *end = NULL;
    if (!p) return 0;
    *out = strtod(p, &end);
    return end != p;
}

/* ---------------------------------------------------------------------------------------------- results */

/* " key=value" on a line: the value ends at a blank or at the end of the line. */
static int audit_value(const char *line, const char *key, char out[TEXT_CAP])
{
    char needle[64];
    int n = snprintf(needle, sizeof(needle), " %s=", key);
    if (n < 0 || n >= (int)sizeof(needle)) return 0;
    const char *p = strstr(line, needle);
    if (!p) return 0;
    p += n;
    size_t len = strcspn(p, " \r\n");
    if (len >= TEXT_CAP) return 0;
    memcpy(out, p, len);
    out[len] = '\0';
    return 1;
}

/* The AUDIT line of `aim verify --audit`: every basin converged, nothing failed, and with basin interaction energies
 * their sum closes on the energy of the wavefunction, within the tolerance that the audit states. */
static int read_audit(const char *path, int with_bie, double *energy_tolerance)
{
    char *text = read_text(path, NULL);
    if (!text) return fail("cannot read", path);
    char *line = strstr(text, "AUDIT ");
    int ok = 0;
    *energy_tolerance = NAN;
    if (line) {
        line[strcspn(line, "\n")] = '\0';
        char value[TEXT_CAP];
        ok = audit_value(line, "unconverged", value) && strcmp(value, "0") == 0 &&
             audit_value(line, "status", value) && (strcmp(value, "passed") == 0 || strcmp(value, "partial") == 0);
        if (ok && with_bie) {
            ok = audit_value(line, "energy_closure", value) && strcmp(value, "passed") == 0 &&
                 audit_value(line, "tol_E", value);
            if (ok) {
                char *end = NULL;
                *energy_tolerance = strtod(value, &end);
                ok = end != value && *end == '\0' && isfinite(*energy_tolerance) && *energy_tolerance > 0.0;
            }
        }
    }
    free(text);
    return ok ? 1 : fail("the audit of the project file does not pass", path);
}

typedef struct menu_source {
    char program[TEXT_CAP];     /* "PySCF 2.15.1", from the header of the Molden file */
    char point_group[32];       /* from the comment line of the XYZ file of the PySCF run */
    double scf_energy;
} menu_source;

/* "made by pyscf v[2.15.1]" in the second line of a Molden file that PySCF wrote. */
static int read_molden_program(const char *path, menu_source *src)
{
    char *text = read_text(path, NULL);
    if (!text) return fail("cannot read", path);
    const char *p = strstr(text, "made by pyscf v[");
    const char *end = p ? strchr(p += strlen("made by pyscf v["), ']') : NULL;
    int ok = end && end - p < 32;
    if (ok) snprintf(src->program, sizeof(src->program), "PySCF %.*s", (int)(end - p), p);
    free(text);
    return ok ? 1 : fail("the Molden file was not written by PySCF", path);
}

/* The second line of the geometry: "<id> RHF/dyall-v2z minimum, <group>, E = <energy> Eh". */
static int read_geometry_comment(const char *path, const char *id, menu_source *src)
{
    char *text = read_text(path, NULL);
    if (!text) return fail("cannot read", path);
    char want[TEXT_CAP];
    int n = snprintf(want, sizeof(want), "\n%s RHF/dyall-v2z minimum, ", id);
    const char *p = n > 0 && n < (int)sizeof(want) ? strstr(text, want) : NULL;
    int ok = 0;
    if (p) {
        p += n;
        const char *comma = strstr(p, ", E = ");
        if (comma && comma - p > 0 && comma - p < (long)sizeof(src->point_group)) {
            memcpy(src->point_group, p, (size_t)(comma - p));
            src->point_group[comma - p] = '\0';
            char *end = NULL;
            src->scf_energy = strtod(comma + strlen(", E = "), &end);
            ok = end && strncmp(end, " Eh", 3) == 0 && isfinite(src->scf_energy);
        }
    }
    free(text);
    return ok ? 1 : fail("unexpected comment line in the geometry", path);
}

static void put_cps(FILE *fp, const aim_cp *cps, int32_t n)
{
    fputs("  \"cps\": [", fp);
    for (int32_t i = 0; i < n; ++i) {
        const aim_cp *cp = &cps[i];
        fprintf(fp, "%s\n    {\"type\": %d, \"rank\": %d, \"signature\": %d, \"xyz\": ", i ? "," : "", (int)cp->type,
                (int)cp->rank, (int)cp->signature);
        put_xyz(fp, cp->xyz);
        fputs(", \"rho\": ", fp);
        put_number(fp, cp->rho);
        fputs(", \"laplacian\": ", fp);
        put_number(fp, cp->laplacian);
        fputs(", \"ellipticity\": ", fp);
        put_number(fp, cp->signature == -1 && cp->rank == 3 && cp->hess_eig[1] < 0.0
                           ? cp->hess_eig[0] / cp->hess_eig[1] - 1.0 : NAN);
        fputc('}', fp);
    }
    fputs("\n  ],\n", fp);
}

static void put_atoms(FILE *fp, const aim_atom_result *atoms, int32_t n, int with_bie)
{
    double sum_N = 0.0, sum_E = 0.0;
    fputs("  \"atoms\": [", fp);
    for (int32_t i = 0; i < n; ++i) {
        const aim_atom_result *a = &atoms[i];
        sum_N += a->N;
        sum_E += a->E_BIE;
        fprintf(fp, "%s\n    {\"atom\": %d, \"Z\": ", i ? "," : "", (int)(a->atom_index + 1));
        put_number(fp, a->nuclear_charge);
        fputs(", \"N\": ", fp);
        put_number(fp, a->N);
        fputs(", \"q\": ", fp);
        put_number(fp, a->q);
        fputs(", \"G\": ", fp);
        put_number(fp, a->G);
        fputs(", \"K\": ", fp);
        put_number(fp, a->K);
        fputs(", \"E_BIE\": ", fp);
        put_number(fp, with_bie ? a->E_BIE : NAN);
        fputs(", \"volume\": ", fp);
        put_number(fp, a->volume);
        if (a->host_basin != 0) fprintf(fp, ", \"host_basin\": %d", (int)a->host_basin);
        fputc('}', fp);
    }
    fputs("\n  ],\n  \"sum_N\": ", fp);
    put_number(fp, sum_N);
    fputs(",\n  \"sum_E_BIE\": ", fp);
    put_number(fp, with_bie ? sum_E : NAN);
    fputs(",\n", fp);
}

/* The nuclei and the traced bond paths that the project stores (aim_scene_build_stored), as the page draws them. */
static void put_graph(FILE *fp, const aim_scene *sc)
{
    fputs("  \"graph\": {\"atoms\": [", fp);
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        fprintf(fp, "%s{\"Z\": ", a ? ", " : "");
        put_number(fp, sc->atom_Z[a]);
        fputs(", \"xyz\": ", fp);
        put_xyz(fp, sc->atom_xyz + 3 * (size_t)a);
        fputc('}', fp);
    }
    fputs("],\n    \"paths\": [", fp);
    int32_t n_paths = 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        if (line->kind != AIM_SCENE_LINE_BOND_PATH) continue;
        fputs(n_paths++ ? ",\n      [" : "\n      [", fp);
        for (int32_t k = 0; k < line->n_pts; ++k) {
            if (k) fputc(',', fp);
            put_xyz(fp, sc->line_pts_xyz + 3 * (size_t)(line->pt_offset + k));
        }
        fputc(']', fp);
    }
    fputs("\n    ],\n    \"path_dashed\": [", fp);
    int32_t n_dashed = 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        if (sc->lines[i].kind != AIM_SCENE_LINE_BOND_PATH) continue;
        fprintf(fp, "%s%d", n_dashed++ ? "," : "", (int)aim_scene_line_is_dashed(sc, i));
    }
    fputs("]\n  },\n  \"graph_status\": 0\n", fp);
}

static int write_results(const char *setd, const char *id, const char *project, const char *run_json,
                         const char *audit_log, const char *wfx, const char *command, const char *data)
{
    menu_source source;
    memset(&source, 0, sizeof(source));
    char path[PATH_CAP], out_path[PATH_CAP];
    if (!join_path(path, setd, id, ".molden") || !read_molden_program(path, &source)) return 0;
    if (!join_path(path, setd, id, ".xyz") || !read_geometry_comment(path, id, &source)) return 0;
    if (!join_path(out_path, data, id, ".results.json")) return 0;

    /* The run that made the project file: it must have completed, with every basin converged. */
    char *run = read_text(run_json, NULL);
    if (!run) return fail("cannot read", run_json);
    char status[TEXT_CAP] = "", version[TEXT_CAP] = "", partition[TEXT_CAP] = "";
    double tolerance = NAN, unconverged = NAN;
    int run_ok = json_text(run, "status", status) && json_text(run, "engine_version", version) &&
                 json_number(run, "population_tolerance", &tolerance) &&
                 json_number(run, "n_unconverged_basins", &unconverged);
    (void)json_text(run, "bie_partition", partition); /* null without basin interaction energies */
    free(run);
    if (!run_ok) return fail("unexpected run summary", run_json);
    if (strcmp(status, "completed") != 0 || unconverged != 0.0) return fail("the run did not complete cleanly", status);

    int32_t st = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_wfx(wfx, &st);
    if (!wfn) return fail("cannot load the wavefunction", wfx);
    const double nelec = aim_wfn_nelec(wfn);
    const int32_t n_atoms = aim_wfn_natoms(wfn);
    aim_wfn_destroy(wfn);

    int32_t n_cps = 0, n_basins = 0, has_bie = 0;
    aim_cp_search_report search;
    memset(&search, 0, sizeof(search));
    aim_h5_bie_status_record bie;
    memset(&bie, 0, sizeof(bie));
    if (aim_h5_read_topology(project, &n_cps, 0, NULL, &search) != AIM_OK || n_cps < 1 ||
        aim_h5_read_basins(project, &n_basins, &has_bie, 0, NULL, NULL) != AIM_OK || n_basins < 1 ||
        aim_h5_read_bie_status(project, &bie) != AIM_OK) {
        return fail("the project file has no complete result", project);
    }
    const uint32_t search_bad = AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_LOCAL_TEST_FAILED |
                                AIM_CPS_STILL_FINDING | AIM_CPS_DENSITY_AT_BOX | AIM_CPS_SOURCE_FAILED;
    if (((uint32_t)search.status_flags & search_bad) != 0u) return fail("the critical-point search needs review", project);

    const int with_bie = has_bie != 0 && strcmp(bie.status, "available") == 0;
    double energy_tolerance = NAN;
    if (!read_audit(audit_log, with_bie, &energy_tolerance)) return 0;
    if (with_bie && !partition[0]) return fail("the run summary names no partition of the basin energies", run_json);

    aim_cp *cps = (aim_cp *)calloc((size_t)n_cps, sizeof(*cps));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)n_basins, sizeof(*atoms));
    aim_scene scene;
    memset(&scene, 0, sizeof(scene));
    int ok = cps && atoms &&
             aim_h5_read_topology(project, &n_cps, n_cps, cps, &search) == AIM_OK &&
             aim_h5_read_basins(project, &n_basins, &has_bie, n_basins, atoms, NULL) == AIM_OK &&
             aim_scene_build_stored(project, id, AIM_SCENE_INCLUDE_BONDS, &scene) == AIM_OK;
    FILE *fp = ok ? fopen(out_path, "wb") : NULL;
    if (fp) {
        fputs("{\n  \"format\": \"aim-molecule-results\",\n  \"schema\": 1,\n  \"id\": ", fp);
        put_string(fp, id);
        fputs(",\n  \"version\": ", fp);
        put_string(fp, version);
        fputs(",\n  \"command\": ", fp);
        put_string(fp, command);
        fputs(",\n  \"method\": \"restricted Hartree\xe2\x80\x93" "Fock (RHF)\",\n"
              "  \"basis\": \"uncontracted Dyall v2z (PySCF dyall-v2z)\",\n  \"wavefunction_program\": ", fp);
        put_string(fp, source.program);
        fputs(",\n  \"geometry_source\": \"RHF/dyall-v2z minimum from PySCF with geomeTRIC\",\n  \"point_group\": ", fp);
        put_string(fp, source.point_group);
        fputs(",\n  \"scf_energy_hartree\": ", fp);
        put_number(fp, source.scf_energy);
        fputs(",\n  \"population_tolerance\": ", fp);
        put_number(fp, tolerance);
        fputs(",\n  \"energy_tolerance_hartree\": ", fp);
        put_number(fp, energy_tolerance);
        fputs(",\n  \"bie_status\": ", fp);
        put_string(fp, bie.status);
        fputs(",\n  \"bie_reason\": ", fp);
        put_string(fp, bie.reason);
        fputs(",\n  \"bie_partition\": ", fp);
        if (with_bie) put_string(fp, partition);
        else fputs("null", fp);
        fprintf(fp, ",\n  \"n_atoms\": %d,\n  \"nelec_ref\": ", (int)n_atoms);
        put_number(fp, nelec);
        fprintf(fp, ",\n  \"cp_status\": 0,\n  \"cp_flags\": %u,\n  \"cp_warning\": false,\n"
                    "  \"counts_nbrc\": [%d, %d, %d, %d],\n  \"euler\": %d,\n",
                (unsigned int)search.status_flags, (int)search.counts_nbrc[0], (int)search.counts_nbrc[1],
                (int)search.counts_nbrc[2], (int)search.counts_nbrc[3], (int)search.euler);
        put_cps(fp, cps, n_cps);
        fputs("  \"basin_status\": 0,\n", fp);
        put_atoms(fp, atoms, n_basins, with_bie);
        put_graph(fp, &scene);
        fputs("}\n", fp);
        ok = close_output(fp, out_path);
    } else if (ok) {
        ok = fail("cannot write", out_path);
    } else {
        fail("cannot read the results of the project file", project);
    }
    aim_scene_free(&scene);
    free(cps);
    free(atoms);
    return ok;
}

/* ---------------------------------------------------------------------------------------------- index */

/* question <TAB> role <TAB> id <TAB> name <TAB> formula; lines that start with # are comments. */
static int split_row(char *line, char *field[ROW_FIELDS])
{
    size_t n = strlen(line);
    while (n && (line[n - 1u] == '\n' || line[n - 1u] == '\r')) line[--n] = '\0';
    if (!n || line[0] == '#') return 0;
    int count = 0;
    for (char *p = line; p && count < ROW_FIELDS; ++count) {
        field[count] = p;
        p = strchr(p, '\t');
        if (p) *p++ = '\0';
    }
    return count == ROW_FIELDS ? 1 : -1;
}

static int file_record(const char *data, const char *id, const char *suffix, long *bytes, char sha[65])
{
    char path[PATH_CAP];
    size_t n = 0;
    if (!join_path(path, data, id, suffix)) return 0;
    char *text = read_text(path, &n);
    if (!text || n == 0) { free(text); return 0; }
    free(text);
    if (aim_sha256_file_hex(path, sha) != 0) return 0;
    *bytes = (long)n;
    return 1;
}

static int write_index(const char *table, const char *data)
{
    static const char *const kind[3] = {"results", "wfx", "molden"};
    static const char *const suffix[3] = {".results.json", ".wfx", ".molden"};
    char out_path[PATH_CAP];
    if (!join_path(out_path, data, "index", ".json")) return 0;
    FILE *in = fopen(table, "rb");
    if (!in) return fail("cannot read", table);
    FILE *fp = fopen(out_path, "wb");
    if (!fp) { fclose(in); return fail("cannot write", out_path); }
    fputs("{\n  \"format\": \"aim-molecule-index\",\n  \"schema\": 1,\n  \"groups\": [", fp);
    char line[1024], question[TEXT_CAP] = "";
    int ok = 1, n_groups = 0, n_in_group = 0, n_total = 0, n_missing = 0;
    while (ok && fgets(line, (int)sizeof(line), in)) {
        char *field[ROW_FIELDS];
        int row = split_row(line, field);
        if (row < 0) ok = fail("a row of the molecule table needs five fields", line);
        if (row <= 0) continue;
        long bytes[3];
        char sha[3][65];
        int present = 1;
        for (int k = 0; k < 3 && present; ++k) present = file_record(data, field[2], suffix[k], &bytes[k], sha[k]);
        if (!present) { ++n_missing; continue; }
        if (strcmp(question, field[0]) != 0) {
            if (strlen(field[0]) >= sizeof(question)) { ok = fail("question too long", field[0]); continue; }
            strcpy(question, field[0]);
            fprintf(fp, "%s%s\n    {\"question\": ", n_groups ? "]}" : "", n_groups ? "," : "");
            put_string(fp, question);
            fputs(", \"molecules\": [", fp);
            ++n_groups;
            n_in_group = 0;
        }
        fprintf(fp, "%s\n      {\"id\": ", n_in_group++ ? "," : "");
        put_string(fp, field[2]);
        fputs(", \"name\": ", fp);
        put_string(fp, field[3]);
        fputs(", \"formula\": ", fp);
        put_string(fp, field[4]);
        fputs(", \"role\": ", fp);
        put_string(fp, field[1]);
        fputs(", \"files\": {", fp);
        for (int k = 0; k < 3; ++k) {
            fprintf(fp, "%s\"%s\": {\"path\": \"%s%s\", \"sha256\": \"%s\", \"bytes\": %ld}", k ? ", " : "", kind[k],
                    field[2], suffix[k], sha[k], bytes[k]);
        }
        fputs("}}", fp);
        ++n_total;
    }
    if (ferror(in)) ok = fail("cannot read", table);
    fclose(in);
    fprintf(fp, "%s\n  ]\n}\n", n_groups ? "]}" : "");
    if (!close_output(fp, out_path)) ok = 0;
    if (ok) printf("%s: %d molecules in %d groups; %d rows of the table have no results here\n", out_path, n_total,
                   n_groups, n_missing);
    return ok;
}

int main(int argc, char **argv)
{
    if (argc == 10 && strcmp(argv[1], "results") == 0)
        return write_results(argv[2], argv[3], argv[4], argv[5], argv[6], argv[7], argv[8], argv[9]) ? 0 : 1;
    if (argc == 4 && strcmp(argv[1], "index") == 0) return write_index(argv[2], argv[3]) ? 0 : 1;
    fprintf(stderr, "usage: %s results <setd-dir> <id> <project.aimh5> <run.json> <audit.log> <molecule.wfx> <command> "
                    "<data-dir>\n"
                    "       %s index <molecules.tsv> <data-dir>\n", argv[0], argv[0]);
    return 2;
}
