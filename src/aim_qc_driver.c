/*
 * aim_qc_driver.c — Geometry-Only Seed .wfx Computation Driver & Host Binary Discovery
 *
 * Parses minimal seed .wfx files (<Atomic Numbers>, <Nuclear Cartesian Coordinates>,
 * <Net Charge>, <Electronic Spin Multiplicity>, <Title>), discovers available
 * quantum-chemistry host drivers (internal libaim SCF or external host binaries),
 * generates a populated wavefunction + .aimh5/.wfx/.json container, and runs AIM.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_h5_internal.h"
#include "aim/h5.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32) || !defined(AIM_DISABLE_POSIX)
#  include <sys/stat.h>
#endif

#if defined(_WIN32)
#  include <io.h>
#  define AIM_ACCESS _access
#  define AIM_X_OK 0
#  define AIM_PATH_SEP ';'
#elif defined(AIM_DISABLE_POSIX)
/* strict ISO C17 (CONVENTIONS.md Section 1.6): no stat or access, so a program is found when its file opens for reading */
#  define AIM_X_OK 1
#  define AIM_PATH_SEP ':'
#else
#  include <unistd.h>
#  define AIM_ACCESS access
#  define AIM_X_OK X_OK
#  define AIM_PATH_SEP ':'
#endif

static int aim_driver_find_in_dirs(const char *dirs, const char *name, int mode,
                                   char *path_out, size_t cap)
{
    if (!dirs) return 0;
    size_t nlen = strlen(name);
    const char *p = dirs;
    for (;;) {
        const char *sep = strchr(p, AIM_PATH_SEP);
        size_t dlen = sep ? (size_t)(sep - p) : strlen(p);
        const char *dir = dlen ? p : ".";
        if (!dlen) dlen = 1;
        if (cap >= 2 && dlen <= cap - 2 && nlen <= cap - dlen - 2) {
            memcpy(path_out, dir, dlen);
            path_out[dlen] = '/';
            memcpy(path_out + dlen + 1, name, nlen + 1);
#if defined(AIM_DISABLE_POSIX) && !defined(_WIN32)
            FILE *probe = fopen(path_out, "rb");
            (void)mode;
            if (probe) {
                (void)fclose(probe);
                return 1;
            }
#elif defined(_WIN32)
            struct _stat st;
            if (_stat(path_out, &st) == 0 && (st.st_mode & _S_IFMT) == _S_IFREG &&
                AIM_ACCESS(path_out, mode) == 0) return 1;
#else
            struct stat st;
            if (stat(path_out, &st) == 0 && S_ISREG(st.st_mode) &&
                AIM_ACCESS(path_out, mode) == 0) return 1;
#endif
        }
        if (!sep) break;
        p = sep + 1;
    }
    return 0;
}

static int aim_driver_ext_is(const char *ext, const char *lower)
{
    if (!ext) return 0;
    while (*lower && tolower((unsigned char)*ext) == *lower) { ++ext; ++lower; }
    return *ext == '\0' && *lower == '\0';
}

static const char *aim_driver_skip_ws(const char *s)
{
    while (s && *s && (*s == ' ' || *s == '\t' || *s == '\r' || *s == '\n')) ++s;
    return s;
}

static int aim_driver_parse_i32(const char *s, int32_t *out)
{
    char *end = NULL;
    errno = 0;
    long value = strtol(s, &end, 10);
    if (errno == ERANGE || end == s || *aim_driver_skip_ws(end) ||
        value < INT32_MIN || value > INT32_MAX) return 0;
    *out = (int32_t)value;
    return 1;
}

/* The x mode reserves a new scratch file even for concurrent callers. */
static int32_t aim_driver_work_path(const char *dst, const char *suffix,
                                    char *path, size_t cap)
{
    for (unsigned int i = 0; i < 1024; ++i) {
        int n = snprintf(path, cap, "%s.work.%u%s", dst, i, suffix);
        if (n < 0 || (size_t)n >= cap) return AIM_ERR_RANGE;
        FILE *fp = fopen(path, "wbx");
        if (fp) {
            if (fclose(fp) == 0) return AIM_OK;
            remove(path);
            return AIM_ERR_IO;
        }
        if (errno != EEXIST) return AIM_ERR_IO;
    }
    return AIM_ERR_IO;
}

static char *aim_driver_find_block(const char *buf, const char *open_tag, const char *close_tag, size_t *len_out)
{
    const char *start = strstr(buf, open_tag);
    if (!start) return NULL;
    start += strlen(open_tag);
    while (*start == ' ' || *start == '\t' || *start == '\r' || *start == '\n') ++start;
    const char *end = strstr(start, close_tag);
    if (!end || end < start) return NULL;
    size_t len = (size_t)(end - start);
    while (len > 0 && (start[len - 1] == ' ' || start[len - 1] == '\t' ||
                       start[len - 1] == '\r' || start[len - 1] == '\n')) {
        --len;
    }
    char *copy = (char *)malloc(len + 1u);
    if (!copy) return NULL;
    memcpy(copy, start, len);
    copy[len] = '\0';
    if (len_out) *len_out = len;
    return copy;
}

int32_t aim_qc_discover_drivers(int32_t capacity, aim_qc_driver_info *out, int32_t *n_found_out)
{
    static const struct {
        const char *slug;
        const char *exe;
        int32_t pbc;
        int32_t has_4c;
    } defs[14] = {
        {"internal",   "libaim (internal RHF/ROHF STO/GTO)", 0, 0},
        {"pyscf",      "pyscf",      1, 1},
        {"psi4",       "psi4",       0, 0},
        {"dirac",      "dirac.x",    0, 1},
        {"chronusq",   "chronusq",   0, 1},
        {"cp2k",       "cp2k.psmp",  1, 0},
        {"dalton",     "dalton.x",   0, 0},
        {"nwchem",     "nwchem",     1, 0},
        {"openmolcas", "pymolcas",   0, 0},
        {"openlowdin", "openlowdin", 0, 0},
        {"q-e",        "pw.x",       1, 0},
        {"xtb",        "xtb",        1, 0},
        {"mopac",      "mopac",      1, 0},
        {"orca",       "orca",       0, 0}
    };

    int32_t count = 14;
    if (n_found_out) *n_found_out = count;
    if (!out || capacity <= 0) return AIM_OK;

    int32_t lim = (capacity < count) ? capacity : count;
    for (int32_t i = 0; i < lim; ++i) {
        memset(&out[i], 0, sizeof(out[i]));
        snprintf(out[i].slug, sizeof(out[i].slug), "%s", defs[i].slug);
        out[i].supports_pbc = defs[i].pbc;
        out[i].supports_4c = defs[i].has_4c;
        if (i == 0) {
            out[i].available = 1;
            snprintf(out[i].executable, sizeof(out[i].executable), "%s", defs[i].exe);
        } else {
            char resolved[256] = {0};
            const char *path = getenv("PATH");
            int found = aim_driver_find_in_dirs(path, defs[i].exe, AIM_X_OK, resolved, sizeof(resolved));
            if (!found && strcmp(defs[i].slug, "pyscf") == 0) {
                char module[1024];
                found = aim_driver_find_in_dirs(getenv("PYTHONPATH"), "pyscf/__init__.py", 4, module, sizeof(module)) &&
                        aim_driver_find_in_dirs(path, "python3", AIM_X_OK, resolved, sizeof(resolved));
            }
            if (found) {
                out[i].available = 1;
                snprintf(out[i].executable, sizeof(out[i].executable), "%s", resolved);
            }
        }
    }
    return AIM_OK;
}

int32_t aim_qc_compute_from_seed_wfx(
    aim_ctx *ctx,
    const char *seed_wfx_path,
    const char *driver_opt,
    const char *out_path,
    int32_t compute_bie,
    int32_t run_aim)
{
    if (!seed_wfx_path || !*seed_wfx_path || !out_path || !*out_path) return AIM_ERR_ARG;

    if (driver_opt && *driver_opt &&
        strcmp(driver_opt, "auto") != 0 &&
        strcmp(driver_opt, "internal") != 0) {
        /* Discovery does not supply a native input writer or result reader. */
        return AIM_ERR_UNSUPPORTED;
    }

    size_t raw_len = 0;
    int32_t rrc = AIM_OK;
    char *buf = aim_wfx_read_raw_file_buf(seed_wfx_path, &raw_len, &rrc);
    if (!buf) return (rrc != AIM_OK) ? rrc : AIM_ERR_IO;

    char *title = aim_driver_find_block(buf, "<Title>", "</Title>", NULL);
    char *nnuc_s = aim_driver_find_block(buf, "<Number of Nuclei>", "</Number of Nuclei>", NULL);
    char *chg_s  = aim_driver_find_block(buf, "<Net Charge>", "</Net Charge>", NULL);
    char *mult_s = aim_driver_find_block(buf, "<Electronic Spin Multiplicity>", "</Electronic Spin Multiplicity>", NULL);
    char *z_s    = aim_driver_find_block(buf, "<Atomic Numbers>", "</Atomic Numbers>", NULL);
    char *xyz_s  = aim_driver_find_block(buf, "<Nuclear Cartesian Coordinates>", "</Nuclear Cartesian Coordinates>", NULL);

    if (!nnuc_s || !z_s || !xyz_s) {
        free(title); free(nnuc_s); free(chg_s); free(mult_s); free(z_s); free(xyz_s); free(buf);
        return AIM_ERR_PARSE;
    }

    int32_t nat = 0, net_charge = 0, mult = 0;
    if (!aim_driver_parse_i32(nnuc_s, &nat) || nat <= 0 || nat > 4096 ||
        (chg_s && !aim_driver_parse_i32(chg_s, &net_charge)) ||
        (mult_s && (!aim_driver_parse_i32(mult_s, &mult) || mult < 0))) {
        free(title); free(nnuc_s); free(chg_s); free(mult_s); free(z_s); free(xyz_s); free(buf);
        return AIM_ERR_RANGE;
    }

    double *Z_arr = (double *)calloc((size_t)nat, sizeof(double));
    double *xyz_arr = (double *)calloc((size_t)nat * 3u, sizeof(double));
    if (!Z_arr || !xyz_arr) {
        free(Z_arr); free(xyz_arr);
        free(title); free(nnuc_s); free(chg_s); free(mult_s); free(z_s); free(xyz_s); free(buf);
        return AIM_ERR_NOMEM;
    }

    const char *pz = aim_driver_skip_ws(z_s);
    for (int32_t a = 0; a < nat; ++a) {
        char *endp = NULL;
        Z_arr[a] = aim_wfx_strtod_fortran(pz, &endp);
        if (endp == pz || !isfinite(Z_arr[a]) || Z_arr[a] < 1.0 || Z_arr[a] > 118.0 ||
            floor(Z_arr[a]) != Z_arr[a]) {
            free(Z_arr); free(xyz_arr);
            free(title); free(nnuc_s); free(chg_s); free(mult_s); free(z_s); free(xyz_s); free(buf);
            return AIM_ERR_PARSE;
        }
        pz = aim_driver_skip_ws(endp);
    }

    const char *px = aim_driver_skip_ws(xyz_s);
    for (int32_t k = 0; k < 3 * nat; ++k) {
        char *endp = NULL;
        xyz_arr[k] = aim_wfx_strtod_fortran(px, &endp);
        if (endp == px || !isfinite(xyz_arr[k])) {
            free(Z_arr); free(xyz_arr);
            free(title); free(nnuc_s); free(chg_s); free(mult_s); free(z_s); free(xyz_s); free(buf);
            return AIM_ERR_PARSE;
        }
        px = aim_driver_skip_ws(endp);
    }

    if (*px || *pz) {
        free(Z_arr); free(xyz_arr);
        free(title); free(nnuc_s); free(chg_s); free(mult_s); free(z_s); free(xyz_s); free(buf);
        return AIM_ERR_PARSE;
    }

    double scf_e = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, nat, Z_arr, xyz_arr, net_charge, mult, &scf_e);
    free(Z_arr);
    free(xyz_arr);
    free(nnuc_s); free(chg_s); free(mult_s); free(z_s); free(xyz_s); free(buf);
    if (!wfn) {
        free(title);
        return AIM_ERR_CONVERGE;
    }

    const char *ext = strrchr(out_path, '.');
    int is_wfn_out = aim_driver_ext_is(ext, ".wfn");
    int is_wfx_out = aim_driver_ext_is(ext, ".wfx");
    int is_json_out = aim_driver_ext_is(ext, ".json");

    int is_h5_out = aim_driver_ext_is(ext, ".aimh5") || aim_driver_ext_is(ext, ".h5");
    int32_t rc = AIM_OK;
    char result[2048] = {0}, work[2048] = {0};
    if ((!is_h5_out && !is_wfn_out && !is_wfx_out && !is_json_out) || strchr(out_path, '#') ||
        strcmp(seed_wfx_path, out_path) == 0) {
        rc = AIM_ERR_ARG;
        goto done;
    }
    if (!aim_has_hdf5() && (is_h5_out || run_aim)) {
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    if (is_h5_out) {
        FILE *existing = fopen(out_path, "rb");
        if (existing) {
            fclose(existing);
            if (!aim_is_h5_file(out_path)) { rc = AIM_ERR_ARG; goto done; }
        }
    }
    rc = aim_driver_work_path(out_path, ext, result, sizeof(result));
    if (rc != AIM_OK) goto done;
    if ((is_wfn_out || is_wfx_out) && !run_aim) {
        rc = is_wfn_out ? aim_wfn_write_wide_wfn(wfn, result) : aim_wfn_write_wfx3(wfn, result);
    } else if (!aim_has_hdf5()) {
        rc = aim_driver_work_path(out_path, ".wfx", work, sizeof(work));
        if (rc == AIM_OK) {
            rc = aim_wfn_write_wfx3(wfn, work);
            if (rc == AIM_OK) rc = aim_json_export_file(work, result);
            remove(work);
        }
    } else {
        const char *project = result;
        if (!is_h5_out) {
            rc = aim_driver_work_path(out_path, ".aimh5", work, sizeof(work));
            if (rc != AIM_OK) { remove(result); goto done; }
            project = work;
        }
        rc = aim_h5_project_create(project, title ? title : "Seed WFX Calculation");
        if (rc == AIM_OK) rc = aim_h5_add_wfn_molecule(project, "root", wfn, title);
        if (rc == AIM_OK && run_aim) {
            int32_t nc = 0, na = 0;
            rc = aim_h5_run_project(ctx, project, compute_bie, 0, &nc, &na);
        }
        if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
            int32_t convert = AIM_OK;
            if (is_wfn_out) convert = aim_wfn_write_wide_wfn(wfn, result);
            if (is_wfx_out) convert = aim_h5_to_wfx(project, result);
            if (is_json_out) convert = aim_json_export_file(project, result);
            if (convert != AIM_OK) rc = convert;
        }
        if (!is_h5_out) remove(work);
    }
    if ((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && aim_h5_replace_file(result, out_path) != AIM_OK)
        rc = AIM_ERR_IO;
    remove(result);
done:
    aim_wfn_destroy(wfn);
    free(title);
    return rc;
}
