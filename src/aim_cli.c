/*
 * aim_cli.c — Command-line driver for libaim & AIM HDF5 (aim_h5 v1.0)
 *
 * Subcommands:
 *   aim --version
 *   aim run [<input>] [--in <in.wfx|in.h5>] [--in-wfx <in.wfx>] [--in-h5 <in.h5>]
 *           [--h5 [out.h5]] [--aimh5 [out.aimh5]] [--aim_h5 [out.aimh5]] [--wfx [out.wfx]]
 *           [--out-h5 <out.h5>] [--out-aimh5 <out.aimh5>] [--out-aim_h5 <out.aimh5>] [--out-wfx <out.wfx>]
 *           [--iqa off|on|auto] [--ints 0|1|2] [--threads N] [--json <summary.json>]
 *   aim bundle <out.h5> <title> <mol_id> <in.wfx> <iqa_0_1_2> <ints_0_1_2> [...]
 *   aim convert <src> <dst>
 *   aim verify <path.h5[#mol]|path.wfx>
 *
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(_WIN32)
#  include <process.h>
static int aim_cli_pid(void) { return _getpid(); }
#else
#  include <unistd.h>
static int aim_cli_pid(void) { return (int)getpid(); }
#endif

static void print_usage(FILE *fp)
{
    fprintf(fp,
            "Usage:\n"
            "  aim --version\n"
            "  aim run [<input>] [--in <in.wfx|in.h5>] [--in-wfx <in.wfx>] [--in-h5 <in.h5>]\n"
            "          [--h5 [out.h5]] [--aimh5 [out.aimh5]] [--aim_h5 [out.aimh5]] [--wfx [out.wfx]]\n"
            "          [--out-h5 <out.h5>] [--out-aimh5 <out.aimh5>] [--out-aim_h5 <out.aimh5>] [--out-wfx <out.wfx>]\n"
            "          [--iqa off|on|auto] [--ints 0|1|2] [--threads N] [--json <summary.json>]\n"
            "  aim bundle <out.h5> <title> <mol_id> <in.wfx> <iqa_0_1_2> <ints_0_1_2> [...]\n"
            "  aim convert <src> <dst>\n"
            "  aim verify <path.h5[#mol]|path.wfx>\n");
}

static int file_exists_nonempty(const char *path)
{
    if (!path || !*path) return 0;
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return 0;
    }
    long sz = ftell(fp);
    fclose(fp);
    return sz > 0;
}

static int copy_file_bytes(const char *src, const char *dst)
{
    if (!src || !*src || !dst || !*dst) return AIM_ERR_ARG;
    if (strcmp(src, dst) == 0) return AIM_OK;
    FILE *in = fopen(src, "rb");
    if (!in) return AIM_ERR_IO;
    char tmp[2048];
    int pn = snprintf(tmp, sizeof(tmp), "%s.tmp.%d", dst, aim_cli_pid());
    if (pn < 0 || (size_t)pn >= sizeof(tmp)) {
        fclose(in);
        return AIM_ERR_RANGE;
    }
    FILE *out = fopen(tmp, "wb");
    if (!out) {
        fclose(in);
        return AIM_ERR_IO;
    }
    char buf[65536];
    int err = 0;
    for (;;) {
        size_t nr = fread(buf, 1, sizeof(buf), in);
        if (nr > 0) {
            if (fwrite(buf, 1, nr, out) != nr) {
                err = 1;
                break;
            }
        }
        if (nr < sizeof(buf)) {
            if (ferror(in)) err = 1;
            break;
        }
    }
    if (ferror(out)) err = 1;
    fclose(in);
    fclose(out);
    if (err || rename(tmp, dst) != 0) {
        (void)remove(tmp);
        return AIM_ERR_IO;
    }
    return AIM_OK;
}

static void write_json_str(FILE *fp, const char *s)
{
    if (!s) {
        fputs("null", fp);
        return;
    }
    fputc('"', fp);
    for (const char *p = s; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '"' || c == '\\') {
            fputc('\\', fp);
            fputc((int)c, fp);
        } else if (c == '\n') {
            fputs("\\n", fp);
        } else if (c == '\r') {
            fputs("\\r", fp);
        } else if (c == '\t') {
            fputs("\\t", fp);
        } else if (c < 0x20u) {
            fprintf(fp, "\\u%04x", (unsigned)c);
        } else {
            fputc((int)c, fp);
        }
    }
    fputc('"', fp);
}

static void write_json_f64(FILE *fp, double v)
{
    if (isfinite(v)) fprintf(fp, "%.17g", v);
    else fputs("null", fp);
}

static int parse_iqa_arg(const char *s, int32_t *out)
{
    if (!s || !out) return 0;
    if (strcmp(s, "off") == 0 || strcmp(s, "0") == 0) { *out = AIM_H5_IQA_OFF; return 1; }
    if (strcmp(s, "on") == 0 || strcmp(s, "1") == 0) { *out = AIM_H5_IQA_ON; return 1; }
    if (strcmp(s, "auto") == 0 || strcmp(s, "2") == 0) { *out = AIM_H5_IQA_AUTO; return 1; }
    return 0;
}

typedef struct aim_cli_summary {
    int32_t run_rc;
    int32_t lv_lo;
    int32_t lv_hi;
    int32_t ncps;
    int32_t counts_nbrc[4];
    int32_t euler;
    int32_t nat;
    int32_t has_iqa;
    int32_t is_4c;
    int32_t n_paths;
    int32_t n_path_points;
    int32_t has_approx_density;
    int32_t has_integrals;
    int32_t n_unconverged_basins;
    double  sum_N;
    double  sum_L;
    double  sum_G;
    double  sum_K;
    double  sum_E_IQA;
    double  wall_sec;
} aim_cli_summary;

static int collect_summary(const char *spec, int32_t run_rc, aim_cli_summary *sum)
{
    memset(sum, 0, sizeof(*sum));
    sum->run_rc = run_rc;
    sum->sum_E_IQA = NAN;
    sum->wall_sec = NAN;

    if (!aim_is_h5_file(spec)) return AIM_ERR_IO;
    if (aim_h5_get_file_libver(spec, &sum->lv_lo, &sum->lv_hi) != AIM_OK ||
        sum->lv_lo != AIM_H5_LIBVER_V110 || sum->lv_hi != AIM_H5_LIBVER_V110) {
        return AIM_ERR_PARSE;
    }

    int32_t ncps_q = 0, nat_q = 0, has_iqa_q = 0, np_q = 0, npts_q = 0;
    if (aim_h5_read_topology(spec, &ncps_q, 0, NULL, NULL) != AIM_OK) return AIM_ERR_PARSE;
    if (aim_h5_read_basins(spec, &nat_q, &has_iqa_q, 0, NULL, NULL) != AIM_OK) return AIM_ERR_PARSE;
    if (ncps_q < 0 || nat_q <= 0) return AIM_ERR_PARSE;

    aim_cp *cps = (ncps_q > 0) ? (aim_cp *)calloc((size_t)ncps_q, sizeof(aim_cp)) : NULL;
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat_q, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat_q, sizeof(aim_basin_error));
    if ((ncps_q > 0 && !cps) || !atoms || !errs) {
        free(cps); free(atoms); free(errs);
        return AIM_ERR_NOMEM;
    }

    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = aim_h5_read_topology(spec, &sum->ncps, ncps_q, cps, &rep);
    if (rc == AIM_OK) {
        memcpy(sum->counts_nbrc, rep.counts_nbrc, sizeof(sum->counts_nbrc));
        sum->euler = rep.euler;
        rc = aim_h5_read_basins(spec, &sum->nat, &sum->has_iqa, nat_q, atoms, errs);
    }
    if (rc == AIM_OK) {
        double sum_n = 0.0, sum_l = 0.0, sum_g = 0.0, sum_k = 0.0, sum_ei = 0.0;
        int32_t n_e_finite = 0, n_unc = 0;
        for (int32_t i = 0; i < sum->nat; ++i) {
            if (isfinite(atoms[i].N)) sum_n += atoms[i].N;
            if (isfinite(atoms[i].L)) sum_l += atoms[i].L;
            if (isfinite(atoms[i].G)) sum_g += atoms[i].G;
            if (isfinite(atoms[i].K)) sum_k += atoms[i].K;
            if (sum->has_iqa && isfinite(atoms[i].E_IQA)) {
                sum_ei += atoms[i].E_IQA;
                ++n_e_finite;
            }
            if (errs[i].n_unconverged_panels > 0) ++n_unc;
        }
        sum->sum_N = sum_n;
        sum->sum_L = sum_l;
        sum->sum_G = sum_g;
        sum->sum_K = sum_k;
        sum->sum_E_IQA = (sum->has_iqa && n_e_finite > 0) ? sum_ei : NAN;
        sum->n_unconverged_basins = n_unc;
    }

    free(cps); free(atoms); free(errs);
    if (rc != AIM_OK) return rc;

    if (aim_h5_read_traced_paths(spec, &np_q, &npts_q, 0, NULL, 0, NULL, NULL, NULL) == AIM_OK) {
        sum->n_paths = np_q;
        sum->n_path_points = npts_q;
    }

    int32_t mad_st = AIM_OK;
    aim_multipole_approx_density_report mrep;
    memset(&mrep, 0, sizeof(mrep));
    aim_multipole_approx_density *mad = aim_h5_load_approx_density(spec, &mrep, &mad_st);
    if (mad && mad_st == AIM_OK) {
        sum->has_approx_density = 1;
        aim_multipole_approx_density_destroy(mad);
    }

    double ecore = NAN;
    if (aim_h5_read_core_energy(spec, &ecore) == AIM_OK) sum->has_integrals = 1;

    int32_t nr = 0, nc = 0;
    if (aim_h5_read_iqa_matrix(spec, "4c_delta_ab", &nr, &nc, 0, NULL) == AIM_OK ||
        aim_h5_read_iqa_matrix(spec, "4c_T_dirac", &nr, &nc, 0, NULL) == AIM_OK) {
        sum->is_4c = 1;
    }
    return AIM_OK;
}

static void print_mol_line(const char *label, const aim_cli_summary *s)
{
    printf("  MOL %-20s | CPs=%3d (%d,%d,%d,%d chi=%d) | atoms=%2d | sum_N=%12.6f | sum_L=%11.3e | has_iqa=%d is_4c=%d E_IQA=%.6f | paths=%2d (%4d pts) | approx=%d ints=%d\n",
           label, (int)s->ncps,
           (int)s->counts_nbrc[0], (int)s->counts_nbrc[1],
           (int)s->counts_nbrc[2], (int)s->counts_nbrc[3],
           (int)s->euler, (int)s->nat, s->sum_N, s->sum_L,
           (int)s->has_iqa, (int)s->is_4c,
           isfinite(s->sum_E_IQA) ? s->sum_E_IQA : NAN,
           (int)s->n_paths, (int)s->n_path_points,
           (int)s->has_approx_density, (int)s->has_integrals);
}

static int write_run_json(
    const char *json_path, const char *in_wfx, const char *in_h5,
    const char *out_h5, const char *out_wfx, int32_t iqa_req, int32_t ints_req,
    const aim_cli_summary *s)
{
    char tmp[2048];
    int pn = snprintf(tmp, sizeof(tmp), "%s.tmp.%d", json_path, aim_cli_pid());
    if (pn < 0 || (size_t)pn >= sizeof(tmp)) return AIM_ERR_RANGE;
    FILE *fp = fopen(tmp, "wb");
    if (!fp) return AIM_ERR_IO;

    const char *status_str = (s->run_rc == AIM_OK && s->n_unconverged_basins == 0)
                                 ? "completed"
                                 : "completed_with_warning";
    char ver[32];
    (void)snprintf(ver, sizeof(ver), "%d.%d.%d",
                   aim_version_major(), aim_version_minor(), aim_version_patch());

    fputs("{\n", fp);
    fputs("  \"engine_version\": ", fp); write_json_str(fp, ver); fputs(",\n", fp);
    fputs("  \"status\": ", fp); write_json_str(fp, status_str); fputs(",\n", fp);
    fprintf(fp, "  \"run_rc\": %d,\n", (int)s->run_rc);
    fprintf(fp, "  \"iqa_requested\": %d,\n", (int)iqa_req);
    fprintf(fp, "  \"ints_requested\": %d,\n", (int)ints_req);
    fputs("  \"in_wfx\": ", fp); write_json_str(fp, in_wfx); fputs(",\n", fp);
    fputs("  \"in_h5\": ", fp); write_json_str(fp, in_h5); fputs(",\n", fp);
    fputs("  \"out_h5\": ", fp); write_json_str(fp, out_h5); fputs(",\n", fp);
    fputs("  \"out_wfx\": ", fp); write_json_str(fp, out_wfx); fputs(",\n", fp);
    fprintf(fp, "  \"libver\": [%d, %d],\n", (int)s->lv_lo, (int)s->lv_hi);
    fprintf(fp, "  \"n_cps\": %d,\n", (int)s->ncps);
    fprintf(fp, "  \"counts_nbrc\": [%d, %d, %d, %d],\n",
            (int)s->counts_nbrc[0], (int)s->counts_nbrc[1],
            (int)s->counts_nbrc[2], (int)s->counts_nbrc[3]);
    fprintf(fp, "  \"euler\": %d,\n", (int)s->euler);
    fprintf(fp, "  \"n_atoms\": %d,\n", (int)s->nat);
    fprintf(fp, "  \"n_unconverged_basins\": %d,\n", (int)s->n_unconverged_basins);
    fputs("  \"sum_N\": ", fp); write_json_f64(fp, s->sum_N); fputs(",\n", fp);
    fputs("  \"sum_L\": ", fp); write_json_f64(fp, s->sum_L); fputs(",\n", fp);
    fputs("  \"sum_G\": ", fp); write_json_f64(fp, s->sum_G); fputs(",\n", fp);
    fputs("  \"sum_K\": ", fp); write_json_f64(fp, s->sum_K); fputs(",\n", fp);
    fprintf(fp, "  \"has_iqa\": %d,\n", (int)s->has_iqa);
    fprintf(fp, "  \"is_4c\": %d,\n", (int)s->is_4c);
    fputs("  \"sum_E_IQA\": ", fp); write_json_f64(fp, s->sum_E_IQA); fputs(",\n", fp);
    fprintf(fp, "  \"n_traced_paths\": %d,\n", (int)s->n_paths);
    fprintf(fp, "  \"n_path_points\": %d,\n", (int)s->n_path_points);
    fprintf(fp, "  \"has_approx_density\": %d,\n", (int)s->has_approx_density);
    fprintf(fp, "  \"has_integrals\": %d,\n", (int)s->has_integrals);
    fputs("  \"wall_sec\": ", fp); write_json_f64(fp, s->wall_sec); fputs("\n", fp);
    fputs("}\n", fp);

    int err = ferror(fp);
    fclose(fp);
    if (err || rename(tmp, json_path) != 0) {
        (void)remove(tmp);
        return AIM_ERR_IO;
    }
    return AIM_OK;
}

static int ends_with_ci(const char *s, const char *suf);

static void strip_mol_fragment(const char *spec, char *file_buf, size_t cap)
{
    if (!file_buf || cap == 0) return;
    if (!spec || !*spec) {
        file_buf[0] = '\0';
        return;
    }
    const char *hash = strrchr(spec, '#');
    size_t len = (hash && hash > spec && hash[1] != '\0') ? (size_t)(hash - spec) : strlen(spec);
    if (len >= cap) len = cap - 1u;
    memcpy(file_buf, spec, len);
    file_buf[len] = '\0';
}

static int is_foreign_existing_file(const char *spec)
{
    char fbuf[2048];
    strip_mol_fragment(spec, fbuf, sizeof(fbuf));
    return fbuf[0] != '\0' && file_exists_nonempty(fbuf) && !aim_is_h5_file(fbuf);
}

static int is_h5_path_like(const char *p)
{
    if (!p || !*p) return 0;
    const char *hash = strrchr(p, '#');
    if (hash) {
        size_t plen = (size_t)(hash - p);
        if (plen >= 3 && strncmp(p + plen - 3, ".h5", 3) == 0) return 1;
        if (plen >= 6 && strncmp(p + plen - 6, ".aimh5", 6) == 0) return 1;
    }
    return aim_is_h5_file(p) || ends_with_ci(p, ".h5") || ends_with_ci(p, ".aimh5");
}

static int derive_input_stem(const char *in_path, char *stem_buf, size_t cap)
{
    if (!in_path || !*in_path || !stem_buf || cap == 0) return 0;
    const char *hash = strrchr(in_path, '#');
    size_t len = hash ? (size_t)(hash - in_path) : strlen(in_path);
    if (len == 0 || len >= cap) return 0;
    memcpy(stem_buf, in_path, len);
    stem_buf[len] = '\0';

    static const char *const suffixes[] = {
        ".in.aimh5", ".in.h5", ".aim.h5", ".in.wfx", ".in.wfn",
        ".out.aimh5", ".out.h5", ".out.wfx", ".aimh5", ".h5", ".wfx", ".wfn"
    };
    for (size_t s = 0; s < sizeof(suffixes) / sizeof(suffixes[0]); ++s) {
        size_t slen = strlen(suffixes[s]);
        if (len > slen && ends_with_ci(stem_buf, suffixes[s])) {
            stem_buf[len - slen] = '\0';
            break;
        }
    }
    return stem_buf[0] != '\0';
}

static int ensure_output_ext(const char *raw, const char *ext, char *buf, size_t cap)
{
    if (!raw || !*raw || !ext || !buf || cap == 0) return 0;
    if (strchr(raw, '#') != NULL ||
        (strcmp(ext, ".wfx") == 0 && (ends_with_ci(raw, ".wfx") || ends_with_ci(raw, ".wfn"))) ||
        (strcmp(ext, ".wfx") != 0 && (ends_with_ci(raw, ".h5") || ends_with_ci(raw, ".aimh5")))) {
        return snprintf(buf, cap, "%s", raw) < (int)cap;
    }
    return snprintf(buf, cap, "%s%s", raw, ext) < (int)cap;
}

static int cmd_run(int argc, char **argv)
{
    const char *in_wfx = NULL;
    const char *in_h5 = NULL;
    const char *out_h5 = NULL;
    const char *out_wfx = NULL;
    const char *json_path = NULL;
    int32_t iqa_mode = AIM_H5_IQA_AUTO;
    int32_t ints_mode = 1;
    int32_t n_threads = 0;

    int want_h5 = 0;
    int want_wfx = 0;
    int explicit_h5_flag = 0;
    const char *h5_ext = ".h5";
    char out_h5_buf[2048] = {0};
    char out_wfx_buf[2048] = {0};
    char temp_h5_buf[2048] = {0};
    int cleanup_temp_h5 = 0;

    int has_explicit_in = 0;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--in") == 0 || strcmp(argv[i], "--in-wfx") == 0 ||
            strcmp(argv[i], "--in-h5") == 0 || strcmp(argv[i], "--in-aim_h5") == 0 ||
            strcmp(argv[i], "--in-aim-h5") == 0 || strcmp(argv[i], "--in-aimh5") == 0) {
            has_explicit_in = 1;
            break;
        }
    }

    for (int i = 2; i < argc; ++i) {
        const char *arg = argv[i];
        if (strcmp(arg, "--in-wfx") == 0 && i + 1 < argc) {
            in_wfx = argv[++i];
        } else if ((strcmp(arg, "--in-h5") == 0 || strcmp(arg, "--in-aim_h5") == 0 ||
                    strcmp(arg, "--in-aim-h5") == 0 || strcmp(arg, "--in-aimh5") == 0) &&
                   i + 1 < argc) {
            in_h5 = argv[++i];
        } else if (strcmp(arg, "--in") == 0 && i + 1 < argc) {
            const char *p = argv[++i];
            if (is_h5_path_like(p)) in_h5 = p;
            else in_wfx = p;
        } else if (strcmp(arg, "--out-h5") == 0 && i + 1 < argc) {
            want_h5 = 1;
            explicit_h5_flag = 1;
            h5_ext = ".h5";
            out_h5 = argv[++i];
        } else if ((strcmp(arg, "--out-aim_h5") == 0 || strcmp(arg, "--out-aim-h5") == 0 ||
                    strcmp(arg, "--out-aimh5") == 0) && i + 1 < argc) {
            want_h5 = 1;
            explicit_h5_flag = 1;
            h5_ext = ".aimh5";
            out_h5 = argv[++i];
        } else if (strcmp(arg, "--out-wfx") == 0 && i + 1 < argc) {
            want_wfx = 1;
            out_wfx = argv[++i];
        } else if (strcmp(arg, "--h5") == 0 || strcmp(arg, "--aim_h5") == 0 ||
                   strcmp(arg, "--aim-h5") == 0 || strcmp(arg, "--aimh5") == 0) {
            want_h5 = 1;
            explicit_h5_flag = 1;
            h5_ext = (strcmp(arg, "--h5") == 0) ? ".h5" : ".aimh5";
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                const char *nxt = argv[i + 1];
                int nxt_is_in = ends_with_ci(nxt, ".wfx") || ends_with_ci(nxt, ".wfn") ||
                                (!has_explicit_in && !in_h5 && !in_wfx &&
                                 (i + 2 == argc || argv[i + 2][0] == '-') &&
                                 file_exists_nonempty(nxt) && aim_is_h5_file(nxt));
                if (!nxt_is_in) {
                    const char *raw = argv[++i];
                    if (!ensure_output_ext(raw, h5_ext, out_h5_buf, sizeof(out_h5_buf))) {
                        fprintf(stderr, "ERROR: output path too long\n");
                        return 2;
                    }
                    out_h5 = out_h5_buf;
                }
            }
        } else if (strcmp(arg, "--wfx") == 0) {
            want_wfx = 1;
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                const char *nxt = argv[i + 1];
                int nxt_is_in = ends_with_ci(nxt, ".h5") || ends_with_ci(nxt, ".aimh5") ||
                                (!has_explicit_in && !in_h5 && !in_wfx &&
                                 (i + 2 == argc || argv[i + 2][0] == '-') &&
                                 file_exists_nonempty(nxt) && aim_is_h5_file(nxt));
                if (!nxt_is_in) {
                    const char *raw = argv[++i];
                    if (!ensure_output_ext(raw, ".wfx", out_wfx_buf, sizeof(out_wfx_buf))) {
                        fprintf(stderr, "ERROR: output path too long\n");
                        return 2;
                    }
                    out_wfx = out_wfx_buf;
                }
            }
        } else if (strcmp(arg, "--json") == 0 && i + 1 < argc) {
            json_path = argv[++i];
        } else if (strcmp(arg, "--iqa") == 0 && i + 1 < argc) {
            if (!parse_iqa_arg(argv[++i], &iqa_mode)) {
                fprintf(stderr, "ERROR: invalid --iqa mode\n");
                return 2;
            }
        } else if (strcmp(arg, "--ints") == 0 && i + 1 < argc) {
            ints_mode = atoi(argv[++i]);
        } else if (strcmp(arg, "--threads") == 0 && i + 1 < argc) {
            n_threads = atoi(argv[++i]);
        } else if (arg[0] != '-' && !in_h5 && !in_wfx) {
            if (is_h5_path_like(arg)) in_h5 = arg;
            else in_wfx = arg;
        } else {
            fprintf(stderr, "ERROR: unknown or incomplete option %s\n", arg);
            return 2;
        }
    }

    if (!in_wfx && !in_h5) {
        fprintf(stderr, "ERROR: aim run requires an input (--in-wfx, --in-h5, --in, or positional path)\n");
        return 2;
    }
    if (!want_h5 && !want_wfx && !out_h5 && !out_wfx) {
        want_h5 = 1;
        h5_ext = ".h5";
    }
    char stem[2048] = {0};
    if ((want_h5 && !out_h5) || (want_wfx && !out_wfx)) {
        if (!derive_input_stem(in_h5 ? in_h5 : in_wfx, stem, sizeof(stem))) {
            fprintf(stderr, "ERROR: could not derive output stem from input path\n");
            return 2;
        }
    }
    if (want_wfx && !out_wfx) {
        if (snprintf(out_wfx_buf, sizeof(out_wfx_buf), "%s.wfx", stem) >= (int)sizeof(out_wfx_buf)) {
            fprintf(stderr, "ERROR: output WFX path too long\n");
            return 2;
        }
        out_wfx = out_wfx_buf;
    }
    if (want_h5 && !out_h5) {
        const char *chosen_ext = h5_ext;
        if (!explicit_h5_flag) {
            if (snprintf(out_h5_buf, sizeof(out_h5_buf), "%s.h5", stem) >= (int)sizeof(out_h5_buf)) {
                fprintf(stderr, "ERROR: output H5 path too long\n");
                return 2;
            }
            if (is_foreign_existing_file(out_h5_buf)) {
                chosen_ext = ".aimh5";
            }
        }
        if (snprintf(out_h5_buf, sizeof(out_h5_buf), "%s%s", stem, chosen_ext) >= (int)sizeof(out_h5_buf)) {
            fprintf(stderr, "ERROR: output H5 path too long\n");
            return 2;
        }
        out_h5 = out_h5_buf;
    }
    if (!out_h5) {
        if (!out_wfx ||
            snprintf(temp_h5_buf, sizeof(temp_h5_buf), "%s.aim_work.%d.h5", out_wfx, aim_cli_pid()) >= (int)sizeof(temp_h5_buf)) {
            fprintf(stderr, "ERROR: working H5 path too long\n");
            return 2;
        }
        out_h5 = temp_h5_buf;
        cleanup_temp_h5 = 1;
    }
    if (!cleanup_temp_h5 && is_foreign_existing_file(out_h5)) {
        fprintf(stderr, "ERROR: refusing to overwrite existing non-aim_h5 file %s (use --aimh5 to write .aimh5 without colliding with a host .h5)\n", out_h5);
        return 1;
    }

    int32_t rc = AIM_OK;
    if (in_h5 && file_exists_nonempty(in_h5) && aim_is_h5_file(in_h5)) {
        rc = copy_file_bytes(in_h5, out_h5);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: failed to copy %s -> %s (rc=%d)\n", in_h5, out_h5, (int)rc);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
    } else if (in_wfx && file_exists_nonempty(in_wfx)) {
        rc = aim_wfx_to_h5(in_wfx, out_h5);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_wfx_to_h5(%s -> %s) failed (rc=%d)\n", in_wfx, out_h5, (int)rc);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
        if (in_h5 && !file_exists_nonempty(in_h5)) {
            rc = copy_file_bytes(out_h5, in_h5);
            if (rc != AIM_OK) {
                fprintf(stderr, "ERROR: failed to populate %s (rc=%d)\n", in_h5, (int)rc);
                if (cleanup_temp_h5) (void)remove(temp_h5_buf);
                return 1;
            }
        }
    } else {
        if (in_h5 && file_exists_nonempty(in_h5) && !aim_is_h5_file(in_h5)) {
            fprintf(stderr, "ERROR: %s is not an aim_h5 container (may be a host program .h5 checkpoint)\n", in_h5);
        } else {
            fprintf(stderr, "ERROR: neither --in-h5 nor --in-wfx exists on disk\n");
        }
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        return 1;
    }

    if (in_wfx && !file_exists_nonempty(in_wfx)) {
        rc = aim_h5_to_wfx(out_h5, in_wfx);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_h5_to_wfx(%s -> %s) failed (rc=%d)\n", out_h5, in_wfx, (int)rc);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
    }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, n_threads);
    if (!ctx) {
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        return 1;
    }

    struct timespec t0, t1;
    timespec_get(&t0, TIME_UTC);
    int32_t ncps = 0, nat = 0;
    int32_t run_rc = aim_h5_run_project(ctx, out_h5, iqa_mode, ints_mode, &ncps, &nat);
    timespec_get(&t1, TIME_UTC);
    aim_ctx_destroy(ctx);

    if (run_rc != AIM_OK && run_rc != AIM_ERR_CONVERGE) {
        fprintf(stderr, "ERROR: aim_h5_run_project(%s) failed (rc=%d)\n", out_h5, (int)run_rc);
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        return 1;
    }

    if (out_wfx && *out_wfx) {
        if (in_wfx && file_exists_nonempty(in_wfx)) {
            rc = aim_wfx_augment_from_h5(in_wfx, out_h5, out_wfx);
        } else {
            rc = aim_h5_to_wfx(out_h5, out_wfx);
        }
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: writing augmented WFX %s failed (rc=%d)\n", out_wfx, (int)rc);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
    }

    aim_cli_summary sum;
    rc = collect_summary(out_h5, run_rc, &sum);
    if (cleanup_temp_h5) (void)remove(temp_h5_buf);
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: verification failed for %s (rc=%d)\n", out_h5, (int)rc);
        return 1;
    }
    sum.wall_sec = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);

    printf("FILE %s (run_rc=%d libver=(%d,%d) wall=%.2fs)\n",
           cleanup_temp_h5 ? out_wfx : out_h5, (int)run_rc, (int)sum.lv_lo, (int)sum.lv_hi, sum.wall_sec);
    print_mol_line("root", &sum);

    if (json_path && *json_path) {
        rc = write_run_json(json_path, in_wfx, in_h5, cleanup_temp_h5 ? NULL : out_h5, out_wfx, iqa_mode, ints_mode, &sum);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: failed to write %s (rc=%d)\n", json_path, (int)rc);
            return 1;
        }
    }
    return 0;
}

static int cmd_bundle(int argc, char **argv)
{
    if (argc < 8 || ((argc - 4) % 4 != 0)) {
        fprintf(stderr, "ERROR: bad bundle arguments\n");
        return 2;
    }
    const char *h5 = argv[2];
    const char *title = argv[3];
    if (aim_h5_project_create(h5, title) != AIM_OK) {
        fprintf(stderr, "ERROR: aim_h5_project_create(%s) failed\n", h5);
        return 1;
    }
    int nmols = (argc - 4) / 4;
    for (int k = 0; k < nmols; ++k) {
        const char *mid = argv[4 + 4 * k + 0];
        const char *wfx = argv[4 + 4 * k + 1];
        if (aim_h5_add_wfx_molecule(h5, mid, wfx) != AIM_OK) {
            fprintf(stderr, "ERROR: aim_h5_add_wfx_molecule(%s#%s) failed\n", h5, mid);
            return 1;
        }
    }
    int32_t lo = 0, hi = 0;
    if (aim_h5_get_file_libver(h5, &lo, &hi) != AIM_OK || lo != 2 || hi != 2 || !aim_is_h5_file(h5)) {
        fprintf(stderr, "ERROR: libver/format check failed for %s (%d,%d)\n", h5, (int)lo, (int)hi);
        return 1;
    }
    printf("BUNDLE %s (%d molecules, libver=(%d,%d))\n", h5, nmols, (int)lo, (int)hi);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
    if (!ctx) return 1;
    int exit_rc = 0;
    for (int k = 0; k < nmols && exit_rc == 0; ++k) {
        const char *mid = argv[4 + 4 * k + 0];
        int32_t do_iqa = AIM_H5_IQA_AUTO;
        if (!parse_iqa_arg(argv[4 + 4 * k + 2], &do_iqa)) do_iqa = atoi(argv[4 + 4 * k + 2]);
        int32_t do_ints = atoi(argv[4 + 4 * k + 3]);
        char spec[2048];
        if (snprintf(spec, sizeof(spec), "%s#%s", h5, mid) >= (int)sizeof(spec)) {
            exit_rc = 1;
            break;
        }
        int32_t ncps = 0, nat = 0;
        int32_t rrc = aim_h5_run_project(ctx, spec, do_iqa, do_ints, &ncps, &nat);
        if (rrc != AIM_OK && rrc != AIM_ERR_CONVERGE) {
            fprintf(stderr, "ERROR: aim_h5_run_project(%s) rc=%d\n", spec, (int)rrc);
            exit_rc = 1;
            break;
        }
        aim_cli_summary sum;
        if (collect_summary(spec, rrc, &sum) != AIM_OK) {
            fprintf(stderr, "ERROR: summary check failed for %s\n", spec);
            exit_rc = 1;
            break;
        }
        print_mol_line(mid, &sum);
    }
    aim_ctx_destroy(ctx);
    return exit_rc;
}

static int ends_with_ci(const char *s, const char *suf)
{
    size_t n = strlen(s), m = strlen(suf);
    if (n < m) return 0;
    for (size_t i = 0; i < m; ++i) {
        if (tolower((unsigned char)s[n - m + i]) != tolower((unsigned char)suf[i])) return 0;
    }
    return 1;
}

static int cmd_convert(int argc, char **argv)
{
    if (argc != 4) {
        fprintf(stderr, "ERROR: usage: aim convert <src> <dst>\n");
        return 2;
    }
    const char *src = argv[2], *dst = argv[3];
    if (aim_is_h5_file(src) || ends_with_ci(dst, ".wfx")) {
        int32_t rc = aim_h5_to_wfx(src, dst);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_h5_to_wfx(%s -> %s) rc=%d\n", src, dst, (int)rc);
            return 1;
        }
    } else {
        int32_t rc = aim_wfx_to_h5(src, dst);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_wfx_to_h5(%s -> %s) rc=%d\n", src, dst, (int)rc);
            return 1;
        }
    }
    printf("CONVERTED %s -> %s\n", src, dst);
    return 0;
}

static int cmd_verify(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: aim verify <path.h5[#mol]|path.wfx>\n");
        return 2;
    }
    const char *target = argv[2];
    if (!aim_is_h5_file(target) && (ends_with_ci(target, ".wfx") || ends_with_ci(target, ".wfn"))) {
        char tmp_h5[2048];
        int pn = snprintf(tmp_h5, sizeof(tmp_h5), "/tmp/aim_cli_verify_%d.h5", aim_cli_pid());
        if (pn < 0 || (size_t)pn >= sizeof(tmp_h5)) return 1;
        int32_t rc = aim_wfx_to_h5(target, tmp_h5);
        if (rc != AIM_OK) {
            (void)remove(tmp_h5);
            fprintf(stderr, "ERROR: aim_wfx_to_h5(%s) failed (rc=%d)\n", target, (int)rc);
            return 1;
        }
        aim_cli_summary sum;
        rc = collect_summary(tmp_h5, AIM_OK, &sum);
        (void)remove(tmp_h5);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: WFX results verification failed for %s (rc=%d)\n", target, (int)rc);
            return 1;
        }
        print_mol_line(target, &sum);
        return 0;
    }

    if (!aim_is_h5_file(target)) {
        fprintf(stderr, "ERROR: %s is not a valid aim_h5 file\n", target);
        return 1;
    }

    if (strrchr(target, '#') != NULL) {
        aim_cli_summary sum;
        if (collect_summary(target, AIM_OK, &sum) != AIM_OK) {
            fprintf(stderr, "ERROR: verification failed for %s\n", target);
            return 1;
        }
        print_mol_line(target, &sum);
        return 0;
    }

    int32_t mcnt = 0;
    if (aim_h5_molecule_count(target, &mcnt) == AIM_OK && mcnt > 0) {
        for (int32_t i = 0; i < mcnt; ++i) {
            char mid[256] = {0}, spec[2048];
            if (aim_h5_molecule_id(target, i, (int32_t)sizeof(mid), mid) != AIM_OK) return 1;
            if (snprintf(spec, sizeof(spec), "%s#%s", target, mid) >= (int)sizeof(spec)) return 1;
            aim_cli_summary sum;
            if (collect_summary(spec, AIM_OK, &sum) != AIM_OK) {
                fprintf(stderr, "ERROR: verification failed for %s\n", spec);
                return 1;
            }
            print_mol_line(mid, &sum);
        }
        return 0;
    }

    aim_cli_summary sum;
    if (collect_summary(target, AIM_OK, &sum) != AIM_OK) {
        fprintf(stderr, "ERROR: verification failed for %s\n", target);
        return 1;
    }
    print_mol_line("root", &sum);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && (strcmp(argv[1], "--version") == 0 || strcmp(argv[1], "-V") == 0)) {
        printf("aim %d.%d.%d (hdf5=%d)\n",
               aim_version_major(), aim_version_minor(), aim_version_patch(),
               (int)aim_has_hdf5());
        return 0;
    }
    if (argc >= 2 && (strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "-h") == 0)) {
        print_usage(stdout);
        return 0;
    }
    if (argc < 2) {
        print_usage(stderr);
        return 2;
    }
    if (!aim_has_hdf5()) {
        fprintf(stderr, "FATAL: libaim built without HDF5\n");
        return 1;
    }

    if (strcmp(argv[1], "run") == 0) return cmd_run(argc, argv);
    if (strcmp(argv[1], "bundle") == 0) return cmd_bundle(argc, argv);
    if (strcmp(argv[1], "convert") == 0) return cmd_convert(argc, argv);
    if (strcmp(argv[1], "verify") == 0) return cmd_verify(argc, argv);

    fprintf(stderr, "ERROR: unknown subcommand %s\n", argv[1]);
    print_usage(stderr);
    return 2;
}
