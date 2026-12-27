/*
 * aim_cli.c — Command-line, Rich Terminal / Notcurses, MCP JSON-RPC 2.0, & HTTP Property Server
 *
 * Implements: aim run, scf, bundle, compute, inspect, graph, refine, grid, scene, convert, verify,
 *             drivers, selectors, integrals, energy, gasscf, mcp, serve
 * Formats:    .aimh5 / .h5, .wfx / .wfn, .json (AIM container v1), .xyz (0/1/2/N comment lines)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_internal.h"
#define AIM_JSON_DECODE_STRING
#include "aim_json_internal.h"
#include "aim_cli_mcp_host.h"
#include "../manual/aim_manual_sha256.h"

#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(AIM_HAVE_NOTCURSES) && AIM_HAVE_NOTCURSES
#  include <notcurses/notcurses.h>
#endif

#if defined(_WIN32)
#  include <direct.h>
#  include <io.h>
#  include <process.h>
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
static int aim_cli_pid(void) { return _getpid(); }
static int aim_cli_stderr_tty(void) { return _isatty(_fileno(stderr)) != 0; }
#else
#  include <arpa/inet.h>
#  include <signal.h>
#  include <sys/stat.h>
#  include <sys/time.h>
#  include <netinet/in.h>
#  include <sys/socket.h>
#  include <unistd.h>
static int aim_cli_pid(void) { return (int)getpid(); }
static int aim_cli_stderr_tty(void)
{
    if (!isatty(fileno(stderr))) return 0;
    const char *term = getenv("TERM");
    if (term && strcmp(term, "dumb") == 0) return 0;
    return 1;
}
#endif

static int32_t aim_cli_reserve_sibling(const char *dst, const char *suffix, char **path_out)
{
    if (!dst || !*dst || !suffix || !path_out) return AIM_ERR_ARG;
    *path_out = NULL;
    size_t n = strlen(dst), sn = strlen(suffix);
    if (n > SIZE_MAX - 96u - sn) return AIM_ERR_RANGE;
    size_t cap = n + sn + 96u;
    char *path = (char *)malloc(cap);
    if (!path) return AIM_ERR_NOMEM;
    for (unsigned i = 0; i < 1024; ++i) {
        int written = snprintf(path, cap, "%s.tmp.%d.%u%s", dst, aim_cli_pid(), i, suffix);
        if (written < 0 || (size_t)written >= cap) {
            free(path);
            return AIM_ERR_RANGE;
        }
        FILE *fp = fopen(path, "wbx");
        if (fp) {
            if (fclose(fp) == 0) {
                *path_out = path;
                return AIM_OK;
            }
            (void)remove(path);
            break;
        }
        if (errno != EEXIST) break;
    }
    free(path);
    return AIM_ERR_IO;
}

/* After a refused request for basin energies: why the state has no pair density, when its declarations say (B24) */
static void cli_print_pair_reason(const char *path)
{
    aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
    char reason[64] = "";
    if (w && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1) {
        fprintf(stderr, "       the pair density is unavailable%s%s%s, so basin interaction energies are refused\n",
                reason[0] ? " (" : "", reason, reason[0] ? ")" : "");
        if (strcmp(reason, "molden_no_method_record") == 0) {
            fprintf(stderr, "       a Molden file names no method; for a Hartree-Fock determinant with integer occupations, import it with "
                            "--declare-determinant hf\n");
        }
    }
    aim_wfn_destroy(w);
}

/* What the last parser or converter refused, for the line after the ERROR that names the file (aim_last_error_detail) */
static void cli_print_error_detail(void)
{
    const char *detail = aim_last_error_detail();
    if (detail && *detail) fprintf(stderr, "       %s\n", detail);
}

/* The value of --declare-determinant: hf, the state is one Hartree-Fock determinant */
static int cli_parse_declaration(const char *text, int32_t *out)
{
    if (!text) return 0;
    if (tolower((unsigned char)text[0]) == 'h' && tolower((unsigned char)text[1]) == 'f' && text[2] == '\0') {
        *out = AIM_MOLDEN_DECLARE_HF;
        return 1;
    }
    return 0;
}

/* The line that says what the Molden import did, from the record that the container of the import carries */
static void cli_print_import_line(const char *h5_path)
{
    aim_import_record rec;
    if (aim_h5_read_import_record(h5_path, &rec) != AIM_OK || !rec.present) return;
    fprintf(stderr, "MOLDEN IMPORT %s: program=%s dialect=%s %s; %s; ortho_error before=%.3g after=%.3g; implied_charge=%+g; "
            "pair_density=%s\n",
            h5_path, rec.program[0] ? rec.program : "unnamed", rec.dialect, rec.normalization, rec.ordering, rec.ortho_error_before,
            rec.ortho_error_after, rec.implied_charge,
            rec.declared_determinant ? "user_declared_single_determinant" : "unavailable (molden_no_method_record)");
}

static int32_t aim_cli_replace_file(const char *stage, const char *dst)
{
#if defined(_WIN32)
    return MoveFileExA(stage, dst, MOVEFILE_REPLACE_EXISTING) ? AIM_OK : AIM_ERR_IO;
#else
    return rename(stage, dst) == 0 ? AIM_OK : AIM_ERR_IO;
#endif
}

/* The run's own scratch directory: where a command that needs a temporary file keeps it, never beside the user's input
 * (which may be read-only, and whose directory would change). A private directory (mode 0700) is created below
 * AIM_SCRATCH_DIR when that is set, else below the system temporary directory (TMPDIR; TEMP or TMP on Windows), else
 * below the working directory; its path is returned in path. aim_cli_scratch_remove deletes the one file the run kept
 * in it and the directory. */
static int aim_cli_scratch_create(char *path, size_t cap)
{
    const char *base = getenv("AIM_SCRATCH_DIR");
    if (!base || !*base) base = getenv("TMPDIR");
#if defined(_WIN32)
    if (!base || !*base) base = getenv("TEMP");
    if (!base || !*base) base = getenv("TMP");
#endif
#ifdef P_tmpdir
    if (!base || !*base) base = P_tmpdir;
#endif
    if (!base || !*base) base = ".";
    for (unsigned i = 0; i < 1024; ++i) {
        const int n = snprintf(path, cap, "%s/aim-scratch.%d.%u", base, aim_cli_pid(), i);
        if (n < 0 || (size_t)n >= cap) return 0;
#if defined(_WIN32)
        if (_mkdir(path) == 0) return 1;
#else
        if (mkdir(path, 0700) == 0) return 1;
#endif
        if (errno != EEXIST) return 0;
    }
    return 0;
}

static void aim_cli_scratch_remove(const char *dir, const char *file)
{
    if (file && *file) (void)remove(file);
#if defined(_WIN32)
    (void)_rmdir(dir);
#else
    (void)rmdir(dir);
#endif
}

#ifndef AIM_CLI_NAME
#  define AIM_CLI_NAME "aim"
#endif

typedef struct aim_cli_env_caps {
    int  is_tty;
    int  is_ssh_or_mosh;
    int  utf8_ok;
    int  color_ok;
    int  quiet;
    int  default_cpus;
    int  default_eta;
    char charset[16]; /* "utf8" or "ascii" */
} aim_cli_env_caps;

static int ci_contains(const char *hay, const char *needle)
{
    if (!hay || !needle || !*needle) return 0;
    size_t n = strlen(needle);
    for (const char *p = hay; *p; ++p) {
        size_t k = 0;
        while (k < n && p[k] && tolower((unsigned char)p[k]) == tolower((unsigned char)needle[k])) ++k;
        if (k == n) return 1;
    }
    return 0;
}

/* strtod reads 0x10 as 16 and 0x1p-3 as 0.125; an option takes a decimal number, as aim_params.c requires (B35) */
static double cli_strtod_decimal(const char *s, char **end)
{
    const char *p = s;
    while (isspace((unsigned char)*p)) ++p;
    if (*p == '+' || *p == '-') ++p;
    if (p[0] == '0' && (p[1] == 'x' || p[1] == 'X')) {
        *end = (char *)s;
        return 0.0;
    }
    return strtod(s, end);
}

static int cli_parse_real(const char *arg, double *value)
{
    char *end;
    errno = 0;
    *value = cli_strtod_decimal(arg, &end);
    return end != arg && *end == '\0' && errno != ERANGE && isfinite(*value);
}

static int cli_parse_positive_real(const char *arg, double *value)
{
    double v = 0.0;
    if (!cli_parse_real(arg, &v) || v <= 0.0) return 0;
    *value = v;
    return 1;
}

static int cli_parse_bounded_real_open01(const char *arg, double *value)
{
    double v = 0.0;
    if (!cli_parse_positive_real(arg, &v) || v >= 1.0) return 0;
    *value = v;
    return 1;
}

static int cli_parse_int_range(const char *arg, int32_t lo, int32_t hi, int32_t *out)
{
    char *end;
    errno = 0;
    long value = strtol(arg, &end, 10);
    if (errno == ERANGE || end == arg || *end || value < (long)lo || value > (long)hi) return 0;
    *out = (int32_t)value;
    return 1;
}

static int cli_parse_vector(const char *arg, double value[3])
{
    const char *p = arg;
    for (int i = 0; i < 3; ++i) {
        char *end;
        errno = 0;
        value[i] = cli_strtod_decimal(p, &end);
        if (p == end || errno == ERANGE || !isfinite(value[i]) ||
            *end != (i < 2 ? ',' : '\0')) return 0;
        if (i < 2) p = end + 1;
    }
    return 1;
}

static int cli_parse_count(const char *arg, int32_t *out)
{
    char *end;
    errno = 0;
    long value = strtol(arg, &end, 10);
    if (errno == ERANGE || end == arg || *end || value < 0 || value > INT32_MAX) return 0;
    *out = (int32_t)value;
    return 1;
}

static char *cli_trim(char *text)
{
    while (isspace((unsigned char)*text)) ++text;
    char *end = text + strlen(text);
    while (end > text && isspace((unsigned char)end[-1])) --end;
    *end = '\0';
    return text;
}

static void aim_cli_probe_env(aim_cli_env_caps *caps)
{
    memset(caps, 0, sizeof(*caps));
    caps->is_tty = aim_cli_stderr_tty();
    caps->is_ssh_or_mosh = (getenv("SSH_CONNECTION") || getenv("SSH_TTY") ||
                            getenv("MOSH_KEY") || ci_contains(getenv("TERM"), "mosh"));
    const char *lc = getenv("LC_ALL");
    if (!lc || !*lc) lc = getenv("LC_CTYPE");
    if (!lc || !*lc) lc = getenv("LANG");
    caps->utf8_ok = (ci_contains(lc, "utf-8") || ci_contains(lc, "utf8")) ? 1 : 0;
    caps->color_ok = (caps->is_tty && getenv("NO_COLOR") == NULL) ? 1 : 0;
    caps->default_eta = 1;
    const char *env_cpus = getenv("AIM_CPUS");
    if (env_cpus) (void)cli_parse_count(env_cpus, &caps->default_cpus);
    snprintf(caps->charset, sizeof(caps->charset), "%s", caps->utf8_ok ? "utf8" : "ascii");

    const char *home = getenv("HOME");
    if (home && *home) {
        char cfg_path[1024];
        int n = snprintf(cfg_path, sizeof(cfg_path), "%s/.config/%s/config.toml", home, AIM_CLI_NAME);
        FILE *cf = n >= 0 && (size_t)n < sizeof(cfg_path) ? fopen(cfg_path, "rb") : NULL;
        if (cf) {
            char line[512];
            while (fgets(line, sizeof(line), cf)) {
                /* Only these top-level scalar settings apply to the CLI. */
                line[strcspn(line, "#")] = '\0';
                char *key = cli_trim(line);
                if (*key == '[') break;
                char *eq = strchr(key, '=');
                if (!eq) continue;
                *eq = '\0';
                key = cli_trim(key);
                const char *value = cli_trim(eq + 1);
                if (strcmp(key, "quiet") == 0 && (!strcmp(value, "true") || !strcmp(value, "false")))
                    caps->quiet = !strcmp(value, "true");
                if (strcmp(key, "eta") == 0 && (!strcmp(value, "true") || !strcmp(value, "false")))
                    caps->default_eta = !strcmp(value, "true");
                if (strcmp(key, "charset") == 0 && !strcmp(value, "\"ascii\"")) {
                    caps->utf8_ok = 0;
                    snprintf(caps->charset, sizeof(caps->charset), "ascii");
                }
                if (strcmp(key, "cpus") == 0) (void)cli_parse_count(value, &caps->default_cpus);
            }
            fclose(cf);
        }
    }
}

static char *cli_dup_str(const char *s)
{
    if (!s) return NULL;
    size_t n = strlen(s);
    char *copy = (char *)malloc(n + 1u);
    if (!copy) return NULL;
    memcpy(copy, s, n + 1u);
    return copy;
}

static char *cli_strip_quotes(char *s)
{
    size_t n = strlen(s);
    if (n >= 2u && ((s[0] == '"' && s[n - 1u] == '"') || (s[0] == '\'' && s[n - 1u] == '\''))) {
        s[n - 1u] = '\0';
        return s + 1;
    }
    return s;
}

static void cli_strip_toml_comment(char *line)
{
    int in_sq = 0, in_dq = 0;
    for (char *p = line; *p; ++p) {
        if (*p == '\'' && !in_dq) in_sq = !in_sq;
        else if (*p == '"' && !in_sq && (p == line || p[-1] != '\\')) in_dq = !in_dq;
        else if (*p == '#' && !in_sq && !in_dq) {
            *p = '\0';
            break;
        }
    }
}

static int cli_load_config_params(aim_ctx *ctx)
{
    const char *home = getenv("HOME");
    if (!home || !*home || !ctx) return 1;
    char cfg_path[1024];
    int n = snprintf(cfg_path, sizeof(cfg_path), "%s/.config/%s/config.toml", home, AIM_CLI_NAME);
    if (n < 0 || (size_t)n >= sizeof(cfg_path)) return 1;
    FILE *cf = fopen(cfg_path, "rb");
    if (!cf) return 1;

    char line[1024];
    int in_params = 0;
    int line_no = 0;
    while (fgets(line, sizeof(line), cf)) {
        ++line_no;
        cli_strip_toml_comment(line);
        char *p = cli_trim(line);
        if (!*p) continue;
        if (*p == '[') {
            char *rb = strchr(p + 1, ']');
            if (!rb) {
                fclose(cf);
                fprintf(stderr, "ERROR: malformed section header in %s:%d\n", cfg_path, line_no);
                return 0;
            }
            *rb = '\0';
            char *sec = cli_trim(p + 1);
            in_params = (strcmp(sec, "parameters") == 0);
            continue;
        }
        if (!in_params) continue;
        char *eq = strchr(p, '=');
        if (!eq) {
            fclose(cf);
            fprintf(stderr, "ERROR: invalid entry in %s [parameters] line %d\n", cfg_path, line_no);
            return 0;
        }
        *eq = '\0';
        char *key = cli_strip_quotes(cli_trim(p));
        char *val = cli_strip_quotes(cli_trim(eq + 1));
        char err[640] = {0};
        if (aim_ctx_set_param_str(ctx, key, val, err, (int32_t)sizeof(err)) != AIM_OK) {
            fclose(cf);
            fprintf(stderr, "ERROR: %s [parameters] line %d: %s\n", cfg_path, line_no, err);
            return 0;
        }
    }
    fclose(cf);
    return 1;
}

static void print_cost_notice(const aim_cli_env_caps *caps, int suppress)
{
    if (suppress || (caps && caps->quiet)) return;
    fprintf(stderr,
            "NOTICE [COMPUTATIONAL COST]: Full 3D AIM basin integration and BIE decomposition can be\n"
            "  orders of magnitude more expensive than the underlying SCF step. For a supplied WFX, use\n"
            "  `%s scene <input.wfx> --df exact --format svg --out graph.svg` first; for an existing result,\n"
            "  use `%s refine <file.aimh5> --basins 1,2 --coarser`. Pass -q/--quiet to silence.\n",
            AIM_CLI_NAME, AIM_CLI_NAME);
    fflush(stderr);
}

static void print_usage(FILE *fp)
{
    fprintf(fp,
            "Usage:\n"
            "  %s --version\n"
            "  %s run [<input.wfx|input.molden|input.aimh5|mol.xyz>] [--in ...] [--molden <in.molden>] [--aimh5|--aim_h5|--h5 [out.aimh5]] [--wfx [out.wfx]]\n"
            "     [--df exact|polish|only|cartoon|off] [--cartoon] [--selector <rho|f_of_rho|J0_space>]\n"
            "     [--df-max-l 0..16] [--df-aux-lindep <tol>] [--df-metric-lindep <tol>] [--df-tau <bohr2>]\n"
            "     [--df-xc-tol <tol>] [--df-tier2 on|off|--df-no-tier2] [--df-tier2-tol <tol>] [--df-validate-samples <N>]\n"
            "     [--density-cutoff <au>] [--pop-tol <tol>] [--finer|--coarser|--scale <S>]\n"
            "     [--symmetry auto|report|off] [--sym-state-tol <tol>] [--sym-geom-tol <bohr>] [--sym-site-tol <bohr>]\n"
            "     [--diagnostic <noether_current|ehrenfest_force|ias_current_flux>] [--diagnostic-boundary <stationary|moving>]\n"
            "     [--legacy <bader-virial|oviedo-iqa|keith-response|mc-iqa|all>] [--mc-iqa-hartree-product]\n"
            "     [--bie off|on|auto] [--bie-partition auto|punctured_maxwell_ray|punctured_maxwell_field|topological_component_sum] [--ints 0|1|2] [--cpus N|--threads N|-j N] [-q|--quiet] [--json <summary.json>]\n"
            "     [--max-seconds N|off] [--bie-auto-seconds N|off]  (budget of the BIE stage: --bie auto defaults to 43200 s and, when it is spent,\n"
            "      keeps the populations and reports the BIE unavailable; --bie on has none; 0 or off removes it)\n"
            "  %s scf <mol.xyz> --basis <sto-3g|cc-pvdz|aug-cc-pvdz|6-31g**|epr-ii|epr-iii|dyall-v2z> --wfx <out.wfx> [--charge Q] [--mult M] [--state-target lowest|full-group] [--field Fx,Fy,Fz] [--cpus N]\n"
            "  %s compute <seed.wfx|mol.xyz> [--driver internal] [--cpus N] [--graph-only] [--aimh5|--h5|--wfx|--json <out>]\n"
            "  %s inspect [--stamp] <path.aimh5|path.wfx|path.json|mol.xyz>\n"
            "  %s graph <path.aimh5|path.h5> [--df ...] [--df-* ...] [--cpus N]\n"
            "  %s refine <path.aimh5|path.h5> [--basins 1,2] [--finer|--coarser|--scale S] [--density-cutoff <au>] [--pop-tol <tol>] [--df exact|polish|only|cartoon|off] [--cartoon] [--df-* ...] [--symmetry auto|report|off] [--c1] [--bie off|on|auto] [--bie-partition auto|punctured_maxwell_ray|punctured_maxwell_field|topological_component_sum] [--cpus N]\n"
            "  %s grid <path.aimh5|path.h5> --field <rho|laplacian|negative_laplacian|grad_norm|elf|dori|esp|no_1> [--spacing h] [--name g] [--cube out.cube] [--df ...] [--cartoon] [--df-* ...]\n"
            "  %s scene <path> --format <js|json|svg|u3d> --out <file> [--title <title>] [--df exact|polish|only|cartoon|off] [--cartoon] [--df-* ...]\n"
            "  %s convert <src> <dst> [--declare-determinant hf]\n"
            "  %s bundle <out.h5> <title> <mol_id> <in.wfx> <bie_0_1_2> <ints_0_1_2> [...]\n"
            "  %s verify [--audit] <path.aimh5[#mol]|path.wfx|container.json>\n"
            "  %s verify --qc-energy <NATIVE|nonrelativistic_coulomb|DC|DCG|DCB> <native_Ha> <tol_mol> <tol_reg> <tol_end> <path.aimh5[#mol]>\n"
            "  %s drivers | selectors | integrals\n"
            "  %s params [--domain <name>] [--json]\n"
            "  %s energy <path> | gasscf <path> [--basins 1,2] [--max-active N] [--host dirac|pyscf|openmolcas] | [--solve --charge Q --mult M --inactive N --gas n1:min1:max1,... --wfx out.wfx]\n"
            "  %s epr <path> [--gasscf] [--mult M] [--charge Q] [--inactive N] [--gas ...] [--isotopes m1,m2,...]\n"
            "  %s nmr-j <path> [--gasscf] [--inactive N] [--gas ...] [--isotopes m1,m2,...] [--field T] [--atoms 1,2,...] [--host-sigma s1,s2,...] [--host-j ...]\n"
            "  %s magnetic [--qc-current-moment <iso|zz> <native_field_au> <tol_mol> <tol_reg> <tol_end>] [--gasscf [--symmetric-ground] [--mult M] [--charge Q] [--inactive N] [--gas ...] [--max-iter N] [--grad-tol T] [--no-london] [--origin x,y,z] [--resolvent <auto|dense|matrix-free>] [--h5 out.aimh5]] <path>\n",
            AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME,
            AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME,
            AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME,
            AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME);
    /* the second call: one format string of the usage would pass 4095 characters, the limit of ISO C99 (-Woverlength-strings) */
    fprintf(fp,
            "  %s polarizability [--origin x,y,z] [--legacy <keith-response|all>] [--qc-polarizability <iso|zz> <native_au> <tol_mol> <tol_reg> <tol_end>] <path>\n"
            "  %s corpus [--list] [--class 1..5] [--entry <slug>] [--ch2] [--no-bie] [--zero-ode] [--no-electric] [--origin-shift] [--bie-curvature]\n"
            "  %s fci <mol.xyz|h|h2+|d2+|hd+|h2> [--basis epr-iii|epr-ii|cc-pvdz|dyall-v2z] [--neo-basis prot-sp-iso|nakai-3-sp] [--eto] [--neo] [--neo-matrix-free] [--rel] [--breit] [--series] [--precision] [--codata 2018|2014|2022] [--clamped|--cm] [--c AU] [--field Fx,Fy,Fz] [--bfield Bx,By,Bz] [--out FILE]\n"
            "  %s mcp | serve --port <PORT> [--once] [--file <path>]\n",
            AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME, AIM_CLI_NAME);
    fprintf(fp, "  %s run <input.molden> [--declare-determinant hf]\n"
                "     A Molden file (.molden, .molden.input, or a first line [Molden Format]) is read wherever a .wfx is; --molden and\n"
                "     --in-molden name it like --in-wfx. The file names no method, so its pair density is unavailable and basin\n"
                "     interaction energies are refused (reason molden_no_method_record). --declare-determinant hf (run, convert) states that\n"
                "     the state is one Hartree-Fock determinant, and is refused for fractional occupations. The import tests the orbitals for\n"
                "     orthonormality under the format's conventions and prints the one it used (MOLDEN IMPORT) or refuses by name.\n",
            AIM_CLI_NAME);
    fprintf(fp, "  %s mc <path.wfx|.aimh5|.json> [--electrons-only] [--cp] [--finer] [--max-basins N] [--cpus N]\n"
                "     [--bie [--bie-operator dc|dcg|dcb] [--bie-product] [--host-energy HA] [--bie-tol HA]]\n"
                "     Zero-flux basins of the multicomponent field of a state with quantum species, with the population of\n"
                "     every species in each basin: Gamma_MC^rel = sum_s (m_e/m_s) J_s^0 for four-component electrons,\n"
                "     Gamma_MC for scalar ones. For a lab_pinned state the selector registry has Gamma_MC GREEN and Gamma_MC^rel\n"
                "     YELLOW (mark M1 open); in any other frame both are RED and the result is a diagnostic.\n"
                "     --bie replaces the populations by the basin interaction energies of the field (partition punctured_maxwell_mc_field):\n"
                "     gradient-form kinetic energy of every species plus the field energy located in the basin, closed against\n"
                "     the analytic energy of the state; a state outside the definition is refused by name (exit status 2).\n",
            AIM_CLI_NAME);
    fprintf(fp, "  %s fci <h2+|d2+|hd+> --eto-jets [--rel|--c AU] [--clamped]\n"
                "     Clamped equilibrium, energy derivatives and axial polarizability curvature.\n"
                "     Finite Gaussian nuclear attraction by default. No vibrational averaging.\n",
            AIM_CLI_NAME);
    fprintf(fp, "  %s fci atom --Z Z --electrons N --basis NAME [--isotope A] [--nuclear-mass-me M] [--gas norb:min:max,...]\n"
                "     [--spectrum-state STATE_ID [--response-frequency AU]]\n"
                "     Field-free spin-free LS multiplets in full spherical shells; point nucleus, clamped by default.\n",
            AIM_CLI_NAME);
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
    char *tmp = NULL;
    int32_t rc = aim_cli_reserve_sibling(dst, ".copy", &tmp);
    if (rc != AIM_OK) {
        fclose(in);
        return rc;
    }
    FILE *out = fopen(tmp, "wb");
    if (!out) {
        fclose(in);
        (void)remove(tmp);
        free(tmp);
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
    if (fclose(in) != 0) err = 1;
    if (fclose(out) != 0) err = 1;
    if (err || aim_cli_replace_file(tmp, dst) != AIM_OK) {
        (void)remove(tmp);
        free(tmp);
        return AIM_ERR_IO;
    }
    free(tmp);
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

/* Basin interaction energies were requested with --iqa before 0.0.2. IQA now names only the literature
 * method behind --legacy oviedo-iqa, so the old spelling is refused rather than aliased: exit status 2, and a message
 * that says what to type. main() asks every subcommand, so that no command reads the old flag as something else. */
static int cli_reject_iqa_flag(const char *arg)
{
    if (!arg || strncmp(arg, "--", 2) != 0) return 0;
    const char *f = arg + 2;
    if (strncmp(f, "no-", 3) == 0) f += 3;
    if (strncmp(f, "iqa", 3) != 0 || (f[3] != '\0' && f[3] != '-' && f[3] != '=')) return 0;
    fprintf(stderr, "ERROR: %s was renamed in 0.0.2: use --bie (--bie off|on|auto, --no-bie, --bie-curvature), the basin "
                    "interaction energies; IQA now names only the literature method (--legacy oviedo-iqa)\n", arg);
    return 1;
}

static int parse_bie_arg(const char *s, int32_t *out)
{
    if (!s || !out) return 0;
    if (strcmp(s, "off") == 0 || strcmp(s, "0") == 0) { *out = AIM_H5_BIE_OFF; return 1; }
    if (strcmp(s, "on") == 0 || strcmp(s, "1") == 0) { *out = AIM_H5_BIE_ON; return 1; }
    if (strcmp(s, "auto") == 0 || strcmp(s, "2") == 0) { *out = AIM_H5_BIE_AUTO; return 1; }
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
    int32_t has_bie;
    int32_t bie_status_rc;
    aim_h5_bie_status_record bie_status;
    aim_import_record import;   /* the record of a foreign-format import that the container carries (present 0: none) */
    int32_t is_4c;
    int32_t periodic_count_reported;
    int     periodic;
    double  periodic_electrons;
    int32_t n_paths;
    int32_t n_path_points;
    int32_t has_approx_density;
    int32_t has_integrals;
    int32_t n_unconverged_basins;
    int32_t cp_flags;
    int     topology_consistent;
    int     invalid_population;
    int32_t n_kinetic;
    int     invalid_kinetic;
    int     invalid_bie_components;
    double  max_kinetic_residual;
    double  max_abs_basin_L;
    double  sum_N;
    double  sum_L;
    double  sum_G;
    double  sum_K;
    double  sum_E_BIE;
    double  sum_field_V_BIE;
    int32_t n_external_charges;         /* external point charges recorded with the basin energies */
    double  external_charge_self_energy; /* their omitted repulsion, signed hartree; NaN without the record */
    int     has_native;                 /* 4c native host operator record present */
    aim_h5_4c_native_record native;
    double  wall_sec;
    int32_t eval_mode;
    int32_t research_grade;
    double  density_cutoff;
    double  population_tolerance;
    double  scale_factor;
    int32_t density_cutoff_override;
    int32_t population_tolerance_override;
    int32_t has_gaussian_df;
    aim_gaussian_df_options df_options;
    int32_t n_aom;                      /* quantity groups of AOM-derived output in the file (AIM_AOM_STATUS) */
    aim_h5_aom_status_group aom[AIM_H5_AOM_STATUS_MAX];
    int32_t n_basins;                   /* rows of the basin table that are basins (K3): not nuclei held by another */
    int32_t n_multinuclear;             /* basins that contain more than one nucleus */
    aim_multinuclear_basin multinuclear[8];
    int32_t n_unassigned;               /* nuclei on a zero-flux surface: reported, not assigned */
    int32_t unassigned[8];
    int32_t n_empty_energy;             /* basins without population that carry energy: forbidden by K3 */
    char    bie_partition[48];          /* the partition of the energies of the rows (aim_h5_read_bie_partition), "" without any */
    int32_t bie_partition_inferred;     /* 1: inferred from the datasets of a file that does not record it */
    int32_t field_record_status;        /* the typed all-space field record reader result */
    int     field_claimed;              /* a field partition token is present, whether or not diagnostics are present */
    int     has_field;                  /* the named all-space field diagnostics record was read and validated */
    const char *field_path;             /* source path for dynamically sized adaptive region readback */
    aim_h5_4c_field_record field;
    int32_t n_field_atoms;              /* geometry labels for a validated two-region field record */
    aim_atom_result field_atoms[2];

    int     refused;                    /* the run found no isolated attractor and wrote no basin table (K3) */
    int32_t refusal_degenerate_points;
    char    refusal_code[64];
    char    refusal_reason[1024];
    int     has_route;                  /* a density-grid route (experimental in 0.0.2): /aim/route, or its absence in an old file */
    aim_h5_grid_route route;
} aim_cli_summary;

static const char *cli_eval_mode_str(int32_t eval_mode)
{
    if (eval_mode == AIM_DF_MODE_ONLY) return "df_only";
    if (eval_mode == AIM_DF_MODE_EXACT) return "exact";
    return "df_polish";
}

static int parse_df_mode_arg(const char *s, int32_t *mode_out)
{
    if (!s || !mode_out) return 0;
    if (strcmp(s, "exact") == 0 || strcmp(s, "off") == 0 || strcmp(s, "none") == 0) {
        *mode_out = AIM_DF_MODE_EXACT;
        return 1;
    }
    if (strcmp(s, "polish") == 0 || strcmp(s, "df_polish") == 0) {
        *mode_out = AIM_DF_MODE_POLISH;
        return 1;
    }
    if (strcmp(s, "only") == 0 || strcmp(s, "df_only") == 0 || strcmp(s, "cartoon") == 0) {
        *mode_out = AIM_DF_MODE_ONLY;
        return 1;
    }
    return 0;
}

static int cli_match_flag_val(
    int argc, char **argv, int *i_io, const char *flag, const char **val_out)
{
    const char *arg = argv[*i_io];
    size_t flen = strlen(flag);
    if (strcmp(arg, flag) == 0) {
        if (*i_io + 1 >= argc) {
            fprintf(stderr, "ERROR: %s requires a value\n", flag);
            return -1;
        }
        *val_out = argv[++(*i_io)];
        return 1;
    }
    if (strncmp(arg, flag, flen) == 0 && arg[flen] == '=') {
        *val_out = arg + flen + 1;
        return 1;
    }
    return 0;
}

static int cli_match_flag2_val(
    int argc, char **argv, int *i_io, const char *flag_a, const char *flag_b, const char **val_out)
{
    int rc = cli_match_flag_val(argc, argv, i_io, flag_a, val_out);
    if (rc != 0) return rc;
    return cli_match_flag_val(argc, argv, i_io, flag_b, val_out);
}

static int cli_parse_on_off_text(const char *s, int *out)
{
    if (!s || !out) return 0;
    if (strcmp(s, "on") == 0 || strcmp(s, "1") == 0 || strcmp(s, "true") == 0) { *out = 1; return 1; }
    if (strcmp(s, "off") == 0 || strcmp(s, "0") == 0 || strcmp(s, "false") == 0) { *out = 0; return 1; }
    return 0;
}

static void cli_ensure_df_opt_init(aim_gaussian_df_options *df_opt_io, int32_t *has_df_opt_io)
{
    if (has_df_opt_io && !*has_df_opt_io) {
        aim_gaussian_df_options_default(df_opt_io);
        *has_df_opt_io = 1;
    }
}

enum cli_param_domain_mask {
    CLI_DOM_EXEC    = 1u << 0,
    CLI_DOM_INTS    = 1u << 1,
    CLI_DOM_CP      = 1u << 2,
    CLI_DOM_MAD     = 1u << 3,
    CLI_DOM_DF      = 1u << 4,
    CLI_DOM_BASIN   = 1u << 5,
    CLI_DOM_IAS     = 1u << 6,
    CLI_DOM_DIAG    = 1u << 7,
    CLI_DOM_OBS     = 1u << 8,
    CLI_DOM_GRID    = 1u << 9,
    CLI_DOM_SCENE   = 1u << 10,
    CLI_DOM_CRYSTAL = 1u << 11,
    CLI_DOM_VERIFY  = 1u << 12,
    CLI_DOM_FCI     = 1u << 13,
    CLI_DOM_ETO     = 1u << 14,
    CLI_DOM_ION     = 1u << 15,
    CLI_DOM_SYM     = 1u << 16,
    CLI_DOM_QUAD    = 1u << 17,
    CLI_DOM_JET     = 1u << 18,
    CLI_DOM_ALL     = 0x7FFFFu
};

static uint32_t cli_domain_bit(const char *domain)
{
    static const struct {
        const char *name;
        uint32_t    bit;
    } map[19] = {
        {"exec", CLI_DOM_EXEC}, {"ints", CLI_DOM_INTS}, {"cp", CLI_DOM_CP}, {"mad", CLI_DOM_MAD},
        {"df", CLI_DOM_DF}, {"basin", CLI_DOM_BASIN}, {"ias", CLI_DOM_IAS}, {"diag", CLI_DOM_DIAG},
        {"obs", CLI_DOM_OBS}, {"grid", CLI_DOM_GRID}, {"scene", CLI_DOM_SCENE}, {"crystal", CLI_DOM_CRYSTAL},
        {"verify", CLI_DOM_VERIFY}, {"fci", CLI_DOM_FCI}, {"eto", CLI_DOM_ETO}, {"ion", CLI_DOM_ION},
        {"sym", CLI_DOM_SYM}, {"quad", CLI_DOM_QUAD}, {"jet", CLI_DOM_JET}
    };
    if (!domain) return 0u;
    for (size_t k = 0; k < sizeof(map) / sizeof(map[0]); ++k) {
        if (strcmp(domain, map[k].name) == 0) return map[k].bit;
    }
    return 0u;
}

typedef struct cli_param_kv {
    char  key[96];
    char *val;
} cli_param_kv;

typedef struct cli_param_bag {
    cli_param_kv *items;
    int32_t       n;
    int32_t       cap;
    aim_ctx      *vctx;
} cli_param_bag;

static void cli_param_bag_init(cli_param_bag *bag)
{
    if (!bag) return;
    memset(bag, 0, sizeof(*bag));
}

static void cli_param_bag_free(cli_param_bag *bag)
{
    if (!bag) return;
    for (int32_t k = 0; k < bag->n; ++k) free(bag->items[k].val);
    free(bag->items);
    if (bag->vctx) aim_ctx_destroy(bag->vctx);
    memset(bag, 0, sizeof(*bag));
}

static int cli_param_bag_push(cli_param_bag *bag, const char *key, const char *val)
{
    if (!bag || !key || !val) return 0;
    if (!bag->vctx) {
        bag->vctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
        if (!bag->vctx) return 0;
    }
    char err[640] = {0};
    if (aim_ctx_set_param_str(bag->vctx, key, val, err, (int32_t)sizeof(err)) != AIM_OK) {
        fprintf(stderr, "ERROR: %s\n", err);
        return 0;
    }
    if (bag->n >= bag->cap) {
        int32_t ncap = bag->cap ? bag->cap * 2 : 8;
        cli_param_kv *nv = (cli_param_kv *)realloc(bag->items, (size_t)ncap * sizeof(*nv));
        if (!nv) return 0;
        bag->items = nv;
        bag->cap = ncap;
    }
    snprintf(bag->items[bag->n].key, sizeof(bag->items[bag->n].key), "%s", key);
    bag->items[bag->n].val = cli_dup_str(val);
    if (!bag->items[bag->n].val) return 0;
    ++bag->n;
    return 1;
}

static int cli_is_bool_literal(const char *s)
{
    static const char *const toks[] = {"on", "off", "true", "false", "1", "0", "yes", "no"};
    if (!s || !*s) return 0;
    for (size_t k = 0; k < sizeof(toks) / sizeof(toks[0]); ++k) {
        const char *a = s, *b = toks[k];
        while (*a && *b && tolower((unsigned char)*a) == tolower((unsigned char)*b)) {
            ++a;
            ++b;
        }
        if (*a == '\0' && *b == '\0') return 1;
    }
    return 0;
}

static int cli_param_bag_try_parse(
    cli_param_bag *bag, uint32_t allowed_domains, int argc, char **argv, int *i_io)
{
    if (!bag || !i_io || *i_io >= argc) return 0;
    const char *arg = argv[*i_io];

    if (strcmp(arg, "--set") == 0 || strncmp(arg, "--set=", 6) == 0) {
        const char *kv = NULL;
        if (arg[5] == '=') {
            kv = arg + 6;
        } else {
            if (*i_io + 1 >= argc) {
                fprintf(stderr, "ERROR: --set requires <key>=<value>\n");
                return -1;
            }
            kv = argv[++(*i_io)];
        }
        const char *eq = strchr(kv, '=');
        if (!eq || eq == kv || (size_t)(eq - kv) >= 96u) {
            fprintf(stderr, "ERROR: --set requires <key>=<value>\n");
            return -1;
        }
        char key[96];
        size_t klen = (size_t)(eq - kv);
        memcpy(key, kv, klen);
        key[klen] = '\0';
        int32_t idx = aim_param_find(key);
        if (idx < 0) {
            fprintf(stderr, "ERROR: unknown parameter '%s'\n", key);
            return -1;
        }
        aim_param_spec sp;
        (void)aim_param_get_spec(idx, &sp);
        if (!cli_param_bag_push(bag, sp.key, eq + 1)) return -1;
        return 1;
    }

    if (strncmp(arg, "--", 2) != 0 || arg[2] == '\0') return 0;
    const char *eq = strchr(arg, '=');
    size_t flen = eq ? (size_t)(eq - arg) : strlen(arg);
    if (flen >= 96u) return 0;
    char flag[96];
    memcpy(flag, arg, flen);
    flag[flen] = '\0';

    int32_t idx = aim_param_find(flag);
    if (idx < 0) return 0;
    aim_param_spec sp;
    if (aim_param_get_spec(idx, &sp) != AIM_OK) return 0;
    if (strcmp(sp.cli_flag, flag) != 0) return 0;
    if ((allowed_domains & cli_domain_bit(sp.domain)) == 0u) return 0;

    const char *val = NULL;
    if (eq) {
        val = eq + 1;
    } else if (sp.type == AIM_PARAM_BOOL) {
        const char *nxt = (*i_io + 1 < argc) ? argv[*i_io + 1] : NULL;
        if (nxt && cli_is_bool_literal(nxt)) {
            val = argv[++(*i_io)];
        } else {
            val = "on";
        }
    } else {
        if (*i_io + 1 >= argc) {
            fprintf(stderr, "ERROR: %s requires a value\n", flag);
            return -1;
        }
        val = argv[++(*i_io)];
    }
    if (!cli_param_bag_push(bag, sp.key, val)) return -1;
    return 1;
}

/* --c1 is the alias of --symmetry off: given together with another mode the two contradict each other. */
static int cli_symmetry_flags_conflict(const aim_ctx *ctx)
{
    const int32_t i_mode = aim_param_find("sym.mode"), i_c1 = aim_param_find("basin.c1_symmetry");
    if (!ctx || i_mode < 0 || i_c1 < 0 || !aim_ctx_param_is_set(ctx, i_mode) || !aim_ctx_param_is_set(ctx, i_c1)) return 0;
    int64_t c1 = 0;
    char mode[16] = {0};
    if (aim_ctx_get_param_i64(ctx, "basin.c1_symmetry", &c1) != AIM_OK || !c1) return 0;
    if (aim_ctx_get_param_str(ctx, "sym.mode", mode, (int32_t)sizeof(mode)) != AIM_OK || strcmp(mode, "off") == 0) return 0;
    fprintf(stderr, "ERROR: --c1 is the alias of --symmetry off and contradicts --symmetry %s\n", mode);
    return 1;
}

/* One line per run: what the symmetry certificate decided and why, read back from /aim/symmetry of the file that the
 * run wrote (the same text the file carries). The library does not print; the command does. */
static void cli_print_symmetry_summary(const char *h5_path)
{
    aim_h5_symmetry_report sr;
    if (h5_path && aim_h5_read_symmetry(h5_path, &sr) == AIM_OK && sr.summary[0] != '\0') {
        fprintf(stderr, "symmetry: %s\n", sr.summary);
        /* the group is smaller than the nuclear frame's because the density misses the tolerance by a little: say so */
        if (sr.notice[0] != '\0') fprintf(stderr, "NOTICE [SYMMETRY]: %s\n", sr.notice);
    } else {
        fprintf(stderr, "symmetry: not recorded in %s\n", h5_path ? h5_path : "(no file)");
    }
    fflush(stderr);
}

/* A density-grid route (periodic cell, isolated box) remains experimental (B18, B19): one line per run, from the record
 * that the run wrote in /aim/route. It comes before the summary is collected, which a run without basins cannot give. */
static void cli_print_route_notice(const char *h5_path)
{
    aim_h5_grid_route gr;
    if (h5_path && aim_h5_read_grid_route(h5_path, &gr) == AIM_OK) {
        fprintf(stderr, "NOTICE [EXPERIMENTAL ROUTE]: %s\n", gr.summary);
        fflush(stderr);
    }
}

static aim_ctx *cli_ctx_create_with_bag(
    int32_t default_threads, int explicit_threads, const cli_param_bag *bag)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, default_threads);
    if (!ctx) return NULL;
    if (!cli_load_config_params(ctx)) {
        aim_ctx_destroy(ctx);
        return NULL;
    }
    if (bag) {
        for (int32_t k = 0; k < bag->n; ++k) {
            char err[640] = {0};
            if (aim_ctx_set_param_str(ctx, bag->items[k].key, bag->items[k].val, err, (int32_t)sizeof(err)) != AIM_OK) {
                fprintf(stderr, "ERROR: %s\n", err);
                aim_ctx_destroy(ctx);
                return NULL;
            }
        }
    }
    if (explicit_threads && default_threads > 0) {
        (void)aim_ctx_set_param_i64(ctx, "exec.threads", (int64_t)default_threads);
    }
    return ctx;
}

static int cli_ctx_has_explicit_df_refit(const aim_ctx *ctx)
{
    static const char *const keys[9] = {
        "df.max_l", "df.aux_lindep", "df.metric_lindep", "df.sobolev_tau",
        "df.xc_eig_tol", "df.tier2", "df.tier2_occ_tol", "df.validate_samples",
        "df.max_candidates"
    };
    if (!ctx) return 0;
    for (int k = 0; k < 9; ++k) {
        int32_t idx = aim_param_find(keys[k]);
        if (idx >= 0 && aim_ctx_param_is_set(ctx, idx)) return 1;
    }
    return 0;
}

static int cli_parse_df_arg(
    int argc, char **argv, int *i_io, int32_t *df_mode_io,
    aim_gaussian_df_options *df_opt_io, int32_t *has_df_opt_io, cli_param_bag *bag_opt)
{
    const char *arg = argv[*i_io];
    const char *val = NULL;
    int m = 0;

    if (df_mode_io) {
        m = cli_match_flag_val(argc, argv, i_io, "--df", &val);
        if (m < 0) return -1;
        if (m > 0) {
            if (!parse_df_mode_arg(val, df_mode_io)) {
                fprintf(stderr, "ERROR: invalid --df mode (expected exact|polish|only|cartoon|off)\n");
                return -1;
            }
            if (bag_opt) {
                const char *canon = (*df_mode_io == AIM_DF_MODE_EXACT) ? "exact"
                                  : (*df_mode_io == AIM_DF_MODE_ONLY) ? "only" : "polish";
                if (!cli_param_bag_push(bag_opt, "df.mode", canon)) return -1;
            }
            return 1;
        }
        if (strcmp(arg, "--cartoon") == 0) {
            *df_mode_io = AIM_DF_MODE_ONLY;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.mode", "only")) return -1;
            return 1;
        }
    }

    if (df_opt_io && has_df_opt_io) {
        m = cli_match_flag_val(argc, argv, i_io, "--df-max-l", &val);
        if (m < 0) return -1;
        if (m > 0) {
            int32_t lval = 0;
            if (!cli_parse_int_range(val, 0, AIM_MAX_ANGULAR_MOMENTUM, &lval)) {
                fprintf(stderr, "ERROR: --df-max-l requires an integer in 0..%d\n",
                        AIM_MAX_ANGULAR_MOMENTUM);
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->max_l_aux = lval;
            df_opt_io->max_l_aux_explicit = 1;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.max_l", val)) return -1;
            return 1;
        }

        m = cli_match_flag_val(argc, argv, i_io, "--df-aux-lindep", &val);
        if (m < 0) return -1;
        if (m > 0) {
            double tol = 0.0;
            if (!cli_parse_bounded_real_open01(val, &tol)) {
                fprintf(stderr, "ERROR: --df-aux-lindep requires a real number in (0, 1)\n");
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->aux_lindep = tol;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.aux_lindep", val)) return -1;
            return 1;
        }

        m = cli_match_flag_val(argc, argv, i_io, "--df-metric-lindep", &val);
        if (m < 0) return -1;
        if (m > 0) {
            double tol = 0.0;
            if (!cli_parse_bounded_real_open01(val, &tol)) {
                fprintf(stderr, "ERROR: --df-metric-lindep requires a real number in (0, 1)\n");
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->metric_lindep = tol;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.metric_lindep", val)) return -1;
            return 1;
        }

        m = cli_match_flag2_val(argc, argv, i_io, "--df-tau", "--df-sobolev-tau", &val);
        if (m < 0) return -1;
        if (m > 0) {
            double tau = 0.0;
            if (!cli_parse_positive_real(val, &tau)) {
                fprintf(stderr, "ERROR: --df-tau requires a positive number\n");
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->sobolev_tau_bohr2 = tau;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.sobolev_tau", val)) return -1;
            return 1;
        }

        m = cli_match_flag2_val(argc, argv, i_io, "--df-xc-tol", "--df-xc-eig-tol", &val);
        if (m < 0) return -1;
        if (m > 0) {
            double tol = 0.0;
            if (!cli_parse_bounded_real_open01(val, &tol)) {
                fprintf(stderr, "ERROR: --df-xc-tol requires a real number in (0, 1)\n");
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->xc_eig_tol = tol;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.xc_eig_tol", val)) return -1;
            return 1;
        }

        m = cli_match_flag_val(argc, argv, i_io, "--df-tier2", &val);
        if (m < 0) return -1;
        if (m > 0) {
            int on_val = 0;
            if (!cli_parse_on_off_text(val, &on_val)) {
                fprintf(stderr, "ERROR: --df-tier2 requires on|off|1|0\n");
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->disable_tier2 = on_val ? 0 : 1;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.tier2", on_val ? "on" : "off")) return -1;
            return 1;
        }

        if (strcmp(arg, "--df-no-tier2") == 0) {
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->disable_tier2 = 1;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.tier2", "off")) return -1;
            return 1;
        }

        m = cli_match_flag2_val(argc, argv, i_io, "--df-tier2-tol", "--df-tier2-occ-tol", &val);
        if (m < 0) return -1;
        if (m > 0) {
            double tol = 0.0;
            if (!cli_parse_bounded_real_open01(val, &tol)) {
                fprintf(stderr, "ERROR: --df-tier2-tol requires a real number in (0, 1)\n");
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->tier2_occ_tol = tol;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.tier2_occ_tol", val)) return -1;
            return 1;
        }

        m = cli_match_flag_val(argc, argv, i_io, "--df-validate-samples", &val);
        if (m < 0) return -1;
        if (m > 0) {
            int32_t nsamp = 0;
            if (!cli_parse_int_range(val, 1, INT32_MAX, &nsamp)) {
                fprintf(stderr, "ERROR: --df-validate-samples requires a positive integer\n");
                return -1;
            }
            cli_ensure_df_opt_init(df_opt_io, has_df_opt_io);
            df_opt_io->validate_samples = nsamp;
            if (bag_opt && !cli_param_bag_push(bag_opt, "df.validate_samples", val)) return -1;
            return 1;
        }
    }

    return 0;
}

static int cli_parse_project_opt_arg(
    int argc, char **argv, int *i_io, aim_h5_project_options *opt,
    int32_t *df_mode_io, aim_gaussian_df_options *df_opt_io, int32_t *has_df_opt_io,
    cli_param_bag *bag_opt, uint32_t allowed_domains)
{
    const char *arg = argv[*i_io];
    const char *val = NULL;
    int m = 0;

    m = cli_match_flag_val(argc, argv, i_io, "--density-cutoff", &val);
    if (m < 0) return -1;
    if (m > 0) {
        if (!cli_parse_positive_real(val, &opt->density_cutoff)) {
            fprintf(stderr, "ERROR: --density-cutoff requires a positive number\n");
            return -1;
        }
        if (bag_opt && !cli_param_bag_push(bag_opt, "basin.density_cutoff", val)) return -1;
        return 1;
    }

    m = cli_match_flag2_val(argc, argv, i_io, "--pop-tol", "--population-tolerance", &val);
    if (m < 0) return -1;
    if (m > 0) {
        if (!cli_parse_positive_real(val, &opt->population_tolerance)) {
            fprintf(stderr, "ERROR: --pop-tol requires a positive number\n");
            return -1;
        }
        if (bag_opt && !cli_param_bag_push(bag_opt, "basin.population_tolerance", val)) return -1;
        return 1;
    }

    m = cli_match_flag_val(argc, argv, i_io, "--scale", &val);
    if (m < 0) return -1;
    if (m > 0) {
        if (!cli_parse_positive_real(val, &opt->scale_factor)) {
            fprintf(stderr, "ERROR: --scale requires a positive number\n");
            return -1;
        }
        if (bag_opt && !cli_param_bag_push(bag_opt, "basin.scale_factor", val)) return -1;
        return 1;
    }

    if (strcmp(arg, "--finer") == 0) {
        opt->scale_factor = 1.5;
        if (bag_opt && !cli_param_bag_push(bag_opt, "basin.scale_factor", "1.5")) return -1;
        return 1;
    }
    if (strcmp(arg, "--coarser") == 0) {
        opt->scale_factor = 0.6;
        if (bag_opt && !cli_param_bag_push(bag_opt, "basin.scale_factor", "0.6")) return -1;
        return 1;
    }
    int drc = cli_parse_df_arg(argc, argv, i_io, df_mode_io, df_opt_io, has_df_opt_io, bag_opt);
    if (drc != 0) return drc;
    return cli_param_bag_try_parse(bag_opt, allowed_domains, argc, argv, i_io);
}

static int collect_summary(const char *spec, int32_t run_rc, aim_cli_summary *sum)
{
    memset(sum, 0, sizeof(*sum));
    sum->field_path = spec;
    sum->run_rc = run_rc;
    sum->sum_E_BIE = NAN;
    sum->external_charge_self_energy = NAN;
    sum->wall_sec = NAN;
    sum->eval_mode = AIM_DF_MODE_EXACT;
    sum->research_grade = 1;
    sum->density_cutoff = NAN;
    sum->population_tolerance = NAN;
    sum->scale_factor = 1.0;

    if (!aim_is_h5_file(spec)) return AIM_ERR_IO;
    if (aim_h5_get_file_libver(spec, &sum->lv_lo, &sum->lv_hi) != AIM_OK ||
        sum->lv_lo != AIM_H5_LIBVER_V110 || sum->lv_hi != AIM_H5_LIBVER_V110) {
        return AIM_ERR_PARSE;
    }
    sum->bie_status_rc = aim_h5_read_bie_status(spec, &sum->bie_status);
    if (sum->bie_status_rc != AIM_OK && sum->bie_status_rc != AIM_ERR_UNSUPPORTED) return AIM_ERR_PARSE;
    if (aim_h5_read_import_record(spec, &sum->import) != AIM_OK) memset(&sum->import, 0, sizeof(sum->import));

    int32_t ncps_q = 0, nat_q = 0, has_bie_q = 0, np_q = 0, npts_q = 0;
    if (aim_h5_read_topology(spec, &ncps_q, 0, NULL, NULL) != AIM_OK) return AIM_ERR_PARSE;
    if (aim_h5_read_basins(spec, &nat_q, &has_bie_q, 0, NULL, NULL) != AIM_OK) return AIM_ERR_PARSE;
    if (ncps_q < 0 || nat_q <= 0) return AIM_ERR_PARSE;
    if (has_bie_q) {
        (void)aim_h5_read_bie_partition(spec, sum->bie_partition, sizeof(sum->bie_partition),
                                        &sum->bie_partition_inferred);
    }
    sum->field_record_status = aim_h5_read_4c_field_record(spec, &sum->field);
    sum->has_field = sum->field_record_status == AIM_OK;
    sum->field_claimed = sum->has_field || sum->field_record_status == AIM_ERR_PARSE ||
        strcmp(sum->bie_partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0;

    aim_cp *cps = (ncps_q > 0) ? (aim_cp *)calloc((size_t)ncps_q, sizeof(aim_cp)) : NULL;
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat_q, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat_q, sizeof(aim_basin_error));
    if ((ncps_q > 0 && !cps) || !atoms || !errs) {
        free(cps); free(atoms); free(errs);
        return AIM_ERR_NOMEM;
    }

    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t ncps_read = ncps_q;
    int32_t rc = aim_h5_read_topology(spec, &ncps_read, ncps_q, cps, &rep);
    if (rc == AIM_OK && ncps_read != ncps_q) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) {
        sum->ncps = ncps_read;
        memcpy(sum->counts_nbrc, rep.counts_nbrc, sizeof(sum->counts_nbrc));
        sum->euler = rep.euler;
        sum->cp_flags = rep.status_flags;
        int32_t observed[4] = {0, 0, 0, 0};
        for (int32_t i = 0; i < sum->ncps; ++i) {
            int32_t sig = cps[i].signature;
            if (cps[i].rank == 3 && (sig == -3 || sig == -1 || sig == 1 || sig == 3))
                ++observed[(sig + 3) / 2];
        }
        sum->topology_consistent = (int64_t)observed[0] + observed[1] + observed[2] + observed[3] == sum->ncps &&
            (int64_t)observed[0] - observed[1] + observed[2] - observed[3] == sum->euler &&
            memcmp(observed, rep.counts_nbrc, sizeof(observed)) == 0;
        rc = aim_h5_read_basins(spec, &sum->nat, &sum->has_bie, nat_q, atoms, errs);
        if (rc == AIM_OK && sum->has_field && sum->field.n_regions == 2 && sum->nat == 2) {
            memcpy(sum->field_atoms, atoms, sizeof(sum->field_atoms));
            sum->n_field_atoms = 2;
        }
    }
    if (rc == AIM_OK) {
        double sum_n = 0.0, sum_l = 0.0, sum_g = 0.0, sum_k = 0.0, sum_ei = 0.0, sum_field_v = 0.0;
        int32_t n_e_finite = 0, n_unc = 0;
        for (int32_t i = 0; i < sum->nat; ++i) {
            sum_n += atoms[i].N;
            sum_l += atoms[i].L;
            sum_g += atoms[i].G;
            sum_k += atoms[i].K;
            if (!isfinite(atoms[i].N) || atoms[i].N < 0.0) sum->invalid_population = 1;
            double k = atoms[i].K, g = atoms[i].G, l = atoms[i].L;
            if (isfinite(k) && isfinite(g) && isfinite(l)) {
                double residual = fabs((k - g) - l);
                double scale = fmax(fabs(k), fmax(fabs(g), fabs(l)));
                ++sum->n_kinetic;
                sum->max_kinetic_residual = fmax(sum->max_kinetic_residual, residual);
                sum->max_abs_basin_L = fmax(sum->max_abs_basin_L, fabs(l));
                if (!isfinite(residual) || residual > 1e-10 + 64.0 * DBL_EPSILON * scale)
                    sum->invalid_kinetic = 1;
            } else if (!(isnan(k) && isnan(g) && isnan(l))) sum->invalid_kinetic = 1;
            if (sum->has_bie && sum->field_claimed) {
                /* The typed field route stores signed Dirac T and its field channels separately. Generic G+V=E
                 * rows are not defined for it, but finite row V/E values remain a required storage invariant. */
                if (!(isnan(k) && isnan(g) && isnan(l))) sum->invalid_kinetic = 1;
                if (!isfinite(atoms[i].V_BIE) || !isfinite(atoms[i].E_BIE)) {
                    sum->invalid_bie_components = 1;
                } else {
                    sum_field_v += atoms[i].V_BIE;
                    sum_ei += atoms[i].E_BIE;
                    ++n_e_finite;
                }
            } else if (sum->has_bie && isfinite(atoms[i].E_BIE)) {
                sum_ei += atoms[i].E_BIE;
                ++n_e_finite;
                double v = atoms[i].V_BIE, e = atoms[i].E_BIE;
                double de = (atoms[i].G + v) - e;
                double scale = fmax(fabs(v), fmax(fabs(atoms[i].G), fabs(e)));
                if (!isfinite(de) || fabs(de) > 1e-10 + 64.0 * DBL_EPSILON * scale)
                    sum->invalid_bie_components = 1;
            }
            if (errs[i].n_unconverged_panels != 0) ++n_unc;
        }
        sum->sum_N = sum_n;
        sum->sum_L = sum_l;
        sum->sum_G = sum_g;
        sum->sum_K = sum_k;
        sum->sum_E_BIE = (sum->has_bie && n_e_finite == sum->nat) ? sum_ei : NAN;
        sum->sum_field_V_BIE = (sum->field_claimed && n_e_finite == sum->nat) ? sum_field_v : NAN;
        sum->n_unconverged_basins = n_unc;
        for (int32_t i = 0; i < sum->nat; ++i) {
            if (atoms[i].host_basin == 0) ++sum->n_basins;
            else if (atoms[i].host_basin < 0) {
                if (sum->n_unassigned < 8) sum->unassigned[sum->n_unassigned] = atoms[i].atom_index;
                ++sum->n_unassigned;
            }
            /* A basin that holds no electron holds no energy (K3): a nucleus without an attractor of its own
             * belongs to the basin that contains it. A nucleus on a zero-flux surface (host_basin < 0) keeps its
             * own nuclear terms, reported as such, and is not counted. Without any electron there is no basin to
             * speak of: the bare nuclei keep the nuclear repulsion, which is all the energy there is. */
            if (atoms[i].host_basin == 0 && sum->has_bie && sum_n > 1e-6 && fabs(atoms[i].N) <= 1e-6 &&
                isfinite(atoms[i].E_BIE) && fabs(atoms[i].E_BIE) > 1e-6) ++sum->n_empty_energy;
        }
        int32_t n_multi = 0;
        if (aim_h5_read_multinuclear_basins(spec, 8, sum->multinuclear, &n_multi) == AIM_OK) sum->n_multinuclear = n_multi;
    }
    sum->has_native = sum->has_bie && aim_h5_read_4c_native(spec, &sum->native) == AIM_OK;
    if (sum->has_bie &&
        aim_h5_read_external_charge_self_energy(spec, &sum->external_charge_self_energy,
                                                &sum->n_external_charges) != AIM_OK) {
        sum->external_charge_self_energy = NAN;
        sum->n_external_charges = 0;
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
    aim_gaussian_df *gdf = aim_h5_load_gaussian_df(spec, NULL);
    if (gdf) {
        sum->has_approx_density = 1;
        if (aim_gaussian_df_get_options(gdf, &sum->df_options) == AIM_OK) {
            sum->has_gaussian_df = 1;
        }
        aim_gaussian_df_destroy(gdf);
    }
    if (aim_h5_read_aom_status(spec, AIM_H5_AOM_STATUS_MAX, sum->aom, &sum->n_aom) != AIM_OK || sum->n_aom < 0) sum->n_aom = 0;
    if (sum->n_aom > AIM_H5_AOM_STATUS_MAX) sum->n_aom = AIM_H5_AOM_STATUS_MAX;
    (void)aim_h5_read_eval_mode(spec, &sum->eval_mode, &sum->research_grade);
    (void)aim_h5_read_project_tolerances(
        spec, &sum->density_cutoff, &sum->population_tolerance, &sum->scale_factor,
        &sum->density_cutoff_override, &sum->population_tolerance_override);

    double ecore = NAN;
    if (aim_h5_read_core_energy(spec, &ecore) == AIM_OK) sum->has_integrals = 1;

    int32_t nr = 0, nc = 0;
    int32_t spin_rc = aim_h5_read_spinor_basin_flag(spec, &sum->is_4c);
    if (spin_rc == AIM_ERR_UNSUPPORTED) {
        sum->is_4c = aim_h5_read_bie_matrix(spec, "4c_delta_ab", &nr, &nc, 0, NULL) == AIM_OK;
        if (!sum->is_4c && aim_h5_periodic_grid_info(spec, NULL, NULL) == AIM_OK) {
            sum->periodic = 1;
            if (aim_h5_read_periodic_electron_count(spec, &sum->periodic_electrons,
                                                    &sum->periodic_count_reported) != AIM_OK) {
                sum->periodic_electrons = NAN;
                sum->periodic_count_reported = 0;
            }
            /* Older density-grid reports stored zeros for unavailable operators. */
            sum->sum_L = sum->sum_G = sum->sum_K = NAN;
        }
    } else if (spin_rc != AIM_OK) {
        return spin_rc;
    }
    if (aim_h5_read_grid_route(spec, &sum->route) == AIM_OK) {
        sum->has_route = 1;
    } else if (sum->periodic) {
        /* a result of a run before the record existed: the route is experimental all the same */
        memset(&sum->route, 0, sizeof(sum->route));
        sum->has_route = 1;
        sum->route.nuclear_atom = -1;
        sum->route.nuclear_relative_max = sum->route.nuclear_absolute_max = sum->route.grid_minus_count = NAN;
        sum->route.b18 = sum->route.b19 = 1;
        (void)snprintf(sum->route.route, sizeof(sum->route.route), "periodic_scalar");
        (void)snprintf(sum->route.status, sizeof(sum->route.status), "experimental");
        (void)snprintf(sum->route.release, sizeof(sum->route.release), "unknown");
        (void)snprintf(sum->route.blockers, sizeof(sum->route.blockers), "B18,B19");
        (void)snprintf(sum->route.summary, sizeof(sum->route.summary),
                       "EXPERIMENTAL route periodic_scalar (release unknown, blockers B18,B19): populations and densities from "
                       "this route are not qualified. This file has no /aim/route record, so its originating release is unknown. "
                       "B18: the periodic run cannot return AIM_OK. "
                       "B19: nuclear-region density from the "
                       "grid spline is unreliable; the mismatch of the evaluator with the stored samples at the nuclei was "
                       "not evaluated.");
    }
    return AIM_OK;
}

/* The summary of a refused run: the graph that was written and the named reason, no basin table. */
static int collect_refusal_summary(const char *spec, int32_t run_rc, aim_cli_summary *sum)
{
    memset(sum, 0, sizeof(*sum));
    sum->bie_status_rc = aim_h5_read_bie_status(spec, &sum->bie_status);
    sum->run_rc = run_rc;
    sum->sum_N = sum->sum_L = sum->sum_G = sum->sum_K = sum->sum_E_BIE = NAN;
    sum->wall_sec = NAN;
    sum->eval_mode = AIM_DF_MODE_EXACT;
    sum->research_grade = 1;
    sum->density_cutoff = NAN;
    sum->population_tolerance = NAN;
    sum->scale_factor = 1.0;
    if (!aim_is_h5_file(spec)) return AIM_ERR_IO;
    if (aim_h5_get_file_libver(spec, &sum->lv_lo, &sum->lv_hi) != AIM_OK) return AIM_ERR_PARSE;
    int32_t rc = aim_h5_read_project_refusal(spec, sum->refusal_code, sizeof(sum->refusal_code),
                                             sum->refusal_reason, sizeof(sum->refusal_reason),
                                             &sum->refusal_degenerate_points);
    if (rc != AIM_OK) return rc;
    sum->refused = 1;
    int32_t ncps_q = 0;
    if (aim_h5_read_topology(spec, &ncps_q, 0, NULL, NULL) == AIM_OK && ncps_q >= 0) {
        aim_cp_search_report rep;
        memset(&rep, 0, sizeof(rep));
        aim_cp *cps = (ncps_q > 0) ? (aim_cp *)calloc((size_t)ncps_q, sizeof(aim_cp)) : NULL;
        if (ncps_q == 0 || cps) {
            int32_t ncps_read = ncps_q;
            if (aim_h5_read_topology(spec, &ncps_read, ncps_q, cps, &rep) == AIM_OK && ncps_read == ncps_q) {
                sum->ncps = ncps_read;
                memcpy(sum->counts_nbrc, rep.counts_nbrc, sizeof(sum->counts_nbrc));
                sum->euler = rep.euler;
                sum->cp_flags = rep.status_flags;
            }
        }
        free(cps);
    }
    int32_t np_q = 0, npts_q = 0;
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
    (void)aim_h5_read_eval_mode(spec, &sum->eval_mode, &sum->research_grade);
    (void)aim_h5_read_project_tolerances(
        spec, &sum->density_cutoff, &sum->population_tolerance, &sum->scale_factor,
        &sum->density_cutoff_override, &sum->population_tolerance_override);
    return AIM_OK;
}

static void print_mol_line(const char *label, const aim_cli_summary *s)
{
    if (s->field_claimed) {
        printf("  MOL %-20s | CPs=%3d (%d,%d,%d,%d chi=%d) | atoms=%2d | sum_N=%12.6f | sum_L=unavailable | has_bie=%d is_4c=%d E_BIE=%.6f | paths=%2d (%4d pts) | approx=%d ints=%d\n",
               label, (int)s->ncps,
               (int)s->counts_nbrc[0], (int)s->counts_nbrc[1],
               (int)s->counts_nbrc[2], (int)s->counts_nbrc[3],
               (int)s->euler, (int)s->nat, s->sum_N,
               (int)s->has_bie, (int)s->is_4c, s->sum_E_BIE,
               (int)s->n_paths, (int)s->n_path_points,
               (int)s->has_approx_density, (int)s->has_integrals);
    } else {
        printf("  MOL %-20s | CPs=%3d (%d,%d,%d,%d chi=%d) | atoms=%2d | sum_N=%12.6f | sum_L=%11.3e | has_bie=%d is_4c=%d E_BIE=%.6f | paths=%2d (%4d pts) | approx=%d ints=%d\n",
               label, (int)s->ncps,
               (int)s->counts_nbrc[0], (int)s->counts_nbrc[1],
               (int)s->counts_nbrc[2], (int)s->counts_nbrc[3],
               (int)s->euler, (int)s->nat, s->sum_N, s->sum_L,
               (int)s->has_bie, (int)s->is_4c,
               isfinite(s->sum_E_BIE) ? s->sum_E_BIE : NAN,
               (int)s->n_paths, (int)s->n_path_points,
               (int)s->has_approx_density, (int)s->has_integrals);
    }
    if (s->bie_status_rc == AIM_OK) {
        printf("  BIE_STATUS %-17s | status=%s", label, s->bie_status.status);
        if (s->bie_status.reason[0]) printf(" reason=%s", s->bie_status.reason);
        if (s->bie_status.inferred) printf(" inferred=1");
        if (s->import.present && s->import.declared_determinant) printf(" pair_density=user_declared_single_determinant");
        putchar('\n');
    }
    if (s->n_aom > 0) { /* the AOM-derived outputs of the file are approximations with no error estimate in 0.0.2 */
        printf("  AOM %-20s | %s | groups=", label, s->aom[0].status);
        for (int32_t g = 0; g < s->n_aom; ++g) printf("%s%s", g ? "," : "", s->aom[g].name);
        for (int32_t g = 1; g < s->n_aom; ++g) {
            if (strcmp(s->aom[g].status, s->aom[0].status) != 0) printf(" | %s: %s", s->aom[g].name, s->aom[g].status);
        }
        putchar('\n');
    }
    /* the partition of the energy that the rows of the table are: the rows of two partitions do not compare */
    if (s->field_claimed && !s->has_field) {
        printf("  FIELD %-19s | partition=%s | field_diagnostics=unavailable (partition token does not qualify the field route)\n",
               label, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD);
    } else if (s->has_field) {
        const aim_h5_4c_field_record *f = &s->field;
        printf("  FIELD %-19s | partition=%s operator=%s closure=%s kinetic=%s selector=%s representation=%s actual_selector_M1=%s K2=%s J0_selector_M1_status=%s state=%d kind=%s root=%d symmetry=%d trace=%.12g\n",
               label, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD, f->operator_name, f->closure_verified ? "verified" : "failed", f->kinetic,
               f->selector_effective_id, f->selector_representation_id,
               f->selector_registry_marks[0] == AIM_MARK_OPEN ? "open" :
                   f->selector_registry_marks[0] == AIM_MARK_YES ? "yes" : "other",
               f->regional_K2_status, f->J0_selector_M1_status,
               (int)f->selected_wfx_state, f->density_kind, (int)f->source_root,
               (int)f->source_symmetry, f->rdm_trace);
        printf("  FIELD %-19s | N=%.12g(%.3e) T_signed=%.12g(%.3e) Vne_endpoint=%.12g(%.3e) Vne_field=%.12g(%.3e)\n",
               label, f->value[AIM_H5_4C_FIELD_N], f->error[AIM_H5_4C_FIELD_N],
               f->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED], f->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED],
               f->value[AIM_H5_4C_FIELD_VNE_ENDPOINT], f->error[AIM_H5_4C_FIELD_VNE_ENDPOINT],
               f->value[AIM_H5_4C_FIELD_VNE_FIELD], f->error[AIM_H5_4C_FIELD_VNE_FIELD]);
        printf("  FIELD %-19s | C_endpoint=%.12g(%.3e) C_volume=%.12g(%.3e) G_endpoint=%.12g(%.3e) G_volume=%.12g(%.3e)\n",
               label, f->value[AIM_H5_4C_FIELD_C_ENDPOINT], f->error[AIM_H5_4C_FIELD_C_ENDPOINT],
               f->value[AIM_H5_4C_FIELD_C_VOLUME], f->error[AIM_H5_4C_FIELD_C_VOLUME],
               f->value[AIM_H5_4C_FIELD_G_ENDPOINT], f->error[AIM_H5_4C_FIELD_G_ENDPOINT],
               f->value[AIM_H5_4C_FIELD_G_VOLUME], f->error[AIM_H5_4C_FIELD_G_VOLUME]);
        printf("  FIELD %-19s | R_endpoint=%.12g(%.3e) R_volume=%.12g(%.3e) B_endpoint=%.12g(%.3e) B_volume=%.12g(%.3e)\n",
               label, f->value[AIM_H5_4C_FIELD_R_ENDPOINT], f->error[AIM_H5_4C_FIELD_R_ENDPOINT],
               f->value[AIM_H5_4C_FIELD_R_VOLUME], f->error[AIM_H5_4C_FIELD_R_VOLUME],
               f->value[AIM_H5_4C_FIELD_B_ENDPOINT], f->error[AIM_H5_4C_FIELD_B_ENDPOINT],
               f->value[AIM_H5_4C_FIELD_B_VOLUME], f->error[AIM_H5_4C_FIELD_B_VOLUME]);
        printf("  FIELD %-19s | E_DC=%.12g E_DCG=%.12g E_DCB=%.12g error_estimate=%s native_term_record=%s\n",
               label, f->field_E_coulomb, f->field_E_dcg, f->field_E_dcb,
               strcmp(f->method, "adaptive_vector_ray_v2") == 0
                   ? "embedded_radial_angular_difference_uncertified" : "successive_uncertified",
               f->native_status == 1 ? "matched" : "not_applicable_single_electron");
        if (strcmp(f->method, "adaptive_vector_ray_v2") == 0) {
            printf("  FIELD %-19s | method=%s regions=%d dipole_integrated=yes V_nn=%.12g(%.3e)"
                   " reference_V_nn=%.12g error_estimate=embedded_radial_angular_difference_uncertified"
                   " K2=%s J0_selector_M1=%s\n",
                   label, f->method, (int)f->n_regions, f->V_nn_field, f->V_nn_error,
                   f->reference_V_nn, f->regional_K2_status, f->J0_selector_M1_status);
            int32_t n_regions = 0;
            if (aim_h5_read_4c_field_regions(s->field_path, 0, NULL, &n_regions) == AIM_OK && n_regions > 0 &&
                (size_t)n_regions <= SIZE_MAX / sizeof(aim_h5_4c_adaptive_region)) {
                aim_h5_4c_adaptive_region *regions =
                    (aim_h5_4c_adaptive_region *)calloc((size_t)n_regions, sizeof(*regions));
                if (regions && aim_h5_read_4c_field_regions(s->field_path, n_regions, regions, &n_regions) == AIM_OK) {
                    for (int32_t i = 0; i < n_regions; ++i) {
                        const aim_h5_4c_adaptive_region *r = &regions[i];
                        printf("  FIELD %-19s | region%d atom=%d host=%d active=%d convergence=%d"
                               " N=%.12g T_signed=%.12g Vne=%.12g Vnn=%.12g V=%.12g E=%.12g"
                               " dipole=(%.9g,%.9g,%.9g) radial_order=%d angular_points=%d"
                               " points=%lld unconverged=%d representative=%d operation=%d\n",
                               label, (int)i, (int)r->field.atom_index, (int)r->host_basin,
                               (int)r->active_region, (int)r->convergence_status,
                               r->field.value[AIM_H5_4C_FIELD_N],
                               r->field.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED],
                               r->field.value[AIM_H5_4C_FIELD_VNE_FIELD], r->field.V_nn_field,
                               r->field.V_BIE, r->field.E_BIE,
                               r->field.dipole[0], r->field.dipole[1], r->field.dipole[2],
                               (int)r->radial_order, (int)r->angular_points, (long long)r->n_points,
                               (int)r->n_unconverged, (int)r->representative_region_index,
                               (int)r->symmetry_operation_index);
                    }
                } else {
                    printf("  FIELD %-19s | region_diagnostics=unavailable\n", label);
                }
                free(regions);
            } else {
                printf("  FIELD %-19s | region_diagnostics=unavailable\n", label);
            }
        } else if (f->n_regions == 2) {
            const aim_atom_result *a = s->field_atoms;
            const double distance = s->n_field_atoms == 2
                ? hypot(hypot(a[1].center[0] - a[0].center[0], a[1].center[1] - a[0].center[1]),
                        a[1].center[2] - a[0].center[2]) : NAN;
            printf("  FIELD %-19s | method=%s regions=2 dipole_integrated=%s V_nn=%.12g(%.3e) reference_V_nn=%.12g sampled_plane_grad=%.3e sampled_plane_flux=%.3e orbital_tolerance=%.3e\n",
                   label, f->method, f->dipole_integrated ? "yes" : "no", f->V_nn_field, f->V_nn_error,
                   f->reference_V_nn, f->plane_max_abs_grad, f->plane_max_abs_flux, f->orbital_tolerance);
            if (s->n_field_atoms == 2) {
                printf("  FIELD %-19s | geometry region0_atom=%d Z=%.12g xyz=(%.9g,%.9g,%.9g) region1_atom=%d Z=%.12g xyz=(%.9g,%.9g,%.9g) R=%.12g bohr\n",
                       label, (int)a[0].atom_index, a[0].nuclear_charge,
                       a[0].center[0], a[0].center[1], a[0].center[2],
                       (int)a[1].atom_index, a[1].nuclear_charge,
                       a[1].center[0], a[1].center[1], a[1].center[2], distance);
            }
            printf("  FIELD %-19s | representative_V_nn_r_gt_8=%.12g representative_V_ne_endpoint=%.12g\n",
                   label, f->representative_V_nn_beyond_8_bohr, f->representative_V_ne_symmetric_endpoint);
            for (int32_t i = 0; i < 2; ++i) {
                const aim_h5_4c_field_region *r = &f->region[i];
                printf("  FIELD %-19s | region%d atom=%d N=%.12g(%.3e) T_signed=%.12g(%.3e) Vne_endpoint=%.12g(%.3e) Vne_field=%.12g(%.3e)\n",
                       label, (int)i, (int)r->atom_index,
                       r->value[AIM_H5_4C_FIELD_N], r->error[AIM_H5_4C_FIELD_N],
                       r->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED], r->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED],
                       r->value[AIM_H5_4C_FIELD_VNE_ENDPOINT], r->error[AIM_H5_4C_FIELD_VNE_ENDPOINT],
                       r->value[AIM_H5_4C_FIELD_VNE_FIELD], r->error[AIM_H5_4C_FIELD_VNE_FIELD]);
                printf("  FIELD %-19s | region%d C_endpoint=%.12g(%.3e) C_volume=%.12g(%.3e) G_endpoint=%.12g(%.3e) G_volume=%.12g(%.3e)\n",
                       label, (int)i,
                       r->value[AIM_H5_4C_FIELD_C_ENDPOINT], r->error[AIM_H5_4C_FIELD_C_ENDPOINT],
                       r->value[AIM_H5_4C_FIELD_C_VOLUME], r->error[AIM_H5_4C_FIELD_C_VOLUME],
                       r->value[AIM_H5_4C_FIELD_G_ENDPOINT], r->error[AIM_H5_4C_FIELD_G_ENDPOINT],
                       r->value[AIM_H5_4C_FIELD_G_VOLUME], r->error[AIM_H5_4C_FIELD_G_VOLUME]);
                printf("  FIELD %-19s | region%d R_endpoint=%.12g(%.3e) R_volume=%.12g(%.3e) B_endpoint=%.12g(%.3e) B_volume=%.12g(%.3e)\n",
                       label, (int)i,
                       r->value[AIM_H5_4C_FIELD_R_ENDPOINT], r->error[AIM_H5_4C_FIELD_R_ENDPOINT],
                       r->value[AIM_H5_4C_FIELD_R_VOLUME], r->error[AIM_H5_4C_FIELD_R_VOLUME],
                       r->value[AIM_H5_4C_FIELD_B_ENDPOINT], r->error[AIM_H5_4C_FIELD_B_ENDPOINT],
                       r->value[AIM_H5_4C_FIELD_B_VOLUME], r->error[AIM_H5_4C_FIELD_B_VOLUME]);
                printf("  FIELD %-19s | region%d V_nn=%.12g(%.3e) V_BIE=%.12g E_BIE=%.12g dipole_nucleus=(%.12g,%.12g,%.12g) dipole_err=(%.3e,%.3e,%.3e)\n",
                       label, (int)i, r->V_nn_field, r->V_nn_error, r->V_BIE, r->E_BIE,
                       r->dipole[0], r->dipole[1], r->dipole[2],
                       r->dipole_error[0], r->dipole_error[1], r->dipole_error[2]);
            }
        }
    }
    if (s->has_bie && s->bie_partition[0] && !s->field_claimed)
        printf("  BIE %-20s | partition=%s%s | the rows add up to the energy of the molecule; rows of another partition are not comparable\n",
               label, s->bie_partition, s->bie_partition_inferred ? " (inferred from the datasets)" : "");
    if (s->has_native && !s->field_claimed) {
        const aim_h5_4c_native_record *n = &s->native;
        if (n->status == 1) {
            printf("  NATIVE %-17s | operator=%s | E_native(regional)=%.9f molecular=%.9f host=%.9f molecular-host=%+.3e%s%s\n",
                   label, n->op, n->sum_E_native, n->ref_E_native, n->host_total, n->native_minus_host,
                   n->unevaluated[0] ? " | host terms not evaluated: " : "", n->unevaluated);
        } else {
            printf("  NATIVE %-17s | unresolved (%s); E_BIE partitions the full operator\n",
                   label, n->reason[0] ? n->reason : "unknown");
        }
    }
    if (s->has_route) printf("  ROUTE %-18s | %s\n", label, s->route.summary);
}

/* The k-th label ("H3") of the name ("O9+H3") of a multi-nuclear basin. */
static void multinuclear_label(const aim_multinuclear_basin *m, int32_t k, char *buf, size_t cap)
{
    const char *p = m->name;
    for (int32_t i = 0; i < k && p; ++i) {
        p = strchr(p, '+');
        if (p) ++p;
    }
    size_t n = 0;
    while (p && p[n] && p[n] != '+') ++n;
    if (n >= cap) n = cap - 1;
    if (p) memcpy(buf, p, n);
    buf[n] = '\0';
}

/* CONVENTIONS.md K3: name the basins that hold more than one nucleus, and the nuclei that no basin could be shown to
 * hold. Printed on the line after the molecule line; nothing is printed when every basin holds one attractor's nucleus.
 * For each nucleus without a maximum of its own the line gives the cusp test (aim_multinuclear_basin): where
 * 2 Z rho > |grad rho| an exact density would have a maximum there, so the maximum that this density lacks is an artifact
 * of the basis. */
static void print_multinuclear(const aim_cli_summary *s)
{
    const int32_t shown = s->n_multinuclear < 8 ? s->n_multinuclear : 8;
    for (int32_t i = 0; i < shown; ++i) {
        const aim_multinuclear_basin *m = &s->multinuclear[i];
        printf("  MULTINUCLEAR basin %d (%s): %d nuclei, Z=%.6f N=%.6f q=%.6f;",
               (int)(m->basin_row + 1), m->name, (int)m->n_nuclei, m->nuclear_charge, m->N, m->q);
        const int32_t listed = m->n_nuclei < AIM_MULTINUCLEAR_MAX_NUCLEI ? m->n_nuclei : AIM_MULTINUCLEAR_MAX_NUCLEI;
        for (int32_t k = 0; k < listed; ++k) {
            char label[32];
            multinuclear_label(m, k, label, sizeof(label));
            if (m->cusp[k] == 1) {
                printf(" %s has no maximum of its own (rho=%.6g, |grad rho|=%.6g < 2 Z rho=%.6g: an exact density would have "
                       "one, so the missing maximum is an artifact of the basis);",
                       label, m->rho[k], m->grad[k], m->two_z_rho[k]);
            } else if (m->cusp[k] == 2) {
                printf(" %s has no maximum of its own (rho=%.6g, |grad rho|=%.6g >= 2 Z rho=%.6g: an exact density has none "
                       "either);", label, m->rho[k], m->grad[k], m->two_z_rho[k]);
            }
        }
        printf(" the nuclear terms of the nuclei without an attractor of their own are on this basin and no empty basin "
               "carries energy\n");
    }
    for (int32_t i = 0; i < s->n_unassigned && i < 8; ++i)
        printf("  UNASSIGNED nucleus %d lies on a zero-flux surface: reported, not assigned to any basin\n",
               (int)(s->unassigned[i] + 1));
}

static const char *cli_selector_mark_name(int32_t mark)
{
    if (mark == AIM_MARK_YES) return "yes";
    if (mark == AIM_MARK_NO) return "no";
    if (mark == AIM_MARK_NA) return "na";
    return "open";
}

static const char *cli_selector_tier_name(int32_t tier)
{
    if (tier == AIM_TIER_GREEN) return "green";
    if (tier == AIM_TIER_YELLOW) return "yellow";
    return "red";
}

/* What a multicomponent basin result may be used for, by the tier of its field in its frame */
static const char *cli_mc_result_status(int32_t tier)
{
    if (tier == AIM_TIER_GREEN) return "status=selector: the basins of a GREEN field in the laboratory frame are its atoms";
    return tier == AIM_TIER_YELLOW
               ? "status=provisional: the field is YELLOW, its mark M1 (variational origin) is open"
               : "status=diagnostic: a basin result of a RED field is no claim of the theory";
}

static int write_run_json(
    const char *json_path, const char *in_wfx, const char *in_h5,
    const char *out_h5, const char *out_wfx, int32_t bie_req, int32_t ints_req,
    const aim_cli_summary *s, const aim_h5_selector_report *selector, uint32_t diagnostics)
{
    char *tmp = NULL;
    int32_t rc = aim_cli_reserve_sibling(json_path, ".json", &tmp);
    if (rc != AIM_OK) return rc;
    FILE *fp = fopen(tmp, "wb");
    if (!fp) {
        (void)remove(tmp);
        free(tmp);
        return AIM_ERR_IO;
    }

    const char *status_str = s->refused ? "refused"
                                 : ((s->run_rc == AIM_OK && s->n_unconverged_basins == 0)
                                        ? "completed"
                                        : "completed_with_warning");
    char ver[32];
    (void)snprintf(ver, sizeof(ver), "%s", aim_version_string());

    fputs("{\n", fp);
    fputs("  \"engine_version\": ", fp); write_json_str(fp, ver); fputs(",\n", fp);
    fputs("  \"status\": ", fp); write_json_str(fp, status_str); fputs(",\n", fp);
    fprintf(fp, "  \"run_rc\": %d,\n", (int)s->run_rc);
    if (s->refused) {
        /* K3: no isolated attractor, so no basin. The named reason replaces a basin table of N = 0. */
        fputs("  \"refusal\": {\"code\": ", fp); write_json_str(fp, s->refusal_code);
        fputs(", \"reason\": ", fp); write_json_str(fp, s->refusal_reason);
        fprintf(fp, ", \"degenerate_points\": %d},\n", (int)s->refusal_degenerate_points);
    }
    fprintf(fp, "  \"bie_requested\": %d,\n", (int)bie_req);
    fprintf(fp, "  \"ints_requested\": %d,\n", (int)ints_req);
    fprintf(fp, "  \"ints_effective\": %d,\n", (int)selector->populate_integrals);
    fputs("  \"in_wfx\": ", fp); write_json_str(fp, in_wfx); fputs(",\n", fp);
    fputs("  \"in_h5\": ", fp); write_json_str(fp, in_h5); fputs(",\n", fp);
    fputs("  \"out_h5\": ", fp); write_json_str(fp, out_h5); fputs(",\n", fp);
    fputs("  \"out_wfx\": ", fp); write_json_str(fp, out_wfx); fputs(",\n", fp);
    fputs("  \"selector\": {\"requested\": ", fp); write_json_str(fp, selector->requested_id);
    fputs(", \"effective\": ", fp); write_json_str(fp, selector->effective_id);
    fputs(", \"descriptor\": ", fp);
    write_json_str(fp, selector->descriptor_id[0] ? selector->descriptor_id : NULL);
    fputs(", \"transform\": ", fp); write_json_str(fp, selector->transform_id[0] ? selector->transform_id : NULL);
    fputs(", \"frame\": ", fp); write_json_str(fp, selector->slice_frame);
    fputs(", \"representation\": ", fp); write_json_str(fp, selector->representation_id);
    fputs(", \"tier\": ", fp); write_json_str(fp, cli_selector_tier_name(selector->tier));
    fputs(", \"best_case_tier\": ", fp); write_json_str(fp, cli_selector_tier_name(selector->best_case_tier));
    fprintf(fp, ", \"marks_met\": %d, \"rho_alias_to_J0_space\": %s, \"marks\": {",
            (int)selector->marks_met, selector->rho_alias_to_J0_space ? "true" : "false");
    for (int k = 0; k < 5; ++k) {
        fprintf(fp, "%s\"M%d\": ", k ? ", " : "", k + 1);
        write_json_str(fp, cli_selector_mark_name(selector->registry_marks[k]));
    }
    fputs("}},\n", fp);
    fprintf(fp, "  \"diagnostics_requested\": %u,\n", (unsigned)diagnostics);
    fputs("  \"diagnostics_h5_group\": ", fp); write_json_str(fp, diagnostics ? "/aim/diagnostics" : NULL);
    fputs(",\n", fp);
    fprintf(fp, "  \"libver\": [%d, %d],\n", (int)s->lv_lo, (int)s->lv_hi);
    fprintf(fp, "  \"n_cps\": %d,\n", (int)s->ncps);
    fprintf(fp, "  \"counts_nbrc\": [%d, %d, %d, %d],\n",
            (int)s->counts_nbrc[0], (int)s->counts_nbrc[1],
            (int)s->counts_nbrc[2], (int)s->counts_nbrc[3]);
    fprintf(fp, "  \"euler\": %d,\n", (int)s->euler);
    fprintf(fp, "  \"n_atoms\": %d,\n", (int)s->nat);
    /* K3: n_atoms counts the rows of the basin table, one per nucleus and per non-nuclear attractor; n_basins counts
     * the rows that are basins. They differ when a nucleus with no attractor of its own lies inside another basin. */
    fprintf(fp, "  \"n_basins\": %d,\n", (int)(s->refused ? 0 : s->n_basins));
    fputs("  \"multinuclear_basins\": [", fp);
    for (int32_t i = 0; i < s->n_multinuclear && i < 8; ++i) {
        const aim_multinuclear_basin *m = &s->multinuclear[i];
        fprintf(fp, "%s{\"basin\": %d, \"name\": ", i ? ", " : "", (int)(m->basin_row + 1));
        write_json_str(fp, m->name);
        fputs(", \"nuclei\": [", fp);
        for (int32_t k = 0; k < m->n_nuclei && k < AIM_MULTINUCLEAR_MAX_NUCLEI; ++k)
            fprintf(fp, "%s%d", k ? ", " : "", (int)(m->nuclei[k] + 1));
        fputs("], \"nuclear_charge\": ", fp); write_json_f64(fp, m->nuclear_charge);
        fputs(", \"N\": ", fp); write_json_f64(fp, m->N);
        fputs(", \"q\": ", fp); write_json_f64(fp, m->q);
        /* the cusp test at each nucleus the basin holds: rho, |grad rho|, 2 Z rho and whether an exact density would have
         * a maximum there (the missing one is then an artifact of the basis) */
        fputs(", \"held\": [", fp);
        int32_t n_held = 0;
        for (int32_t k = 0; k < m->n_nuclei && k < AIM_MULTINUCLEAR_MAX_NUCLEI; ++k) {
            if (m->cusp[k] != 1 && m->cusp[k] != 2) continue;
            fprintf(fp, "%s{\"nucleus\": %d, \"rho\": ", n_held++ ? ", " : "", (int)(m->nuclei[k] + 1));
            write_json_f64(fp, m->rho[k]);
            fputs(", \"grad\": ", fp); write_json_f64(fp, m->grad[k]);
            fputs(", \"two_z_rho\": ", fp); write_json_f64(fp, m->two_z_rho[k]);
            fprintf(fp, ", \"exact_density_has_maximum\": %s}", m->cusp[k] == 1 ? "true" : "false");
        }
        fputs("]}", fp);
    }
    fputs("],\n", fp);
    fputs("  \"unassigned_nuclei\": [", fp);
    for (int32_t i = 0; i < s->n_unassigned && i < 8; ++i) fprintf(fp, "%s%d", i ? ", " : "", (int)(s->unassigned[i] + 1));
    fputs("],\n", fp);
    fprintf(fp, "  \"n_unconverged_basins\": %d,\n", (int)s->n_unconverged_basins);
    if (s->has_route) {
        const aim_h5_grid_route *r = &s->route;
        fputs("  \"grid_route\": {\"route\": ", fp); write_json_str(fp, r->route[0] ? r->route : NULL);
        fputs(", \"status\": ", fp); write_json_str(fp, r->status[0] ? r->status : "experimental");
        fputs(", \"release\": ", fp); write_json_str(fp, r->release[0] ? r->release : "unknown");
        fputs(", \"blockers\": ", fp); write_json_str(fp, r->blockers[0] ? r->blockers : NULL);
        fprintf(fp, ", \"b18\": %d, \"b19\": %d, \"recorded\": %d", (int)r->b18, (int)r->b19, (int)r->present);
        fputs(", \"unmet\": ", fp); write_json_str(fp, r->unmet[0] ? r->unmet : NULL);
        fprintf(fp, ", \"nuclear_evaluated\": %d, \"nuclear_atom\": %d", (int)r->nuclear_evaluated, (int)r->nuclear_atom);
        fputs(", \"nuclear_relative_max\": ", fp); write_json_f64(fp, r->nuclear_relative_max);
        fputs(", \"nuclear_absolute_max\": ", fp); write_json_f64(fp, r->nuclear_absolute_max);
        fputs(", \"grid_minus_count\": ", fp); write_json_f64(fp, r->grid_minus_count);
        fputs(", \"summary\": ", fp); write_json_str(fp, r->summary);
        fputs("},\n", fp);
    }
    fputs("  \"sum_N\": ", fp); write_json_f64(fp, s->sum_N); fputs(",\n", fp);
    fputs("  \"sum_L\": ", fp); write_json_f64(fp, s->sum_L); fputs(",\n", fp);
    fputs("  \"sum_G\": ", fp); write_json_f64(fp, s->sum_G); fputs(",\n", fp);
    fputs("  \"sum_K\": ", fp); write_json_f64(fp, s->sum_K); fputs(",\n", fp);
    if (s->refused) {
        /* no integration took place: neither the energy decomposition nor the integrator is defined */
        fputs("  \"has_bie\": null,\n  \"is_4c\": null,\n", fp);
    } else {
        fprintf(fp, "  \"has_bie\": %d,\n", (int)s->has_bie);
        fprintf(fp, "  \"is_4c\": %d,\n", (int)s->is_4c);
    }
    fputs("  \"bie_status\": ", fp);
    write_json_str(fp, s->bie_status_rc == AIM_OK ? s->bie_status.status : NULL);
    fputs(",\n  \"bie_reason\": ", fp);
    write_json_str(fp, s->bie_status_rc == AIM_OK && s->bie_status.reason[0] ? s->bie_status.reason : NULL);
    fprintf(fp, ",\n  \"bie_status_inferred\": %d,\n",
            (int)(s->bie_status_rc == AIM_OK && s->bie_status.inferred));
    fputs("  \"pair_density_declaration\": ", fp);
    write_json_str(fp, s->import.present && s->import.declared_determinant ? "user_declared_single_determinant" : NULL);
    fputs(",\n  \"import\": ", fp);
    if (s->import.present) {
        fputs("{\"source_format\": ", fp); write_json_str(fp, s->import.source_format);
        fputs(", \"program\": ", fp); write_json_str(fp, s->import.program);
        fputs(", \"dialect\": ", fp); write_json_str(fp, s->import.dialect);
        fputs(", \"normalization\": ", fp); write_json_str(fp, s->import.normalization);
        fputs(", \"ordering\": ", fp); write_json_str(fp, s->import.ordering);
        fputs(", \"ortho_error_before\": ", fp); write_json_f64(fp, s->import.ortho_error_before);
        fputs(", \"ortho_error_after\": ", fp); write_json_f64(fp, s->import.ortho_error_after);
        fprintf(fp, ", \"repaired\": %d, \"n_orbitals_file\": %d, \"declared_determinant\": %d, \"implied_charge\": ",
                (int)s->import.repaired, (int)s->import.n_orbitals_file, (int)s->import.declared_determinant);
        write_json_f64(fp, s->import.implied_charge);
        fputs("},\n", fp);
    } else {
        fputs("null,\n", fp);
    }
    fputs("  \"sum_E_BIE\": ", fp); write_json_f64(fp, s->sum_E_BIE); fputs(",\n", fp);
    /* the AOM-derived outputs of the file, one field per quantity group (AIM_AOM_STATUS) */
    fputs("  \"approximation\": {", fp);
    for (int32_t g = 0; g < s->n_aom; ++g) {
        fputs(g ? ", " : "", fp);
        write_json_str(fp, s->aom[g].name); fputs(": ", fp); write_json_str(fp, s->aom[g].status);
    }
    fputs("},\n", fp);
    if (s->n_external_charges > 0 && isfinite(s->external_charge_self_energy)) {
        /* omitted from sum_E_BIE and from the molecular energy, as the host omits it; reported so it does not vanish */
        fprintf(fp, "  \"n_external_charges\": %d,\n", (int)s->n_external_charges);
        fputs("  \"external_charge_self_energy\": ", fp);
        write_json_f64(fp, s->external_charge_self_energy);
        fputs(",\n", fp);
    }
    /* the partition of the energies of the basin rows; null when the project has none */
    if (s->has_bie && s->bie_partition[0]) {
        fputs("  \"bie_partition\": ", fp); write_json_str(fp, s->bie_partition);
        fprintf(fp, ",\n  \"bie_partition_inferred\": %d,\n", (int)s->bie_partition_inferred);
    } else {
        fputs("  \"bie_partition\": null,\n", fp);
    }
    if (s->has_field) {
        const aim_h5_4c_field_record *field = &s->field;
        fputs("  \"punctured_maxwell_field\": {\"operator\": ", fp);
        write_json_str(fp, field->operator_name);
        fputs(", \"kinetic\": ", fp); write_json_str(fp, field->kinetic);
        fputs(", \"T_dirac_signed\": ", fp); write_json_f64(fp, field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED]);
        fputs(", \"regional_K2_status\": ", fp); write_json_str(fp, field->regional_K2_status);
        fputs(", \"J0_selector_M1_status\": ", fp); write_json_str(fp, field->J0_selector_M1_status);
        fputs(", \"method\": ", fp); write_json_str(fp, field->method);
        fprintf(fp, ", \"n_regions\": %d, \"dipole_integrated\": %d",
                (int)field->n_regions, (int)field->dipole_integrated);
        fputs(", \"V_nn_field\": ", fp); write_json_f64(fp, field->V_nn_field);
        fprintf(fp, ", \"closure_verified\": %d, \"error_estimate_certified\": %d",
                (int)field->closure_verified, (int)field->error_estimate_certified);
        fputs(", \"diagnostics_h5_group\": \"/aim/bie/punctured_maxwell_field\"},\n", fp);
    }
    if (s->has_native) {
        static const char *const tn[4] = {"one_electron", "nuclear_repulsion", "two_electron", "small_small_model"};
        const aim_h5_4c_native_record *n = &s->native;
        fprintf(fp, "  \"native_status\": %d,\n", (int)n->status);
        fputs("  \"native_operator\": ", fp); write_json_str(fp, n->op[0] ? n->op : NULL); fputs(",\n", fp);
        fputs("  \"native_reason\": ", fp); write_json_str(fp, n->reason[0] ? n->reason : NULL); fputs(",\n", fp);
        fputs("  \"sum_E_native\": ", fp); write_json_f64(fp, n->sum_E_native); fputs(",\n", fp);
        fputs("  \"ref_E_native\": ", fp); write_json_f64(fp, n->ref_E_native); fputs(",\n", fp);
        fputs("  \"host_native_total\": ", fp); write_json_f64(fp, n->host_total); fputs(",\n", fp);
        fputs("  \"native_minus_host\": ", fp); write_json_f64(fp, n->native_minus_host); fputs(",\n", fp);
        fprintf(fp, "  \"native_state_matches\": %d,\n", (int)n->state_matches);
        fputs("  \"native_terms\": {", fp);
        for (int q = 0; q < 4; ++q) {
            fprintf(fp, "%s\"%s\": {\"aim\": ", q ? ", " : "", tn[q]);
            write_json_f64(fp, n->term_aim[q]);
            fputs(", \"host\": ", fp); write_json_f64(fp, n->term_host[q]);
            fputs(", \"residual\": ", fp); write_json_f64(fp, n->term_aim[q] - n->term_host[q]);
            fputs("}", fp);
        }
        fputs("},\n", fp);
        fputs("  \"native_unevaluated\": ", fp); write_json_str(fp, n->unevaluated[0] ? n->unevaluated : NULL);
        fputs(",\n", fp);
    }
    fprintf(fp, "  \"n_traced_paths\": %d,\n", (int)s->n_paths);
    fprintf(fp, "  \"n_path_points\": %d,\n", (int)s->n_path_points);
    fprintf(fp, "  \"has_approx_density\": %d,\n", (int)s->has_approx_density);
    fprintf(fp, "  \"has_integrals\": %d,\n", (int)s->has_integrals);
    fputs("  \"eval_mode\": ", fp); write_json_str(fp, cli_eval_mode_str(s->eval_mode)); fputs(",\n", fp);
    fprintf(fp, "  \"research_grade\": %d,\n", (int)s->research_grade);
    fputs("  \"scale_factor\": ", fp); write_json_f64(fp, s->scale_factor); fputs(",\n", fp);
    fputs("  \"density_cutoff\": ", fp); write_json_f64(fp, s->density_cutoff); fputs(",\n", fp);
    fputs("  \"population_tolerance\": ", fp); write_json_f64(fp, s->population_tolerance); fputs(",\n", fp);
    fprintf(fp, "  \"density_cutoff_override\": %d,\n", (int)s->density_cutoff_override);
    fprintf(fp, "  \"population_tolerance_override\": %d,\n", (int)s->population_tolerance_override);
    if (s->has_gaussian_df) {
        fputs("  \"df_options\": {\"max_l_aux\": ", fp);
        fprintf(fp, "%d, \"disable_tier2\": %d, \"validate_samples\": %d, \"aux_lindep\": ",
                (int)s->df_options.max_l_aux, (int)s->df_options.disable_tier2,
                (int)s->df_options.validate_samples);
        write_json_f64(fp, s->df_options.aux_lindep);
        fputs(", \"metric_lindep\": ", fp); write_json_f64(fp, s->df_options.metric_lindep);
        fputs(", \"sobolev_tau_bohr2\": ", fp); write_json_f64(fp, s->df_options.sobolev_tau_bohr2);
        fputs(", \"xc_eig_tol\": ", fp); write_json_f64(fp, s->df_options.xc_eig_tol);
        fputs(", \"tier2_occ_tol\": ", fp); write_json_f64(fp, s->df_options.tier2_occ_tol);
        fputs("},\n", fp);
    } else {
        fputs("  \"df_options\": null,\n", fp);
    }
    fputs("  \"wall_sec\": ", fp); write_json_f64(fp, s->wall_sec); fputs("\n", fp);
    fputs("}\n", fp);

    int err = ferror(fp);
    if (fclose(fp) != 0) err = 1;
    if (err || aim_cli_replace_file(tmp, json_path) != AIM_OK) {
        (void)remove(tmp);
        free(tmp);
        return AIM_ERR_IO;
    }
    free(tmp);
    return AIM_OK;
}

enum {
    CLI_PROG_AUTO  = 0,
    CLI_PROG_TTY   = 1,
    CLI_PROG_PLAIN = 2,
    CLI_PROG_OFF   = 3
};

typedef struct cli_progress_state {
    int             mode;      /* resolved CLI_PROG_TTY / CLI_PROG_PLAIN / CLI_PROG_OFF */
    int             show_eta;
    int             in_line;
    int             last_pct;
    char            cur_phase[32];
    int32_t         cur_phase_idx;
    int32_t         cur_phase_cnt;
    struct timespec run_t0;
    struct timespec phase_t0;
    struct timespec last_draw;
} cli_progress_state;

static double cli_elapsed_sec(const struct timespec *a, const struct timespec *b)
{
    double dt = (double)(b->tv_sec - a->tv_sec) + 1e-9 * (double)(b->tv_nsec - a->tv_nsec);
    return dt > 0.0 ? dt : 0.0;
}

static void cli_fmt_duration(double sec, char *buf, size_t cap)
{
    if (!isfinite(sec) || sec < 0.0) {
        (void)snprintf(buf, cap, "--");
    } else if (sec < 60.0) {
        (void)snprintf(buf, cap, "%.1fs", sec);
    } else if (sec < 3600.0) {
        int m = (int)(sec / 60.0);
        int s = (int)(sec - 60.0 * m + 0.5);
        if (s >= 60) { ++m; s = 0; }
        (void)snprintf(buf, cap, "%dm%02ds", m, s);
    } else {
        int h = (int)(sec / 3600.0);
        int m = (int)((sec - 3600.0 * h) / 60.0 + 0.5);
        if (m >= 60) { ++h; m = 0; }
        (void)snprintf(buf, cap, "%dh%02dm", h, m);
    }
}

static int parse_progress_mode(const char *s, int *out)
{
    if (!s || !out) return 0;
    if (strcmp(s, "auto") == 0)  { *out = CLI_PROG_AUTO;  return 1; }
    if (strcmp(s, "tty") == 0)   { *out = CLI_PROG_TTY;   return 1; }
    if (strcmp(s, "plain") == 0) { *out = CLI_PROG_PLAIN; return 1; }
    if (strcmp(s, "off") == 0 || strcmp(s, "none") == 0) { *out = CLI_PROG_OFF; return 1; }
    return 0;
}

static int parse_on_off_flag(const char *s, int *out)
{
    if (!s || !out) return 0;
    if (strcmp(s, "on") == 0 || strcmp(s, "1") == 0 || strcmp(s, "true") == 0)  { *out = 1; return 1; }
    if (strcmp(s, "off") == 0 || strcmp(s, "0") == 0 || strcmp(s, "false") == 0) { *out = 0; return 1; }
    return 0;
}

static void aim_now_ts(struct timespec *ts)
{
#if !defined(_WIN32) && defined(CLOCK_MONOTONIC)
    if (clock_gettime(CLOCK_MONOTONIC, ts) == 0) return;
#endif
#if defined(TIME_UTC)
    if (timespec_get(ts, TIME_UTC) != 0) return;
#endif
    memset(ts, 0, sizeof(*ts));
}

static void cli_progress_init(cli_progress_state *ps, int req_mode, int show_eta)
{
    memset(ps, 0, sizeof(*ps));
    if (req_mode == CLI_PROG_AUTO) {
        ps->mode = aim_cli_stderr_tty() ? CLI_PROG_TTY : CLI_PROG_PLAIN;
    } else {
        ps->mode = req_mode;
    }
    ps->show_eta = show_eta;
    ps->last_pct = -1;
    aim_now_ts(&ps->run_t0);
    ps->phase_t0 = ps->run_t0;
    ps->last_draw.tv_sec = 0;
    ps->last_draw.tv_nsec = 0;
}

static void cli_progress_close_phase(cli_progress_state *ps, double elapsed_s, const char *detail)
{
    if (!ps || !ps->in_line || ps->mode == CLI_PROG_OFF) return;
    char ebuf[32];
    cli_fmt_duration(elapsed_s, ebuf, sizeof(ebuf));
    if (ps->mode == CLI_PROG_TTY) {
        char bar[25];
        memset(bar, '#', 24);
        bar[24] = '\0';
        fprintf(stderr, "\r\033[K  [%d/%d] %-9s [%s] 100.0%%  %s%s%s\n",
                (int)ps->cur_phase_idx, (int)(ps->cur_phase_cnt > 0 ? ps->cur_phase_cnt : 1),
                ps->cur_phase, bar, ebuf,
                (detail && *detail) ? " | " : "", (detail && *detail) ? detail : "");
    } else {
        if (ps->last_pct < 100) fprintf(stderr, " 100%%");
        if (detail && *detail) fprintf(stderr, " (%s, %s)\n", ebuf, detail);
        else fprintf(stderr, " (%s)\n", ebuf);
    }
    fflush(stderr);
    ps->in_line = 0;
    ps->last_pct = 100;
}

static void cli_progress_finish(cli_progress_state *ps)
{
    if (!ps || !ps->in_line) return;
    struct timespec now;
    aim_now_ts(&now);
    cli_progress_close_phase(ps, cli_elapsed_sec(&ps->phase_t0, &now), NULL);
}

static void cli_progress_callback(const aim_progress_event *ev, void *user_data)
{
    cli_progress_state *ps = (cli_progress_state *)user_data;
    if (!ps || ps->mode == CLI_PROG_OFF || !ev || !ev->phase) return;

    struct timespec now;
    aim_now_ts(&now);

    if (ps->cur_phase[0] == '\0' || strcmp(ps->cur_phase, ev->phase) != 0) {
        if (ps->in_line) {
            cli_progress_close_phase(ps, cli_elapsed_sec(&ps->phase_t0, &now), NULL);
        }
        (void)snprintf(ps->cur_phase, sizeof(ps->cur_phase), "%s", ev->phase);
        ps->cur_phase_idx = ev->phase_index;
        ps->cur_phase_cnt = ev->phase_count;
        ps->phase_t0 = now;
        ps->last_pct = -1;
        ps->last_draw.tv_sec = 0;
        ps->last_draw.tv_nsec = 0;
    } else {
        if (ev->phase_index > 0) ps->cur_phase_idx = ev->phase_index;
        if (ev->phase_count > 0) ps->cur_phase_cnt = ev->phase_count;
    }

    double f = isfinite(ev->fraction) ? ev->fraction : 0.0;
    if (f < 0.0) f = 0.0;
    if (f > 1.0) f = 1.0;
    double elapsed = cli_elapsed_sec(&ps->phase_t0, &now);

    if (ps->mode == CLI_PROG_TTY) {
        double since_draw = (ps->last_draw.tv_sec == 0) ? 1.0 : cli_elapsed_sec(&ps->last_draw, &now);
        if (f >= 1.0) {
            ps->in_line = 1;
            cli_progress_close_phase(ps, elapsed, ev->detail);
            return;
        }
        if (since_draw < 0.08 && ps->in_line) return;
        ps->last_draw = now;
        ps->in_line = 1;
        int filled = (int)floor(f * 24.0 + 0.5);
        if (filled < 0) filled = 0;
        if (filled > 24) filled = 24;
        char bar[25];
        for (int i = 0; i < 24; ++i) bar[i] = (i < filled) ? '#' : '-';
        bar[24] = '\0';
        char ebuf[32], etabuf[32];
        cli_fmt_duration(elapsed, ebuf, sizeof(ebuf));
        if (ps->show_eta && elapsed >= 0.4 && f >= 0.005) {
            cli_fmt_duration(elapsed * (1.0 - f) / f, etabuf, sizeof(etabuf));
        } else {
            (void)snprintf(etabuf, sizeof(etabuf), "--");
        }
        if (ps->show_eta) {
            fprintf(stderr, "\r\033[K  [%d/%d] %-9s [%s] %5.1f%%  %s  ETA %s%s%s",
                    (int)ps->cur_phase_idx, (int)(ps->cur_phase_cnt > 0 ? ps->cur_phase_cnt : 1),
                    ps->cur_phase, bar, 100.0 * f, ebuf, etabuf,
                    (ev->detail && *ev->detail) ? " | " : "", (ev->detail && *ev->detail) ? ev->detail : "");
        } else {
            fprintf(stderr, "\r\033[K  [%d/%d] %-9s [%s] %5.1f%%  %s%s%s",
                    (int)ps->cur_phase_idx, (int)(ps->cur_phase_cnt > 0 ? ps->cur_phase_cnt : 1),
                    ps->cur_phase, bar, 100.0 * f, ebuf,
                    (ev->detail && *ev->detail) ? " | " : "", (ev->detail && *ev->detail) ? ev->detail : "");
        }
        fflush(stderr);
        return;
    }

    int pct = (int)floor(f * 100.0 + 1e-9);
    if (pct < 0) pct = 0;
    if (pct > 100) pct = 100;
    if (!ps->in_line) {
        if (ps->cur_phase_cnt > 0) {
            fprintf(stderr, "  [%d/%d] %s: 0%%", (int)ps->cur_phase_idx, (int)ps->cur_phase_cnt, ps->cur_phase);
        } else {
            fprintf(stderr, "  %s: 0%%", ps->cur_phase);
        }
        ps->in_line = 1;
        ps->last_pct = 0;
        if (f < 1.0) fflush(stderr);
    }

    static const int marks[12] = {1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 99, 100};
    for (size_t k = 0; k < sizeof(marks) / sizeof(marks[0]); ++k) {
        int m = marks[k];
        if (pct >= m && ps->last_pct < m) {
            if (m < 100) {
                fprintf(stderr, " %d%%", m);
                if (ps->show_eta && (m == 20 || m == 50 || m == 80) && elapsed >= 1.5 && f > 0.005) {
                    char ebuf[32], etabuf[32];
                    cli_fmt_duration(elapsed, ebuf, sizeof(ebuf));
                    cli_fmt_duration(elapsed * (1.0 - f) / f, etabuf, sizeof(etabuf));
                    fprintf(stderr, "(%s,ETA %s)", ebuf, etabuf);
                }
                ps->last_pct = m;
            } else {
                cli_progress_close_phase(ps, elapsed, ev->detail);
                return;
            }
        }
    }
    if (f >= 1.0 && ps->in_line) {
        cli_progress_close_phase(ps, elapsed, ev->detail);
    } else {
        fflush(stderr);
    }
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
        ".out.aimh5", ".out.h5", ".out.wfx", ".aimh5", ".h5", ".wfx", ".wfn", ".molden.input", ".molden"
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

static int cli_reserve_file(const char *path)
{
    FILE *fp = fopen(path, "wbx");
    if (!fp) return 0;
    if (fclose(fp) == 0) return 1;
    (void)remove(path);
    return 0;
}

static int cli_parse_legacy_mask(const char *spec, int32_t *mask_out)
{
    if (!spec || !*spec || !mask_out) return 0;
    int32_t mask = 0;
    const char *p = spec;
    while (*p) {
        const char *comma = strchr(p, ',');
        size_t len = comma ? (size_t)(comma - p) : strlen(p);
        if (len == 0) return 0;
        if (len == 3 && strncmp(p, "all", 3) == 0) mask |= 7;
        else if ((len == 12 && strncmp(p, "bader-virial", 12) == 0) ||
                 (len == 5 && strncmp(p, "bader", 5) == 0)) mask |= 1;
        else if ((len == 10 && strncmp(p, "oviedo-iqa", 10) == 0) ||
                 (len == 6 && strncmp(p, "oviedo", 6) == 0)) mask |= 2;
        else if ((len == 14 && strncmp(p, "keith-response", 14) == 0) ||
                 (len == 5 && strncmp(p, "keith", 5) == 0)) mask |= 4;
        else if ((len == 6 && strncmp(p, "mc-iqa", 6) == 0) ||
                 (len == 10 && strncmp(p, "shahbazian", 10) == 0)) mask |= 8;
        else return 0;
        if (!comma) break;
        p = comma + 1;
    }
    if (mask == 0) return 0;
    *mask_out = mask;
    return 1;
}

static int cmd_run_with_bag(int argc, char **argv, cli_param_bag *bag)
{
    const char *in_wfx = NULL;
    const char *in_h5 = NULL;
    const char *out_h5 = NULL;
    const char *out_wfx = NULL;
    const char *json_path = NULL;
    int32_t declare_determinant = AIM_MOLDEN_DECLARE_NONE;
    int32_t bie_mode = AIM_H5_BIE_AUTO;
    int bie_explicit = 0;
    int32_t ints_mode = -1;
    int32_t n_threads = 0;
    int explicit_threads = 0;
    int prog_mode = CLI_PROG_AUTO;
    int show_eta = 1;
    aim_cli_env_caps env_caps;
    aim_cli_probe_env(&env_caps);
    n_threads = env_caps.default_cpus;
    show_eta = env_caps.default_eta;
    if (env_caps.quiet) prog_mode = CLI_PROG_OFF;
    const char *selector_id = NULL;
    uint32_t diagnostics = 0;
    int32_t diagnostic_boundary = AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED;
    int32_t legacy_mask = 0;
    int mc_iqa_product = 0;
    int suppress_cost = env_caps.quiet;
    int32_t df_mode = -1;
    aim_gaussian_df_options df_opt;
    int32_t has_df_opt = 0;
    memset(&df_opt, 0, sizeof(df_opt));
    aim_h5_project_options options = {0};
    options.scale_factor = 1.0;

    int want_h5 = 0;
    int want_wfx = 0;
    /* Every output extension that aim chooses is .aimh5: an AIM container never takes the name of a host program's
     * <job>.h5 checkpoint. A path the caller types is kept as typed. */
    const char *h5_ext = ".aimh5";
    char out_h5_buf[2048] = {0};
    char out_wfx_buf[2048] = {0};
    char temp_h5_buf[2048] = {0};
    int cleanup_temp_h5 = 0;

    int has_explicit_in = 0;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--in") == 0 || strcmp(argv[i], "--in-wfx") == 0 || strcmp(argv[i], "--molden") == 0 ||
            strcmp(argv[i], "--in-molden") == 0 ||
            strcmp(argv[i], "--in-h5") == 0 || strcmp(argv[i], "--in-aim_h5") == 0 ||
            strcmp(argv[i], "--in-aim-h5") == 0 || strcmp(argv[i], "--in-aimh5") == 0) {
            has_explicit_in = 1;
            break;
        }
    }

    for (int i = 2; i < argc; ++i) {
        const char *arg = argv[i];
        if ((strcmp(arg, "--in-wfx") == 0 || strcmp(arg, "--molden") == 0 || strcmp(arg, "--in-molden") == 0) && i + 1 < argc) {
            in_wfx = argv[++i];
        } else if (strcmp(arg, "--declare-determinant") == 0 && i + 1 < argc) {
            if (!cli_parse_declaration(argv[++i], &declare_determinant)) {
                fprintf(stderr, "ERROR: --declare-determinant takes hf (the state is one Hartree-Fock determinant)\n");
                return 2;
            }
        } else if ((strcmp(arg, "--in-h5") == 0 || strcmp(arg, "--in-aim_h5") == 0 ||
                    strcmp(arg, "--in-aim-h5") == 0 || strcmp(arg, "--in-aimh5") == 0) &&
                   i + 1 < argc) {
            in_h5 = argv[++i];
        } else if (strcmp(arg, "--in") == 0 && i + 1 < argc) {
            const char *p = argv[++i];
            if (is_h5_path_like(p)) in_h5 = p;
            else in_wfx = p;
        } else if ((strcmp(arg, "--out-h5") == 0 || strcmp(arg, "--out-aim_h5") == 0 ||
                    strcmp(arg, "--out-aim-h5") == 0 || strcmp(arg, "--out-aimh5") == 0) && i + 1 < argc) {
            want_h5 = 1;
            out_h5 = argv[++i];
        } else if (strcmp(arg, "--out-wfx") == 0 && i + 1 < argc) {
            want_wfx = 1;
            out_wfx = argv[++i];
        } else if (strcmp(arg, "--h5") == 0 || strcmp(arg, "--aim_h5") == 0 ||
                   strcmp(arg, "--aim-h5") == 0 || strcmp(arg, "--aimh5") == 0) {
            want_h5 = 1;
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                const char *nxt = argv[i + 1];
                int nxt_is_in = ends_with_ci(nxt, ".wfx") || ends_with_ci(nxt, ".wfn") || ends_with_ci(nxt, ".molden") ||
                                ends_with_ci(nxt, ".molden.input") ||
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
                int nxt_is_in = ends_with_ci(nxt, ".h5") || ends_with_ci(nxt, ".aimh5") || ends_with_ci(nxt, ".molden") ||
                                ends_with_ci(nxt, ".molden.input") ||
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
        } else if (cli_reject_iqa_flag(arg)) {
            return 2;
        } else if (strcmp(arg, "--bie") == 0 && i + 1 < argc) {
            if (!parse_bie_arg(argv[++i], &bie_mode)) {
                fprintf(stderr, "ERROR: invalid --bie mode\n");
                return 2;
            }
            bie_explicit = 1;
            {
                const char *iqs = (bie_mode == AIM_H5_BIE_ON) ? "on"
                                : (bie_mode == AIM_H5_BIE_OFF) ? "off" : "auto";
                if (!cli_param_bag_push(bag, "basin.bie_mode", iqs)) return 2;
            }
        } else if (strcmp(arg, "--ints") == 0 && i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &ints_mode) || ints_mode > 2) return 2;
        } else if ((strcmp(arg, "--threads") == 0 || strcmp(arg, "--cpus") == 0 || strcmp(arg, "-j") == 0) &&
                   i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &n_threads)) return 2;
            explicit_threads = 1;
        } else if (strcmp(arg, "--selector") == 0 && i + 1 < argc) {
            selector_id = argv[++i];
        } else if (strcmp(arg, "--diagnostic") == 0 && i + 1 < argc) {
            const char *kind = argv[++i];
            if (strcmp(kind, "noether_current") == 0)
                diagnostics |= AIM_H5_DIAG_NOETHER_CURRENT | AIM_H5_DIAG_IAS_CURRENT_FLUX;
            else if (strcmp(kind, "ehrenfest_force") == 0) diagnostics |= AIM_H5_DIAG_EHRENFEST_FORCE;
            else if (strcmp(kind, "ias_current_flux") == 0) diagnostics |= AIM_H5_DIAG_IAS_CURRENT_FLUX;
            else {
                fprintf(stderr, "ERROR: unknown run diagnostic %s\n", kind);
                return 2;
            }
        } else if (strcmp(arg, "--diagnostic-boundary") == 0 && i + 1 < argc) {
            const char *motion = argv[++i];
            if (strcmp(motion, "stationary") == 0) diagnostic_boundary = AIM_DIAGNOSTIC_BOUNDARY_STATIONARY;
            else if (strcmp(motion, "moving") == 0) diagnostic_boundary = AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY;
            else {
                fprintf(stderr, "ERROR: --diagnostic-boundary requires stationary or moving\n");
                return 2;
            }
        } else if (strcmp(arg, "--mc-iqa-hartree-product") == 0) {
            mc_iqa_product = 1;
        } else if (strcmp(arg, "--legacy") == 0 && i + 1 < argc) {
            if (!cli_parse_legacy_mask(argv[++i], &legacy_mask)) {
                fprintf(stderr, "ERROR: --legacy expects bader-virial, oviedo-iqa, keith-response, mc-iqa, or all\n");
                return 2;
            }
        } else if (strcmp(arg, "--progress") == 0 && i + 1 < argc) {
            if (!parse_progress_mode(argv[++i], &prog_mode)) {
                fprintf(stderr, "ERROR: invalid --progress mode (expected auto|tty|plain|off)\n");
                return 2;
            }
        } else if (strcmp(arg, "--eta") == 0 && i + 1 < argc) {
            if (!parse_on_off_flag(argv[++i], &show_eta)) {
                fprintf(stderr, "ERROR: invalid --eta flag (expected on|off)\n");
                return 2;
            }
        } else if (strcmp(arg, "-q") == 0 || strcmp(arg, "--quiet") == 0) {
            prog_mode = CLI_PROG_OFF;
            suppress_cost = 1;
        } else {
            const uint32_t run_doms = CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_CP | CLI_DOM_MAD |
                                      CLI_DOM_DF | CLI_DOM_BASIN | CLI_DOM_IAS | CLI_DOM_DIAG |
                                      CLI_DOM_OBS | CLI_DOM_CRYSTAL | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET;
            int prc = cli_parse_project_opt_arg(argc, argv, &i, &options, &df_mode, &df_opt, &has_df_opt,
                                                bag, run_doms);
            if (prc < 0) return 2;
            if (prc > 0) continue;
            if (arg[0] != '-' && !in_h5 && !in_wfx) {
                if (is_h5_path_like(arg)) in_h5 = arg;
                else in_wfx = arg;
            } else {
                fprintf(stderr, "ERROR: unknown or incomplete option %s\n", arg);
                return 2;
            }
        }
    }

    if (legacy_mask != 0 && !aim_has_legacy_literature()) {
        fprintf(stderr, "ERROR: --legacy literature comparisons require -DAIM_ENABLE_LEGACY_LITERATURE=ON at build time.\n");
        return 2;
    }
    (void)mc_iqa_product; /* read only by the legacy comparators */
    if (selector_id) {
        aim_selector_info selector;
        if (aim_selector_get(aim_selector_find(selector_id), &selector) != AIM_OK) {
            fprintf(stderr, "ERROR: unknown basin selector %s\n", selector_id);
            return 2;
        }
        if (strcmp(selector_id, "gamma_MC_lab") == 0 || strcmp(selector_id, "gamma_mc_rel_lab") == 0) {
            fprintf(stderr, "ERROR: %s is the field of a state with quantum species; use the command mc\n", selector_id);
            return 2;
        }
        if (selector.tier != AIM_TIER_GREEN && strcmp(selector_id, "J0_space") != 0) {
            fprintf(stderr, "ERROR: %s has tier %s (verdict %s) and is unavailable for this basin run\n",
                    selector_id, cli_selector_tier_name(selector.tier), selector.verdict);
            return 2;
        }
    }
    if (!in_wfx && !in_h5) {
        fprintf(stderr, "ERROR: aim run requires an input (--in-wfx, --in-h5, --in, or positional path)\n");
        return 2;
    }
    if (!want_h5 && !want_wfx && !out_h5 && !out_wfx) want_h5 = 1;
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
        if (snprintf(out_h5_buf, sizeof(out_h5_buf), "%s%s", stem, h5_ext) >= (int)sizeof(out_h5_buf)) {
            fprintf(stderr, "ERROR: output H5 path too long\n");
            return 2;
        }
        out_h5 = out_h5_buf;
    }
    if (!out_h5 && diagnostics) {
        int n = snprintf(out_h5_buf, sizeof(out_h5_buf), "%s.diagnostics.aimh5", out_wfx);
        if (n < 0 || (size_t)n >= sizeof(out_h5_buf)) {
            fprintf(stderr, "ERROR: diagnostic AIM-H5 output path is too long\n");
            return 2;
        }
        out_h5 = out_h5_buf;
    }
    if (!out_h5) {
        if (!out_wfx ||
            snprintf(temp_h5_buf, sizeof(temp_h5_buf), "%s.aim_work.%d.aimh5", out_wfx, aim_cli_pid()) >= (int)sizeof(temp_h5_buf)) {
            fprintf(stderr, "ERROR: working H5 path too long\n");
            return 2;
        }
        out_h5 = temp_h5_buf;
        cleanup_temp_h5 = 1;
    }
    if (!cleanup_temp_h5 && is_foreign_existing_file(out_h5)) {
        fprintf(stderr, "ERROR: refusing to overwrite existing non-aim_h5 file %s (a host program's checkpoint?); name an .aimh5 output\n", out_h5);
        return 1;
    }

    if (!aim_has_hdf5()) {
        fprintf(stderr, "ERROR: aim run requires HDF5 support (use aim compute/convert/scene for WFX/JSON/XYZ on non-HDF5 hosts)\n");
        return 1;
    }

    if (cleanup_temp_h5 && !cli_reserve_file(temp_h5_buf)) return 1;
    char xyz_wfx_buf[2048] = {0};
    int cleanup_xyz_wfx = 0;
    if (in_wfx && ends_with_ci(in_wfx, ".xyz")) {
        int n = snprintf(xyz_wfx_buf, sizeof(xyz_wfx_buf), "%s.xyz_seed.%d.wfx", out_h5, aim_cli_pid());
        if (n < 0 || (size_t)n >= sizeof(xyz_wfx_buf) || !cli_reserve_file(xyz_wfx_buf)) {
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
        aim_wfn *wx = aim_wfn_from_xyz_file(NULL, in_wfx, 0, 0, 0, NULL, NULL);
        if (!wx || aim_wfn_write_wfx3(wx, xyz_wfx_buf) != AIM_OK) {
            if (wx) aim_wfn_destroy(wx);
            (void)remove(xyz_wfx_buf);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            fprintf(stderr, "ERROR: failed to build wavefunction from .xyz file %s\n", in_wfx);
            return 1;
        }
        aim_wfn_destroy(wx);
        in_wfx = xyz_wfx_buf;
        cleanup_xyz_wfx = 1;
    }

    int32_t rc = AIM_OK;
    /* A Molden input that declares its state (--declare-determinant) is converted first, with the declaration, to a WFX of its own beside
     * the output; without a declaration the import reads the Molden file where it stands (aim_wfx_read_raw_file_buf) */
    char molden_wfx_buf[2048] = {0};
    const char *molden_orig = NULL;
    if (declare_determinant != AIM_MOLDEN_DECLARE_NONE) {
        if (!in_wfx || !aim_is_molden_file(in_wfx)) {
            fprintf(stderr, "ERROR: --declare-determinant applies to a Molden input (.molden, .molden.input, or a first line [Molden Format])\n");
            if (cleanup_xyz_wfx) (void)remove(xyz_wfx_buf);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 2;
        }
        const int mn = snprintf(molden_wfx_buf, sizeof(molden_wfx_buf), "%s.molden_seed.%d.wfx", out_h5, aim_cli_pid());
        aim_molden_options mopt;
        memset(&mopt, 0, sizeof(mopt));
        mopt.declare_determinant = declare_determinant;
        rc = (mn < 0 || (size_t)mn >= sizeof(molden_wfx_buf) || !cli_reserve_file(molden_wfx_buf)) ? AIM_ERR_IO
             : aim_molden_to_wfx(in_wfx, molden_wfx_buf, &mopt, NULL);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: the Molden file %s is not imported (rc=%d)\n", in_wfx, (int)rc);
            cli_print_error_detail();
            if (molden_wfx_buf[0]) (void)remove(molden_wfx_buf);
            if (cleanup_xyz_wfx) (void)remove(xyz_wfx_buf);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
        molden_orig = in_wfx;
        in_wfx = molden_wfx_buf;
    }
    if (in_wfx && !molden_orig && aim_is_molden_file(in_wfx) && !file_exists_nonempty(in_wfx)) {
        fprintf(stderr, "ERROR: the Molden file %s does not exist (a Molden file is only read, never written)\n", in_wfx);
        if (cleanup_xyz_wfx) (void)remove(xyz_wfx_buf);
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        return 1;
    }
    if (in_h5 && file_exists_nonempty(in_h5) && aim_is_h5_file(in_h5)) {
        rc = copy_file_bytes(in_h5, out_h5);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: failed to copy %s -> %s (rc=%d)\n", in_h5, out_h5, (int)rc);
            if (molden_wfx_buf[0]) (void)remove(molden_wfx_buf);
            if (cleanup_xyz_wfx) (void)remove(xyz_wfx_buf);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
    } else if (in_wfx && file_exists_nonempty(in_wfx)) {
        rc = aim_wfx_to_h5(in_wfx, out_h5);
        if (molden_wfx_buf[0]) {
            (void)remove(molden_wfx_buf);
            in_wfx = molden_orig; /* the name of the file the user gave, for what follows */
        }
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_wfx_to_h5(%s -> %s) failed (rc=%d)\n", in_wfx, out_h5, (int)rc);
            cli_print_error_detail();
            if (cleanup_xyz_wfx) (void)remove(xyz_wfx_buf);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
        if (in_wfx && aim_is_molden_file(in_wfx)) cli_print_import_line(out_h5);
        if (in_h5 && !file_exists_nonempty(in_h5)) {
            rc = copy_file_bytes(out_h5, in_h5);
            if (rc != AIM_OK) {
                fprintf(stderr, "ERROR: failed to populate %s (rc=%d)\n", in_h5, (int)rc);
                if (cleanup_xyz_wfx) (void)remove(xyz_wfx_buf);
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
        if (cleanup_xyz_wfx) (void)remove(xyz_wfx_buf);
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        return 1;
    }
    if (cleanup_xyz_wfx) {
        (void)remove(xyz_wfx_buf);
        in_wfx = NULL;
    }

    if (in_wfx && !file_exists_nonempty(in_wfx)) {
        rc = aim_h5_to_wfx(out_h5, in_wfx);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_h5_to_wfx(%s -> %s) failed (rc=%d)\n", out_h5, in_wfx, (int)rc);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
    }

    print_cost_notice(&env_caps, suppress_cost);
    (void)df_mode;
    (void)df_opt;
    (void)has_df_opt;
    aim_ctx *ctx = cli_ctx_create_with_bag(n_threads, explicit_threads, bag);
    if (!ctx) {
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        return 1;
    }
    if (cli_symmetry_flags_conflict(ctx)) {
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        aim_ctx_destroy(ctx);
        return 2;
    }
    if (!bie_explicit && aim_ctx_param_is_set(ctx, aim_param_find("basin.bie_mode"))) {
        char iq_buf[16] = {0};
        if (aim_ctx_get_param_str(ctx, "basin.bie_mode", iq_buf, (int32_t)sizeof(iq_buf)) == AIM_OK) {
            if (strcmp(iq_buf, "on") == 0) bie_mode = AIM_H5_BIE_ON;
            else if (strcmp(iq_buf, "off") == 0) bie_mode = AIM_H5_BIE_OFF;
            else bie_mode = AIM_H5_BIE_AUTO;
        }
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.scale_factor"))) {
        (void)aim_ctx_get_param_f64(ctx, "basin.scale_factor", &options.scale_factor);
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.density_cutoff"))) {
        (void)aim_ctx_get_param_f64(ctx, "basin.density_cutoff", &options.density_cutoff);
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.population_tolerance"))) {
        (void)aim_ctx_get_param_f64(ctx, "basin.population_tolerance", &options.population_tolerance);
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.c1_symmetry"))) {
        int64_t bv = 0;
        if (aim_ctx_get_param_i64(ctx, "basin.c1_symmetry", &bv) == AIM_OK) options.force_c1_symmetry = bv ? 1 : 0;
    }

    cli_progress_state prog;
    cli_progress_init(&prog, prog_mode, show_eta);
    if (prog.mode != CLI_PROG_OFF) {
        const char *bie_label = (bie_mode == AIM_H5_BIE_OFF) ? "off"
                              : (bie_mode == AIM_H5_BIE_ON) ? "on" : "auto";
        char ints_label[12];
        if (ints_mode < 0) snprintf(ints_label, sizeof(ints_label), "auto");
        else snprintf(ints_label, sizeof(ints_label), "%d", (int)ints_mode);
        fprintf(stderr, "aim %s | %s -> %s (threads=%d, bie=%s, ints=%s)\n",
                aim_version_string(),
                in_h5 ? in_h5 : in_wfx, cleanup_temp_h5 ? out_wfx : out_h5,
                (int)aim_ctx_num_threads(ctx), bie_label, ints_label);
        fflush(stderr);
        (void)aim_ctx_set_progress(ctx, cli_progress_callback, &prog);
    }

    struct timespec t0, t1;
    aim_now_ts(&t0);
    int32_t ncps = 0, nat = 0;
    options.compute_bie = bie_mode;
    options.populate_integrals = ints_mode;
    if (options.scale_factor <= 0.0) options.scale_factor = 1.0;
    aim_h5_selector_report selector = {0};
    int32_t run_rc = aim_h5_run_project_selected(ctx, out_h5, &options, selector_id, &selector, &ncps, &nat);
    aim_now_ts(&t1);
    cli_progress_finish(&prog);
    if (run_rc == AIM_ERR_CONVERGE) {
        /* a run that ends unconverged keeps the reason: it is what the file lacks when it is incomplete */
        const char *why = aim_last_error_detail();
        if (why && *why) fprintf(stderr, "WARNING: the basin run did not converge: %s\n", why);
    }

    if (run_rc == AIM_ERR_UNSUPPORTED) {
        aim_cli_summary refusal;
        if (collect_refusal_summary(out_h5, run_rc, &refusal) == AIM_OK) {
            /* K3: the density has no isolated attractor, hence no basin. Say why, in the terminal, the JSON and the
             * file status, and do not read the absence of a basin table as a molecule of N = 0. */
            refusal.wall_sec = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
            fprintf(stderr, "REFUSED [%s]: %s\n", refusal.refusal_code, refusal.refusal_reason);
            if (strcmp(refusal.refusal_code, "canonical_bie_unsupported") == 0) cli_print_pair_reason(out_h5);
            printf("REFUSED %s (run_rc=%d code=%s degenerate_points=%d CPs=%d (%d,%d,%d,%d chi=%d) basins=none)\n",
                   cleanup_temp_h5 ? out_wfx : out_h5, (int)run_rc, refusal.refusal_code,
                   (int)refusal.refusal_degenerate_points, (int)refusal.ncps,
                   (int)refusal.counts_nbrc[0], (int)refusal.counts_nbrc[1], (int)refusal.counts_nbrc[2],
                   (int)refusal.counts_nbrc[3], (int)refusal.euler);
            int jrc = AIM_OK;
            if (json_path && *json_path) {
                jrc = write_run_json(json_path, in_wfx, in_h5, cleanup_temp_h5 ? NULL : out_h5, NULL,
                                     bie_mode, ints_mode, &refusal, &selector, diagnostics);
                if (jrc != AIM_OK) fprintf(stderr, "ERROR: failed to write %s (rc=%d)\n", json_path, (int)jrc);
            }
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            aim_ctx_destroy(ctx);
            return jrc != AIM_OK ? 1 : 2;
        }
    }
    if (run_rc != AIM_OK && run_rc != AIM_ERR_CONVERGE) {
        fprintf(stderr, "ERROR: basin run with selector %s failed for %s (rc=%d)\n",
                selector_id ? selector_id : "auto", out_h5, (int)run_rc);
        if (run_rc == AIM_ERR_UNSUPPORTED) cli_print_pair_reason(out_h5);
        if (cleanup_temp_h5) (void)remove(temp_h5_buf);
        aim_ctx_destroy(ctx);
        return 1;
    }
    cli_print_symmetry_summary(out_h5);
    cli_print_route_notice(out_h5);
    if (diagnostics) {
        (void)aim_ctx_set_progress(ctx, NULL, NULL);
        aim_h5_diagnostics_options diagnostic_options = {0};
        diagnostic_options.components = diagnostics;
        diagnostic_options.stored_boundary_motion = diagnostic_boundary;
        rc = aim_h5_run_project_diagnostics(ctx, out_h5, &diagnostic_options);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: writing the requested diagnostics to %s failed (rc=%d)\n", out_h5, (int)rc);
            aim_ctx_destroy(ctx);
            return 1;
        }
    }
    aim_ctx_destroy(ctx);

#ifdef AIM_ENABLE_LEGACY_LITERATURE
    if ((legacy_mask & 7) != 0) {
        int32_t leg_nat = 0, leg_has_bie = 0;
        int32_t qrc = aim_h5_read_basins(out_h5, &leg_nat, &leg_has_bie, 0, NULL, NULL);
        if (qrc != AIM_OK || leg_nat <= 0) {
            fprintf(stderr, "ERROR: reading canonical basins from %s failed for --legacy (rc=%d)\n",
                    out_h5, (int)qrc);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
        aim_atom_result *leg_atoms = (aim_atom_result *)calloc((size_t)leg_nat, sizeof(*leg_atoms));
        aim_legacy_bader_reconcile *bader = (legacy_mask & 1)
            ? (aim_legacy_bader_reconcile *)calloc((size_t)leg_nat, sizeof(*bader)) : NULL;
        aim_legacy_oviedo_reconcile *oviedo = (legacy_mask & 2)
            ? (aim_legacy_oviedo_reconcile *)calloc((size_t)leg_nat, sizeof(*oviedo)) : NULL;
        aim_legacy_keith_reconcile *keith = (legacy_mask & 4)
            ? (aim_legacy_keith_reconcile *)calloc((size_t)leg_nat, sizeof(*keith)) : NULL;
        double *e_intra = (legacy_mask & 2) ? (double *)calloc((size_t)leg_nat, sizeof(double)) : NULL;
        double *e_inter = (legacy_mask & 2)
            ? (double *)calloc((size_t)leg_nat * (size_t)leg_nat, sizeof(double)) : NULL;
        int alloc_ok = leg_atoms && (!(legacy_mask & 1) || bader) &&
                       (!(legacy_mask & 2) || (oviedo && e_intra && e_inter)) &&
                       (!(legacy_mask & 4) || keith);
        int32_t lrc = alloc_ok
            ? aim_h5_read_basins(out_h5, &leg_nat, &leg_has_bie, leg_nat, leg_atoms, NULL)
            : AIM_ERR_NOMEM;
        int have_bader = 0, have_oviedo = 0, have_keith = 0;
        if (lrc == AIM_OK && (legacy_mask & 1)) {
            lrc = aim_legacy_reconcile_bader(1, leg_nat, leg_atoms, bader);
            if (lrc == AIM_OK) have_bader = 1;
        }
        if (lrc == AIM_OK && (legacy_mask & 2)) {
            int32_t ir1 = 0, ic1 = 0, ir2 = 0, ic2 = 0;
            if (!leg_has_bie ||
                aim_h5_read_bie_matrix(out_h5, "e_intra", &ir1, &ic1, (size_t)leg_nat, e_intra) != AIM_OK ||
                aim_h5_read_bie_matrix(out_h5, "e_inter", &ir2, &ic2, (size_t)leg_nat * (size_t)leg_nat, e_inter) != AIM_OK ||
                ir1 != leg_nat || ic1 != 1 || ir2 != leg_nat || ic2 != leg_nat) {
                fprintf(stderr, "ERROR: --legacy oviedo-iqa requires matching /aim/bie datasets (run with --bie on)\n");
                lrc = AIM_ERR_UNSUPPORTED;
            } else {
                lrc = aim_legacy_reconcile_oviedo(1, leg_nat, leg_atoms, e_intra, e_inter, oviedo);
                if (lrc == AIM_OK) have_oviedo = 1;
            }
        }
        if (lrc == AIM_OK && (legacy_mask & 4)) {
            lrc = aim_legacy_reconcile_keith(1, leg_nat, leg_atoms, NULL, 0, NULL, keith);
            if (lrc == AIM_OK) have_keith = 1;
        }
        if (lrc == AIM_OK && !cleanup_temp_h5 && aim_has_hdf5()) {
            lrc = aim_legacy_write_h5(1, out_h5, leg_nat,
                                      have_bader ? bader : NULL,
                                      have_oviedo ? oviedo : NULL,
                                      have_keith ? keith : NULL);
        }
        if (lrc == AIM_OK) {
            if (have_bader) {
                double s_vir = 0.0, s_bie = 0.0, s_def = 0.0;
                for (int32_t a = 0; a < leg_nat; ++a) {
                    s_vir += bader[a].E_virial_assumed;
                    s_bie += bader[a].E_bie_canonical;
                    s_def += bader[a].virial_defect;
                }
                printf("LEGACY_BADER_VIRIAL basins=%d sum_E_virial=%.9f sum_E_bie=%.9f virial_defect=%.6g\n",
                       (int)leg_nat, s_vir, s_bie, s_def);
            }
            if (have_oviedo) {
                double s_eff = 0.0, s_bie = 0.0, max_dv = 0.0;
                for (int32_t a = 0; a < leg_nat; ++a) {
                    s_eff += oviedo[a].E_eff_oviedo;
                    s_bie += oviedo[a].E_bie_canonical;
                    if (fabs(oviedo[a].dV_maxwell_surface) > max_dv) max_dv = fabs(oviedo[a].dV_maxwell_surface);
                }
                printf("LEGACY_OVIEDO_IQA basins=%d sum_E_eff=%.9f sum_E_bie=%.9f max_abs_dV_surf=%.6g\n",
                       (int)leg_nat, s_eff, s_bie, max_dv);
            }
            if (have_keith) {
                double s_ct[3] = {0.0, 0.0, 0.0}, s_bf[3] = {0.0, 0.0, 0.0};
                for (int32_t a = 0; a < leg_nat; ++a) {
                    for (int k = 0; k < 3; ++k) {
                        s_ct[k] += keith[a].mu_ct_legacy[k];
                        s_bf[k] += keith[a].mu_bond_flux_aim[k];
                    }
                }
                printf("LEGACY_KEITH_DIPOLE basins=%d sum_mu_ct=(%.6f,%.6f,%.6f) sum_mu_bond_flux=(%.6f,%.6f,%.6f)\n",
                       (int)leg_nat, s_ct[0], s_ct[1], s_ct[2], s_bf[0], s_bf[1], s_bf[2]);
            }
        } else {
            fprintf(stderr, "ERROR: --legacy reconciliation failed (rc=%d)\n", (int)lrc);
        }
        free(e_inter); free(e_intra); free(keith); free(oviedo); free(bader); free(leg_atoms);
        if (lrc != AIM_OK) {
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
    }
    if ((legacy_mask & 8) != 0) {
        /* Shahbazian's MC-IQA of the species state in the input, on its own basins of Gamma_MC; the tables go to the legacy group of the run */
        const char *mc_path = (in_wfx && *in_wfx && file_exists_nonempty(in_wfx)) ? in_wfx : in_h5;
        int32_t mrc = AIM_OK;
        aim_mc_state *mcs = mc_path ? aim_mc_state_load_file(mc_path, &mrc) : NULL;
        if (!mcs) {
            fprintf(stderr, "ERROR: --legacy mc-iqa needs a multicomponent state (<Non-BO Quantum Species>) in %s (rc=%d)\n", mc_path ? mc_path : "(no input)", (int)mrc);
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
        char mc_sha[65] = {0};
        (void)aim_sha256_file_hex(mc_path, mc_sha);
        aim_legacy_mc_iqa_options mo;
        memset(&mo, 0, sizeof(mo));
        mo.declare_hartree_product = mc_iqa_product;
        mo.provenance_program = "aim run --legacy mc-iqa";
        mo.provenance_method = mc_iqa_product ? "state of the input file; pair sectors without data declared Hartree products" : "state of the input file; pair sectors from the file";
        mo.provenance_file = mc_path;
        mo.provenance_sha256 = mc_sha;
        aim_ctx *mctx = aim_ctx_create(AIM_EXEC_OSTHREAD, explicit_threads ? n_threads : 0);
        aim_legacy_mc_iqa_result mr;
        mrc = aim_legacy_reconcile_mc_iqa(1, mctx, mcs, &mo, &mr);
        if (mrc == AIM_OK || mrc == AIM_ERR_CONVERGE) {
            double max_de = 0.0;
            for (int32_t b = 0; b < mr.n_basins; ++b)
                if (fabs(mr.basins[b].E_effective_minus_bie_ha) > max_de) max_de = fabs(mr.basins[b].E_effective_minus_bie_ha);
            printf("LEGACY_MC_IQA basins=%d components=%d sectors=%d E_total=%.9f E_reference=%.9f closure=%.3e sum_E_eff=%.9f sum_E_bie=%.9f max_abs_dE_vs_bie=%.3e T_sum_rule_max=%.3e\n",
                   (int)mr.n_basins, (int)mr.n_components, (int)mr.n_sectors, mr.E_total_ha, mr.E_reference_ha, mr.closure_residual_ha,
                   mr.E_total_effective_ha, mr.E_bie_total_ha, max_de, mr.T_sum_rule_max_abs_residual_ha);
            printf("LEGACY_MC_IQA_BIE partition=%s status=%s reference=%.9f closure=%+.3e estimate=%.2e sum_E_eff_minus_sum_E_bie=%+.3e\n", mr.bie_partition,
                   mr.bie_status_code[0] ? mr.bie_status_code : "ok", mr.bie_reference_ha, mr.bie_closure_residual_ha, mr.bie_estimate_ha, mr.bie_sum_difference_ha);
            if (!cleanup_temp_h5 && aim_has_hdf5()) {
                const int32_t wrc = aim_legacy_write_mc_iqa_h5(1, out_h5, &mr);
                if (wrc != AIM_OK) fprintf(stderr, "WARNING: writing /aim/legacy_literature/shahbazian_mc_iqa to %s failed (rc=%d)\n", out_h5, (int)wrc);
            }
        } else {
            fprintf(stderr, "REFUSED mc-iqa [%s]: %s\n", mr.refusal_code, mr.refusal_reason);
            if (strcmp(mr.refusal_code, "mc_iqa_pair_sector_absent") == 0)
                fprintf(stderr, "  for a state that is a Hartree product of distinguishable components, pass --mc-iqa-hartree-product\n");
        }
        aim_legacy_mc_iqa_result_free(&mr);
        if (mctx) aim_ctx_destroy(mctx);
        aim_mc_state_destroy(mcs);
        if (mrc != AIM_OK && mrc != AIM_ERR_CONVERGE) {
            if (cleanup_temp_h5) (void)remove(temp_h5_buf);
            return 1;
        }
    }
#endif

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
        fprintf(stderr, "ERROR: verification failed for %s (rc=%d); the run itself ended with status %d%s\n",
                out_h5, (int)rc, (int)run_rc,
                run_rc == AIM_ERR_CONVERGE ? " (the reason is the WARNING above; a tighter --pop-tol and --energy-tol often closes a four-component run)" : "");
        return 1;
    }
    sum.wall_sec = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);

    printf("FILE %s (run_rc=%d libver=(%d,%d) wall=%.2fs)\n",
           cleanup_temp_h5 ? out_wfx : out_h5, (int)run_rc, (int)sum.lv_lo, (int)sum.lv_hi, sum.wall_sec);
    printf("SELECTOR requested=%s effective=%s frame=%s tier=%s representation=%s",
           selector.requested_id, selector.effective_id, selector.slice_frame,
           cli_selector_tier_name(selector.tier), selector.representation_id);
    for (int k = 0; k < 5; ++k) printf(" M%d=%s", k + 1, cli_selector_mark_name(selector.registry_marks[k]));
    if (selector.descriptor_id[0]) printf(" descriptor=%s", selector.descriptor_id);
    if (selector.rho_alias_to_J0_space) printf(" rho_alias_to_J0_space=true");
    putchar('\n');
    if (diagnostics) printf("DIAGNOSTICS %s group=/aim/diagnostics components=%u\n", out_h5, (unsigned)diagnostics);
    print_mol_line("root", &sum);
    print_multinuclear(&sum);
    if ((sum.eval_mode == AIM_DF_MODE_ONLY || sum.research_grade == 0) && !sum.has_route) {
        fprintf(stderr,
                "NOTICE [CARTOON MODE]: eval_mode=df_only research_grade=0 (pure Gaussian DF; excluded from --audit/--qc-energy).\n");
        fflush(stderr);
    }

    if (json_path && *json_path) {
        rc = write_run_json(json_path, in_wfx, in_h5, cleanup_temp_h5 ? NULL : out_h5, out_wfx,
                            bie_mode, ints_mode, &sum, &selector, diagnostics);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: failed to write %s (rc=%d)\n", json_path, (int)rc);
            return 1;
        }
    }
    return 0;
}

static int cmd_run(int argc, char **argv)
{
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    int rc = cmd_run_with_bag(argc, argv, &bag);
    cli_param_bag_free(&bag);
    return rc;
}

static int cmd_bundle(int argc, char **argv)
{
    if (argc < 8 || ((argc - 4) % 4 != 0)) {
        fprintf(stderr, "ERROR: bad bundle arguments\n");
        return 2;
    }
    const char *h5 = argv[2];
    const char *title = argv[3];
    int nmols = (argc - 4) / 4;
    /* The BIE mode (off|on|auto or 0|1|2) and the integrals mode (0|1|2) of every molecule are read before any file is
     * created: a typo in the last molecule must not leave a bundle of the others, and a mode that is not one of the
     * documented values is an error, never another mode. */
    for (int k = 0; k < nmols; ++k) {
        const char *mid = argv[4 + 4 * k + 0];
        const char *bie_arg = argv[4 + 4 * k + 2];
        const char *ints_arg = argv[4 + 4 * k + 3];
        int32_t mode = 0;
        if (!parse_bie_arg(bie_arg, &mode)) {
            fprintf(stderr, "ERROR: bundle molecule %s: BIE mode '%s' is not off, on, auto, 0, 1 or 2\n", mid, bie_arg);
            return 2;
        }
        if (!cli_parse_int_range(ints_arg, 0, 2, &mode)) {
            fprintf(stderr, "ERROR: bundle molecule %s: integrals mode '%s' is not 0, 1 or 2\n", mid, ints_arg);
            return 2;
        }
    }
    if (aim_h5_project_create(h5, title) != AIM_OK) {
        fprintf(stderr, "ERROR: aim_h5_project_create(%s) failed\n", h5);
        return 1;
    }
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
    cli_progress_state prog;
    cli_progress_init(&prog, CLI_PROG_AUTO, 1);
    if (prog.mode != CLI_PROG_OFF) {
        (void)aim_ctx_set_progress(ctx, cli_progress_callback, &prog);
    }
    int exit_rc = 0;
    for (int k = 0; k < nmols && exit_rc == 0; ++k) {
        const char *mid = argv[4 + 4 * k + 0];
        if (prog.mode != CLI_PROG_OFF) {
            fprintf(stderr, "bundle %s [%d/%d] %s\n", h5, k + 1, nmols, mid);
            fflush(stderr);
        }
        int32_t do_bie = AIM_H5_BIE_AUTO, do_ints = 0;
        (void)parse_bie_arg(argv[4 + 4 * k + 2], &do_bie);                 /* both read and checked above */
        (void)cli_parse_int_range(argv[4 + 4 * k + 3], 0, 2, &do_ints);
        char spec[2048];
        if (snprintf(spec, sizeof(spec), "%s#%s", h5, mid) >= (int)sizeof(spec)) {
            exit_rc = 1;
            break;
        }
        int32_t ncps = 0, nat = 0;
        int32_t rrc = aim_h5_run_project(ctx, spec, do_bie, do_ints, &ncps, &nat);
        cli_progress_finish(&prog);
        if (rrc != AIM_OK && rrc != AIM_ERR_CONVERGE) {
            fprintf(stderr, "ERROR: aim_h5_run_project(%s) rc=%d\n", spec, (int)rrc);
            cli_print_error_detail();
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
        print_multinuclear(&sum);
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

/* Multiwfn reads the total energy and the virial ratio of a WFX file without asking whether they are there, and stops at the end of
 * the file when they are not. A converted file that names no energy is given AIM's own, computed from the orbitals, where AIM evaluates the
 * Hamiltonian of the state and has its pair density. <AIM Computed Energy> marks both numbers as AIM's, so that no later step takes them for the energy
 * of the source program (aim_h5_wfx.c leaves them out of a container). Otherwise the file is left as it is and the reason is printed. */
static int32_t cli_wfx_add_energy(const char *path)
{
    static const char end_tag[] = "<End of WFX File>";
    FILE *fp = fopen(path, "rb");
    if (!fp) return AIM_ERR_IO;
    long size = fseek(fp, 0, SEEK_END) == 0 ? ftell(fp) : -1;
    char *text = size >= 0 && fseek(fp, 0, SEEK_SET) == 0 ? (char *)malloc((size_t)size + 1u) : NULL;
    const int read_ok = text && fread(text, 1, (size_t)size, fp) == (size_t)size;
    (void)fclose(fp);
    if (!read_ok) {
        free(text);
        return AIM_ERR_IO;
    }
    text[size] = '\0';
    char *end = strstr(text, end_tag);
    if (end) { /* these come from the source or not at all; a value is never made up for them */
        static const char *const required[] = {"Nuclear Names", "Atomic Numbers", "Number of Alpha Electrons", "Number of Beta Electrons",
                                               "Molecular Orbital Energies", "Molecular Orbital Spin Types"};
        int missing = 0;
        for (size_t i = 0; i < sizeof(required) / sizeof(required[0]); ++i) {
            char tag[64];
            (void)snprintf(tag, sizeof(tag), "<%s>", required[i]);
            if (strstr(text, tag)) continue;
            printf("%s%s", missing++ ? ", " : "NOTE: the source does not give sections that Multiwfn requires: ", tag);
        }
        if (missing) printf("\n");
    }
    if (!end || strstr(text, "<Energy = T + Vne + Vee + Vnn>") || strstr(text, "<Virial Ratio (-V/T)>")) {
        free(text);
        return AIM_OK;
    }
    const char *why = "AIM cannot evaluate the energy of this state";
    aim_energy_breakdown e;
    memset(&e, 0, sizeof(e));
    int have = 0;
    char reason[96] = "";
    /* several states or frames in one file: no single energy belongs to it */
    if (!strstr(text, "<State Specific 1-RDMs>") && !strstr(text, "<Time-Dependent Wavefunction Frames>")) {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
        aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
        if (w && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) != 0) {
            why = strcmp(reason, "molden_no_method_record") == 0
                      ? "the file does not say that its state is Hartree-Fock; if it is, convert with --declare-determinant hf"
                      : "the state has no pair density";
        } else if (w && aim_wfn_one_electron_operator_evaluated(w, NULL, 0) == 1 && aim_recompute_total_energy(ctx, w, NULL, &e) == AIM_OK) {
            have = isfinite(e.e_total) && isfinite(e.e_kinetic) && e.e_kinetic > 0.0 && e.e_uniform_electric == 0.0 && e.n_external_charges == 0;
        }
        if (w) aim_wfn_destroy(w);
        if (ctx) aim_ctx_destroy(ctx);
    }
    int32_t rc = AIM_OK;
    if (!have) {
        printf("NOTE: %s has no total energy or virial ratio, which Multiwfn requires: %s\n", path, why);
    } else {
        char stage[2048];
        const int n = snprintf(stage, sizeof(stage), "%s.energy.%d", path, aim_cli_pid());
        if (n < 0 || (size_t)n >= sizeof(stage) || !cli_reserve_file(stage)) {
            free(text);
            return AIM_ERR_IO;
        }
        fp = fopen(stage, "wb");
        int ok = fp != NULL;
        if (fp) {
            ok = fwrite(text, 1, (size_t)(end - text), fp) == (size_t)(end - text) &&
                 fprintf(fp, "<Energy = T + Vne + Vee + Vnn>\n %.16e\n</Energy = T + Vne + Vee + Vnn>\n"
                             "<Virial Ratio (-V/T)>\n %.16e\n</Virial Ratio (-V/T)>\n<AIM Computed Energy>\n 1\n</AIM Computed Energy>\n",
                         e.e_total, (e.e_kinetic - e.e_total) / e.e_kinetic) > 0 &&
                 fputs(end, fp) >= 0;
            if (fclose(fp) != 0) ok = 0;
        }
        if (ok) ok = aim_cli_replace_file(stage, path) == AIM_OK;
        if (!ok) {
            (void)remove(stage);
            rc = AIM_ERR_IO;
        }
    }
    free(text);
    return rc;
}

static int cmd_convert(int argc, char **argv)
{
    int32_t declare = AIM_MOLDEN_DECLARE_NONE;
    if (argc == 6 && strcmp(argv[4], "--declare-determinant") == 0) {
        if (!cli_parse_declaration(argv[5], &declare)) {
            fprintf(stderr, "ERROR: --declare-determinant takes hf (the state is one Hartree-Fock determinant)\n");
            return 2;
        }
        argc = 4;
    }
    if (argc != 4) {
        fprintf(stderr, "ERROR: usage: %s convert <src> <dst> [--declare-determinant hf]\n", AIM_CLI_NAME);
        return 2;
    }
    const char *src = argv[2], *dst = argv[3];
    if (declare != AIM_MOLDEN_DECLARE_NONE) {
        /* a Molden file with its state declared: converted to a WFX of its own first, which the container conversion reads */
        if (!aim_is_molden_file(src)) {
            fprintf(stderr, "ERROR: --declare-determinant applies to a Molden input (.molden, .molden.input, or a first line [Molden Format])\n");
            return 2;
        }
        char tmp_wfx[2048];
        const int tn = snprintf(tmp_wfx, sizeof(tmp_wfx), "%s.molden_conv.%d.wfx", dst, aim_cli_pid());
        aim_molden_options mopt;
        memset(&mopt, 0, sizeof(mopt));
        mopt.declare_determinant = declare;
        int32_t crc = (tn < 0 || (size_t)tn >= sizeof(tmp_wfx) || !cli_reserve_file(tmp_wfx)) ? AIM_ERR_IO
                      : aim_molden_to_wfx(src, tmp_wfx, &mopt, NULL);
        if (crc == AIM_OK) crc = aim_convert_container(tmp_wfx, dst);
        if (crc == AIM_OK && ends_with_ci(dst, ".wfx")) crc = cli_wfx_add_energy(dst);
        (void)remove(tmp_wfx);
        if (crc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_convert_container(%s -> %s) rc=%d\n", src, dst, (int)crc);
            cli_print_error_detail();
            return 1;
        }
        printf("CONVERTED %s -> %s\n", src, dst);
        return 0;
    }
    if (ends_with_ci(src, ".xyz")) {
        aim_wfn *wx = aim_wfn_from_xyz_file(NULL, src, 0, 0, 0, NULL, NULL);
        if (!wx) {
            fprintf(stderr, "ERROR: failed to build wavefunction from %s\n", src);
            return 1;
        }
        char tmp_wfx[2048];
        int n = snprintf(tmp_wfx, sizeof(tmp_wfx), "%s.xyz_conv.%d.wfx", dst, aim_cli_pid());
        if (n < 0 || (size_t)n >= sizeof(tmp_wfx) || !cli_reserve_file(tmp_wfx)) {
            aim_wfn_destroy(wx);
            return 1;
        }
        int32_t rc = aim_wfn_write_wfx3(wx, tmp_wfx);
        aim_wfn_destroy(wx);
        if (rc == AIM_OK) rc = aim_convert_container(tmp_wfx, dst);
        if (rc == AIM_OK && ends_with_ci(dst, ".wfx")) rc = cli_wfx_add_energy(dst);
        (void)remove(tmp_wfx);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: aim_convert_container(%s -> %s) rc=%d\n", src, dst, (int)rc);
            cli_print_error_detail();
            return 1;
        }
        printf("CONVERTED %s -> %s\n", src, dst);
        return 0;
    }

    int32_t rc = aim_convert_container(src, dst);
    if (rc == AIM_OK && ends_with_ci(dst, ".wfx") && !ends_with_ci(src, ".wfx")) rc = cli_wfx_add_energy(dst); /* a WFX is copied as it is */
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: aim_convert_container(%s -> %s) rc=%d\n", src, dst, (int)rc);
        cli_print_error_detail();
        return 1;
    }
    printf("CONVERTED %s -> %s\n", src, dst);
    return 0;
}

typedef struct cli_spinor_state {
    int32_t state, source_root, source_symmetry, n_spinors, n_centers;
    char kind[64];
    double electrons, trace;
} cli_spinor_state;

static int32_t cli_spinor_state_info(const aim_wfx_4c_density *d, cli_spinor_state *info)
{
    aim_density_source source = {0};
    int32_t rc = aim_wfx_4c_density_get_state(d, &info->state, info->kind, sizeof(info->kind),
                                               &info->source_root, &info->source_symmetry,
                                               &info->electrons, &info->trace);
    if (rc == AIM_OK) rc = aim_wfx_4c_density_get_rdm(d, &info->n_spinors, 0, NULL, NULL);
    if (rc == AIM_OK) rc = aim_wfx_4c_density_as_source(d, &source);
    if (rc == AIM_OK) info->n_centers = source.n_centers;
    return rc;
}

static double cli_ctx_param_f64_or(const aim_ctx *ctx, const char *key, double fallback)
{
    double v = fallback;
    if (ctx && aim_ctx_get_param_f64(ctx, key, &v) == AIM_OK && isfinite(v)) return v;
    return fallback;
}

static int cli_audit_energy(
    const aim_ctx *vctx, double basin_energy, double ref_energy, int32_t nat, const char *reference)
{
    /* The adaptive basin integration requests a 0.003 hartree absolute energy tolerance per basin. */
    double delta = basin_energy - ref_energy;
    double tolerance = (vctx && aim_ctx_param_is_set(vctx, aim_param_find("verify.audit_energy_tol")))
        ? cli_ctx_param_f64_or(vctx, "verify.audit_energy_tol", 5e-2)
        : (0.003 * nat);
    int ok = isfinite(delta) && fabs(delta) <= tolerance;
    printf(" energy_closure=%s energy_operator=%s E_ref=%.12g dE=%+.6g tol_E=%.6g",
           ok ? "passed" : "failed", reference, ref_energy, delta, tolerance);
    return ok;
}

typedef struct cli_qc_reference {
    double native;
    double molecular_tolerance;
    double regional_tolerance;
    double end_to_end_tolerance;
} cli_qc_reference;

typedef struct cli_qc_energy {
    const char *operator_name;
    uint32_t spinor_operator;  /* zero for the nonrelativistic Coulomb Hamiltonian */
    int native;                /* NATIVE: the operator the host SCF used, from its operator record */
    cli_qc_reference ref;
} cli_qc_energy;

static int cli_parse_qc_reference(char **args, cli_qc_reference *ref)
{
    return cli_parse_real(args[0], &ref->native) &&
           cli_parse_real(args[1], &ref->molecular_tolerance) && ref->molecular_tolerance > 0.0 &&
           cli_parse_real(args[2], &ref->regional_tolerance) && ref->regional_tolerance > 0.0 &&
           cli_parse_real(args[3], &ref->end_to_end_tolerance) && ref->end_to_end_tolerance > 0.0;
}

static int cli_qc_residuals(const cli_qc_reference *ref, double molecular, double regional, double residuals[3])
{
    residuals[0] = molecular - ref->native;
    residuals[1] = regional - molecular;
    residuals[2] = regional - ref->native;
    return isfinite(residuals[0]) && fabs(residuals[0]) <= ref->molecular_tolerance &&
           isfinite(residuals[1]) && fabs(residuals[1]) <= ref->regional_tolerance &&
           isfinite(residuals[2]) && fabs(residuals[2]) <= ref->end_to_end_tolerance;
}

static const char *cli_spinor_energy_operator_name(uint32_t op)
{
    if (op == AIM_4C_BIE_COULOMB) return "DC";
    if (op == AIM_4C_BIE_GAUNT) return "DCG";
    if (op == AIM_4C_BIE_BREIT) return "DCB";
    return NULL;
}

/* Field-free means every applied amplitude is zero: static E, B and A, and every pulse or
 * frequency mode. A gauge origin, the London-orbital flag and zero-amplitude response modes
 * (response-property settings) do not change the ground-state Hamiltonian. */
static int cli_energy_field_free(const aim_wfn *wfn, const aim_wfx_4c_density *d)
{
    aim_em_field_spec em;
    int32_t rc = wfn ? aim_wfn_get_em_field(wfn, &em) : aim_wfx_4c_density_get_em_field(d, &em);
    if (rc != AIM_OK) return 0;
    for (int i = 0; i < 3; ++i) {
        if (em.efield[i] != 0.0 || em.bfield[i] != 0.0) return 0;
        if (em.has_vec_potential && em.vec_potential[i] != 0.0) return 0;
    }
    if (em.n_pulse_modes > 0) {
        aim_em_pulse_mode *modes = (aim_em_pulse_mode *)calloc((size_t)em.n_pulse_modes, sizeof(*modes));
        int32_t nm = 0;
        if (!modes) return 0;
        rc = wfn ? aim_wfn_get_em_pulse_modes(wfn, &nm, em.n_pulse_modes, modes)
                 : aim_wfx_4c_density_get_em_pulse_modes(d, &nm, em.n_pulse_modes, modes);
        int free_of_field = rc == AIM_OK;
        for (int32_t m = 0; m < nm && free_of_field; ++m) {
            for (int i = 0; i < 3; ++i) {
                if (modes[m].e_re[i] != 0.0 || modes[m].e_im[i] != 0.0 || modes[m].b_re[i] != 0.0 ||
                    modes[m].b_im[i] != 0.0 || modes[m].a_re[i] != 0.0 || modes[m].a_im[i] != 0.0) free_of_field = 0;
            }
        }
        free(modes);
        if (!free_of_field) return 0;
    }
    return 1;
}

/* The audit's list of unresolved items: each named once, comma separated, in the order met. A list that does not fit
 * ends in "..." so that the status never reads as complete when it is not. */
static void cli_note_unresolved(char *list, size_t cap, const char *item)
{
    if (!list || cap < 8 || !item || !*item) return;
    const size_t m = strlen(item);
    for (const char *p = list; *p; ) {
        const char *e = strchr(p, ',');
        const size_t len = e ? (size_t)(e - p) : strlen(p);
        if (len == m && memcmp(p, item, m) == 0) return;
        p = e ? e + 1 : p + len;
    }
    const size_t n = strlen(list);
    if (n + m + 5 > cap) {
        if (!strstr(list, "...") && n + 4 <= cap) (void)snprintf(list + n, cap - n, "%s...", n ? "," : "");
        return;
    }
    (void)snprintf(list + n, cap - n, "%s%s", n ? "," : "", item);
}

static void cli_note_unresolved_names(char *list, size_t cap, const char *names)
{
    char one[96];
    for (const char *p = names; p && *p; ) {
        const char *e = strchr(p, ',');
        const size_t len = e ? (size_t)(e - p) : strlen(p);
        if (len > 0 && len < sizeof(one)) {
            memcpy(one, p, len);
            one[len] = '\0';
            cli_note_unresolved(list, cap, one);
        }
        p = e ? e + 1 : p + len;
    }
}

/* The number of quantum species of a multicomponent state, 0 for an electronic-only one: its total energy holds the
 * species' own terms and their coupling with the electrons, which AIM's electronic terms and basin energies do not, until
 * the multicomponent operator is consumed (B21), so no energy comparison with the host's total is made */
static int32_t cli_multicomponent_species(const char *spec)
{
    int32_t n = 0;
    return aim_h5_read_species_count(spec, &n) == AIM_OK && n > 0 ? n : 0;
}

static int cli_multicomponent_terms_unresolved(char *unresolved, size_t unresolved_cap)
{
    printf(" native_terms=unresolved native_terms_reason=multicomponent_operator_not_consumed");
    cli_note_unresolved(unresolved, unresolved_cap, "multicomponent_operator_not_consumed");
    return 1;
}

/* Term-by-term comparison of AIM's molecular terms with the host energy manifest
 * (one_electron, nuclear_repulsion, two_electron, small_small_model), by aim_h5_audit_native_terms: a residual
 * above 1e-6 hartree fails; a nonzero host term AIM does not evaluate, or a term AIM cannot evaluate, leaves the
 * comparison unresolved and names the term. one_electron_reason is non-NULL when the declared Hamiltonian has a
 * one-electron operator AIM does not evaluate (X2C, DKH, ZORA, ECP, ...): that term is then NaN in aim_terms, is not
 * compared and its reason is printed, while the terms AIM does evaluate are compared as usual, so a mismatch there
 * still fails. Every unresolved item is added to the list (the whole comparison, by its reason). Returns 0 when a
 * term fails. */
static int cli_native_term_audit_xc(const char *spec, const double aim_terms[4], double xc_term, double xc_limit,
                                    const char *aim_source, const char *one_electron_reason, char *unresolved,
                                    size_t unresolved_cap)
{
    static const char *const names[4] = {"one_electron", "nuclear_repulsion", "two_electron", "small_small_model"};
    if (cli_multicomponent_species(spec) > 0) return cli_multicomponent_terms_unresolved(unresolved, unresolved_cap);
    aim_native_terms_audit audit;
    if (aim_h5_audit_native_terms_ks(spec, aim_terms, xc_term, xc_limit, one_electron_reason, &audit) != AIM_OK) {
        printf(" native_terms=unresolved native_terms_reason=host_energy_manifest_absent");
        cli_note_unresolved(unresolved, unresolved_cap, "host_energy_manifest_absent");
        return 1;
    }
    if (audit.reason[0]) {
        printf(" native_terms=unresolved native_terms_reason=%s", audit.reason);
        if (isfinite(audit.manifest_total)) printf(" E_manifest=%.12g", audit.manifest_total);
        cli_note_unresolved(unresolved, unresolved_cap, audit.reason);
        return 1;
    }
    printf(" native_terms_source=%s", aim_source);
    for (int q = 0; q < 4; ++q) {
        if (isfinite(audit.residual[q])) printf(" dE_%s=%+.3e", names[q], audit.residual[q]);
    }
    if (isfinite(audit.xc_residual)) printf(" dE_exchange_correlation=%+.3e xc_limit=%.1e", audit.xc_residual, audit.xc_limit);
    if (audit.aim_unavailable[0]) printf(" native_terms_aim_unavailable=%s", audit.aim_unavailable);
    /* one reason key, the reasons joined when more than one term was left uncompared (X2C and density fitting) */
    char reasons[sizeof(audit.one_electron_reason) + sizeof(audit.two_electron_reason) + 4] = "";
    cli_note_unresolved(reasons, sizeof(reasons), audit.one_electron_reason);
    cli_note_unresolved(reasons, sizeof(reasons), audit.two_electron_reason);
    if (reasons[0]) printf(" native_terms_reason=%s", reasons);
    if (audit.approximation[0]) printf(" native_terms_approximation=%s", audit.approximation);
    if (isfinite(audit.approximation_difference)) {
        /* not a residual and not judged: the approximation's own difference, so that it is not hidden */
        printf(" two_electron_approximation_difference=%+.3e", audit.approximation_difference);
    }
    /* the host's own names of every term that was not compared: those AIM could not supply (the two-electron term
     * of a Kohn-Sham state, the one-electron term of an unevaluated operator), the two-electron term of a declared
     * approximation, and the nonzero terms AIM does not evaluate (exchange_correlation, dispersion, ...) */
    char uneval[sizeof(audit.aim_unavailable) + sizeof(audit.unevaluated) + 32] = "";
    cli_note_unresolved_names(uneval, sizeof(uneval), audit.aim_unavailable);
    if (audit.two_electron_reason[0]) cli_note_unresolved(uneval, sizeof(uneval), "two_electron");
    cli_note_unresolved_names(uneval, sizeof(uneval), audit.unevaluated);
    if (uneval[0]) printf(" native_terms_unevaluated=%s", uneval);
    printf(" native_terms=%s", audit.status == AIM_NATIVE_TERMS_FAILED ? "failed"
                              : (audit.status == AIM_NATIVE_TERMS_UNRESOLVED ? "unresolved" : "passed"));
    if (audit.status == AIM_NATIVE_TERMS_UNRESOLVED || audit.status == AIM_NATIVE_TERMS_FAILED) {
        /* a term that was not compared is named by the reason when there is one (the operator, the approximation) */
        if (audit.one_electron_reason[0]) cli_note_unresolved(unresolved, unresolved_cap, audit.one_electron_reason);
        if (audit.two_electron_reason[0]) cli_note_unresolved(unresolved, unresolved_cap, audit.two_electron_reason);
        char rest[sizeof(audit.aim_unavailable)] = "";
        for (const char *p = audit.aim_unavailable; *p; ) {
            const char *e = strchr(p, ',');
            const size_t len = e ? (size_t)(e - p) : strlen(p);
            if (!(audit.one_electron_reason[0] && len == strlen("one_electron") && memcmp(p, "one_electron", len) == 0)) {
                size_t used = strlen(rest);
                (void)snprintf(rest + used, sizeof(rest) - used, "%s%.*s", used ? "," : "", (int)len, p);
            }
            p = e ? e + 1 : p + len;
        }
        cli_note_unresolved_names(unresolved, unresolved_cap, rest);
        cli_note_unresolved_names(unresolved, unresolved_cap, audit.unevaluated);
    }
    return audit.status != AIM_NATIVE_TERMS_FAILED;
}

static int cli_native_term_audit(const char *spec, const double aim_terms[4], const char *aim_source,
                                 const char *one_electron_reason, char *unresolved, size_t unresolved_cap)
{
    return cli_native_term_audit_xc(spec, aim_terms, NAN, 0.0, aim_source, one_electron_reason, unresolved, unresolved_cap);
}

/* A text as one audit token: no blank inside a value */
static void cli_token_text(const char *in, char *out, size_t cap)
{
    size_t k = 0;
    for (; in[k] && k + 1 < cap; ++k) out[k] = isspace((unsigned char)in[k]) ? '_' : in[k];
    out[k] = '\0';
}

/* The one-electron operator of a spinor file that AIM does not evaluate, by the one-electron operator record
 * (CONVENTIONS.md 4.11.15) or, without it, by the declared Hamiltonian: the reason, or NULL when AIM evaluates the
 * operator. The labels of the four-component Dirac family are not among the operators it does not evaluate
 * (aim_4c_mol_ref_1e is that operator), and a two-component label that names none of the families below leaves the
 * term as it was: unavailable, without a reason that would call the operator exotic. */
static const char *cli_spinor_one_electron_reason(const aim_wfx_4c_density *d, const aim_one_electron_operator *record,
                                                  int has_record, char *reason, size_t cap)
{
    static const char *const families[] = {"x2c", "dkh", "zora", "bss", "ecp"};
    if (has_record && strcmp(record->kind, "X2C_ONE_ELECTRON") == 0) {
        (void)snprintf(reason, cap, "host_one_electron_operator_x2c_not_evaluated");
        return reason;
    }
    char named[96];
    if (d && aim_hamiltonian_one_electron_evaluated(d->hamiltonian, NULL, named, sizeof(named)) == 0) {
        for (size_t i = 0; i < sizeof(families) / sizeof(families[0]); ++i) {
            char want[96];
            (void)snprintf(want, sizeof(want), "host_one_electron_operator_%s_not_evaluated", families[i]);
            if (strcmp(named, want) == 0) {
                (void)snprintf(reason, cap, "%s", want);
                return reason;
            }
        }
    }
    return NULL;
}

/* The X2C operator the host declared, by what its SCF used (the variants of one label are different operators) */
static void cli_print_one_electron_operator(const aim_one_electron_operator *record)
{
    if (strcmp(record->kind, "X2C_ONE_ELECTRON") != 0) return;
    printf(" x2c_decoupling=%s x2c_global_picture_change=%d x2c_spin_orbit_screening=%s x2c_nuclear_model=%s"
           " x2c_two_electron_picture_change=%s",
           record->decoupling, (int)record->global_picture_change, record->spin_orbit_screening, record->nuclear_model,
           record->two_electron_picture_change);
}

/* The host's energy manifest, present or not: a cheap read, so that nothing is evaluated for a file that has none */
static int cli_host_manifest_present(const char *spec)
{
    aim_native_energy_terms man;
    const int present = aim_h5_read_native_energy_terms(spec, &man) == AIM_OK && man.n_terms > 0;
    aim_native_energy_terms_free(&man);
    return present;
}

/* Whether the file declares a two-electron approximation (density fitting, ADMM, ...) that AIM does not evaluate */
static int cli_declares_two_electron_approximation(const char *spec)
{
    aim_two_electron_approximation approx;
    return aim_h5_read_two_electron_approximation(spec, &approx) == AIM_OK && approx.n_records > 0;
}

/* The term-by-term comparison for a molecular scalar handle, from its energy breakdown (aim_recompute_total_energy):
 * every term with AIM_OK; with AIM_ERR_UNSUPPORTED the terms that are determined and NaN for the rest, so that a
 * Kohn-Sham state is compared in nuclear_repulsion and one_electron and names two_electron and exchange_correlation
 * as not evaluated. The external charges, whose repulsion is in neither the molecular nor the basin energies, are
 * reported with it. Returns 0 when a term fails. */
static int cli_scalar_term_audit(const char *spec, const aim_wfn *wfn, const aim_energy_breakdown *energy,
                                 int32_t energy_rc, char *unresolved, size_t unresolved_cap)
{
    char reason[96] = "";
    const int evaluated = aim_wfn_one_electron_operator_evaluated(wfn, reason, sizeof(reason)) != 0;
    if (energy->n_external_charges > 0) {
        printf(" external_charges=%d external_charge_self_energy=%+.12f", (int)energy->n_external_charges,
               energy->e_external_charge_self);
    }
    const double terms[4] = {evaluated ? energy->e_1e : NAN, energy->e_Vnn, energy->e_2e, 0.0};
    if (wfn->ks_defined && isfinite(energy->e_xc_semilocal)) {
        /* a Kohn-Sham model: the semilocal term is a quadrature, compared with the host's own, under the limit of
         * CONVENTIONS.md 4.11.14 (the quadrature's error estimate sets it) */
        const double limit = aim_ks_xc_limit(energy->e_xc_semilocal_error);
        printf(" xc_semilocal=%+.9f xc_quadrature_error=%.2e", energy->e_xc_semilocal, energy->e_xc_semilocal_error);
        return cli_native_term_audit_xc(spec, terms, energy->e_xc_semilocal, limit, "analytic_nonrelativistic_coulomb_ks_model",
                                        evaluated ? NULL : reason, unresolved, unresolved_cap);
    }
    return cli_native_term_audit(spec, terms, energy_rc == AIM_OK ? "analytic_nonrelativistic_coulomb" : "analytic_density_terms",
                                 evaluated ? NULL : reason, unresolved, unresolved_cap);
}

/* The field route's successive-rule errors are checked against the independently contracted molecular channels. Keep
 * the same envelope used when the typed field record is written; the values remain explicitly successive, not certified. */
static int cli_field_value_matches(double value, double reference, double error)
{
    return isfinite(value) && isfinite(reference) && isfinite(error) && error >= 0.0 &&
           fabs(value - reference) <= 5e-8 + 8.0 * error;
}

static int cli_field_exact_close(double a, double b)
{
    const double scale = fmax(1.0, fmax(fabs(a), fabs(b)));
    return isfinite(a) && isfinite(b) && fabs(a - b) <= 1e-10 + 64.0 * DBL_EPSILON * scale;
}

static double cli_field_energy(const aim_h5_4c_field_record *field, uint32_t op)
{
    if (op == AIM_4C_BIE_COULOMB) return field->field_E_coulomb;
    if (op == AIM_4C_BIE_GAUNT) return field->field_E_dcg;
    if (op == AIM_4C_BIE_BREIT) return field->field_E_dcb;
    return NAN;
}

static int cli_field_region_value_matches(double value, double reference, double error, int magnetic)
{
    const double base = magnetic ? 1e-10 : 2.5e-8;
    return isfinite(value) && isfinite(reference) && isfinite(error) && error >= 0.0 &&
           fabs(value - reference) <= base + 8.0 * error;
}

static int cli_audit_4c_field_mirror(
    const char *spec, const aim_h5_4c_field_record *field, const aim_wfx_4c_density *d,
    int32_t nat, int has_bie, double basin_count, double basin_potential, double basin_energy,
    double electrons, double trace, double *molecular_out, double *regional_out,
    char *unresolved, size_t unresolved_cap, int audit_native_manifest)
{
    static const char *const channel_names[AIM_H5_4C_FIELD_VALUE_COUNT] = {
        "N", "T_signed", "Vne_endpoint", "Vne_field", "C_endpoint", "C_volume",
        "G_endpoint", "G_volume", "R_endpoint", "R_volume", "B_endpoint", "B_volume"
    };
    int ok = 1;
    cli_spinor_state info;
    memset(&info, 0, sizeof(info));
    const int32_t info_rc = cli_spinor_state_info(d, &info);
    const int state_matches = info_rc == AIM_OK && info.state == field->selected_wfx_state &&
        info.source_root == field->source_root && info.source_symmetry == field->source_symmetry &&
        strcmp(info.kind, field->density_kind) == 0 &&
        fabs(info.electrons - field->electron_count) <= 1e-6 &&
        fabs(info.trace - field->rdm_trace) <= 1e-6 && fabs(info.electrons - info.trace) <= 1e-6;
    const int32_t expected_marks[5] = {AIM_MARK_OPEN, AIM_MARK_YES, AIM_MARK_YES, AIM_MARK_YES, AIM_MARK_YES};
    const int selector_matches = strcmp(field->selector_effective_id, "J0_space") == 0 &&
        strcmp(field->selector_representation_id, "dirac_4c") == 0 && field->selector_marks_met == 4 &&
        memcmp(field->selector_registry_marks, expected_marks, sizeof(expected_marks)) == 0 &&
        strcmp(field->regional_K2_status, "open") == 0 && strcmp(field->J0_selector_M1_status, "open") == 0;
    uint32_t operator_flag = 0;
    const int32_t operator_rc = aim_h5_read_4c_energy_operator(spec, &operator_flag);
    const int operator_matches = operator_rc == AIM_OK && operator_flag == field->operator_flag &&
        field->operator_flag == AIM_4C_BIE_BREIT &&
        cli_spinor_energy_operator_name(field->operator_flag) != NULL;
    int64_t expected_points = 0;
    int integration_matches = field->radial_order == field->angular_points &&
        (field->radial_order == 16 || field->radial_order == 32 || field->radial_order == 64) &&
        field->spherical_radial == 0;
    if (integration_matches) {
        for (int32_t order = 8; order <= field->radial_order; order *= 2)
            expected_points += INT64_C(5) * order * order;
        integration_matches = field->n_points == expected_points;
    }
    integration_matches = integration_matches && field->n_regions == 2 && field->dipole_integrated == 1 &&
        strcmp(field->method, "compactified_mirror_halfspace_gauss_v1") == 0;

    printf(" field_partition=punctured_maxwell_field operator=%s operator_metadata=%s closure=%s"
           " kinetic=%s K2=%s selector=%s representation=%s actual_selector_M1=%s selector_marks_met=%d"
           " J0_selector_M1=%s state=%d kind=%s root=%d symmetry=%d trace=%.12g state_match=%s"
           " regions=2 dipole_integrated=yes method=%s integration=%s error_estimate=successive_uncertified",
           field->operator_name, operator_matches ? "matched" : "failed",
           field->closure_verified == 1 ? "stored_verified" : "failed", field->kinetic,
           field->regional_K2_status, field->selector_effective_id, field->selector_representation_id,
           field->selector_registry_marks[0] == AIM_MARK_OPEN ? "open" :
               field->selector_registry_marks[0] == AIM_MARK_YES ? "yes" : "other",
           (int)field->selector_marks_met, field->J0_selector_M1_status,
           (int)field->selected_wfx_state, field->density_kind, (int)field->source_root,
           (int)field->source_symmetry, field->rdm_trace, state_matches ? "passed" : "failed",
           field->method, integration_matches ? "passed" : "failed");
    if (!operator_matches || !selector_matches || !state_matches || !integration_matches ||
        field->closure_verified != 1 || field->error_estimate_certified != 0 ||
        strcmp(field->kinetic, "signed_rest_subtracted_Dirac") != 0 ||
        strcmp(field->kinetic_convention, "signed_rest_subtracted_Dirac") != 0 ||
        field->native_status != 1 || field->native_state_matches != 1) ok = 0;

    aim_atom_result rows[2];
    memset(rows, 0, sizeof(rows));
    int32_t row_count = 0, row_has_bie = 0;
    const int32_t rows_rc = aim_h5_read_basins(spec, &row_count, &row_has_bie, 2, rows, NULL);
    const int rows_available = rows_rc == AIM_OK && row_count == 2 && row_has_bie;
    if (!rows_available) {
        printf(" field_region_rows=failed");
        ok = 0;
    }

    aim_density_source density_source;
    memset(&density_source, 0, sizeof(density_source));
    const int32_t density_source_rc = aim_wfx_4c_density_as_source(d, &density_source);
    const int density_geometry_available = density_source_rc == AIM_OK && density_source.n_centers == 2 &&
        density_source.center_xyz != NULL && rows_available;
    double native_terms[4] = {NAN, NAN, NAN, NAN};
    const int32_t native_rc = aim_4c_mol_ref_native_terms(NULL, d, native_terms);
    const int native_analytic = native_rc == AIM_OK;
    double distance = NAN, reference_nn = NAN;
    int geometry_matches = density_geometry_available;
    if (density_geometry_available) {
        const double z0 = rows[0].nuclear_charge, z1 = rows[1].nuclear_charge;
        distance = hypot(hypot(density_source.center_xyz[3] - density_source.center_xyz[0],
                               density_source.center_xyz[4] - density_source.center_xyz[1]),
                         density_source.center_xyz[5] - density_source.center_xyz[2]);
        geometry_matches = isfinite(z0) && isfinite(z1) && z0 > 0.0 && z0 == z1 &&
            isfinite(distance) && distance > 0.0 && distance < 4.0;
        if (geometry_matches) {
            reference_nn = z0 * z1 / distance;
            geometry_matches = isfinite(reference_nn) && isfinite(field->reference_V_nn) &&
                fabs(field->reference_V_nn - reference_nn) <= 1e-12 && native_analytic &&
                isfinite(native_terms[1]) && fabs(native_terms[1] - reference_nn) <= 1e-12;
        }
        for (int32_t i = 0; i < 2; ++i) {
            if (rows[i].atom_index != i || rows[i].host_basin != 0) geometry_matches = 0;
            for (int32_t k = 0; k < 3; ++k)
                if (!cli_field_exact_close(rows[i].center[k],
                                            density_source.center_xyz[3 * (size_t)i + (size_t)k]))
                    geometry_matches = 0;
        }
    }
    const double expected_tail = geometry_matches
        ? rows[0].nuclear_charge * rows[1].nuclear_charge * (1.0 / 16.0 - distance / 512.0) : NAN;
    const int representative_matches = geometry_matches &&
        isfinite(field->representative_V_nn_beyond_8_bohr) &&
        fabs(field->representative_V_nn_beyond_8_bohr - expected_tail) <= 2e-10 &&
        isfinite(field->representative_V_ne_symmetric_endpoint) &&
        fabs(field->representative_V_ne_symmetric_endpoint - field->region[0].value[AIM_H5_4C_FIELD_VNE_FIELD]) <= 1e-8 &&
        isfinite(field->plane_max_abs_grad) && field->plane_max_abs_grad >= 0.0 &&
        field->plane_max_abs_grad <= 2e-9 && isfinite(field->plane_max_abs_flux) &&
        field->plane_max_abs_flux >= 0.0 && field->plane_max_abs_flux <= 2e-9 &&
        isfinite(field->orbital_tolerance) && field->orbital_tolerance > 0.0;
    printf(" field_geometry=%s region0_atom=%d Z=%.12g xyz=(%.9g,%.9g,%.9g)"
           " region1_atom=%d Z=%.12g xyz=(%.9g,%.9g,%.9g) R=%.12g bohr"
           " reference_V_nn=%.12g field_V_nn=%.12g representative_V_nn_r_gt_8=%.12g"
           " representative_V_ne_endpoint=%.12g sampled_plane_grad=%.3e sampled_plane_flux=%.3e"
           " orbital_tolerance=%.3e geometry_diagnostics=%s",
           geometry_matches ? "passed" : "failed",
           rows_available ? (int)rows[0].atom_index : -1, rows_available ? rows[0].nuclear_charge : NAN,
           rows_available ? rows[0].center[0] : NAN, rows_available ? rows[0].center[1] : NAN,
           rows_available ? rows[0].center[2] : NAN,
           rows_available ? (int)rows[1].atom_index : -1, rows_available ? rows[1].nuclear_charge : NAN,
           rows_available ? rows[1].center[0] : NAN, rows_available ? rows[1].center[1] : NAN,
           rows_available ? rows[1].center[2] : NAN, distance,
           field->reference_V_nn, field->V_nn_field, field->representative_V_nn_beyond_8_bohr,
           field->representative_V_ne_symmetric_endpoint, field->plane_max_abs_grad,
           field->plane_max_abs_flux, field->orbital_tolerance, representative_matches ? "passed" : "failed");
    if (!geometry_matches || !representative_matches) ok = 0;

    double ref_n = NAN, ref_t = NAN, ref_vne = NAN, dipole[3] = {NAN, NAN, NAN};
    const int32_t ref1_rc = aim_4c_mol_ref_1e(NULL, d, &ref_n, &ref_t, &ref_vne, dipole);
    double ref_dc = NAN, ref_dcg = NAN, ref_dcb = NAN;
    const int32_t dc_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_COULOMB, &ref_dc);
    const int32_t dcg_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_GAUNT, &ref_dcg);
    const int32_t dcb_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_BREIT, &ref_dcb);
    const int refs_ok = ref1_rc == AIM_OK && dc_rc == AIM_OK && dcg_rc == AIM_OK && dcb_rc == AIM_OK &&
        isfinite(ref_n) && isfinite(ref_t) && isfinite(ref_vne) && isfinite(ref_dc) &&
        isfinite(ref_dcg) && isfinite(ref_dcb) && isfinite(reference_nn);
    if (!refs_ok) {
        printf(" field_reference=unavailable");
        cli_note_unresolved(unresolved, unresolved_cap, "field_analytic_reference_unavailable");
        ok = 0;
    }

    double expected[AIM_H5_4C_FIELD_VALUE_COUNT];
    for (int32_t i = 0; i < AIM_H5_4C_FIELD_VALUE_COUNT; ++i) expected[i] = NAN;
    if (refs_ok) {
        const double ref_c = ref_dc - ref_t - ref_vne - reference_nn;
        const double ref_g = ref_dcg - ref_dc;
        const double ref_r = ref_dcb - ref_dcg;
        const double ref_b = ref_dcb - ref_dc;
        expected[AIM_H5_4C_FIELD_N] = ref_n;
        expected[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] = ref_t;
        expected[AIM_H5_4C_FIELD_VNE_ENDPOINT] = ref_vne;
        expected[AIM_H5_4C_FIELD_VNE_FIELD] = ref_vne;
        expected[AIM_H5_4C_FIELD_C_ENDPOINT] = expected[AIM_H5_4C_FIELD_C_VOLUME] = ref_c;
        expected[AIM_H5_4C_FIELD_G_ENDPOINT] = expected[AIM_H5_4C_FIELD_G_VOLUME] = ref_g;
        expected[AIM_H5_4C_FIELD_R_ENDPOINT] = expected[AIM_H5_4C_FIELD_R_VOLUME] = ref_r;
        expected[AIM_H5_4C_FIELD_B_ENDPOINT] = expected[AIM_H5_4C_FIELD_B_VOLUME] = ref_b;
    }

    int row_mapping_matches = rows_available;
    int regional_channels_match = rows_available && refs_ok;
    double region_v_sum = 0.0, region_e_sum = 0.0, region_n_sum = 0.0, region_nn_sum = 0.0;
    double region_t_sum = 0.0;
    double region_value_sum[AIM_H5_4C_FIELD_VALUE_COUNT] = {0.0};
    double region_error_sum[AIM_H5_4C_FIELD_VALUE_COUNT] = {0.0};
    if (rows_available) {
        for (int32_t r = 0; r < 2; ++r) {
            const aim_h5_4c_field_region *region = &field->region[r];
            const int mapping = region->atom_index == r && rows[r].atom_index == region->atom_index &&
                cli_field_exact_close(rows[r].N, region->value[AIM_H5_4C_FIELD_N]) &&
                cli_field_exact_close(rows[r].V_BIE, region->V_BIE) &&
                cli_field_exact_close(rows[r].E_BIE, region->E_BIE);
            row_mapping_matches = row_mapping_matches && mapping;
            for (int32_t k = 0; k < 3; ++k)
                if (!cli_field_exact_close(rows[r].dipole[k], region->dipole[k])) row_mapping_matches = 0;
            if (!mapping) regional_channels_match = 0;

            region_n_sum += region->value[AIM_H5_4C_FIELD_N];
            region_t_sum += region->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED];
            region_v_sum += region->V_BIE;
            region_e_sum += region->E_BIE;
            region_nn_sum += region->V_nn_field;
            for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
                region_value_sum[k] += region->value[k];
                region_error_sum[k] += region->error[k];
                if (refs_ok) {
                    const int magnetic = k >= AIM_H5_4C_FIELD_G_ENDPOINT;
                    const int matched = cli_field_region_value_matches(region->value[k], 0.5 * expected[k],
                                                                         region->error[k], magnetic);
                    printf(" field_region%d_d%s=%+.3e field_region%d_err_%s=%.3e",
                           (int)r, channel_names[k], region->value[k] - 0.5 * expected[k],
                           (int)r, channel_names[k], region->error[k]);
                    if (!matched) regional_channels_match = 0;
                }
            }
            const double row_v = region->value[AIM_H5_4C_FIELD_VNE_FIELD] + region->V_nn_field +
                region->value[AIM_H5_4C_FIELD_C_VOLUME] + region->value[AIM_H5_4C_FIELD_B_VOLUME];
            const double row_e = region->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + region->V_BIE;
            const int row_v_matches = cli_field_exact_close(row_v, region->V_BIE);
            const int row_e_matches = cli_field_exact_close(row_e, region->E_BIE);
            printf(" field_region%d_V_closure=%s field_region%d_E_closure=%s field_region%d_dV_row=%+.3e field_region%d_dE_row=%+.3e",
                   (int)r, row_v_matches ? "passed" : "failed", (int)r, row_e_matches ? "passed" : "failed",
                   (int)r, row_v - region->V_BIE, (int)r, row_e - region->E_BIE);
            if (!row_v_matches || !row_e_matches)
                regional_channels_match = 0;
            const double breit_residual = region->value[AIM_H5_4C_FIELD_B_VOLUME] -
                region->value[AIM_H5_4C_FIELD_G_VOLUME] - region->value[AIM_H5_4C_FIELD_R_VOLUME];
            const double breit_error = region->error[AIM_H5_4C_FIELD_B_VOLUME] +
                region->error[AIM_H5_4C_FIELD_G_VOLUME] + region->error[AIM_H5_4C_FIELD_R_VOLUME];
            const int breit_matches = isfinite(breit_residual) && isfinite(breit_error) &&
                fabs(breit_residual) <= 5e-8 + 8.0 * breit_error;
            printf(" field_region%d_Breit_G_plus_R=%s field_region%d_dBreit=%+.3e",
                   (int)r, breit_matches ? "passed" : "failed", (int)r, breit_residual);
            if (!breit_matches) regional_channels_match = 0;
            for (int32_t k = 0; k < 3; ++k) {
                if (!cli_field_exact_close(region->dipole[k], -field->region[1-r].dipole[k]) ||
                    !cli_field_exact_close(region->dipole_error[k], field->region[1-r].dipole_error[k]))
                    regional_channels_match = 0;
            }
            if (!cli_field_region_value_matches(region->V_nn_field, 0.5 * reference_nn,
                                                region->V_nn_error, 0)) regional_channels_match = 0;
            if (r == 0) {
                for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
                    if (!cli_field_exact_close(field->region[1].value[k], region->value[k]) ||
                        !cli_field_exact_close(field->region[1].error[k], region->error[k]))
                        regional_channels_match = 0;
                }
                if (!cli_field_exact_close(field->region[1].V_nn_field, region->V_nn_field) ||
                    !cli_field_exact_close(field->region[1].V_nn_error, region->V_nn_error))
                    regional_channels_match = 0;
            }
        }
    }
    if (rows_available) {
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            if (!cli_field_exact_close(region_value_sum[k], field->value[k]) ||
                !cli_field_exact_close(region_error_sum[k], field->error[k])) regional_channels_match = 0;
        }
        if (!cli_field_exact_close(region_nn_sum, field->V_nn_field) ||
            !cli_field_exact_close(field->V_nn_error,
                                   field->region[0].V_nn_error + field->region[1].V_nn_error))
            regional_channels_match = 0;
    }
    printf(" field_region_mapping=%s", row_mapping_matches ? "passed" : "failed");
    if (!row_mapping_matches) ok = 0;

    int molecular_channels_match = refs_ok;
    if (refs_ok) {
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            const int matched = cli_field_value_matches(field->value[k], expected[k], field->error[k]);
            printf(" field_d%s=%+.3e field_err_%s=%.3e", channel_names[k], field->value[k] - expected[k],
                   channel_names[k], field->error[k]);
            if (!matched) molecular_channels_match = 0;
        }
        if (!cli_field_value_matches(field->reference_N, ref_n, field->error[AIM_H5_4C_FIELD_N]) ||
            !cli_field_value_matches(field->reference_T_dirac, ref_t,
                                     field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED]) ||
            !cli_field_value_matches(field->reference_V_ne, ref_vne,
                                     field->error[AIM_H5_4C_FIELD_VNE_FIELD]) ||
            fabs(field->reference_V_nn - reference_nn) > 1e-12 ||
            !cli_field_value_matches(field->reference_E_coulomb, ref_dc,
                field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD] +
                field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->V_nn_error) ||
            !cli_field_value_matches(field->reference_E_dcg, ref_dcg,
                field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD] +
                field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->error[AIM_H5_4C_FIELD_G_VOLUME] +
                field->V_nn_error) ||
            !cli_field_value_matches(field->reference_E_dcb, ref_dcb,
                field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD] +
                field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->error[AIM_H5_4C_FIELD_B_VOLUME] +
                field->V_nn_error)) molecular_channels_match = 0;
    }
    if (!regional_channels_match || !molecular_channels_match) ok = 0;

    double molecular_dipole[3] = {NAN, NAN, NAN};
    int dipole_matches = density_geometry_available && refs_ok && field->dipole_integrated == 1;
    if (density_geometry_available && refs_ok) {
        for (int32_t k = 0; k < 3; ++k) {
            molecular_dipole[k] = 0.0;
            for (int32_t r = 0; r < 2; ++r)
                molecular_dipole[k] += field->region[r].dipole[k] -
                    field->region[r].value[AIM_H5_4C_FIELD_N] *
                        density_source.center_xyz[3 * (size_t)r + (size_t)k];
            if (!isfinite(dipole[k]) || !isfinite(field->reference_dipole[k]) ||
                fabs(field->reference_dipole[k] - dipole[k]) > 5e-8 ||
                fabs(molecular_dipole[k] - dipole[k]) > 5e-8) dipole_matches = 0;
        }
    }
    printf(" field_dipole_origin=global_electronic field_dipole=(%.12g,%.12g,%.12g)"
           " analytic_dipole=(%.12g,%.12g,%.12g) dipole_reference=%s",
           molecular_dipole[0], molecular_dipole[1], molecular_dipole[2], dipole[0], dipole[1], dipole[2],
           dipole_matches ? "passed" : "failed");
    if (!dipole_matches) ok = 0;

    const double field_dc = field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] +
        field->value[AIM_H5_4C_FIELD_VNE_FIELD] + field->value[AIM_H5_4C_FIELD_C_VOLUME] + field->V_nn_field;
    const double field_dcg = field_dc + field->value[AIM_H5_4C_FIELD_G_VOLUME];
    const double field_dcb = field_dc + field->value[AIM_H5_4C_FIELD_B_VOLUME];
    const double dc_error = field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] +
        field->error[AIM_H5_4C_FIELD_VNE_FIELD] + field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->V_nn_error;
    const double dcg_error = dc_error + field->error[AIM_H5_4C_FIELD_G_VOLUME];
    const double dcb_error = dc_error + field->error[AIM_H5_4C_FIELD_B_VOLUME];
    const int energy_records_match = cli_field_exact_close(field->field_E_coulomb, field_dc) &&
        cli_field_exact_close(field->field_E_dcg, field_dcg) && cli_field_exact_close(field->field_E_dcb, field_dcb);
    const int energy_refs_match = refs_ok && cli_field_value_matches(field_dc, ref_dc, dc_error) &&
        cli_field_value_matches(field_dcg, ref_dcg, dcg_error) &&
        cli_field_value_matches(field_dcb, ref_dcb, dcb_error);
    const int rows_energy_match = rows_available &&
        cli_field_exact_close(region_v_sum, basin_potential) && cli_field_exact_close(region_e_sum, basin_energy) &&
        cli_field_exact_close(region_n_sum, basin_count) &&
        cli_field_exact_close(region_v_sum, field_dcb - field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED]) &&
        cli_field_exact_close(region_e_sum, field_dcb) &&
        cli_field_exact_close(field->region[0].E_BIE + field->region[1].E_BIE, field->field_E_dcb) &&
        fabs(field->region[0].E_BIE + field->region[1].E_BIE - field->native_host_total) <= 1e-7 &&
        cli_field_exact_close(region_nn_sum, field->V_nn_field) &&
        cli_field_region_value_matches(field->V_nn_field, reference_nn, field->V_nn_error, 0);
    const int energy_closure = molecular_channels_match && regional_channels_match && energy_records_match &&
        energy_refs_match && rows_energy_match && nat == 2 && has_bie &&
        isfinite(electrons) && isfinite(trace) && fabs(electrons - field->electron_count) <= 1e-6 &&
        fabs(trace - field->rdm_trace) <= 1e-6;
    printf(" field_energy_closure=%s two_regions=%s signed_T_plus_V=%.12g V_field=%.12g E=%.12g"
           " E_DC=%.12g E_DCG=%.12g E_DCB=%.12g field_dE_row=%+.3e",
           energy_closure ? "passed" : "failed", nat == 2 && has_bie ? "yes" : "failed",
           region_t_sum + region_v_sum, region_v_sum, region_e_sum,
           field->field_E_coulomb, field->field_E_dcg, field->field_E_dcb,
           region_e_sum - field->field_E_dcb);
    if (!energy_closure) ok = 0;

    int native_record_matches = field->native_status == 1 && field->native_state_matches == 1 && native_analytic;
    const double field_native_terms[4] = {
        field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->value[AIM_H5_4C_FIELD_VNE_FIELD],
        field->V_nn_field,
        field->value[AIM_H5_4C_FIELD_C_VOLUME] + field->value[AIM_H5_4C_FIELD_B_VOLUME],
        0.0
    };
    const double field_native_errors[4] = {
        field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD],
        field->V_nn_error,
        field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->error[AIM_H5_4C_FIELD_B_VOLUME],
        0.0
    };
    const char *const native_names[4] = {"one_electron", "nuclear_repulsion", "two_electron", "small_small_model"};
    if (native_record_matches) {
        for (int32_t k = 0; k < 4; ++k) {
            const double scale = fmax(1.0, fmax(fabs(field->native_host_terms[k]), fabs(field->native_aim_terms[k])));
            const int term_matches = isfinite(native_terms[k]) && isfinite(field->native_host_terms[k]) &&
                isfinite(field->native_aim_terms[k]) && isfinite(field->native_host_minus_aim[k]) &&
                fabs(native_terms[k] - field->native_aim_terms[k]) <= 1e-6 &&
                fabs(field->native_host_terms[k] - field->native_aim_terms[k]) <= 1e-6 &&
                fabs(field->native_host_minus_aim[k] -
                     (field->native_host_terms[k] - field->native_aim_terms[k])) <=
                    1e-12 + 64.0 * DBL_EPSILON * scale &&
                fabs(field->native_host_minus_aim[k]) <= 1e-6 &&
                cli_field_value_matches(field->native_aim_terms[k], field_native_terms[k], field_native_errors[k]);
            printf(" field_native_%s_aim=%.12g field_native_%s_host=%.12g field_native_%s_residual=%+.3e",
                   native_names[k], field->native_aim_terms[k], native_names[k], field->native_host_terms[k],
                   native_names[k], field->native_host_minus_aim[k]);
            if (!term_matches) native_record_matches = 0;
        }
    }
    const int native_total_matches = field->native_status == 1 && isfinite(field->native_host_total) &&
        fabs(field->native_host_total - field->field_E_dcb) <= 1e-7;
    printf(" field_native_record=%s field_native_status=%d native_analytic_terms=%s"
           " native_host_total=%.12g native_total=%s",
           native_record_matches && native_total_matches ? "matched" : "failed", (int)field->native_status,
           native_analytic ? "available" : "unavailable", field->native_host_total,
           native_total_matches ? "matched" : "failed");
    if (!native_record_matches || !native_total_matches) ok = 0;
    if (audit_native_manifest) {
        if (native_analytic) {
            if (!cli_native_term_audit(spec, native_terms, "analytic_4c_field", NULL,
                                       unresolved, unresolved_cap)) ok = 0;
        } else {
            printf(" native_terms=unresolved native_terms_reason=analytic_native_terms_unavailable");
            cli_note_unresolved(unresolved, unresolved_cap, "analytic_native_terms_unavailable");
        }
    }
    if (molecular_out) *molecular_out = refs_ok ? ref_dcb : NAN;
    if (regional_out) *regional_out = field->field_E_dcb;
    return ok;
}

static int cli_field_adaptive_matches(double value, double reference, double error)
{
    return isfinite(value) && isfinite(reference) && isfinite(error) && error >= 0.0 &&
        fabs(value - reference) <= 5e-8 + error;
}

static int cli_audit_4c_field_adaptive(
    const char *spec, const aim_h5_4c_field_record *field, const aim_wfx_4c_density *d,
    int32_t nat, int has_bie, double basin_count, double basin_potential, double basin_energy,
    double electrons, double trace, double *molecular_out, double *regional_out,
    char *unresolved, size_t unresolved_cap, int audit_native_manifest)
{
    static const char *const channel_names[AIM_H5_4C_FIELD_VALUE_COUNT] = {
        "N", "T_signed", "Vne_endpoint", "Vne_field", "C_endpoint", "C_volume",
        "G_endpoint", "G_volume", "R_endpoint", "R_volume", "B_endpoint", "B_volume"
    };
    if (!spec || !field || !d || strcmp(field->method, "adaptive_vector_ray_v2") != 0 ||
        field->n_regions <= 0 || (size_t)field->n_regions > SIZE_MAX / sizeof(aim_atom_result) ||
        (size_t)field->n_regions > SIZE_MAX / sizeof(aim_h5_4c_adaptive_region)) return 0;
    int ok = 1;
    aim_atom_result *basins = (aim_atom_result *)calloc((size_t)field->n_regions, sizeof(*basins));
    aim_h5_4c_adaptive_region *regions =
        (aim_h5_4c_adaptive_region *)calloc((size_t)field->n_regions, sizeof(*regions));
    if (!basins || !regions) { free(basins); free(regions); return 0; }
    int32_t row_count = 0, row_has_bie = 0, detail_count = 0;
    const int32_t basin_rc = aim_h5_read_basins(spec, &row_count, &row_has_bie,
                                                field->n_regions, basins, NULL);
    const int32_t detail_rc = aim_h5_read_4c_field_regions(spec, field->n_regions,
                                                           regions, &detail_count);
    const int rows_available = basin_rc == AIM_OK && detail_rc == AIM_OK && row_has_bie == 1 &&
        row_count == field->n_regions && detail_count == field->n_regions && nat == field->n_regions && has_bie;
    if (!rows_available) {
        printf(" field_region_rows=failed");
        ok = 0;
    }

    cli_spinor_state info;
    memset(&info, 0, sizeof(info));
    const int32_t info_rc = cli_spinor_state_info(d, &info);
    const int state_matches = info_rc == AIM_OK && info.state == field->selected_wfx_state &&
        info.source_root == field->source_root && info.source_symmetry == field->source_symmetry &&
        strcmp(info.kind, field->density_kind) == 0 &&
        fabs(info.electrons - field->electron_count) <= 1e-6 &&
        fabs(info.trace - field->rdm_trace) <= 1e-6 && fabs(info.electrons - info.trace) <= 1e-6 &&
        isfinite(electrons) && isfinite(trace) &&
        fabs(electrons - info.electrons) <= 1e-6 && fabs(trace - info.trace) <= 1e-6;
    const int32_t expected_marks[5] = {
        AIM_MARK_OPEN, AIM_MARK_YES, AIM_MARK_YES, AIM_MARK_YES, AIM_MARK_YES
    };
    const int selector_matches = strcmp(field->selector_effective_id, "J0_space") == 0 &&
        strcmp(field->selector_representation_id, "dirac_4c") == 0 && field->selector_marks_met == 4 &&
        memcmp(field->selector_registry_marks, expected_marks, sizeof(expected_marks)) == 0 &&
        strcmp(field->regional_K2_status, "open") == 0 && strcmp(field->J0_selector_M1_status, "open") == 0;
    uint32_t stored_operator = 0;
    const int32_t operator_rc = aim_h5_read_4c_energy_operator(spec, &stored_operator);
    const int operator_matches = operator_rc == AIM_OK && stored_operator == field->operator_flag &&
        cli_spinor_energy_operator_name(field->operator_flag) != NULL;
    const int method_matches = strcmp(field->error_estimate_method,
        "embedded_gauss_kronrod_radial_angular_difference") == 0 && field->error_estimate_certified == 0;
    printf(" field_partition=punctured_maxwell_field operator=%s operator_metadata=%s closure=%s"
           " kinetic=%s K2=%s selector=%s representation=%s actual_selector_M1=%s selector_marks_met=%d"
           " J0_selector_M1=%s state=%d kind=%s root=%d symmetry=%d trace=%.12g state_match=%s"
           " regions=%d method=%s error_estimate=embedded_radial_angular_difference_uncertified"
           " trajectory_outer_estimates=unavailable",
           field->operator_name, operator_matches ? "matched" : "failed",
           field->closure_verified == 1 ? "stored_verified" : "failed", field->kinetic,
           field->regional_K2_status, field->selector_effective_id, field->selector_representation_id,
           field->selector_registry_marks[0] == AIM_MARK_OPEN ? "open" :
               field->selector_registry_marks[0] == AIM_MARK_YES ? "yes" : "other",
           (int)field->selector_marks_met, field->J0_selector_M1_status,
           (int)field->selected_wfx_state, field->density_kind, (int)field->source_root,
           (int)field->source_symmetry, field->rdm_trace, state_matches ? "passed" : "failed",
           (int)field->n_regions, field->method);
    if (!operator_matches || !selector_matches || !state_matches || !method_matches ||
        field->closure_verified != 1 || strcmp(field->kinetic, "signed_rest_subtracted_Dirac") != 0 ||
        strcmp(field->kinetic_convention, "signed_rest_subtracted_Dirac") != 0) ok = 0;

    aim_density_source source;
    memset(&source, 0, sizeof(source));
    const int32_t source_rc = aim_wfx_4c_density_as_source(d, &source);
    const double *nuclear_z = NULL;
    int32_t n_nuclei = 0;
    const int32_t charge_rc = aim_wfx_4c_density_get_real_nuclear_charges(d, &n_nuclei, &nuclear_z);
    uint8_t *nuclear_seen = NULL;
    double *region_charge = NULL;
    double reference_nn = 0.0;
    int geometry_matches = source_rc == AIM_OK && charge_rc == AIM_OK && source.n_centers > 0 &&
        source.n_centers == n_nuclei && source.center_xyz && nuclear_z && rows_available;
    if (geometry_matches) {
        nuclear_seen = (uint8_t *)calloc((size_t)source.n_centers, sizeof(*nuclear_seen));
        region_charge = (double *)calloc((size_t)field->n_regions, sizeof(*region_charge));
        geometry_matches = nuclear_seen && region_charge;
    }
    for (int32_t i = 0; geometry_matches && i < field->n_regions; ++i) {
        const aim_atom_result *a = &basins[i];
        const aim_h5_4c_adaptive_region *r = &regions[i];
        if (r->basin_row_index != i || r->field.atom_index != a->atom_index ||
            r->host_basin != a->host_basin) geometry_matches = 0;
        if (a->atom_index >= 0) {
            const int32_t atom = a->atom_index;
            const int32_t owner = a->host_basin > 0 ? a->host_basin - 1 : i;
            if (atom >= source.n_centers || nuclear_seen[atom] || !isfinite(nuclear_z[atom]) ||
                !(nuclear_z[atom] > 0.0) || owner < 0 || owner >= field->n_regions ||
                !regions[owner].active_region || a->host_basin < 0) {
                geometry_matches = 0;
                continue;
            }
            nuclear_seen[atom] = 1;
            region_charge[owner] += nuclear_z[atom];
            for (int32_t k = 0; k < 3; ++k) {
                const double source_coord = source.center_xyz[3 * (size_t)atom + (size_t)k];
                if (!cli_field_exact_close(a->center[k], source_coord) ||
                    !cli_field_exact_close(r->dipole_origin[k], a->center[k])) geometry_matches = 0;
            }
        } else if (a->atom_index != -1 || a->host_basin != 0 || !r->active_region) {
            geometry_matches = 0;
        }
    }
    for (int32_t i = 0; geometry_matches && i < field->n_regions; ++i)
        if (!cli_field_exact_close(basins[i].nuclear_charge, region_charge[i])) geometry_matches = 0;
    for (int32_t i = 0; geometry_matches && i < source.n_centers; ++i) {
        if (!nuclear_seen[i]) geometry_matches = 0;
        for (int32_t j = 0; geometry_matches && j < i; ++j) {
            const double dx = source.center_xyz[3 * (size_t)i] - source.center_xyz[3 * (size_t)j];
            const double dy = source.center_xyz[3 * (size_t)i + 1u] - source.center_xyz[3 * (size_t)j + 1u];
            const double dz = source.center_xyz[3 * (size_t)i + 2u] - source.center_xyz[3 * (size_t)j + 2u];
            const double distance = hypot(hypot(dx, dy), dz);
            if (!(distance > 0.0) || !isfinite(distance)) geometry_matches = 0;
            else reference_nn += nuclear_z[i] * nuclear_z[j] / distance;
        }
    }
    geometry_matches = geometry_matches && isfinite(field->reference_V_nn) &&
        cli_field_exact_close(reference_nn, field->reference_V_nn);
    printf(" field_geometry=%s n_centers=%d reference_V_nn=%.12g field_V_nn=%.12g",
           geometry_matches ? "passed" : "failed", source.n_centers,
           field->reference_V_nn, field->V_nn_field);
    if (!geometry_matches) {
        cli_note_unresolved(unresolved, unresolved_cap, "field_nuclear_geometry_unavailable_or_mismatched");
        ok = 0;
    }

    double ref_n = NAN, ref_t = NAN, ref_vne = NAN, ref_dipole[3] = {NAN, NAN, NAN};
    const int32_t ref1_rc = aim_4c_mol_ref_1e(NULL, d, &ref_n, &ref_t, &ref_vne, ref_dipole);
    double ref_dc = NAN, ref_dcg = NAN, ref_dcb = NAN;
    const int32_t dc_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_COULOMB, &ref_dc);
    const int32_t dcg_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_GAUNT, &ref_dcg);
    const int32_t dcb_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_BREIT, &ref_dcb);
    const int refs_ok = ref1_rc == AIM_OK && dc_rc == AIM_OK && dcg_rc == AIM_OK && dcb_rc == AIM_OK &&
        isfinite(ref_n) && isfinite(ref_t) && isfinite(ref_vne) && isfinite(ref_dc) &&
        isfinite(ref_dcg) && isfinite(ref_dcb) && isfinite(reference_nn) && geometry_matches &&
        fabs(ref_n - field->reference_N) <= 5e-8 &&
        fabs(ref_t - field->reference_T_dirac) <= 5e-8 &&
        fabs(ref_vne - field->reference_V_ne) <= 5e-8 &&
        fabs(ref_dc - field->reference_E_coulomb) <= 5e-8 &&
        fabs(ref_dcg - field->reference_E_dcg) <= 5e-8 &&
        fabs(ref_dcb - field->reference_E_dcb) <= 5e-8;
    if (!refs_ok) {
        printf(" field_reference=unavailable");
        cli_note_unresolved(unresolved, unresolved_cap, "field_analytic_reference_unavailable");
        ok = 0;
    }
    double expected[AIM_H5_4C_FIELD_VALUE_COUNT];
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) expected[k] = NAN;
    if (refs_ok) {
        const double c = ref_dc - ref_t - ref_vne - reference_nn;
        const double g = ref_dcg - ref_dc, r = ref_dcb - ref_dcg, b = ref_dcb - ref_dc;
        expected[AIM_H5_4C_FIELD_N] = ref_n;
        expected[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] = ref_t;
        expected[AIM_H5_4C_FIELD_VNE_ENDPOINT] = expected[AIM_H5_4C_FIELD_VNE_FIELD] = ref_vne;
        expected[AIM_H5_4C_FIELD_C_ENDPOINT] = expected[AIM_H5_4C_FIELD_C_VOLUME] = c;
        expected[AIM_H5_4C_FIELD_G_ENDPOINT] = expected[AIM_H5_4C_FIELD_G_VOLUME] = g;
        expected[AIM_H5_4C_FIELD_R_ENDPOINT] = expected[AIM_H5_4C_FIELD_R_VOLUME] = r;
        expected[AIM_H5_4C_FIELD_B_ENDPOINT] = expected[AIM_H5_4C_FIELD_B_VOLUME] = b;
    }

    double sum_value[AIM_H5_4C_FIELD_VALUE_COUNT] = {0.0};
    double sum_n = 0.0, sum_vnn = 0.0, sum_v = 0.0, sum_e = 0.0;
    double sum_dipole[3] = {0.0, 0.0, 0.0}, dipole_error[3] = {0.0, 0.0, 0.0};
    int row_mapping_matches = rows_available;
    int regional_closure = rows_available;
    int symmetry_matches = rows_available;
    for (int32_t i = 0; rows_available && i < field->n_regions; ++i) {
        const aim_h5_4c_adaptive_region *region = &regions[i];
        const aim_atom_result *atom = &basins[i];
        int mapping = region->basin_row_index == i && region->field.atom_index == atom->atom_index &&
            region->host_basin == atom->host_basin &&
            cli_field_exact_close(region->field.value[AIM_H5_4C_FIELD_N], atom->N) &&
            cli_field_exact_close(region->field.V_BIE, atom->V_BIE) &&
            cli_field_exact_close(region->field.E_BIE, atom->E_BIE);
        for (int32_t k = 0; k < 3; ++k) {
            mapping = mapping && cli_field_exact_close(region->field.dipole[k], atom->dipole[k]) &&
                cli_field_exact_close(region->dipole_origin[k], atom->center[k]);
        }
        if (!mapping) row_mapping_matches = 0;
        printf(" field_region%d_atom=%d host=%d active=%d convergence=%d representative=%d operation=%d"
               " N=%.12g T_signed=%.12g Vnn=%.12g V=%.12g E=%.12g row_mapping=%s",
               (int)i, (int)region->field.atom_index, (int)region->host_basin, (int)region->active_region,
               (int)region->convergence_status, (int)region->representative_region_index,
               (int)region->symmetry_operation_index,
               region->field.value[AIM_H5_4C_FIELD_N],
               region->field.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED], region->field.V_nn_field,
               region->field.V_BIE, region->field.E_BIE, mapping ? "passed" : "failed");
        const int row_converged = region->active_region
            ? region->convergence_status == AIM_H5_4C_FIELD_REGION_CONVERGED && region->n_unconverged >= 0
            : region->convergence_status == AIM_H5_4C_FIELD_REGION_INACTIVE && region->n_unconverged == 0;
        printf(" field_region%d_convergence=%s", (int)i, row_converged ? "passed" : "failed");
        if (!row_converged) regional_closure = 0;
        printf(" field_region%d_n_points=%lld field_region%d_n_unconverged=%d"
               " field_region%d_metadata=0x%x field_region%d_Vnn_error=%.3e"
               " field_region%d_radial_Vnn_error=%.3e field_region%d_angular_Vnn_error=%.3e",
               (int)i, (long long)region->n_points, (int)i, (int)region->n_unconverged,
               (int)i, (unsigned)region->metadata_flags, (int)i, region->field.V_nn_error,
               (int)i, region->estimator_V_nn_error[AIM_H5_4C_FIELD_ESTIMATE_RADIAL],
               (int)i, region->estimator_V_nn_error[AIM_H5_4C_FIELD_ESTIMATE_ANGULAR]);
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            printf(" field_region%d_error_%s=%.3e field_region%d_radial_%s=%.3e"
                   " field_region%d_angular_%s=%.3e",
                   (int)i, channel_names[k], region->field.error[k],
                   (int)i, channel_names[k],
                   region->estimator_error[AIM_H5_4C_FIELD_ESTIMATE_RADIAL][k],
                   (int)i, channel_names[k],
                   region->estimator_error[AIM_H5_4C_FIELD_ESTIMATE_ANGULAR][k]);
        }
        for (int32_t k = 0; k < 3; ++k) {
            printf(" field_region%d_dipole_error_%d=%.3e field_region%d_radial_dipole_error_%d=%.3e"
                   " field_region%d_angular_dipole_error_%d=%.3e",
                   (int)i, (int)k, region->field.dipole_error[k],
                   (int)i, (int)k, region->estimator_dipole_error[AIM_H5_4C_FIELD_ESTIMATE_RADIAL][k],
                   (int)i, (int)k, region->estimator_dipole_error[AIM_H5_4C_FIELD_ESTIMATE_ANGULAR][k]);
        }
        if (!mapping) regional_closure = 0;
        if (!region->active_region) continue;
        sum_n += region->field.value[AIM_H5_4C_FIELD_N];
        sum_vnn += region->field.V_nn_field;
        sum_v += region->field.V_BIE;
        sum_e += region->field.E_BIE;
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) sum_value[k] += region->field.value[k];
        for (int32_t k = 0; k < 3; ++k) {
            sum_dipole[k] += region->field.dipole[k] - region->field.value[AIM_H5_4C_FIELD_N] *
                region->dipole_origin[k];
            dipole_error[k] += region->field.dipole_error[k] + region->field.error[AIM_H5_4C_FIELD_N] *
                fabs(region->dipole_origin[k]);
        }
        const double row_v = region->field.value[AIM_H5_4C_FIELD_VNE_FIELD] + region->field.V_nn_field +
            region->field.value[AIM_H5_4C_FIELD_C_VOLUME] +
            (field->operator_flag == AIM_4C_BIE_GAUNT ? region->field.value[AIM_H5_4C_FIELD_G_VOLUME] :
             field->operator_flag == AIM_4C_BIE_BREIT ? region->field.value[AIM_H5_4C_FIELD_B_VOLUME] : 0.0);
        const double row_e = region->field.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + region->field.V_BIE;
        if (!cli_field_exact_close(row_v, region->field.V_BIE) ||
            !cli_field_exact_close(row_e, region->field.E_BIE)) regional_closure = 0;
        const double breit_residual = region->field.value[AIM_H5_4C_FIELD_B_VOLUME] -
            region->field.value[AIM_H5_4C_FIELD_G_VOLUME] - region->field.value[AIM_H5_4C_FIELD_R_VOLUME];
        const double breit_error = region->field.error[AIM_H5_4C_FIELD_B_VOLUME] +
            region->field.error[AIM_H5_4C_FIELD_G_VOLUME] + region->field.error[AIM_H5_4C_FIELD_R_VOLUME];
        if (!isfinite(breit_residual) || !isfinite(breit_error) ||
            fabs(breit_residual) > 5e-8 + breit_error) regional_closure = 0;
        if (region->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP) {
            const int32_t representative = region->representative_region_index;
            if (representative < 0 || representative >= field->n_regions ||
                representative == i || region->symmetry_operation_index < 0) {
                symmetry_matches = 0;
            } else {
                const aim_h5_4c_adaptive_region *rep = &regions[representative];
                for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
                    if (!cli_field_exact_close(region->field.value[k], rep->field.value[k])) symmetry_matches = 0;
                }
                for (int32_t k = 0; k < 3; ++k) {
                    double rotated = 0.0;
                    for (int32_t j = 0; j < 3; ++j) rotated += region->symmetry_R[3 * k + j] * rep->field.dipole[j];
                    if (!cli_field_exact_close(region->field.dipole[k], rotated)) symmetry_matches = 0;
                }
            }
        } else if (region->representative_region_index != i || region->symmetry_operation_index != -1) {
            symmetry_matches = 0;
        }
    }
    if (rows_available) {
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            if (!cli_field_exact_close(sum_value[k], field->value[k])) regional_closure = 0;
            if (refs_ok) {
                const int matched = cli_field_adaptive_matches(field->value[k], expected[k], field->error[k]);
                printf(" field_d%s=%+.3e field_err_%s=%.3e", channel_names[k],
                       field->value[k] - expected[k], channel_names[k], field->error[k]);
                if (!matched) regional_closure = 0;
            }
        }
    }
    const double selected_energy = cli_field_energy(field, field->operator_flag);
    const int aggregate_closure = rows_available && cli_field_exact_close(sum_n, field->value[AIM_H5_4C_FIELD_N]) &&
        cli_field_exact_close(sum_vnn, field->V_nn_field) && cli_field_exact_close(sum_e, selected_energy) &&
        cli_field_exact_close(sum_v, selected_energy - field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED]) &&
        cli_field_exact_close(sum_n, basin_count) && cli_field_exact_close(sum_v, basin_potential) &&
        cli_field_exact_close(sum_e, basin_energy);
    printf(" field_region_mapping=%s field_symmetry_mapping=%s field_regional_closure=%s"
           " field_energy_closure=%s signed_T_plus_V=%.12g V_field=%.12g E=%.12g",
           row_mapping_matches ? "passed" : "failed", symmetry_matches ? "passed" : "failed",
           regional_closure ? "passed" : "failed", aggregate_closure ? "passed" : "failed",
           field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + sum_v, sum_v, sum_e);
    if (!row_mapping_matches || !symmetry_matches || !regional_closure || !aggregate_closure) ok = 0;

    const double field_dc = field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] +
        field->value[AIM_H5_4C_FIELD_VNE_FIELD] + field->value[AIM_H5_4C_FIELD_C_VOLUME] + field->V_nn_field;
    const double field_dcg = field_dc + field->value[AIM_H5_4C_FIELD_G_VOLUME];
    const double field_dcb = field_dc + field->value[AIM_H5_4C_FIELD_B_VOLUME];
    const double dc_err = field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] +
        field->error[AIM_H5_4C_FIELD_VNE_FIELD] + field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->V_nn_error;
    const double dcg_err = dc_err + field->error[AIM_H5_4C_FIELD_G_VOLUME];
    const double dcb_err = dc_err + field->error[AIM_H5_4C_FIELD_B_VOLUME];
    const int energy_matches = refs_ok && cli_field_exact_close(field->field_E_coulomb, field_dc) &&
        cli_field_exact_close(field->field_E_dcg, field_dcg) && cli_field_exact_close(field->field_E_dcb, field_dcb) &&
        cli_field_adaptive_matches(field_dc, ref_dc, dc_err) && cli_field_adaptive_matches(field_dcg, ref_dcg, dcg_err) &&
        cli_field_adaptive_matches(field_dcb, ref_dcb, dcb_err);
    if (!energy_matches) ok = 0;
    printf(" field_energy_operators=%s E_DC=%.12g E_DCG=%.12g E_DCB=%.12g",
           energy_matches ? "passed" : "failed", field_dc, field_dcg, field_dcb);

    int dipole_matches = rows_available && refs_ok;
    for (int32_t k = 0; k < 3; ++k) {
        if (!isfinite(ref_dipole[k]) || !isfinite(field->reference_dipole[k]) ||
            fabs(ref_dipole[k] - field->reference_dipole[k]) > 5e-8 ||
            !cli_field_adaptive_matches(sum_dipole[k], ref_dipole[k], dipole_error[k])) dipole_matches = 0;
    }
    printf(" field_dipole_origin=stored_region_origins dipole_reference=%s",
           dipole_matches ? "passed" : "failed");
    if (!dipole_matches) ok = 0;

    double native_terms[4] = {NAN, NAN, NAN, NAN};
    const int32_t native_rc = aim_4c_mol_ref_native_terms(NULL, d, native_terms);
    const int native_analytic = native_rc == AIM_OK;
    const int no_pair_native_unavailable = field->native_status == 0 && field->native_state_matches == -1 &&
        field->electron_count <= 1.0 + 1e-6 && isnan(field->native_host_total);
    int native_matches = no_pair_native_unavailable ||
        (field->native_status == 1 && field->native_state_matches == 1 && native_analytic);
    const double field_terms[4] = {
        field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->value[AIM_H5_4C_FIELD_VNE_FIELD],
        field->V_nn_field, field->value[AIM_H5_4C_FIELD_C_VOLUME] +
            (field->operator_flag == AIM_4C_BIE_GAUNT ? field->value[AIM_H5_4C_FIELD_G_VOLUME] :
             field->operator_flag == AIM_4C_BIE_BREIT ? field->value[AIM_H5_4C_FIELD_B_VOLUME] : 0.0), 0.0
    };
    const double field_term_errors[4] = {
        field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD],
        field->V_nn_error, field->error[AIM_H5_4C_FIELD_C_VOLUME] +
            (field->operator_flag == AIM_4C_BIE_GAUNT ? field->error[AIM_H5_4C_FIELD_G_VOLUME] :
             field->operator_flag == AIM_4C_BIE_BREIT ? field->error[AIM_H5_4C_FIELD_B_VOLUME] : 0.0), 0.0
    };
    const char *const native_names[4] = {"one_electron", "nuclear_repulsion", "two_electron", "small_small_model"};
    double native_host_sum = 0.0, native_aim_sum = 0.0, native_residual_sum = 0.0;
    double field_term_error_sum = 0.0;
    if (field->native_status == 1 && native_matches) {
        for (int32_t k = 0; k < 4; ++k) {
            const double scale = fmax(1.0, fmax(fabs(field->native_host_terms[k]), fabs(field->native_aim_terms[k])));
            const int term = isfinite(native_terms[k]) && isfinite(field->native_host_terms[k]) &&
                isfinite(field->native_aim_terms[k]) && isfinite(field->native_host_minus_aim[k]) &&
                fabs(native_terms[k] - field->native_aim_terms[k]) <= 1e-6 &&
                fabs(field->native_host_terms[k] - field->native_aim_terms[k]) <= 1e-6 &&
                fabs(field->native_host_minus_aim[k] -
                     (field->native_host_terms[k] - field->native_aim_terms[k])) <=
                    1e-12 + 64.0 * DBL_EPSILON * scale && fabs(field->native_host_minus_aim[k]) <= 1e-6 &&
                cli_field_adaptive_matches(field->native_aim_terms[k], field_terms[k], field_term_errors[k]);
            printf(" field_native_%s_aim=%.12g field_native_%s_host=%.12g field_native_%s_residual=%+.3e",
                   native_names[k], field->native_aim_terms[k], native_names[k], field->native_host_terms[k],
                   native_names[k], field->native_host_minus_aim[k]);
            if (!term) native_matches = 0;
            native_host_sum += field->native_host_terms[k];
            native_aim_sum += field->native_aim_terms[k];
            native_residual_sum += field->native_host_minus_aim[k];
            field_term_error_sum += field_term_errors[k];
        }
    }
    const double manifest_arithmetic_residual = field->native_status == 1
        ? field->native_host_total - native_host_sum : NAN;
    const double host_total_closure_residual = field->native_status == 1
        ? field->native_host_total - selected_energy - native_residual_sum : NAN;
    const int native_total_matches = no_pair_native_unavailable ||
        (field->native_status == 1 && isfinite(field->native_host_total) &&
         fabs(manifest_arithmetic_residual) <= 1e-6 &&
         fabs(native_aim_sum - selected_energy) <= 5e-8 + field_term_error_sum &&
         fabs(host_total_closure_residual) <= fabs(manifest_arithmetic_residual) + 5e-8 + field_term_error_sum);
    const char *native_record_label = no_pair_native_unavailable ? "not_applicable_single_electron" :
        native_matches && native_total_matches ? "matched" : "failed";
    printf(" field_native_record=%s native_analytic_terms=%s native_host_total=%.12g"
           " native_term_sum=%.12g native_manifest_arithmetic_residual=%+.3e"
           " host_total_minus_field_minus_term_residuals=%+.3e native_total=%s",
           native_record_label,
           native_analytic ? "available" : "unavailable", field->native_host_total, native_host_sum,
           manifest_arithmetic_residual, host_total_closure_residual,
           no_pair_native_unavailable ? "not_applicable" : native_total_matches ? "matched" : "failed");
    if (!native_matches || !native_total_matches) ok = 0;
    if (audit_native_manifest) {
        if (no_pair_native_unavailable) {
            printf(" native_terms=unresolved native_terms_reason=no_pair_manifest");
            cli_note_unresolved(unresolved, unresolved_cap, "native_terms_unavailable_single_electron");
        } else if (native_analytic) {
            if (!cli_native_term_audit(spec, native_terms, "analytic_4c_field", NULL,
                                       unresolved, unresolved_cap)) ok = 0;
        }
    }
    if (molecular_out) *molecular_out = refs_ok ?
        (field->operator_flag == AIM_4C_BIE_COULOMB ? ref_dc :
         field->operator_flag == AIM_4C_BIE_GAUNT ? ref_dcg : ref_dcb) : NAN;
    if (regional_out) *regional_out = selected_energy;
    free(nuclear_seen); free(region_charge); free(basins); free(regions);
    return ok;
}

static int cli_audit_4c_field_partition(
    const char *spec, const aim_h5_4c_field_record *field, const aim_wfx_4c_density *d,
    int32_t nat, int has_bie, double basin_count, double basin_potential, double basin_energy,
    double electrons, double trace, double *molecular_out, double *regional_out,
    char *unresolved, size_t unresolved_cap, int audit_native_manifest)
{
    if (strcmp(field->method, "adaptive_vector_ray_v2") == 0) {
        return cli_audit_4c_field_adaptive(spec, field, d, nat, has_bie, basin_count,
                                           basin_potential, basin_energy, electrons, trace,
                                           molecular_out, regional_out, unresolved, unresolved_cap,
                                           audit_native_manifest);
    }
    if (field->n_regions == 2) {
        return cli_audit_4c_field_mirror(spec, field, d, nat, has_bie, basin_count,
                                         basin_potential, basin_energy, electrons, trace,
                                         molecular_out, regional_out, unresolved, unresolved_cap,
                                         audit_native_manifest);
    }
    static const char *const channel_names[AIM_H5_4C_FIELD_VALUE_COUNT] = {
        "N", "T_signed", "Vne_endpoint", "Vne_field", "C_endpoint", "C_volume",
        "G_endpoint", "G_volume", "R_endpoint", "R_volume", "B_endpoint", "B_volume"
    };
    int ok = 1;
    cli_spinor_state info;
    memset(&info, 0, sizeof(info));
    int32_t info_rc = cli_spinor_state_info(d, &info);
    const int state_matches = info_rc == AIM_OK && info.state == field->selected_wfx_state &&
        info.source_root == field->source_root && info.source_symmetry == field->source_symmetry &&
        strcmp(info.kind, field->density_kind) == 0 &&
        fabs(info.electrons - field->electron_count) <= 1e-6 &&
        fabs(info.trace - field->rdm_trace) <= 1e-6 &&
        fabs(info.electrons - info.trace) <= 1e-6;
    const int32_t expected_marks[5] = {AIM_MARK_OPEN, AIM_MARK_YES, AIM_MARK_YES, AIM_MARK_YES, AIM_MARK_YES};
    const int selector_matches = strcmp(field->selector_effective_id, "J0_space") == 0 &&
        strcmp(field->selector_representation_id, "dirac_4c") == 0 &&
        field->selector_marks_met == 4 &&
        memcmp(field->selector_registry_marks, expected_marks, sizeof(expected_marks)) == 0 &&
        strcmp(field->regional_K2_status, "open") == 0 &&
        strcmp(field->J0_selector_M1_status, "open") == 0;
    uint32_t operator_flag = 0;
    const int32_t operator_rc = aim_h5_read_4c_energy_operator(spec, &operator_flag);
    const int operator_matches = operator_rc == AIM_OK && operator_flag == field->operator_flag &&
        cli_spinor_energy_operator_name(field->operator_flag) != NULL;

    printf(" field_partition=punctured_maxwell_field operator=%s operator_metadata=%s closure=%s"
           " kinetic=%s K2=%s selector=%s representation=%s actual_selector_M1=%s selector_marks_met=%d"
           " J0_selector_M1=%s state=%d kind=%s root=%d symmetry=%d trace=%.12g state_match=%s"
           " error_estimate=successive_uncertified",
           field->operator_name, operator_matches ? "matched" : "failed",
           field->closure_verified == 1 ? "stored_verified" : "failed", field->kinetic,
           field->regional_K2_status, field->selector_effective_id, field->selector_representation_id,
           field->selector_registry_marks[0] == AIM_MARK_OPEN ? "open" :
               field->selector_registry_marks[0] == AIM_MARK_YES ? "yes" : "other",
           (int)field->selector_marks_met, field->J0_selector_M1_status,
           (int)field->selected_wfx_state, field->density_kind, (int)field->source_root,
           (int)field->source_symmetry, field->rdm_trace, state_matches ? "passed" : "failed");
    if (!operator_matches || !selector_matches || !state_matches || field->closure_verified != 1 ||
        strcmp(field->kinetic, "signed_rest_subtracted_Dirac") != 0 ||
        strcmp(field->kinetic_convention, "signed_rest_subtracted_Dirac") != 0 ||
        field->error_estimate_certified != 0) ok = 0;

    double ref_n = NAN, ref_t = NAN, ref_vne = NAN, dipole[3] = {NAN, NAN, NAN};
    int32_t ref1_rc = aim_4c_mol_ref_1e(NULL, d, &ref_n, &ref_t, &ref_vne, dipole);
    double ref_dc = NAN, ref_dcg = NAN, ref_dcb = NAN;
    int32_t dc_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_COULOMB, &ref_dc);
    int32_t dcg_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_GAUNT, &ref_dcg);
    int32_t dcb_rc = aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_BREIT, &ref_dcb);
    const int refs_ok = ref1_rc == AIM_OK && dc_rc == AIM_OK && dcg_rc == AIM_OK && dcb_rc == AIM_OK &&
        isfinite(ref_n) && isfinite(ref_t) && isfinite(ref_vne) &&
        isfinite(ref_dc) && isfinite(ref_dcg) && isfinite(ref_dcb);
    if (!refs_ok) {
        printf(" field_reference=unavailable");
        cli_note_unresolved(unresolved, unresolved_cap, "field_analytic_reference_unavailable");
        ok = 0;
    }
    double expected[AIM_H5_4C_FIELD_VALUE_COUNT];
    for (int i = 0; i < AIM_H5_4C_FIELD_VALUE_COUNT; ++i) expected[i] = NAN;
    if (refs_ok) {
        const double ref_c = ref_dc - ref_t - ref_vne;
        const double ref_g = ref_dcg - ref_dc;
        const double ref_r = ref_dcb - ref_dcg;
        const double ref_b = ref_dcb - ref_dc;
        expected[AIM_H5_4C_FIELD_N] = ref_n;
        expected[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] = ref_t;
        expected[AIM_H5_4C_FIELD_VNE_ENDPOINT] = ref_vne;
        expected[AIM_H5_4C_FIELD_VNE_FIELD] = ref_vne;
        expected[AIM_H5_4C_FIELD_C_ENDPOINT] = expected[AIM_H5_4C_FIELD_C_VOLUME] = ref_c;
        expected[AIM_H5_4C_FIELD_G_ENDPOINT] = expected[AIM_H5_4C_FIELD_G_VOLUME] = ref_g;
        expected[AIM_H5_4C_FIELD_R_ENDPOINT] = expected[AIM_H5_4C_FIELD_R_VOLUME] = ref_r;
        expected[AIM_H5_4C_FIELD_B_ENDPOINT] = expected[AIM_H5_4C_FIELD_B_VOLUME] = ref_b;
        printf(" field_reference=analytic");
        for (int i = 0; i < AIM_H5_4C_FIELD_VALUE_COUNT; ++i) {
            const int matched = cli_field_value_matches(field->value[i], expected[i], field->error[i]);
            printf(" field_d%s=%+.3e field_err_%s=%.3e", channel_names[i], field->value[i] - expected[i],
                   channel_names[i], field->error[i]);
            if (!matched) ok = 0;
        }
        if (!cli_field_value_matches(field->reference_N, ref_n, field->error[AIM_H5_4C_FIELD_N]) ||
            !cli_field_value_matches(field->reference_T_dirac, ref_t,
                                     field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED]) ||
            !cli_field_value_matches(field->reference_V_ne, ref_vne,
                                     field->error[AIM_H5_4C_FIELD_VNE_FIELD]) ||
            !cli_field_value_matches(field->reference_E_coulomb, ref_dc,
                field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD] +
                field->error[AIM_H5_4C_FIELD_C_VOLUME]) ||
            !cli_field_value_matches(field->reference_E_dcg, ref_dcg,
                field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD] +
                field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->error[AIM_H5_4C_FIELD_G_VOLUME]) ||
            !cli_field_value_matches(field->reference_E_dcb, ref_dcb,
                field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + field->error[AIM_H5_4C_FIELD_VNE_FIELD] +
                field->error[AIM_H5_4C_FIELD_C_VOLUME] + field->error[AIM_H5_4C_FIELD_B_VOLUME])) ok = 0;
    }

    const double field_dc = field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] +
        field->value[AIM_H5_4C_FIELD_VNE_FIELD] + field->value[AIM_H5_4C_FIELD_C_VOLUME];
    const double field_dcg = field_dc + field->value[AIM_H5_4C_FIELD_G_VOLUME];
    const double field_dcb = field_dc + field->value[AIM_H5_4C_FIELD_B_VOLUME];
    const double field_energy = cli_field_energy(field, field->operator_flag);
    const int energy_records_match = cli_field_exact_close(field->field_E_coulomb, field_dc) &&
        cli_field_exact_close(field->field_E_dcg, field_dcg) &&
        cli_field_exact_close(field->field_E_dcb, field_dcb);
    const double dc_error = field->error[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] +
        field->error[AIM_H5_4C_FIELD_VNE_FIELD] + field->error[AIM_H5_4C_FIELD_C_VOLUME];
    const double dcg_error = dc_error + field->error[AIM_H5_4C_FIELD_G_VOLUME];
    const double dcb_error = dc_error + field->error[AIM_H5_4C_FIELD_B_VOLUME];
    const int energy_refs_match = refs_ok && cli_field_value_matches(field_dc, ref_dc, dc_error) &&
        cli_field_value_matches(field_dcg, ref_dcg, dcg_error) &&
        cli_field_value_matches(field_dcb, ref_dcb, dcb_error);
    const double breit_residual = field->value[AIM_H5_4C_FIELD_B_VOLUME] -
        field->value[AIM_H5_4C_FIELD_G_VOLUME] - field->value[AIM_H5_4C_FIELD_R_VOLUME];
    const double breit_error = field->error[AIM_H5_4C_FIELD_B_VOLUME] +
        field->error[AIM_H5_4C_FIELD_G_VOLUME] + field->error[AIM_H5_4C_FIELD_R_VOLUME];
    const int breit_matches = isfinite(breit_residual) && isfinite(breit_error) &&
        fabs(breit_residual) <= 5e-8 + 8.0 * breit_error;
    const double signed_t = field->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED];
    const double field_potential = field_energy - signed_t;
    const int basin_energy_matches = cli_field_exact_close(basin_potential, field_potential) &&
        cli_field_exact_close(signed_t + basin_potential, basin_energy) &&
        cli_field_exact_close(basin_energy, field_energy);
    printf(" field_energy_closure=%s one_basin=%s signed_T_plus_V=%.12g V_field=%.12g E=%.12g field_dE_row=%+.3e"
           " E_DC=%.12g E_DCG=%.12g E_DCB=%.12g dBreit_G_plus_R=%+.3e",
           energy_refs_match && energy_records_match && breit_matches && basin_energy_matches ? "passed" : "failed",
           nat == 1 && has_bie && isfinite(basin_energy) ? "yes" : "failed",
           signed_t + basin_potential, basin_potential, field_energy,
           signed_t + basin_potential - basin_energy,
           field->field_E_coulomb, field->field_E_dcg, field->field_E_dcb, breit_residual);
    if (!energy_refs_match || !energy_records_match || !breit_matches || nat != 1 || !has_bie ||
        !basin_energy_matches) ok = 0;

    const double population_scale = fmax(1.0, fmax(fabs(field->value[AIM_H5_4C_FIELD_N]), fabs(basin_count)));
    const double population_tolerance = fmax(5e-8 + 8.0 * field->error[AIM_H5_4C_FIELD_N],
                                             1e-10 + 64.0 * DBL_EPSILON * population_scale);
    if (!isfinite(electrons) || !isfinite(trace) || !isfinite(basin_count) ||
        fabs(field->value[AIM_H5_4C_FIELD_N] - ref_n) > population_tolerance ||
        fabs(field->value[AIM_H5_4C_FIELD_N] - basin_count) > population_tolerance ||
        fabs(field->electron_count - electrons) > 1e-6 || fabs(field->rdm_trace - trace) > 1e-6) {
        printf(" field_population=failed field_N=%.12g basin_N=%.12g state_N=%.12g tol_N=%.3e",
               field->value[AIM_H5_4C_FIELD_N], basin_count, electrons, population_tolerance);
        ok = 0;
    } else {
        printf(" field_population=passed field_N=%.12g basin_N=%.12g state_N=%.12g tol_N=%.3e",
               field->value[AIM_H5_4C_FIELD_N], basin_count, electrons, population_tolerance);
    }

    double native_terms[4] = {NAN, NAN, NAN, NAN};
    const int32_t native_rc = aim_4c_mol_ref_native_terms(NULL, d, native_terms);
    const int native_analytic = native_rc == AIM_OK;
    int native_record_matches = 1;
    if (field->native_status == 1) {
        native_record_matches = field->native_state_matches == 1 && native_analytic;
        for (int k = 0; k < 4 && native_record_matches; ++k) {
            native_record_matches = isfinite(native_terms[k]) && isfinite(field->native_aim_terms[k]) &&
                isfinite(field->native_host_terms[k]) && isfinite(field->native_host_minus_aim[k]) &&
                fabs(native_terms[k] - field->native_aim_terms[k]) <= 1e-6 &&
                fabs(field->native_host_minus_aim[k]) <= 1e-6;
        }
    } else if (field->native_status == 0) {
        native_record_matches = field->native_state_matches == -1 &&
            field->rdm_trace <= 1.0 + 1e-8;
    } else {
        native_record_matches = 0;
    }
    printf(" field_native_record=%s field_native_status=%d native_analytic_terms=%s",
           native_record_matches ? "matched" : "failed", (int)field->native_status,
           native_analytic ? "available" : "unavailable");
    if (!native_record_matches) ok = 0;
    if (audit_native_manifest) {
        if (native_analytic) {
            if (!cli_native_term_audit(spec, native_terms, "analytic_4c_field", NULL,
                                       unresolved, unresolved_cap)) ok = 0;
        } else {
            printf(" native_terms=unresolved native_terms_reason=analytic_native_terms_unavailable");
            cli_note_unresolved(unresolved, unresolved_cap, "analytic_native_terms_unavailable");
        }
    }
    if (molecular_out) *molecular_out = refs_ok ?
        (field->operator_flag == AIM_4C_BIE_COULOMB ? ref_dc :
         field->operator_flag == AIM_4C_BIE_GAUNT ? ref_dcg :
         field->operator_flag == AIM_4C_BIE_BREIT ? ref_dcb : NAN) : NAN;
    if (regional_out) *regional_out = field_energy;
    return ok;
}

static const char *cli_qc_energy_state_error(const cli_qc_energy *qc, const aim_wfn *wfn,
                                           const aim_wfx_4c_density *d)
{
    aim_wfx_state_identity state;
    int32_t status = wfn ? aim_wfn_get_wfx_state_identity(wfn, &state) :
        aim_wfx_4c_density_get_state_identity(d, &state);
    if (status != AIM_OK) return "state_read_failed";
    if (state.density_kind == AIM_WFX_ZVEC_RELAXED) return "relaxed_response_density";
    if (state.identity_record_present) {
        if (!state.selected || !state.solved || !state.converged) return "state_not_selected_and_converged";
        if (state.has_energy && (!isfinite(state.energy_hartree) ||
            fabs(state.energy_hartree - qc->ref.native) > qc->ref.molecular_tolerance))
            return "selected_state_energy_mismatch";
    }
    return NULL;
}

static int cli_qc_energy_closure(const cli_qc_energy *qc, double molecular, double regional)
{
    const cli_qc_reference *ref = &qc->ref;
    double residuals[3];
    int pass = cli_qc_residuals(ref, molecular, regional, residuals);
    printf(" qc_energy=%s qc_operator=%s units=Ha E_native=%.17g E_AIM_molecular=%.17g E_AIM_regional=%.17g"
           " dE_mol_native=%+.9g tol_mol=%.9g dE_reg_mol=%+.9g tol_reg=%.9g"
           " dE_reg_native=%+.9g tol_end=%.9g native_reference=caller_supplied",
           pass ? "passed" : "failed", qc->operator_name, ref->native, molecular, regional,
           residuals[0], ref->molecular_tolerance, residuals[1], ref->regional_tolerance,
           residuals[2], ref->end_to_end_tolerance);
    return pass;
}

/* A container with no AIM results (a WFX or an AIM-H5 as its host exported it): say what is missing and what to run,
 * instead of a bare "failed to read" (B33). Returns 1 when something is missing, 0 when the results are there and the
 * read failed for another reason. */
static int cli_explain_missing_results(const char *spec, const char *label)
{
    int32_t ncps = -1, nat = 0, has_bie = 0;
    const int have_topology = aim_h5_read_topology(spec, &ncps, 0, NULL, NULL) == AIM_OK && ncps >= 0;
    const int have_basins = aim_h5_read_basins(spec, &nat, &has_bie, 0, NULL, NULL) == AIM_OK && nat > 0;
    if (have_topology && have_basins) return 0;
    fprintf(stderr, "ERROR: molecule \"%s\" holds no AIM results to verify (missing: %s%s%s).\n", label,
            have_topology ? "" : "critical-point topology", (!have_topology && !have_basins) ? ", " : "",
            have_basins ? "" : "basin integration");
    fprintf(stderr, "       The input is a state as its host exported it; verify checks what %s run computed from it.\n"
                    "       Run \"%s run <input> --aimh5 <out.aimh5>\" first, then verify <out.aimh5>.\n",
            AIM_CLI_NAME, AIM_CLI_NAME);
    return 1;
}

/* The THEORY_CELL and THEORY_CHAIN lines of a state in an AIM-H5 container (CONVENTIONS.md 4.13): the cell and the chain that its
 * records make, from the container as it is now, which for a run is what /aim/theory_cell holds when this binary made the run. */
static int cli_print_theory_cell(const char *container_spec)
{
    aim_theory_cell cell;
    char line[1536];
    const int32_t rc = aim_h5_theory_cell(container_spec, &cell);
    if (rc != AIM_OK) {
        printf("  THEORY_CELL unreadable rc=%d\n", (int)rc);
        return 1;
    }
    int bad = 0;
    if (aim_theory_cell_format(&cell, line, sizeof(line)) != AIM_OK) {
        printf("  THEORY_CELL unreadable reason=line_too_long\n");
        bad = 1;
    } else {
        printf("  %s\n", line);
    }
    if (aim_theory_chain_format(&cell, line, sizeof(line)) != AIM_OK) {
        printf("  THEORY_CHAIN unreadable reason=line_too_long\n");
        bad = 1;
    } else {
        printf("  %s\n", line);
    }
    return bad;
}

static int cli_verify_one(
    const aim_ctx *vctx, const char *spec, const char *label, int audit, const cli_qc_energy *qc)
{
    aim_cli_summary sum;
    if (collect_summary(spec, AIM_OK, &sum) != AIM_OK) {
        if (!cli_explain_missing_results(spec, label)) {
            fprintf(stderr, "ERROR: failed to read topology and basin results for %s\n", label);
        }
        return 1;
    }
    print_mol_line(label, &sum);
    print_multinuclear(&sum);
    if (!audit) return 0;
    cli_print_theory_cell(spec);
    /* a density-grid route writes research_grade = 0 because it is experimental (B18, B19), not because it is a DF fit: its audit
     * goes on and checks what it can check */
    if (sum.eval_mode == AIM_DF_MODE_ONLY || (sum.research_grade == 0 && !sum.has_route)) {
        printf("  AUDIT %s eval_mode=%s research_grade=%d reason=non_research_df_only status=failed\n",
               label, cli_eval_mode_str(sum.eval_mode), (int)sum.research_grade);
        return 1;
    }

    aim_wfn *wfn = NULL;
    aim_wfx_4c_density *d = NULL;
    double electrons = NAN, trace = NAN;
    int independent_count = 0;
    int32_t errors_present = 0;
    int have_errors = aim_h5_read_basin_errors_present(spec, &errors_present) == AIM_OK && errors_present;
    int ok = sum.topology_consistent && !sum.invalid_population &&
        (sum.field_claimed || (have_errors && !sum.n_unconverged_basins));
    /* Unresolved and unavailable items, named: the audit is "partial", not "passed", while any remains (below) */
    char unresolved[512] = "";
    int fail_flags = AIM_CPS_TRUNCATED | AIM_CPS_SOURCE_FAILED | AIM_CPS_LOCAL_TEST_FAILED |
                     AIM_CPS_STILL_FINDING | AIM_CPS_DENSITY_AT_BOX;
    if (sum.cp_flags & fail_flags) ok = 0;
    /* An experimental density-grid route (B18, B19) is unresolved quality, not a mismatch: what the audit checks (the topology, the
     * populations against the electron count) still passes or fails, and a file that fails nothing ends in partial (exit 0), never
     * passed: the route is an unresolved item (experimental_grid_route), as is the electron count of the isolated box. */
    int count_unresolved = 0;
    printf("  AUDIT %s", label);
    if (sum.bie_status_rc == AIM_OK) {
        printf(" bie_status=%s", sum.bie_status.status);
        if (sum.bie_status.reason[0]) printf(" bie_reason=%s", sum.bie_status.reason);
        if (sum.import.present && sum.import.declared_determinant) printf(" pair_density_source=user_declared_single_determinant");
        if (strcmp(sum.bie_status.status, "convergence_unresolved") == 0) ok = 0;
        if (strcmp(sum.bie_status.status, "unsupported") == 0 ||
            strcmp(sum.bie_status.status, "unavailable") == 0 ||
            strcmp(sum.bie_status.status, "convergence_unresolved") == 0) {
            cli_note_unresolved(unresolved, sizeof(unresolved),
                                sum.bie_status.reason[0] ? sum.bie_status.reason : sum.bie_status.status);
        }
    }
    if (sum.has_route) {
        printf(" route=%s route_status=%s release=%s blockers=%s", sum.route.route,
               sum.route.status[0] ? sum.route.status : "experimental", sum.route.release[0] ? sum.route.release : "unknown",
               sum.route.blockers);
        cli_note_unresolved(unresolved, sizeof(unresolved), "experimental_grid_route");
    }

    if (sum.periodic) {
        electrons = sum.periodic_electrons;
        independent_count = sum.periodic_count_reported;
        printf(" domain=periodic reference=%s", independent_count ? "producer" : "unavailable");
        if (!independent_count && isfinite(electrons)) printf(" grid_electrons=%.9g", electrons);
        if (sum.euler != 0 || sum.ncps == 0 || (sum.cp_flags & AIM_CPS_PH_MISMATCH)) ok = 0;
    } else {
        int separate = (sum.cp_flags & AIM_CPS_SEPARATE_REGIONS) && sum.euler >= 2 && sum.euler <= sum.counts_nbrc[0];
        if ((sum.euler != 1 || (sum.cp_flags & AIM_CPS_PH_MISMATCH)) && !separate) ok = 0;
        if (sum.has_route) {
            /* the isolated box: the audit has no reader of its electron count, so the closure is unresolved, not failed */
            printf(" domain=uniform_grid reference=unavailable");
            count_unresolved = 1;
            cli_note_unresolved(unresolved, sizeof(unresolved), "reference_electron_count");
        } else {
            if (!sum.is_4c) wfn = aim_wfn_load_file(spec, NULL, NULL, NULL, NULL);
            if (wfn) {
                electrons = aim_wfn_nelec(wfn);
                independent_count = 1;
                printf(" domain=molecular reference=wavefunction");
            } else {
                d = aim_wfx_4c_density_load_project_state(spec, NULL);
                cli_spinor_state info;
                if (d && cli_spinor_state_info(d, &info) == AIM_OK) {
                    electrons = info.electrons;
                    trace = info.trace;
                    independent_count = 1;
                    printf(" domain=spinor state=%d kind=%s rdm_trace=%.9g",
                           (int)info.state, info.kind, trace);
                } else {
                    printf(" domain=molecular reference=unavailable");
                    ok = 0;
                }
            }
        }
    }
    /* The convergence the host recorded for the selected state. A state the host did not converge is an input AIM
     * can analyse but not qualify: the audit says so and stays partial (an input without a state record has no flag
     * to report, and keeps the status it had). */
    if (!sum.periodic && !sum.has_route && (wfn || d)) {
        aim_wfx_state_identity identity;
        memset(&identity, 0, sizeof(identity));
        const int32_t identity_rc = wfn ? aim_wfn_get_wfx_state_identity(wfn, &identity)
                                        : aim_wfx_4c_density_get_state_identity(d, &identity);
        if (identity_rc == AIM_OK && identity.identity_record_present) {
            printf(" state_converged=%d", identity.converged ? 1 : 0);
            if (!identity.converged)
                cli_note_unresolved(unresolved, sizeof(unresolved), "state_not_converged");
            if (!identity.solved) {
                printf(" state_solved=0");
                cli_note_unresolved(unresolved, sizeof(unresolved), "state_not_solved");
            }
        } else {
            printf(" state_converged=unavailable");
        }
    }
    double residual = sum.sum_N - electrons;
    double tol_n = (vctx && aim_ctx_param_is_set(vctx, aim_param_find("verify.audit_pop_tol")))
        ? cli_ctx_param_f64_or(vctx, "verify.audit_pop_tol", 2e-2)
        : fmax(0.005, 0.0002 * electrons);
    if (independent_count) printf(" electrons=%.9g dN=%+.6g tol_N=%.6g", electrons, residual, tol_n);
    else printf(" electrons=unavailable dN=unavailable");
    printf(" chi=%d cp_flags=%d", (int)sum.euler, (int)sum.cp_flags);
    if (!sum.topology_consistent) printf(" topology_counts=failed");
    if (sum.invalid_population) printf(" basin_population=invalid");
    if (sum.has_field && strcmp(sum.field.method, "adaptive_vector_ray_v2") == 0)
        printf(" field_error_estimate=embedded_radial_angular_difference_uncertified trajectory_outer_estimates=unavailable");
    else if (sum.has_field) printf(" field_error_estimate=successive_uncertified");
    else if (sum.field_claimed) printf(" field_diagnostics=unavailable");
    else if (have_errors) printf(" unconverged=%d", (int)sum.n_unconverged_basins);
    else printf(" unconverged=unavailable");
    if (!count_unresolved && (!independent_count || !isfinite(electrons) || electrons < 0.0 ||
        !isfinite(residual) || fabs(residual) > tol_n)) ok = 0;
    if (!sum.periodic && (sum.invalid_kinetic || (sum.n_kinetic != 0 && sum.n_kinetic != sum.nat))) {
        printf(" basin_kinetic_components=failed");
        ok = 0;
    }
    if (d && sum.field_claimed) {
        printf(" field_kinetic_components=%s regional_K2=open",
               sum.has_field ? "recorded_signed_Dirac" : "unavailable");
    } else if (d) {
        double n_ref = NAN, t_ref = NAN, vne = NAN, dip[3];
        int32_t rc = aim_4c_mol_ref_1e(NULL, d, &n_ref, &t_ref, &vne, dip);
        if (rc != AIM_OK || !isfinite(n_ref) || !isfinite(trace) ||
            fabs(n_ref - electrons) > tol_n || fabs(trace - electrons) > tol_n) ok = 0;
        if (rc == AIM_OK && isfinite(t_ref)) {
            double tol_t = fmax(1e-4, 8e-4 * fabs(t_ref));
            double dt = fmax(fabs(sum.sum_G - t_ref), fabs(sum.sum_K - t_ref));
            printf(" T_dirac_ref=%.12g max_dT=%.6g tol_T=%.6g max_basin_K_minus_G_minus_L=%.6g",
                   t_ref, dt, tol_t, sum.max_kinetic_residual);
            if (sum.n_kinetic != sum.nat || sum.max_abs_basin_L > 1e-10 || !isfinite(dt) || dt > tol_t) ok = 0;
        } else {
            printf(" T_dirac=unavailable");
            if (sum.n_kinetic != 0) ok = 0;
        }
        printf(" density_laplacian=unavailable");
    } else if (wfn && sum.n_kinetic == sum.nat) {
        double tol_l = (vctx && aim_ctx_param_is_set(vctx, aim_param_find("verify.audit_lap_tol")))
            ? cli_ctx_param_f64_or(vctx, "verify.audit_lap_tol", 5e-2)
            : fmax(1e-3, 2e-5 * fmax(1.0, electrons));
        printf(" sum_L=%+.6g tol_L=%.6g max_basin_K_minus_G_minus_L=%.6g",
               sum.sum_L, tol_l, sum.max_kinetic_residual);
        if (!isfinite(sum.sum_L) || fabs(sum.sum_L) > tol_l) ok = 0;
    } else {
        printf(" sum_L=unavailable");
        /* a molecular scalar handle without regional kinetic components has no Laplacian check at all */
        if (!sum.periodic && wfn) cli_note_unresolved(unresolved, sizeof(unresolved), "kinetic_components");
    }

    double source_energy = NAN;
    if (!sum.periodic && aim_h5_read_source_energy(spec, &source_energy) == AIM_OK)
        printf(" source_energy=%.12g source_energy_comparison=unqualified", source_energy);
    if (sum.has_bie && sum.invalid_bie_components) {
        printf(" basin_energy_components=failed");
        ok = 0;
    }
    /* the closure below is that of the sum, which every partition satisfies; the rows are those of this one */
    if (sum.has_bie && sum.bie_partition[0])
        printf(" bie_partition=%s%s", sum.bie_partition, sum.bie_partition_inferred ? "(inferred)" : "");
    if (wfn && wfn->ks_defined) {
        /* the pair density of a Kohn-Sham state is a model: the exact exchange of its orbitals times the exact-exchange
         * coefficient, and the semilocal energy density of the host's functional (never an exact 2-RDM) */
        char name[96];
        cli_token_text(wfn->ks_def.name[0] ? wfn->ks_def.name : "UNNAMED", name, sizeof(name));
        printf(" pair_density=model pair_density_model=ks_functional xc_functional=%s xc_exact_exchange=%.6g", name,
               wfn->ks_def.exact_exchange[0]);
    }
    {
        /* the pair density of a coupled-cluster state is the Hermitian part of a density that is not Hermitian (CONVENTIONS.md
         * 4.9): the audit measures what the stored block drops on the raw record the host archived, checks that the stored
         * block is that Hermitian part, and says that the pair need not be N-representable (the closure below is of the
         * coupled-cluster energy, which the unrelaxed Lambda density reproduces). It reads the archive of the file, so it
         * holds on the spinor route as well, which keeps no scalar handle. */
        aim_cc_pair_report cc_pair;
        if (aim_cc_pair_report_load(spec, &cc_pair) == AIM_OK) {
            if (cc_pair.has_stored_record) {
                printf(" cc_pair=%s cc_pair_kind=%s cc_pair_orbitals=%llu cc_pair_spin_summed=%d",
                       cc_pair.has_raw_record ? "hermitian_part_of_raw" : "hermitian_part_raw_not_archived",
                       aim_wfx_density_kind_token(cc_pair.density_kind), (unsigned long long)cc_pair.n_orbitals,
                       cc_pair.spin_summed);
                if (cc_pair.has_raw_record) {
                    const int consistent = isfinite(cc_pair.hermitian_residual) && cc_pair.hermitian_residual <= 1e-8;
                    printf(" cc_pair_antihermitian_max=%.3e cc_pair_antihermitian_fro=%.3e cc_pair_hermitian_residual=%.3e"
                           " cc_pair_hermitian_check=%s",
                           cc_pair.antihermitian_max, cc_pair.antihermitian_fro, cc_pair.hermitian_residual,
                           consistent ? "passed" : "failed");
                    if (!consistent) ok = 0;
                }
                printf(" cc_pair_n_representability=not_required");
            } else {
                printf(" cc_pair=unavailable cc_pair_kind=%s cc_pair_status=%s", aim_wfx_density_kind_token(cc_pair.density_kind),
                       cc_pair.coverage_status[0] ? cc_pair.coverage_status : "absent");
                if (cc_pair.coverage_code[0]) printf(" cc_pair_reason=%s", cc_pair.coverage_code);
            }
        }
    }
    double molecular = NAN;
    double field_regional = NAN;
    int field_path_audited = 0;
    const char *qc_issue = "molecular_energy_unavailable";
    char one_electron_reason[96] = "";
    int one_electron_evaluated = 1;
    int audited = 0; /* a native_terms token was printed: otherwise the host's manifest is compared below */
    if (sum.field_claimed && !sum.has_field) {
        if (sum.field_record_status == AIM_ERR_UNSUPPORTED) {
            printf(" energy_closure=unresolved energy_operator=punctured_maxwell_field field_diagnostics=unavailable");
            cli_note_unresolved(unresolved, sizeof(unresolved), "field_diagnostics_unavailable");
            qc_issue = "field_diagnostics_unavailable";
        } else {
            printf(" energy_closure=failed energy_operator=punctured_maxwell_field field_diagnostics=malformed");
            ok = 0;
            qc_issue = "field_diagnostics_malformed";
        }
        audited = 1;
    } else if (sum.has_field) {
        if (!d || !sum.is_4c) {
            printf(" energy_closure=failed energy_operator=punctured_maxwell_field field_state=unavailable");
            ok = 0;
            qc_issue = "field_spinor_state_unavailable";
        } else {
            const int field_ok = cli_audit_4c_field_partition(
                spec, &sum.field, d, sum.nat, sum.has_bie, sum.sum_N, sum.sum_field_V_BIE, sum.sum_E_BIE,
                electrons, trace, &molecular, &field_regional, unresolved, sizeof(unresolved), !qc);
            field_path_audited = 1;
            audited = 1;
            if (!field_ok) {
                ok = 0;
                qc_issue = "field_partition_audit_failed";
            } else if (qc && qc->native && sum.field.native_status != 1) {
                qc_issue = "native_operator_unknown";
            } else if (qc && !qc->native && qc->spinor_operator != sum.field.operator_flag) {
                qc_issue = "operator_mismatch";
            } else {
                qc_issue = NULL;
            }
            if (!qc) {
                const char *operator_name = cli_spinor_energy_operator_name(sum.field.operator_flag);
                if (!cli_audit_energy(vctx, field_regional, molecular, 1,
                                      operator_name ? operator_name : "punctured_maxwell_field")) ok = 0;
                printf(" native_operator=%s native_reference=analytic_field", sum.field.operator_name);
            }
        }
    } else if (!sum.has_bie) {
        printf(" energy_closure=unavailable");
        if (wfn) {
            /* no pair density, so no pair energies: the reason, when the file's declarations give one (B24) */
            char pair_reason[64];
            if (aim_wfn_pair_density_unavailable(wfn, pair_reason, sizeof(pair_reason)) == 1) {
                printf(" pair_density=unavailable");
                if (pair_reason[0]) printf(" pair_density_reason=%s", pair_reason);
            }
        }
        cli_note_unresolved(unresolved, sizeof(unresolved), "energy_closure");
        qc_issue = "regional_energy_unavailable";
    } else if (wfn) {
        aim_energy_breakdown energy;
        /* a declared Hamiltonian whose one-electron operator is not the nonrelativistic T + V_ne (X2C, DKH, ZORA,
         * ECP, ...) is not evaluated by AIM: the host's one-electron term is then not compared */
        one_electron_evaluated = aim_wfn_one_electron_operator_evaluated(wfn, one_electron_reason,
                                                                         sizeof(one_electron_reason)) != 0;
        const int32_t energy_rc = aim_recompute_total_energy(NULL, wfn, NULL, &energy);
        if (energy_rc == AIM_OK) {
            molecular = energy.e_total - energy.e_uniform_electric;
            if (!qc && !cli_audit_energy(vctx, sum.sum_E_BIE, molecular, sum.nat, "nonrelativistic_coulomb")) ok = 0;
            if (!qc) {
                /* the repulsion among the external point charges, in neither this energy nor the basin energies,
                 * is reported with the terms */
                audited = 1;
                if (!cli_scalar_term_audit(spec, wfn, &energy, energy_rc, unresolved, sizeof(unresolved))) ok = 0;
            }
            qc_issue = qc && (qc->spinor_operator || qc->native) ? "operator_mismatch" : NULL;
            if (qc && !qc_issue && !one_electron_evaluated) qc_issue = one_electron_reason;
        } else {
            /* an operator AIM does not evaluate (an <EDF> core or ECP, an external magnetic field or vector
             * potential, no pair density) leaves the closure unresolved; any other failure to evaluate is a failure */
            if (energy_rc == AIM_ERR_UNSUPPORTED) {
                printf(" energy_closure=unresolved energy_reference=unavailable");
                cli_note_unresolved(unresolved, sizeof(unresolved), "energy_closure");
            } else {
                printf(" energy_closure=unverified energy_reference=unavailable");
                ok = 0;
                audited = 1; /* failed: no second attempt at the terms */
            }
        }
    } else if (d) {
        uint32_t op = 0;
        double ref = NAN;
        int32_t op_rc = aim_h5_read_4c_energy_operator(spec, &op);
        const char *name = op_rc == AIM_OK ? cli_spinor_energy_operator_name(op) : NULL;
        aim_h5_4c_native_record nat;
        const int has_nat = aim_h5_read_4c_native(spec, &nat) == AIM_OK;
        if (has_nat && nat.status == 1) {
            /* Basin energies partition the operator the host SCF used. */
            double terms[4];
            const int analytic = aim_4c_mol_ref_native_terms(NULL, d, terms) == AIM_OK;
            if (!analytic) memcpy(terms, nat.term_aim, sizeof(terms));
            const double total = terms[0] + terms[1] + terms[2] + terms[3];
            const char *source = analytic ? "analytic" : "run_reference";
            double e_ext = 0.0;
            int32_t n_ext = 0;
            if (!qc && aim_wfx_4c_density_external_charge_self_energy(d, &e_ext, &n_ext) == AIM_OK && n_ext > 0) {
                printf(" external_charges=%d external_charge_self_energy=%+.12f", (int)n_ext, e_ext);
            }
            if (qc && !qc->native) {
                qc_issue = "operator_mismatch";
            } else if (isfinite(total)) {
                molecular = total;
                if (!qc) {
                    printf(" native_operator=%s native_reference=%s", nat.op, source);
                    if (!cli_audit_energy(vctx, sum.sum_E_BIE, total, sum.nat, "NATIVE")) ok = 0;
                    audited = 1;
                    if (!cli_native_term_audit(spec, terms, source, NULL, unresolved, sizeof(unresolved))) ok = 0;
                }
                qc_issue = NULL;
            } else {
                printf(" energy_closure=unresolved energy_operator=NATIVE energy_reference=native_reference_unavailable");
                cli_note_unresolved(unresolved, sizeof(unresolved), "energy_closure");
                qc_issue = "native_reference_unavailable";
                if (!qc) {
                    /* the terms that are known, and the host's own names of those that are not */
                    audited = 1;
                    if (!cli_native_term_audit(spec, terms, source, NULL, unresolved, sizeof(unresolved))) ok = 0;
                }
            }
        } else if (qc && qc->native) {
            qc_issue = has_nat ? "native_operator_unresolved" : "native_operator_unknown";
        } else if (qc && name && op != qc->spinor_operator) {
            qc_issue = "operator_mismatch";
        } else if (name && aim_4c_mol_ref_energy(NULL, d, op, &ref) == AIM_OK) {
            molecular = ref;
            if (!qc) {
                if (!cli_audit_energy(vctx, sum.sum_E_BIE, ref, sum.nat, name)) ok = 0;
                if (has_nat) {
                    printf(" native_energy=unresolved native_reason=%s", nat.reason[0] ? nat.reason : "unknown");
                    cli_note_unresolved(unresolved, sizeof(unresolved), "native_energy");
                }
                double terms[4] = {NAN, NAN, NAN, NAN};
                (void)aim_4c_mol_ref_native_terms(NULL, d, terms);
                audited = 1;
                if (!cli_native_term_audit(spec, terms, "analytic_partial", NULL, unresolved, sizeof(unresolved))) ok = 0;
            }
            qc_issue = NULL;
        } else if (op_rc == AIM_OK && name) {
            /* The operator is known but its analytic contraction is out of reach (size): unresolved, not failed. */
            printf(" energy_closure=unresolved energy_operator=%s energy_reference=analytic_contraction_unavailable", name);
            cli_note_unresolved(unresolved, sizeof(unresolved), "energy_closure");
            qc_issue = "analytic_contraction_unavailable";
            if (!qc) {
                /* the terms come from the same contraction, so they are not evaluated here either */
                printf(" native_terms=unresolved native_terms_reason=analytic_contraction_unavailable");
                cli_note_unresolved(unresolved, sizeof(unresolved), "analytic_contraction_unavailable");
                audited = 1;
            }
        } else {
            printf(" energy_closure=unverified energy_reference=operator_metadata_unavailable");
            ok = 0;
            audited = 1;
        }
    } else {
        printf(" energy_closure=unverified");
        ok = 0;
        audited = 1;
    }
    if (!qc && !sum.periodic && !audited) {
        /* Nothing above reached the host's manifest (no basin energies, hence no closure; a Kohn-Sham state; an
         * operator AIM cannot contract): compare it with what AIM can evaluate, or say why it cannot be compared. A
         * file with no manifest is not evaluated at all. */
        if (cli_multicomponent_species(spec) > 0) {
            (void)cli_multicomponent_terms_unresolved(unresolved, sizeof(unresolved));
        } else if (!cli_host_manifest_present(spec)) {
            aim_one_electron_operator operator_record;
            if (d && aim_h5_read_one_electron_operator(spec, &operator_record) == AIM_OK)
                cli_print_one_electron_operator(&operator_record);
            printf(" native_terms=unresolved native_terms_reason=host_energy_manifest_absent");
            cli_note_unresolved(unresolved, sizeof(unresolved), "host_energy_manifest_absent");
        } else if (wfn) {
            aim_energy_breakdown energy;
            const int32_t energy_rc = aim_recompute_total_energy((aim_ctx *)vctx, wfn, NULL, &energy);
            if (energy_rc == AIM_OK || energy_rc == AIM_ERR_UNSUPPORTED) {
                if (!cli_scalar_term_audit(spec, wfn, &energy, energy_rc, unresolved, sizeof(unresolved))) ok = 0;
            } else {
                printf(" native_terms=unresolved native_terms_reason=molecular_terms_unavailable");
                cli_note_unresolved(unresolved, sizeof(unresolved), "molecular_terms_unavailable");
            }
        } else if (d) {
            double terms[4] = {NAN, NAN, NAN, NAN};
            (void)aim_4c_mol_ref_native_terms((aim_ctx *)vctx, d, terms);
            double e_ext = 0.0;
            int32_t n_ext = 0;
            if (aim_wfx_4c_density_external_charge_self_energy(d, &e_ext, &n_ext) == AIM_OK && n_ext > 0) {
                printf(" external_charges=%d external_charge_self_energy=%+.12f", (int)n_ext, e_ext);
            }
            /* an operator AIM does not evaluate (X2C, ...) is named, and its one-electron term is not compared with a
             * Dirac one-electron energy, which is another quantity; the repulsion of the nuclei still is */
            aim_one_electron_operator operator_record;
            const int has_operator_record = aim_h5_read_one_electron_operator(spec, &operator_record) == AIM_OK;
            char operator_reason[96] = "";
            const char *spinor_reason = cli_spinor_one_electron_reason(
                d, &operator_record, has_operator_record, operator_reason, sizeof(operator_reason));
            if (spinor_reason) terms[0] = NAN;
            if (has_operator_record) cli_print_one_electron_operator(&operator_record);
            if (!cli_native_term_audit(spec, terms, "analytic_partial", spinor_reason, unresolved,
                                       sizeof(unresolved))) ok = 0;
        }
    }
    if (qc) {
        /* the host's total of a multicomponent state includes the quantum species, which the electronic energies of AIM
         * do not: unresolved, never a residual (B21) */
        if (cli_multicomponent_species(spec) > 0) qc_issue = "multicomponent_operator_not_consumed";
        /* AIM's molecular energy uses exact integrals: against a host that approximated them the difference is the
         * approximation's, and is named rather than reported as a failure of the energy */
        if (!qc_issue && cli_declares_two_electron_approximation(spec)) qc_issue = "two_electron_approximation_not_evaluated";
        if (!qc_issue) qc_issue = cli_qc_energy_state_error(qc, wfn, d);
        if (!qc_issue && !cli_energy_field_free(wfn, d)) qc_issue = "external_field_operator_unsupported";
        if (!qc_issue && !isfinite(molecular)) qc_issue = "molecular_energy_unavailable";
        if (!qc_issue && sum.has_field && (!field_path_audited || !isfinite(field_regional)))
            qc_issue = "regional_energy_unavailable_or_invalid";
        if (!qc_issue && !sum.has_field && (!isfinite(sum.sum_E_BIE) || sum.invalid_bie_components))
            qc_issue = "regional_energy_unavailable_or_invalid";
        if (qc_issue) {
            printf(" qc_energy=unresolved qc_operator=%s units=Ha E_native=%.17g reason=%s",
                   qc->operator_name, qc->ref.native, qc_issue);
            ok = 0;
        } else if (!cli_qc_energy_closure(qc, molecular, sum.has_field ? field_regional : sum.sum_E_BIE)) ok = 0;
    }
    if (sum.n_empty_energy > 0) {
        printf(" empty_basin_energy=%d", (int)sum.n_empty_energy);
        ok = 0;
    }
    /* passed: every checked term passes and nothing is unresolved or unavailable; partial: nothing failed but an
     * item is unresolved or unavailable (named in unresolved=); failed: any mismatch. Only failed exits non-zero. */
    if (sum.has_route && ok) printf(" reason=experimental_grid_route"); /* what makes a density-grid route partial, B18 and B19 */
    if (unresolved[0]) printf(" unresolved=%s", unresolved);
    printf(" status=%s\n", !ok ? "failed" : (unresolved[0] ? "partial" : "passed"));
    aim_wfn_destroy(wfn);
    aim_wfx_4c_density_destroy(d);
    return !ok;
}

static int cli_verify_container(
    const aim_ctx *vctx, const char *target, const char *label, int audit, const cli_qc_energy *qc)
{
    if (strchr(target, '#')) return cli_verify_one(vctx, target, label, audit, qc);
    int32_t count = 0;
    if (aim_h5_molecule_count(target, &count) != AIM_OK) return 1;
    if (count == 0) return cli_verify_one(vctx, target, label, audit, qc);
    if (qc && count != 1) {
        fprintf(stderr, "ERROR: --qc-energy requires a single molecule. Select it with #id.\n");
        return 1;
    }
    int failed = 0;
    for (int32_t i = 0; i < count; ++i) {
        char id[256], spec[2048];
        if (aim_h5_molecule_id(target, i, sizeof(id), id) != AIM_OK) return 1;
        int n = snprintf(spec, sizeof(spec), "%s#%s", target, id);
        if (n < 0 || (size_t)n >= sizeof(spec)) return 1;
        if (cli_verify_one(vctx, spec, id, audit, qc)) failed = 1;
    }
    return failed;
}

/* A relativistic state that declares no speed of light is evaluated with aim's own c. Say so, once per command, with the
 * value (CONVENTIONS.md Section 3.2); a state that declares c, a nonrelativistic one and an AIM-H5 (which records its
 * c) need no notice. */
static void cli_notice_assumed_c(const char *path)
{
    if (!path || (aim_has_hdf5() && aim_is_h5_file(path))) return;
    int32_t relativistic = 0, declared = 1;
    double c_au = 0.0;
    if (aim_wfx_speed_of_light(path, &relativistic, &declared, &c_au) != AIM_OK || !relativistic || declared) return;
    fprintf(stderr,
            "NOTICE [SPEED OF LIGHT]: %s is a relativistic state that declares no speed of light; aim evaluates it\n"
            "  with c = %.9f (1/alpha of CODATA %d). A calculation run with another c must declare it, in\n"
            "  <Speed of Light au> or as the second field of <Relativistic Hamiltonian> (CONVENTIONS.md Section 3.2;\n"
            "  version 0.0.1 assumed the CODATA 2018 value).\n",
            path, c_au, (int)AIM_CODATA_EDITION);
    fflush(stderr);
}

static int cmd_verify(int argc, char **argv)
{
    int audit = 0;
    cli_qc_energy energy = {0};
    int compare_energy = 0;
    const char *target = NULL;
    cli_param_bag bag;
    cli_param_bag_init(&bag);

    for (int i = 2; i < argc; ++i) {
        int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_VERIFY | CLI_DOM_SYM | CLI_DOM_JET, argc, argv, &i);
        if (prc < 0) { cli_param_bag_free(&bag); return 2; }
        if (prc > 0) continue;
        if (strcmp(argv[i], "--audit") == 0) {
            audit = 1;
        } else if (strcmp(argv[i], "--qc-energy") == 0) {
            if (i + 5 >= argc || compare_energy) {
                cli_param_bag_free(&bag);
                target = NULL;
                break;
            }
            energy.operator_name = argv[++i];
            energy.native = 0;
            if (strcmp(energy.operator_name, "NATIVE") == 0) energy.native = 1;
            else if (strcmp(energy.operator_name, "DC") == 0) energy.spinor_operator = AIM_4C_BIE_COULOMB;
            else if (strcmp(energy.operator_name, "DCG") == 0) energy.spinor_operator = AIM_4C_BIE_GAUNT;
            else if (strcmp(energy.operator_name, "DCB") == 0) energy.spinor_operator = AIM_4C_BIE_BREIT;
            else if (strcmp(energy.operator_name, "nonrelativistic_coulomb") != 0) {
                fprintf(stderr, "ERROR: unknown energy operator %s\n", energy.operator_name);
                cli_param_bag_free(&bag);
                return 2;
            }
            if (!cli_parse_qc_reference(argv + i + 1, &energy.ref)) {
                fprintf(stderr, "ERROR: --qc-energy requires a finite native energy and three positive tolerances in hartree\n");
                cli_param_bag_free(&bag);
                return 2;
            }
            i += 4;
            compare_energy = 1;
            audit = 1;
        } else if (argv[i][0] != '-' && !target) {
            target = argv[i];
        } else {
            cli_param_bag_free(&bag);
            target = NULL;
            break;
        }
    }
    if (!target || !aim_has_hdf5()) {
        cli_param_bag_free(&bag);
        fprintf(stderr, "Usage: %s verify [--audit] <path.aimh5[#mol]|path.wfx|container.json>\n"
                        "       %s verify --qc-energy <NATIVE|nonrelativistic_coulomb|DC|DCG|DCB>"
                        " <native_Ha> <tol_mol> <tol_reg> <tol_end> <path.aimh5[#mol]>\n",
                AIM_CLI_NAME, AIM_CLI_NAME);
        return 2;
    }
    aim_ctx *vctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    if (!vctx) return 1;
    const cli_qc_energy *qc = compare_energy ? &energy : NULL;
    int json = ends_with_ci(target, ".json");
    if (json || ends_with_ci(target, ".wfx") || ends_with_ci(target, ".wfn") || aim_is_molden_file(target)) {
        cli_notice_assumed_c(target);
        if (qc) {
            aim_ctx_destroy(vctx);
            fprintf(stderr, "ERROR: --qc-energy requires an AIM-H5 project with an integrated basin table\n");
            return 2;
        }
        /* the container is imported into the run's own scratch directory, never beside the input */
        char scratch[2048], tmp_h5[2200];
        if (!aim_cli_scratch_create(scratch, sizeof(scratch))) {
            fprintf(stderr, "ERROR: cannot create a scratch directory to import %s (set AIM_SCRATCH_DIR to a writable directory)\n",
                    target);
            aim_ctx_destroy(vctx);
            return 1;
        }
        const int n = snprintf(tmp_h5, sizeof(tmp_h5), "%s/verify.aimh5", scratch);
        if (n < 0 || (size_t)n >= sizeof(tmp_h5) || !cli_reserve_file(tmp_h5)) {
            fprintf(stderr, "ERROR: cannot write the scratch container in %s\n", scratch);
            aim_cli_scratch_remove(scratch, NULL);
            aim_ctx_destroy(vctx);
            return 1;
        }
        int32_t rc = json ? aim_json_import_to_h5(target, tmp_h5) : aim_wfx_to_h5(target, tmp_h5);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: cannot import %s (rc=%d)\n", target, (int)rc);
            cli_print_error_detail();
        }
        int failed = rc != AIM_OK || cli_verify_container(vctx, tmp_h5, target, audit, NULL);
        aim_cli_scratch_remove(scratch, tmp_h5);
        aim_ctx_destroy(vctx);
        return failed;
    }
    if (!aim_is_h5_file(target)) {
        aim_ctx_destroy(vctx);
        fprintf(stderr, "ERROR: %s is not an AIM HDF5 container\n", target);
        return 1;
    }
    int failed = cli_verify_container(vctx, target, target, audit, qc);
    aim_ctx_destroy(vctx);
    return failed;
}

static void cli_fprint_json_str(FILE *fp, const char *s)
{
    fputc('"', fp);
    for (const unsigned char *p = (const unsigned char *)(s ? s : ""); *p; ++p) {
        if (*p == '"' || *p == '\\') {
            fputc('\\', fp);
            fputc((int)*p, fp);
        } else if (*p == '\n') {
            fputs("\\n", fp);
        } else if (*p == '\r') {
            fputs("\\r", fp);
        } else if (*p == '\t') {
            fputs("\\t", fp);
        } else if (*p < 0x20u) {
            fprintf(fp, "\\u%04x", (unsigned)*p);
        } else {
            fputc((int)*p, fp);
        }
    }
    fputc('"', fp);
}

static const char *cli_param_type_name(int32_t t)
{
    switch (t) {
        case AIM_PARAM_INT64: return "int64";
        case AIM_PARAM_REAL:  return "real";
        case AIM_PARAM_BOOL:  return "bool";
        case AIM_PARAM_ENUM:  return "enum";
        default:              return "unknown";
    }
}

static int cmd_params(int argc, char **argv)
{
    const char *domain_filter = NULL;
    int json_mode = 0;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--domain") == 0 && i + 1 < argc) {
            domain_filter = argv[++i];
        } else if (strncmp(argv[i], "--domain=", 9) == 0) {
            domain_filter = argv[i] + 9;
        } else if (strcmp(argv[i], "--json") == 0) {
            json_mode = 1;
        } else {
            fprintf(stderr, "Usage: %s params [--domain <domain>] [--json]\n", AIM_CLI_NAME);
            return 2;
        }
    }

    int32_t n = aim_param_count();
    int32_t matches = 0;
    for (int32_t i = 0; i < n; ++i) {
        aim_param_spec sp;
        if (aim_param_get_spec(i, &sp) != AIM_OK) continue;
        if (!domain_filter || strcmp(sp.domain, domain_filter) == 0) ++matches;
    }
    if (domain_filter && matches == 0) {
        fprintf(stderr, "ERROR: unknown parameter domain '%s'\n", domain_filter);
        return 2;
    }

    if (json_mode) {
        int first = 1;
        fputs("[\n", stdout);
        for (int32_t i = 0; i < n; ++i) {
            aim_param_spec sp;
            if (aim_param_get_spec(i, &sp) != AIM_OK) continue;
            if (domain_filter && strcmp(sp.domain, domain_filter) != 0) continue;
            if (!first) fputs(",\n", stdout);
            first = 0;
            fputs("  {\"key\": ", stdout); cli_fprint_json_str(stdout, sp.key);
            fputs(", \"cli_flag\": ", stdout); cli_fprint_json_str(stdout, sp.cli_flag);
            fputs(", \"domain\": ", stdout); cli_fprint_json_str(stdout, sp.domain);
            fputs(", \"type\": ", stdout); cli_fprint_json_str(stdout, cli_param_type_name(sp.type));
            fputs(", \"default\": ", stdout); cli_fprint_json_str(stdout, sp.default_str);
            printf(", \"zero_auto\": %s", (sp.bound_flags & AIM_PARAM_ZERO_AUTO) ? "true" : "false");
            if (sp.type == AIM_PARAM_REAL) {
                printf(", \"min\": %.17g, \"min_inclusive\": %s, \"max\": %.17g, \"max_inclusive\": %s",
                       sp.min_f64, (sp.bound_flags & AIM_PARAM_MIN_OPEN) ? "false" : "true",
                       sp.max_f64, (sp.bound_flags & AIM_PARAM_MAX_OPEN) ? "false" : "true");
            } else {
                printf(", \"min\": %lld, \"min_inclusive\": %s, \"max\": %lld, \"max_inclusive\": %s",
                       (long long)sp.min_i64, (sp.bound_flags & AIM_PARAM_MIN_OPEN) ? "false" : "true",
                       (long long)sp.max_i64, (sp.bound_flags & AIM_PARAM_MAX_OPEN) ? "false" : "true");
            }
            fputs(", \"enum_choices\": ", stdout); cli_fprint_json_str(stdout, sp.enum_choices);
            fputs(", \"units\": ", stdout); cli_fprint_json_str(stdout, sp.units);
            fputs(", \"summary\": ", stdout); cli_fprint_json_str(stdout, sp.summary);
            fputs(", \"advice\": ", stdout); cli_fprint_json_str(stdout, sp.advice);
            fputs("}", stdout);
        }
        fputs("\n]\n", stdout);
        return 0;
    }

    const char *cur_dom = "";
    printf("AIM Runtime Parameter Registry (%d parameters)\n", (int)matches);
    for (int32_t i = 0; i < n; ++i) {
        aim_param_spec sp;
        if (aim_param_get_spec(i, &sp) != AIM_OK) continue;
        if (domain_filter && strcmp(sp.domain, domain_filter) != 0) continue;
        if (strcmp(cur_dom, sp.domain) != 0) {
            cur_dom = sp.domain;
            printf("\n[%s]\n", cur_dom);
        }
        char bounds[160] = {0};
        if (sp.type == AIM_PARAM_BOOL || sp.type == AIM_PARAM_ENUM) {
            snprintf(bounds, sizeof(bounds), "%s", sp.enum_choices);
        } else if (sp.type == AIM_PARAM_REAL) {
            snprintf(bounds, sizeof(bounds), "%s%c%.6g, %.6g%c",
                     (sp.bound_flags & AIM_PARAM_ZERO_AUTO) ? "0 (auto) or " : "",
                     (sp.bound_flags & AIM_PARAM_MIN_OPEN) ? '(' : '[',
                     sp.min_f64, sp.max_f64,
                     (sp.bound_flags & AIM_PARAM_MAX_OPEN) ? ')' : ']');
        } else {
            snprintf(bounds, sizeof(bounds), "%s%c%lld, %lld%c",
                     (sp.bound_flags & AIM_PARAM_ZERO_AUTO) ? "0 (auto) or " : "",
                     (sp.bound_flags & AIM_PARAM_MIN_OPEN) ? '(' : '[',
                     (long long)sp.min_i64, (long long)sp.max_i64,
                     (sp.bound_flags & AIM_PARAM_MAX_OPEN) ? ')' : ']');
        }
        printf("  %-24s %-28s type=%-5s default=%-12s range=%-24s units=%s\n"
               "    %s\n"
               "    advice: %s\n",
               sp.cli_flag, sp.key, cli_param_type_name(sp.type), sp.default_str, bounds, sp.units,
               sp.summary, sp.advice);
    }
    return 0;
}

static aim_wfn *cli_load_any_wfn(aim_ctx *ctx, const char *path)
{
    if (!path || !*path) return NULL;
    if (ends_with_ci(path, ".xyz")) {
        return aim_wfn_from_xyz_file(ctx, path, 0, 0, 0, NULL, NULL);
    }
    int32_t fmt = 0, pr = 0, st = AIM_OK;
    double oe = 0.0;
    return aim_wfn_load_file(path, &fmt, &oe, &pr, &st);
}

static int cmd_drivers(void)
{
    aim_qc_driver_info info[32];
    int32_t nf = 0;
    if (aim_qc_discover_drivers(32, info, &nf) != AIM_OK) return 1;
    printf("%-14s %-9s %-4s %-4s %s\n", "Driver", "Available", "PBC", "4c", "Executable / Backend");
    for (int32_t i = 0; i < nf && i < 32; ++i) {
        printf("%-14s %-9s %-4s %-4s %s\n",
               info[i].slug,
               info[i].available ? "yes" : "no",
               info[i].supports_pbc ? "yes" : "no",
               info[i].supports_4c ? "yes" : "no",
               info[i].executable[0] ? info[i].executable : "(not found on PATH)");
    }
    return 0;
}

static int cmd_selectors(void)
{
    int32_t n = aim_selector_count();
    printf("%-14s %-16s %-6s %-10s %s\n", "Selector", "Marks(M1..M5)", "Tier", "BestCase", "Verdict");
    for (int32_t i = 0; i < n; ++i) {
        aim_selector_info s;
        if (aim_selector_get(i, &s) != AIM_OK) continue;
        char mb[6];
        for (int k = 0; k < 5; ++k) {
            mb[k] = (s.marks[k] == AIM_MARK_YES) ? 'Y'
                  : (s.marks[k] == AIM_MARK_NA) ? '-'
                  : (s.marks[k] == AIM_MARK_OPEN) ? '?' : 'N';
        }
        mb[5] = '\0';
        const char *tl = (s.tier == AIM_TIER_GREEN) ? "GREEN" : ((s.tier == AIM_TIER_YELLOW) ? "YELLOW" : "RED");
        const char *bl = (s.best_case_tier == AIM_TIER_GREEN) ? "GREEN"
                       : ((s.best_case_tier == AIM_TIER_YELLOW) ? "YELLOW" : "RED");
        printf("%-14s %-16s %-6s %-10s %-11s (%s)\n", s.id, mb, tl, bl, s.verdict, s.slice);
    }
    return 0;
}

static int cmd_integrals(void)
{
    int32_t n = aim_ints_operator_count();
    printf("%-22s %-11s %-4s %-3s %-6s %-7s %-7s %s\n",
           "Operator", "Category", "Comp", "MD", "libcint", "libint2", "gen1int", "Formula");
    for (int32_t i = 0; i < n; ++i) {
        aim_int_operator_info op;
        if (aim_ints_operator_get(i, &op) != AIM_OK) continue;
        printf("%-22s %-11s %4d  %-3s %-7s %-7s %-7s %s\n",
               op.id, op.category, (int)op.components,
               op.in_internal_md ? "Y" : ".",
               op.in_libcint ? "Y" : ".",
               op.in_libint2 ? "Y" : ".",
               op.in_gen1int ? "Y" : ".",
               op.formula);
    }
    return 0;
}

static int cmd_energy(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s energy <in.wfx|.aimh5|.xyz> [--cpus N]\n", AIM_CLI_NAME);
        return 2;
    }
    aim_cli_env_caps caps;
    aim_cli_probe_env(&caps);
    int32_t cpus = caps.default_cpus;
    for (int i = 3; i < argc; ++i) {
        if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "--threads") == 0 || strcmp(argv[i], "-j") == 0) &&
            i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &cpus)) return 2;
        } else return 2;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, cpus);
    aim_wfn *wfn = cli_load_any_wfn(ctx, argv[2]);
    if (!ctx || !wfn) {
        if (wfn) aim_wfn_destroy(wfn);
        if (ctx) aim_ctx_destroy(ctx);
        fprintf(stderr, "ERROR: failed to load wavefunction from %s\n", argv[2]);
        cli_print_error_detail();
        return 1;
    }
    aim_energy_breakdown eb;
    int32_t rc = aim_recompute_total_energy(ctx, wfn, NULL, &eb);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: aim_recompute_total_energy rc=%d\n", (int)rc);
        return 1;
    }
    printf("ENERGY %s (provider=%s)\n"
           "  T_e=%.10f  V_ne=%.10f  E_1e=%.10f\n"
           "  J=%.10f  K=%.10f  V_nn=%.10f  E_uniform_electric=%.10f\n"
           "  E_total=%.10f  E_MVD_rel=%.10f\n",
           argv[2], eb.provider, eb.e_kinetic, eb.e_Vnuc, eb.e_1e,
           eb.e_coulomb_J, eb.e_xc_or_K, eb.e_Vnn, eb.e_uniform_electric, eb.e_total, eb.e_mvd_rel_corr);
    if (isfinite(eb.e_xc_semilocal)) {
        /* a Kohn-Sham model: K above is the exact exchange of the determinant times the exact-exchange coefficient */
        printf("  E_xc_semilocal=%.10f (quadrature error estimate %.2e)  pair_density=model pair_density_model=ks_functional\n",
               eb.e_xc_semilocal, eb.e_xc_semilocal_error);
    }
    if (eb.n_external_charges > 0) {
        printf("  external_charge_self_energy=%+.10f (%d external point charges; not in V_nn or E_total)\n",
               eb.e_external_charge_self, (int)eb.n_external_charges);
    }
    return 0;
}

static int parse_basin_csv(const char *csv, int32_t cap, int32_t *out)
{
    int32_t n = 0;
    const char *p = csv;
    for (;;) {
        char *end;
        errno = 0;
        long id = strtol(p, &end, 10);
        if (errno == ERANGE || end == p || n == cap || id < 1 || id > INT32_MAX) return -1;
        for (int32_t j = 0; j < n; ++j) if (out[j] == id) return -1;
        out[n++] = (int32_t)id;
        while (isspace((unsigned char)*end)) ++end;
        if (!*end) return n;
        if (*end != ',') return -1;
        p = end + 1;
    }
}

static int parse_basin_csv_alloc(const char *csv, int32_t *n_out, int32_t **out_ptr)
{
    if (!csv || !*csv || !n_out || !out_ptr) return 0;
    int32_t cap = 1;
    for (const char *q = csv; *q; ++q) {
        if (*q == ',') {
            if (cap == INT32_MAX) return 0;
            ++cap;
        }
    }
    int32_t *arr = (int32_t *)malloc((size_t)cap * sizeof(*arr));
    if (!arr) return 0;
    int32_t n = parse_basin_csv(csv, cap, arr);
    if (n < 1) {
        free(arr);
        return 0;
    }
    *n_out = n;
    *out_ptr = arr;
    return 1;
}

static int cli_parse_gas_groups(const char *arg, int32_t max_spaces, int32_t max_orbitals,
                                int32_t *n_gas, int32_t *gas_norb, int32_t *cum_min, int32_t *cum_max)
{
    if (!arg || !*arg) return 0;
    const char *p = arg;
    int32_t ng = 0;
    while (*p) {
        if (ng >= max_spaces) return 0;
        char *e1 = NULL, *e2 = NULL, *e3 = NULL;
        errno = 0;
        long norb = strtol(p, &e1, 10);
        if (errno == ERANGE || e1 == p || *e1 != ':' || norb < 1 || norb > max_orbitals) return 0;
        long cmin = strtol(e1 + 1, &e2, 10);
        if (errno == ERANGE || e2 == e1 + 1 || *e2 != ':' || cmin < 0 || cmin > 64) return 0;
        long cmax = strtol(e2 + 1, &e3, 10);
        if (errno == ERANGE || e3 == e2 + 1 || cmax < cmin || cmax > 64) return 0;
        gas_norb[ng] = (int32_t)norb;
        cum_min[ng] = (int32_t)cmin;
        cum_max[ng] = (int32_t)cmax;
        ++ng;
        if (*e3 == ',') p = e3 + 1;
        else if (*e3 == '\0') p = e3;
        else return 0;
    }
    if (ng <= 0) return 0;
    *n_gas = ng;
    return 1;
}

static int cli_parse_gas_spec(const char *arg, aim_gasscf_spec *spec)
{
    return spec && cli_parse_gas_groups(arg, AIM_GASSCF_MAX_SPACES, AIM_GASSCF_MAX_ACT_ORBITALS,
                                        &spec->n_gas, spec->gas_norb, spec->cum_min, spec->cum_max);
}

static int cli_parse_int_list_alloc(
    const char *arg, int32_t lo, int32_t hi, int32_t *n_out, int32_t **vals_out)
{
    if (!arg || !*arg || !n_out || !vals_out) return 0;
    int32_t cnt = 1;
    for (const char *s = arg; *s; ++s) if (*s == ',') ++cnt;
    int32_t *arr = (int32_t *)malloc((size_t)cnt * sizeof(int32_t));
    if (!arr) return 0;
    const char *p = arg;
    for (int32_t k = 0; k < cnt; ++k) {
        char *end = NULL;
        errno = 0;
        long v = strtol(p, &end, 10);
        if (errno == ERANGE || end == p || v < (long)lo || v > (long)hi ||
            *end != (k + 1 < cnt ? ',' : '\0')) {
            free(arr);
            return 0;
        }
        arr[k] = (int32_t)v;
        p = end + 1;
    }
    *n_out = cnt;
    *vals_out = arr;
    return 1;
}

static int cli_parse_real_list_alloc(const char *arg, int32_t *n_out, double **vals_out)
{
    if (!arg || !*arg || !n_out || !vals_out) return 0;
    int32_t cnt = 1;
    for (const char *s = arg; *s; ++s) if (*s == ',') ++cnt;
    double *arr = (double *)malloc((size_t)cnt * sizeof(double));
    if (!arr) return 0;
    const char *p = arg;
    for (int32_t k = 0; k < cnt; ++k) {
        char *end = NULL;
        errno = 0;
        double v = cli_strtod_decimal(p, &end);
        if (errno == ERANGE || end == p || !isfinite(v) || *end != (k + 1 < cnt ? ',' : '\0')) {
            free(arr);
            return 0;
        }
        arr[k] = v;
        p = end + 1;
    }
    *n_out = cnt;
    *vals_out = arr;
    return 1;
}

/* The point group of a GASSCF run, as a line that a script can read: a symmetry-adapted GASSCF is a constrained optimization, and
 * the line says to what (or that it was not constrained); --symmetry off is the unconstrained optimum. */
static void cli_print_gasscf_sym(FILE *to, const aim_gasscf_solve_report *rep)
{
    fprintf(to, "GASSCF_SYM constrained=%d group=%s subgroup=%s projected_ops=%d ci_dim=%d/%d constraint=\"%s\"\n", (int)rep->sym_constrained,
            rep->sym_group[0] ? rep->sym_group : "C1", rep->sym_subgroup[0] ? rep->sym_subgroup : "-", (int)rep->sym_ops_projected,
            (int)rep->sym_ci_dim, (int)rep->n_det, rep->sym_constraint);
}

static int cmd_gasscf(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s gasscf <in> [--basins 1,2] [--max-active N] [--host dirac|pyscf|openmolcas]"
                        " | [--solve --charge Q --mult M --inactive N --gas n1:min1:max1,... --max-iter N --grad-tol T --wfx out.wfx]\n",
                AIM_CLI_NAME);
        return 2;
    }
    aim_cli_env_caps caps;
    aim_cli_probe_env(&caps);
    int32_t cpus = caps.default_cpus;
    int explicit_threads = 0;
    int32_t *sel = NULL, n_sel = 0, max_act = 0;
    const char *host = "dirac";
    const char *wfx_out = NULL;
    int solve_mode = 0, has_charge = 0;
    int32_t charge = 0;
    aim_gasscf_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.n_inactive = -1;
    int suppress_cost = caps.quiet;
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--basins") == 0 && i + 1 < argc) {
            free(sel);
            sel = NULL;
            n_sel = 0;
            if (!parse_basin_csv_alloc(argv[++i], &n_sel, &sel)) {
                cli_param_bag_free(&bag);
                return 2;
            }
        } else if (strcmp(argv[i], "--max-active") == 0 && i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &max_act) || !max_act) { free(sel); cli_param_bag_free(&bag); return 2; }
        } else if (strcmp(argv[i], "--host") == 0 && i + 1 < argc) {
            host = argv[++i];
        } else if (strcmp(argv[i], "--solve") == 0) {
            solve_mode = 1;
        } else if (strcmp(argv[i], "--charge") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], -16, 16, &charge)) { free(sel); cli_param_bag_free(&bag); return 2; }
            has_charge = 1;
            solve_mode = 1;
        } else if (strcmp(argv[i], "--mult") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 1, 16, &spec.multiplicity)) { free(sel); cli_param_bag_free(&bag); return 2; }
            solve_mode = 1;
        } else if (strcmp(argv[i], "--inactive") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 0, 1024, &spec.n_inactive)) { free(sel); cli_param_bag_free(&bag); return 2; }
            solve_mode = 1;
        } else if (strcmp(argv[i], "--gas") == 0 && i + 1 < argc) {
            if (!cli_parse_gas_spec(argv[++i], &spec)) { free(sel); cli_param_bag_free(&bag); return 2; }
            solve_mode = 1;
        } else if (strcmp(argv[i], "--max-iter") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 1, 500, &spec.max_iterations)) { free(sel); cli_param_bag_free(&bag); return 2; }
            solve_mode = 1;
        } else if (strcmp(argv[i], "--grad-tol") == 0 && i + 1 < argc) {
            if (!cli_parse_positive_real(argv[++i], &spec.grad_tol)) { free(sel); cli_param_bag_free(&bag); return 2; }
            solve_mode = 1;
        } else if (strcmp(argv[i], "--wfx") == 0 && i + 1 < argc) {
            wfx_out = argv[++i];
            solve_mode = 1;
        } else if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "--threads") == 0 || strcmp(argv[i], "-j") == 0) &&
                   i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &cpus)) { free(sel); cli_param_bag_free(&bag); return 2; }
            explicit_threads = 1;
        } else if (strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--quiet") == 0) {
            suppress_cost = 1;
        } else {
            int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_OBS | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET, argc, argv, &i);
            if (prc < 0) { free(sel); cli_param_bag_free(&bag); return 2; }
            if (prc > 0) continue;
            free(sel);
            cli_param_bag_free(&bag);
            return 2;
        }
    }
    print_cost_notice(&caps, suppress_cost);
    aim_ctx *ctx = cli_ctx_create_with_bag(cpus, explicit_threads, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) { free(sel); return 1; }

    if (solve_mode) {
        free(sel);
        aim_gasscf_solve_report rep;
        memset(&rep, 0, sizeof(rep));
        aim_wfn *gw = NULL;
        if (ends_with_ci(argv[2], ".xyz")) {
            aim_xyz_geometry geo;
            if (aim_xyz_parse_file(argv[2], 0, &geo) != AIM_OK) {
                aim_ctx_destroy(ctx);
                fprintf(stderr, "ERROR: failed to parse %s\n", argv[2]);
                return 1;
            }
            int32_t q = has_charge ? charge : geo.net_charge;
            int32_t mult = (spec.multiplicity > 0) ? spec.multiplicity : geo.multiplicity;
            gw = aim_wfn_gasscf_from_geometry(ctx, geo.n_atoms, geo.atomic_Z, geo.atom_xyz_bohr,
                                            q, mult, &spec, &rep);
            aim_xyz_geometry_free(&geo);
        } else {
            aim_wfn *seed = cli_load_any_wfn(ctx, argv[2]);
            if (!seed) {
                aim_ctx_destroy(ctx);
                fprintf(stderr, "ERROR: failed to load %s\n", argv[2]);
                cli_print_error_detail();
                return 1;
            }
            gw = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
            aim_wfn_destroy(seed);
        }
        if (!gw) {
            aim_ctx_destroy(ctx);
            if (rep.status == AIM_ERR_CONVERGE && rep.iterations > 0) {
                /* a script reads the numbers of the last step from the same line as for a solve, with converged=0 */
                printf("GASSCF_SOLVE converged=0 iter=%d active=(%de,%do) n_gas=%d n_det=%d twoS=%d"
                       " E=%.10f E_corr=%.8f S2=%.10f spin_contam=%.2e g_max=%.2e\n",
                       (int)rep.iterations, (int)rep.n_active_elec, (int)rep.n_active_orb,
                       (int)rep.n_gas, (int)rep.n_det, (int)rep.two_spin_S, rep.total_energy_ha,
                       rep.correlation_energy_ha, rep.s2_expectation, rep.spin_contamination, rep.orbital_grad_max);
                cli_print_gasscf_sym(stdout, &rep);
            }
            fprintf(stderr, "ERROR: GASSCF solve failed: %s (raise --max-iter, or loosen --grad-tol)\n",
                    rep.detail[0] ? rep.detail : "the seed or the active space is not supported");
            return 1;
        }
        int32_t wrc = AIM_OK;
        if (wfx_out) wrc = aim_wfn_write_wfx3(gw, wfx_out);
        aim_wfn_destroy(gw);
        aim_ctx_destroy(ctx);
        if (wrc != AIM_OK) {
            fprintf(stderr, "ERROR: failed to write %s (rc=%d)\n", wfx_out, (int)wrc);
            return 1;
        }
        printf("GASSCF_SOLVE converged=%d iter=%d active=(%de,%do) n_gas=%d n_det=%d twoS=%d"
               " E=%.10f E_corr=%.8f S2=%.10f spin_contam=%.2e g_max=%.2e\n",
               (int)rep.converged, (int)rep.iterations, (int)rep.n_active_elec, (int)rep.n_active_orb,
               (int)rep.n_gas, (int)rep.n_det, (int)rep.two_spin_S, rep.total_energy_ha,
               rep.correlation_energy_ha, rep.s2_expectation, rep.spin_contamination, rep.orbital_grad_max);
        cli_print_gasscf_sym(stdout, &rep);
        return 0;
    }

    aim_wfn *wfn = cli_load_any_wfn(ctx, argv[2]);
    if (!wfn) {
        free(sel);
        aim_ctx_destroy(ctx);
        fprintf(stderr, "ERROR: failed to load %s\n", argv[2]);
        cli_print_error_detail();
        return 1;
    }
    aim_gasscf_plan plan;
    int32_t nao = aim_wfn_nao(wfn);
    int32_t orb_cap = (nao > 0) ? nao : 1;
    aim_gasscf_orbital_entry *orbs = (aim_gasscf_orbital_entry *)calloc((size_t)orb_cap, sizeof(*orbs));
    if (!orbs) {
        free(sel);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    int32_t rc = aim_select_gasscf_active_space(ctx, wfn, n_sel, sel, max_act, host, &plan, orb_cap, orbs);
    free(orbs);
    free(sel);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        fprintf(stderr, "ERROR: aim_select_gasscf_active_space rc=%d\n", (int)rc);
        return 1;
    }
    printf("GASSCF host=%s n_orb=%d active=(%de,%do) GAS1=%d GAS2=%d inactive=%d target_N=%.4f deloc=%.4f\n"
           "AOM_STATUS target_N, deloc and the orbital selection (from the atomic overlap matrices): %s\n%s\n",
           host, (int)plan.n_orb, (int)plan.n_active_elec, (int)plan.n_active_orb,
           (int)plan.n_gas1_orb, (int)plan.n_gas2_orb, (int)plan.n_inactive_orb,
           plan.target_electron_sum, plan.inter_region_deloc, AIM_AOM_STATUS, plan.deck_snippet);
    return 0;
}

static int cmd_epr(int argc, char **argv)
{
    const char *path = NULL;
    int use_gasscf = 0, has_charge = 0;
    int32_t charge = 0;
    int32_t *masses = NULL, n_masses = 0;
    aim_gasscf_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.n_inactive = -1;
    cli_param_bag bag;
    cli_param_bag_init(&bag);

    for (int i = 2; i < argc; ++i) {
        int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_OBS | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET, argc, argv, &i);
        if (prc < 0) { free(masses); cli_param_bag_free(&bag); return 2; }
        if (prc > 0) continue;
        if (strcmp(argv[i], "--gasscf") == 0) {
            use_gasscf = 1;
        } else if (strcmp(argv[i], "--charge") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], -16, 16, &charge)) { free(masses); cli_param_bag_free(&bag); return 2; }
            has_charge = 1;
        } else if (strcmp(argv[i], "--mult") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 1, 16, &spec.multiplicity)) { free(masses); cli_param_bag_free(&bag); return 2; }
        } else if (strcmp(argv[i], "--inactive") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 0, 1024, &spec.n_inactive)) { free(masses); cli_param_bag_free(&bag); return 2; }
            use_gasscf = 1;
        } else if (strcmp(argv[i], "--gas") == 0 && i + 1 < argc) {
            if (!cli_parse_gas_spec(argv[++i], &spec)) { free(masses); cli_param_bag_free(&bag); return 2; }
            use_gasscf = 1;
        } else if (strcmp(argv[i], "--isotopes") == 0 && i + 1 < argc) {
            free(masses); masses = NULL; n_masses = 0;
            if (!cli_parse_int_list_alloc(argv[++i], 0, 300, &n_masses, &masses)) {
                cli_param_bag_free(&bag);
                return 2;
            }
        } else if (argv[i][0] != '-' && !path) {
            path = argv[i];
        } else {
            free(masses); cli_param_bag_free(&bag); path = NULL; break;
        }
    }
    if (!path) {
        free(masses);
        cli_param_bag_free(&bag);
        fprintf(stderr, "Usage: %s epr <path> [--gasscf] [--mult M] [--charge Q] [--inactive N] [--gas ...] [--isotopes m1,m2,...]\n",
                AIM_CLI_NAME);
        return 2;
    }

    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) { free(masses); return 1; }

    aim_wfn *w = NULL;
    if (ends_with_ci(path, ".xyz")) {
        aim_xyz_geometry geo;
        if (aim_xyz_parse_file(path, 0, &geo) != AIM_OK) {
            free(masses); aim_ctx_destroy(ctx);
            return 1;
        }
        int32_t q = has_charge ? charge : geo.net_charge;
        int32_t mult = (spec.multiplicity > 0) ? spec.multiplicity : (geo.multiplicity > 0 ? geo.multiplicity : 2);
        aim_gasscf_solve_report gre;
        w = aim_wfn_gasscf_from_geometry(ctx, geo.n_atoms, geo.atomic_Z, geo.atom_xyz_bohr,
                                         q, mult, &spec, &gre);
        if (w) cli_print_gasscf_sym(stderr, &gre);
        aim_xyz_geometry_free(&geo);
    } else {
        aim_wfn *loaded = cli_load_any_wfn(ctx, path);
        if (loaded && use_gasscf) {
            aim_gasscf_solve_report gre;
            w = aim_wfn_run_gasscf(ctx, loaded, &spec, &gre);
            if (w) cli_print_gasscf_sym(stderr, &gre);
            aim_wfn_destroy(loaded);
        } else {
            w = loaded;
        }
    }
    if (!w) {
        const char *why = aim_last_error_detail();
        fprintf(stderr, "ERROR: failed to load or solve wavefunction for %s%s%s\n", path, why[0] ? ": " : "", why);
        free(masses); aim_ctx_destroy(ctx);
        return 1;
    }
    int32_t nat = aim_wfn_natoms(w);
    if (masses && n_masses != nat) {
        free(masses); aim_wfn_destroy(w); aim_ctx_destroy(ctx);
        fprintf(stderr, "ERROR: --isotopes count must equal natoms (%d)\n", (int)nat);
        return 2;
    }
    int32_t max_b = nat + 16;
    aim_epr_nucleus_result *nucs = (aim_epr_nucleus_result *)calloc((size_t)nat, sizeof(*nucs));
    double *bmat = (double *)calloc((size_t)nat * (size_t)max_b, sizeof(double));
    aim_epr_hyperfine_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = (nucs && bmat)
        ? aim_eval_epr_hyperfine(ctx, w, masses, max_b, nucs, bmat, &rep)
        : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        printf("EPR_HYPERFINE natoms=%d nbasins=%d twoS=%d S2=%.10f spin_contam=%.2e"
               " max_closure_mhz=%.3e hsf_vs_cusp_err_mhz=%.3e\n",
               (int)rep.n_atoms, (int)rep.n_basins, (int)rep.two_spin_S,
               rep.s2_expectation, rep.spin_contamination,
               rep.max_closure_error_mhz, rep.hsf_vs_cusp_max_err_mhz);
        for (int32_t i = 0; i < nat; ++i) {
            printf("  atom[%d] m=%d g=%.4f rho_s0=%.6f A_fc=%.4f A_iso=%.4f"
                   " A_aniso=[%.4f,%.4f,%.4f] A_intra=%.4f A_flux=%.4f err=%.2e MHz\n",
                   (int)i, (int)nucs[i].mass_number, nucs[i].g_nuclear, nucs[i].spin_density_at_nuc,
                   nucs[i].A_fc_mhz, nucs[i].A_iso_mhz,
                   nucs[i].A_aniso_mhz[0], nucs[i].A_aniso_mhz[1], nucs[i].A_aniso_mhz[2],
                   nucs[i].A_intra_basin_iso_mhz, nucs[i].A_ias_flux_iso_mhz,
                   nucs[i].closure_error_iso_mhz);
        }
    } else {
        fprintf(stderr, "ERROR: aim_eval_epr_hyperfine failed (rc=%d)\n", (int)rc);
    }
    free(nucs); free(bmat); free(masses);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return (rc == AIM_OK) ? 0 : 1;
}

static int cmd_nmr_j(int argc, char **argv)
{
    const char *path = NULL;
    int use_gasscf = 0;
    int32_t *masses = NULL, n_masses = 0;
    int32_t *sel_atoms = NULL, n_sel = 0;
    double *host_sigma = NULL, *host_j = NULL;
    int32_t n_hsigma = 0, n_hj = 0;
    double field_tesla = 14.1;
    aim_gasscf_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.multiplicity = 1;
    spec.n_inactive = -1;
    cli_param_bag bag;
    cli_param_bag_init(&bag);

    for (int i = 2; i < argc; ++i) {
        int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_OBS | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET, argc, argv, &i);
        if (prc < 0) { free(masses); free(sel_atoms); free(host_sigma); free(host_j); cli_param_bag_free(&bag); return 2; }
        if (prc > 0) continue;
        if (strcmp(argv[i], "--gasscf") == 0) {
            use_gasscf = 1;
        } else if (strcmp(argv[i], "--inactive") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 0, 1024, &spec.n_inactive)) {
                free(masses); free(sel_atoms); free(host_sigma); free(host_j); cli_param_bag_free(&bag); return 2;
            }
            use_gasscf = 1;
        } else if (strcmp(argv[i], "--gas") == 0 && i + 1 < argc) {
            if (!cli_parse_gas_spec(argv[++i], &spec)) {
                free(masses); free(sel_atoms); free(host_sigma); free(host_j); cli_param_bag_free(&bag); return 2;
            }
            use_gasscf = 1;
        } else if (strcmp(argv[i], "--isotopes") == 0 && i + 1 < argc) {
            free(masses); masses = NULL; n_masses = 0;
            if (!cli_parse_int_list_alloc(argv[++i], 0, 300, &n_masses, &masses)) {
                free(sel_atoms); free(host_sigma); free(host_j); cli_param_bag_free(&bag); return 2;
            }
        } else if (strcmp(argv[i], "--atoms") == 0 && i + 1 < argc) {
            free(sel_atoms); sel_atoms = NULL; n_sel = 0;
            if (!cli_parse_int_list_alloc(argv[++i], 1, 10000, &n_sel, &sel_atoms)) {
                free(masses); free(host_sigma); free(host_j); cli_param_bag_free(&bag); return 2;
            }
        } else if (strcmp(argv[i], "--host-sigma") == 0 && i + 1 < argc) {
            free(host_sigma); host_sigma = NULL; n_hsigma = 0;
            if (!cli_parse_real_list_alloc(argv[++i], &n_hsigma, &host_sigma)) {
                free(masses); free(sel_atoms); free(host_j); cli_param_bag_free(&bag); return 2;
            }
        } else if (strcmp(argv[i], "--host-j") == 0 && i + 1 < argc) {
            free(host_j); host_j = NULL; n_hj = 0;
            if (!cli_parse_real_list_alloc(argv[++i], &n_hj, &host_j)) {
                free(masses); free(sel_atoms); free(host_sigma); cli_param_bag_free(&bag); return 2;
            }
        } else if (strcmp(argv[i], "--field") == 0 && i + 1 < argc) {
            if (!cli_parse_positive_real(argv[++i], &field_tesla)) {
                free(masses); free(sel_atoms); free(host_sigma); free(host_j); cli_param_bag_free(&bag); return 2;
            }
        } else if (argv[i][0] != '-' && !path) {
            path = argv[i];
        } else {
            free(masses); free(sel_atoms); free(host_sigma); free(host_j);
            cli_param_bag_free(&bag); path = NULL; break;
        }
    }
    if (!path) {
        free(masses); free(sel_atoms); free(host_sigma); free(host_j);
        cli_param_bag_free(&bag);
        fprintf(stderr, "Usage: %s nmr-j <path> [--gasscf] [--inactive N] [--gas ...] [--isotopes m1,m2,...] [--field T] [--atoms 1,2,...] [--host-sigma s1,s2,...] [--host-j ...]\n",
                AIM_CLI_NAME);
        return 2;
    }

    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) { free(masses); free(sel_atoms); free(host_sigma); free(host_j); return 1; }

    aim_wfn *w = NULL;
    if (ends_with_ci(path, ".xyz")) {
        if (use_gasscf) {
            aim_xyz_geometry geo;
            if (aim_xyz_parse_file(path, 0, &geo) != AIM_OK) {
                free(masses); free(sel_atoms); free(host_sigma); free(host_j); aim_ctx_destroy(ctx);
                return 1;
            }
            aim_gasscf_solve_report gre;
            w = aim_wfn_gasscf_from_geometry(ctx, geo.n_atoms, geo.atomic_Z, geo.atom_xyz_bohr,
                                             geo.net_charge, 1, &spec, &gre);
            if (w) cli_print_gasscf_sym(stderr, &gre);
            aim_xyz_geometry_free(&geo);
        } else {
            w = aim_wfn_from_xyz_file(ctx, path, 0, 0, 1, NULL, NULL);
        }
    } else {
        aim_wfn *loaded = cli_load_any_wfn(ctx, path);
        if (loaded && use_gasscf) {
            aim_gasscf_solve_report gre;
            w = aim_wfn_run_gasscf(ctx, loaded, &spec, &gre);
            if (w) cli_print_gasscf_sym(stderr, &gre);
            aim_wfn_destroy(loaded);
        } else {
            w = loaded;
        }
    }
    if (!w) {
        const char *why = aim_last_error_detail();
        fprintf(stderr, "ERROR: failed to load %s%s%s\n", path, why[0] ? ": " : "", why);
        free(masses); free(sel_atoms); free(host_sigma); free(host_j); aim_ctx_destroy(ctx);
        return 1;
    }
    int32_t nat = aim_wfn_natoms(w);
    if (masses && n_masses != nat) {
        free(masses); free(sel_atoms); free(host_sigma); free(host_j);
        aim_wfn_destroy(w); aim_ctx_destroy(ctx);
        fprintf(stderr, "ERROR: --isotopes count must equal natoms (%d)\n", (int)nat);
        return 2;
    }

    int32_t n_pairs = nat * (nat - 1) / 2;
    int32_t max_b = nat + 16;
    aim_nmr_j_pair_result *pairs = n_pairs > 0 ? (aim_nmr_j_pair_result *)calloc((size_t)n_pairs, sizeof(*pairs)) : NULL;
    double *pbm = n_pairs > 0 ? (double *)calloc((size_t)n_pairs * (size_t)max_b, sizeof(double)) : NULL;
    aim_nmr_j_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = (n_pairs == 0 || (pairs && pbm))
        ? aim_eval_nmr_j_coupling(ctx, w, masses, n_pairs, max_b, pairs, pbm, &rep)
        : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        printf("NMR_J_COUPLING natoms=%d nbasins=%d npairs=%d max_closure_hz=%.3e min_s=%.4f min_t=%.4f n_neg=%d\n",
               (int)rep.n_atoms, (int)rep.n_basins, (int)rep.n_pairs, rep.max_closure_error_hz,
               rep.smallest_singlet_curvature_ha, rep.smallest_triplet_curvature_ha, (int)rep.n_negative_curvatures);
        printf("  AOM_STATUS intra/bridge/basin terms (traced with the atomic overlap matrices): %s\n", AIM_AOM_STATUS);
        for (int32_t p = 0; p < rep.n_pairs; ++p) {
            printf("  pair(%d-%d,m=%d,%d) R=%.4f J_iso=%.4f (DSO=%.4f PSO=%.4f FC=%.4f SD=%.4f) Hz K=%.4f intra=%.4f bridge=%.4f err=%.2e\n",
                   (int)pairs[p].atom_a, (int)pairs[p].atom_b, (int)pairs[p].mass_a, (int)pairs[p].mass_b,
                   pairs[p].distance_bohr, pairs[p].J_iso_hz, pairs[p].J_dso_iso_hz, pairs[p].J_pso_iso_hz,
                   pairs[p].J_fc_iso_hz, pairs[p].J_sd_iso_hz, pairs[p].K_iso_si_1e19,
                   pairs[p].J_intra_ab_iso_hz, pairs[p].J_bridge_other_iso_hz, pairs[p].closure_error_iso_hz);
        }
    } else {
        fprintf(stderr, "ERROR: aim_eval_nmr_j_coupling failed (rc=%d)\n", (int)rc);
    }

    if (rc == AIM_OK && sel_atoms && n_sel > 0) {
        if (n_sel > AIM_NMR_MAX_ACTIVE_SPINS || (host_sigma && n_hsigma != n_sel) || (host_j && n_hj != n_sel * n_sel)) {
            fprintf(stderr, "ERROR: invalid --atoms / --host-sigma / --host-j dimensions\n");
            rc = AIM_ERR_ARG;
        } else {
            int32_t *idx0 = (int32_t *)malloc((size_t)n_sel * sizeof(int32_t));
            int32_t *sel_m = masses ? (int32_t *)malloc((size_t)n_sel * sizeof(int32_t)) : NULL;
            aim_nmr_spin_site sites[AIM_NMR_MAX_ACTIVE_SPINS];
            aim_nmr_transition_line lines[256];
            aim_nmr_spectrum_report srep = {0};
            if (!idx0 || (masses && !sel_m)) rc = AIM_ERR_NOMEM;
            for (int32_t k = 0; k < n_sel && rc == AIM_OK; ++k) {
                idx0[k] = sel_atoms[k] - 1;
                if (idx0[k] < 0 || idx0[k] >= nat) rc = AIM_ERR_ARG;
                if (sel_m && rc == AIM_OK) sel_m[k] = masses[idx0[k]];
            }
            if (rc == AIM_OK) {
                rc = aim_eval_nmr_abx_molecule(ctx, w, n_sel, idx0, sel_m, host_sigma, host_j,
                                               field_tesla, 256, sites, lines, &srep);
            }
            if (rc == AIM_OK) {
                printf("NMR_ABX_SPECTRUM regime=%s B0=%.3fT hilbert=%d nlines=%d total_int=%.4f min_dnu_J=%.3f\n",
                       srep.regime_label, srep.field_tesla, (int)srep.hilbert_dim,
                       (int)srep.n_lines, srep.total_intensity, srep.min_delta_nu_over_j);
                for (int32_t l = 0; l < srep.n_lines; ++l) {
                    printf("  line[%d] freq=%.6f Hz (offset=%+.4f Hz) intensity=%.6f\n",
                           (int)l, lines[l].frequency_hz, lines[l].offset_from_mean_larmor_hz, lines[l].intensity);
                }
            } else {
                fprintf(stderr, "ERROR: aim_eval_nmr_abx_molecule failed (rc=%d)\n", (int)rc);
            }
            free(idx0); free(sel_m);
        }
    }

    free(pairs); free(pbm); free(masses); free(sel_atoms); free(host_sigma); free(host_j);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return (rc == AIM_OK) ? 0 : 1;
}

static int cmd_scf(int argc, char **argv)
{
    for (int i = 2; i < argc; ++i)
        if (cli_reject_iqa_flag(argv[i])) return 2;
    if (argc < 4 || !ends_with_ci(argv[2], ".xyz")) {
        fprintf(stderr, "ERROR: usage: %s scf <mol.xyz> --basis <name> --wfx <out.wfx> [--charge Q] [--mult M] [--state-target lowest|full-group] [--field Fx,Fy,Fz] [--cpus N]\n",
                AIM_CLI_NAME);
        return 2;
    }
    const char *basis_name = NULL, *wfx_path = NULL;
    int32_t charge = 0, multiplicity = 0, cpus = 0;
    int has_charge = 0, has_multiplicity = 0, explicit_threads = 0;
    aim_scf_state_target state_target = AIM_SCF_TARGET_LOWEST;
    double electric_field[3] = {0.0, 0.0, 0.0};
    int has_electric_field = 0;
    aim_cli_env_caps caps;
    aim_cli_probe_env(&caps);
    cpus = caps.default_cpus;

    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--basis") == 0 && i + 1 < argc) {
            basis_name = argv[++i];
        } else if ((strcmp(argv[i], "--wfx") == 0 || strcmp(argv[i], "--out") == 0) && i + 1 < argc) {
            wfx_path = argv[++i];
        } else if (strcmp(argv[i], "--charge") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], -32, 32, &charge)) return 2;
            has_charge = 1;
        } else if (strcmp(argv[i], "--mult") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 1, 16, &multiplicity)) return 2;
            has_multiplicity = 1;
        } else if (strcmp(argv[i], "--state-target") == 0 && i + 1 < argc) {
            const char *target = argv[++i];
            if (strcmp(target, "lowest") == 0) state_target = AIM_SCF_TARGET_LOWEST;
            else if (strcmp(target, "full-group") == 0) state_target = AIM_SCF_TARGET_FULL_GROUP;
            else {
                fprintf(stderr, "ERROR: --state-target must be lowest or full-group\n");
                return 2;
            }
        } else if (strcmp(argv[i], "--field") == 0 && i + 1 < argc) {
            if (!cli_parse_vector(argv[++i], electric_field)) return 2;
            has_electric_field = 1;
        } else if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "--threads") == 0 || strcmp(argv[i], "-j") == 0) &&
                   i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &cpus)) return 2;
            explicit_threads = 1;
        } else if (strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--quiet") == 0) {
            /* This SCF-only command has no AIM integration phase or cost notice. */
        } else {
            fprintf(stderr, "ERROR: unknown or incomplete scf option %s\n", argv[i]);
            return 2;
        }
    }
    if (!basis_name || !*basis_name || !wfx_path || !*wfx_path) {
        fprintf(stderr, "ERROR: scf requires --basis and --wfx\n");
        return 2;
    }
    if (!ends_with_ci(wfx_path, ".wfx") || !cli_reserve_file(wfx_path)) {
        fprintf(stderr, "ERROR: --wfx must name a new .wfx output path\n");
        return 1;
    }

    aim_xyz_geometry geometry = {0};
    int32_t rc = aim_xyz_parse_file(argv[2], 0, &geometry);
    if (rc != AIM_OK) {
        (void)remove(wfx_path);
        fprintf(stderr, "ERROR: failed to parse geometry %s (rc=%d)\n", argv[2], (int)rc);
        cli_print_error_detail();
        return 1;
    }
    const int32_t net_charge = has_charge ? charge : geometry.net_charge;
    const int32_t spin = has_multiplicity ? multiplicity : geometry.multiplicity;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, explicit_threads ? cpus : 0);
    if (!ctx) {
        aim_xyz_geometry_free(&geometry);
        (void)remove(wfx_path);
        fprintf(stderr, "ERROR: could not create the native HF execution context\n");
        return 1;
    }
    double energy_ha = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry_basis_target_field(
        ctx, geometry.n_atoms, geometry.atomic_Z, geometry.atom_xyz_bohr,
        net_charge, spin, state_target, basis_name,
        has_electric_field ? electric_field : NULL, &energy_ha);
    aim_xyz_geometry_free(&geometry);
    if (!wfn) {
        aim_ctx_destroy(ctx);
        (void)remove(wfx_path);
        fprintf(stderr, "ERROR: native HF failed for basis %s: ", basis_name);
        cli_print_error_detail();
        return 1;
    }
    rc = aim_wfn_write_wfx3(wfn, wfx_path);
    if (rc != AIM_OK) {
        (void)remove(wfx_path);
        fprintf(stderr, "ERROR: could not write %s (rc=%d)\n", wfx_path, (int)rc);
        cli_print_error_detail();
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    aim_wfn_basis_shells basis;
    int32_t n_shells = -1, n_primitives = -1;
    if (aim_wfn_get_basis_shells(wfn, &basis) == AIM_OK) {
        n_shells = basis.n_shells;
        n_primitives = basis.n_primitives;
    }
    const double nelec = aim_wfn_nelec(wfn);
    const int32_t resolved_multiplicity = spin > 0 ? spin : (((int32_t)llround(nelec) & 1) ? 2 : 1);
    printf("SCF %s -> %s (basis=%s state-target=%s model=%s charge=%d multiplicity=%d field=(%.8g,%.8g,%.8g) Ha/bohr electrons=%.0f shells=%d primitives=%d E=%.12f Ha)\n",
           argv[2], wfx_path, basis_name,
           state_target == AIM_SCF_TARGET_FULL_GROUP ? "full-group" : "lowest",
           resolved_multiplicity > 1 ? "ROHF" : "RHF",
           (int)net_charge, (int)resolved_multiplicity,
           electric_field[0], electric_field[1], electric_field[2],
           nelec, (int)n_shells, (int)n_primitives, energy_ha);
    if (aim_wfn_scf_flag(wfn)[0]) fprintf(stderr, "SCF_STATE %s\n", aim_wfn_scf_flag(wfn));
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return 0;
}

static int cmd_compute(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s compute <seed.wfx|mol.xyz> [--driver internal] [--cpus N] [--graph-only] [--aimh5|--h5|--wfx|--json <out>]\n",
                AIM_CLI_NAME);
        return 2;
    }
    aim_cli_env_caps caps;
    aim_cli_probe_env(&caps);
    const char *seed_in = argv[2];
    const char *driver = "internal";
    const char *out_path = NULL;
    char out_buf[2048] = {0};
    int32_t cpus = caps.default_cpus;
    int explicit_threads = 0;
    int32_t bie_mode = AIM_H5_BIE_AUTO;
    int bie_explicit = 0;
    int graph_only = 0;
    int suppress_cost = caps.quiet;
    cli_param_bag bag;
    cli_param_bag_init(&bag);

    for (int i = 3; i < argc; ++i) {
        int has_value = i + 1 < argc && argv[i + 1][0] && argv[i + 1][0] != '-';
        if (strcmp(argv[i], "--driver") == 0 && has_value) {
            driver = argv[++i];
        } else if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "--threads") == 0 || strcmp(argv[i], "-j") == 0) &&
                   has_value) {
            if (!cli_parse_count(argv[++i], &cpus)) { cli_param_bag_free(&bag); return 2; }
            explicit_threads = 1;
        } else if (cli_reject_iqa_flag(argv[i])) {
            cli_param_bag_free(&bag);
            return 2;
        } else if (strcmp(argv[i], "--bie") == 0 && has_value) {
            if (!parse_bie_arg(argv[++i], &bie_mode)) { cli_param_bag_free(&bag); return 2; }
            bie_explicit = 1;
            {
                const char *iqs = (bie_mode == AIM_H5_BIE_ON) ? "on"
                                : (bie_mode == AIM_H5_BIE_OFF) ? "off" : "auto";
                if (!cli_param_bag_push(&bag, "basin.bie_mode", iqs)) { cli_param_bag_free(&bag); return 2; }
            }
        } else if (strcmp(argv[i], "--graph-only") == 0) {
            graph_only = 1;
        } else if ((strcmp(argv[i], "--aimh5") == 0 || strcmp(argv[i], "--aim_h5") == 0 ||
                    strcmp(argv[i], "--h5") == 0 || strcmp(argv[i], "--wfx") == 0 ||
                    strcmp(argv[i], "--json") == 0 || strcmp(argv[i], "--out") == 0) && has_value) {
            out_path = argv[++i];
        } else if (strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--quiet") == 0) {
            suppress_cost = 1;
        } else {
            const uint32_t cmp_doms = CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_CP | CLI_DOM_MAD |
                                      CLI_DOM_DF | CLI_DOM_BASIN | CLI_DOM_IAS | CLI_DOM_OBS |
                                      CLI_DOM_CRYSTAL | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET;
            int prc = cli_param_bag_try_parse(&bag, cmp_doms, argc, argv, &i);
            if (prc < 0) { cli_param_bag_free(&bag); return 2; }
            if (prc > 0) continue;
            cli_param_bag_free(&bag);
            fprintf(stderr, "ERROR: unknown or incomplete compute option %s\n", argv[i]);
            return 2;
        }
    }
    if (!out_path) {
        char stem[1900];
        if (!derive_input_stem(seed_in, stem, sizeof(stem))) snprintf(stem, sizeof(stem), "aim_out");
        snprintf(out_buf, sizeof(out_buf), "%.1900s%s", stem, aim_has_hdf5() ? ".aimh5" : ".wfx");
        out_path = out_buf;
    }
    if (graph_only && (!aim_has_hdf5() || !(ends_with_ci(out_path, ".aimh5") || ends_with_ci(out_path, ".h5")))) {
        cli_param_bag_free(&bag);
        fprintf(stderr, "ERROR: --graph-only requires an HDF5 output\n");
        return 2;
    }
    if (!graph_only) print_cost_notice(&caps, suppress_cost);

    char seed_wfx[2048];
    int cleanup_seed = 0;
    if (ends_with_ci(seed_in, ".xyz")) {
        aim_xyz_geometry geo;
        if (aim_xyz_parse_file(seed_in, 0, &geo) != AIM_OK) {
            cli_param_bag_free(&bag);
            fprintf(stderr, "ERROR: failed to parse .xyz geometry %s\n", seed_in);
            return 1;
        }
        if (snprintf(seed_wfx, sizeof(seed_wfx), "%s.xyz_seed.%d.wfx", out_path, aim_cli_pid()) >= (int)sizeof(seed_wfx)) {
            aim_xyz_geometry_free(&geo);
            cli_param_bag_free(&bag);
            return 2;
        }
        FILE *fw = fopen(seed_wfx, "wbx");
        if (!fw) { aim_xyz_geometry_free(&geo); cli_param_bag_free(&bag); return 1; }
        fprintf(fw, "<Title>\n  %s\n</Title>\n<Number of Nuclei>\n  %d\n</Number of Nuclei>\n"
                    "<Net Charge>\n  %d\n</Net Charge>\n<Electronic Spin Multiplicity>\n  %d\n</Electronic Spin Multiplicity>\n"
                    "<Atomic Numbers>\n", geo.title, (int)geo.n_atoms, (int)geo.net_charge, (int)geo.multiplicity);
        for (int32_t a = 0; a < geo.n_atoms; ++a) fprintf(fw, "  %d\n", (int)llround(geo.atomic_Z[a]));
        fputs("</Atomic Numbers>\n<Nuclear Cartesian Coordinates>\n", fw);
        for (int32_t a = 0; a < geo.n_atoms; ++a) {
            fprintf(fw, "  %.12f %.12f %.12f\n",
                    geo.atom_xyz_bohr[3 * a + 0], geo.atom_xyz_bohr[3 * a + 1], geo.atom_xyz_bohr[3 * a + 2]);
        }
        fputs("</Nuclear Cartesian Coordinates>\n", fw);
        int write_error = ferror(fw);
        if (fclose(fw) != 0) write_error = 1;
        aim_xyz_geometry_free(&geo);
        if (write_error) { remove(seed_wfx); cli_param_bag_free(&bag); return 1; }
        cleanup_seed = 1;
    } else {
        if (snprintf(seed_wfx, sizeof(seed_wfx), "%s", seed_in) >= (int)sizeof(seed_wfx)) {
            cli_param_bag_free(&bag);
            return 2;
        }
    }

    aim_ctx *ctx = cli_ctx_create_with_bag(cpus, explicit_threads, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) {
        if (cleanup_seed) (void)remove(seed_wfx);
        return 1;
    }
    if (!bie_explicit && aim_ctx_param_is_set(ctx, aim_param_find("basin.bie_mode"))) {
        char iq_buf[16] = {0};
        if (aim_ctx_get_param_str(ctx, "basin.bie_mode", iq_buf, (int32_t)sizeof(iq_buf)) == AIM_OK) {
            if (strcmp(iq_buf, "on") == 0) bie_mode = AIM_H5_BIE_ON;
            else if (strcmp(iq_buf, "off") == 0) bie_mode = AIM_H5_BIE_OFF;
            else bie_mode = AIM_H5_BIE_AUTO;
        }
    }
    int32_t run_aim = !graph_only && aim_has_hdf5();
    int32_t rc = aim_qc_compute_from_seed_wfx(ctx, seed_wfx, driver, out_path, bie_mode, run_aim);
    if (cleanup_seed) (void)remove(seed_wfx);

    if (rc == AIM_OK && graph_only && aim_has_hdf5() && aim_is_h5_file(out_path)) {
        aim_h5_project_options opt;
        memset(&opt, 0, sizeof(opt));
        opt.compute_bie = AIM_H5_BIE_OFF;
        opt.graph_only = 1;
        opt.store_cartesian_ias = 1;
        opt.scale_factor = 1.0;
        int32_t ncps = 0, nat = 0;
        rc = aim_h5_run_project_ext(ctx, out_path, &opt, &ncps, &nat);
        aim_ctx_destroy(ctx);
        if (rc != AIM_OK) {
            fprintf(stderr, "ERROR: graph_only compute failed (rc=%d)\n", (int)rc);
            return 1;
        }
        cli_print_symmetry_summary(out_path);
        printf("GRAPH %s (driver=%s, cpus=%d, cps=%d, nat=%d)\n",
               out_path, driver, (int)cpus, (int)ncps, (int)nat);
        return 0;
    }
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: compute %s -> %s failed (rc=%d)\n", seed_in, out_path, (int)rc);
        return 1;
    }
    printf("COMPUTED %s -> %s (driver=%s)\n", seed_in, out_path, driver);
    return 0;
}

/* aim mc <path>: the basins of the multicomponent field of a state with quantum species. The electron slot decides the
 * field (aim_mc_state_info.field_label): J_e^0 of four-component electrons makes it Gamma_MC^rel, a scalar density makes it
 * Gamma_MC. --electrons-only drops the species: the partition of the electron field alone (J_e^0, the one-species limit).
 * The registry status of the field (RED, verdict open) is printed with every result: no basin of it is a claim of the theory. */
static const char *cli_mc_cp_letter(int32_t rank, int32_t signature)
{
    if (rank == 3 && signature == -3) return "n";
    if (rank == 3 && signature == -1) return "b";
    if (rank == 3 && signature == 1) return "r";
    if (rank == 3 && signature == 3) return "c";
    return "?";
}

static int cmd_mc(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s mc <path.wfx|.aimh5|.json> [--electrons-only] [--cp] [--finer] [--no-diagnostics] [--max-basins N] [--cpus N] "
                        "[--bie [--bie-operator dc|dcg|dcb] [--bie-product] [--host-energy HA] [--bie-tol HA] [--bie-net-charge Q] [--bie-references-only]]\n",
                AIM_CLI_NAME);
        return 2;
    }
    const char *path = argv[2];
    int electrons_only = 0, want_cp = 0, finer = 0, no_diagnostics = 0, want_bie = 0, bie_product = 0, has_host_energy = 0;
    int bie_references_only = 0, has_net_charge = 0, bie_opt_seen = 0;
    uint32_t bie_operator = 0;
    double host_energy = NAN, bie_tol = 0.0, net_charge = 0.0;
    int32_t max_basins = 16;
    aim_cli_env_caps caps;
    aim_cli_probe_env(&caps);
    int32_t cpus = caps.default_cpus;
    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--electrons-only") == 0) {
            electrons_only = 1;
        } else if (strcmp(argv[i], "--no-diagnostics") == 0) {
            no_diagnostics = 1;
        } else if (strcmp(argv[i], "--cp") == 0) {
            want_cp = 1;
        } else if (strcmp(argv[i], "--bie") == 0) {
            want_bie = 1;
        } else if (strcmp(argv[i], "--bie-product") == 0) {
            bie_product = 1;
            bie_opt_seen = 1;
        } else if (strcmp(argv[i], "--bie-references-only") == 0) {
            want_bie = 1;
            bie_references_only = 1;
        } else if (strcmp(argv[i], "--bie-net-charge") == 0 && i + 1 < argc) {
            char *end = NULL;
            const double v = strtod(argv[++i], &end);
            if (end == argv[i] || *end != '\0' || !isfinite(v)) {
                fprintf(stderr, "ERROR: --bie-net-charge takes a finite number\n");
                return 2;
            }
            net_charge = v;
            has_net_charge = 1;
            bie_opt_seen = 1;
        } else if (strcmp(argv[i], "--bie-operator") == 0 && i + 1 < argc) {
            ++i;
            if (strcmp(argv[i], "dc") == 0) bie_operator = AIM_4C_BIE_COULOMB;
            else if (strcmp(argv[i], "dcg") == 0) bie_operator = AIM_4C_BIE_GAUNT;
            else if (strcmp(argv[i], "dcb") == 0) bie_operator = AIM_4C_BIE_BREIT;
            else {
                fprintf(stderr, "ERROR: --bie-operator takes dc, dcg or dcb\n");
                return 2;
            }
            bie_opt_seen = 1;
        } else if ((strcmp(argv[i], "--host-energy") == 0 || strcmp(argv[i], "--bie-tol") == 0) && i + 1 < argc) {
            const int is_host = strcmp(argv[i], "--host-energy") == 0;
            char *end = NULL;
            const double v = strtod(argv[++i], &end);
            if (end == argv[i] || *end != '\0' || !isfinite(v) || (!is_host && !(v > 0.0))) {
                fprintf(stderr, "ERROR: %s takes a finite number%s\n", is_host ? "--host-energy" : "--bie-tol", is_host ? "" : " above zero");
                return 2;
            }
            if (is_host) { host_energy = v; has_host_energy = 1; } else bie_tol = v;
            bie_opt_seen = 1;
        } else if (strcmp(argv[i], "--finer") == 0) {
            finer = 1;
        } else if (strcmp(argv[i], "--max-basins") == 0 && i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &max_basins) || max_basins < 1 || max_basins > 64) return 2;
        } else if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "--threads") == 0 || strcmp(argv[i], "-j") == 0) &&
                   i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &cpus)) return 2;
        } else {
            fprintf(stderr, "ERROR: unknown or incomplete option %s\n", argv[i]);
            return 2;
        }
    }
    if (bie_opt_seen && !want_bie) {
        fprintf(stderr, "ERROR: --bie-operator, --bie-product, --host-energy, --bie-tol, and --bie-net-charge require --bie or --bie-references-only\n");
        return 2;
    }
    int32_t status = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_file(path, &status);
    if (!mc) {
        fprintf(stderr, "ERROR: failed to load a multicomponent state from %s (status %d)\n", path, (int)status);
        cli_print_error_detail();
        return 1;
    }
    if (electrons_only && (status = aim_mc_state_remove_species(mc)) != AIM_OK) {
        fprintf(stderr, "ERROR: the state has no electron slot to keep (status %d)\n", (int)status);
        aim_mc_state_destroy(mc);
        return 1;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, cpus);
    aim_mc_basin_result *basins = (aim_mc_basin_result *)calloc((size_t)max_basins, sizeof(*basins));
    if (!ctx || !basins) {
        fprintf(stderr, "ERROR: out of memory\n");
        free(basins);
        if (ctx) aim_ctx_destroy(ctx);
        aim_mc_state_destroy(mc);
        return 1;
    }
    /* the small-component boundary flux is asked wherever it exists: four-component electrons with small components */
    const int diagnostics_on = !no_diagnostics && aim_mc_state_set_diagnostics(mc, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK;
    aim_mc_state_info info;
    (void)aim_mc_state_get_info(mc, &info);
    static const char *const picture[4] = {"unspecified", "nonrelativistic rho", "Dirac-picture J0 (large + small)",
                                           "two-component picture (not J0)"};
    aim_selector_info sel;
    const int32_t sel_idx = aim_selector_find(aim_mc_registry_id(info.electron_field, info.coordinate_frame));
    if (aim_selector_get(sel_idx, &sel) != AIM_OK) memset(&sel, 0, sizeof(sel));
    printf("MC %s\n", path);
    printf("  FIELD %s electrons=%s species=%d%s frame=%s registry=%s tier=%s verdict=%s status=%s\n", info.field_label,
           picture[info.electron_field & 3], (int)info.n_quantum_species, electrons_only ? " (removed: electron field alone)" : "",
           info.coordinate_frame, sel.id ? sel.id : "-", cli_selector_tier_name(info.selector_tier), sel.verdict ? sel.verdict : "-",
           info.selector_tier == AIM_TIER_GREEN ? "selector" : (info.selector_tier == AIM_TIER_YELLOW ? "provisional" : "diagnostic"));
    for (int32_t k = 0; k < info.total_species; ++k) {
        aim_mc_species_info si;
        if (aim_mc_state_get_species_info(mc, k, &si) != AIM_OK) continue;
        printf("  SPECIES %d symbol=%s mass_me=%.10g charge=%+g particles=%.10g weight_me_over_m=%.10g\n", (int)k, si.symbol,
               si.mass_me, si.charge, si.n_particles, 1.0 / si.mass_me);
    }
    int rc_out = 0;
    if (want_cp) {
        aim_density_source src;
        aim_cp *cps = (aim_cp *)calloc(256, sizeof(*cps));
        aim_cp_search_report cr;
        memset(&cr, 0, sizeof(cr));
        int32_t crc = cps && aim_mc_state_as_density_source(mc, &src) == AIM_OK
                          ? aim_search_critical_points_source(ctx, &src, NULL, 256, cps, &cr) : AIM_ERR_NOMEM;
        if (crc != AIM_OK && crc != AIM_ERR_CONVERGE) {
            fprintf(stderr, "ERROR: critical point search failed (status %d)\n", (int)crc);
            rc_out = 1;
        } else {
            printf("  CPS field=%s n=%d b=%d r=%d c=%d euler=%d found=%d flags=0x%x\n", info.field_label, (int)cr.counts_nbrc[0],
                   (int)cr.counts_nbrc[1], (int)cr.counts_nbrc[2], (int)cr.counts_nbrc[3], (int)cr.euler, (int)cr.n_found,
                   (unsigned)cr.status_flags);
            for (int32_t k = 0; k < cr.n_written; ++k) {
                printf("  CP %d type=%s rank=%d sig=%+d xyz=(%.9f,%.9f,%.9f) gamma=%.12g grad=%.3e laplacian=%.9g\n", (int)k + 1,
                       cli_mc_cp_letter(cps[k].rank, cps[k].signature), (int)cps[k].rank, (int)cps[k].signature, cps[k].xyz[0],
                       cps[k].xyz[1], cps[k].xyz[2], cps[k].rho, cps[k].grad_norm, cps[k].laplacian);
            }
        }
        free(cps);
    }
    if (want_bie) {
        aim_mc_bie_options bo;
        aim_mc_bie_options_default(&bo);
        bo.declare_hartree_product = bie_product;
        bo.operator_declaration = bie_operator;
        bo.host_energy_ha = host_energy;
        bo.has_host_energy = has_host_energy;
        bo.has_net_charge = has_net_charge;
        bo.net_charge = net_charge;
        bo.references_only = bie_references_only;
        if (bie_tol > 0.0) bo.energy_tolerance = bo.population_tolerance = bie_tol;
        aim_mc_bie_basin *bb = (aim_mc_bie_basin *)calloc((size_t)AIM_MC_BIE_MAX_BASINS, sizeof(*bb));
        aim_mc_bie_report brep = {0};
        const int32_t brc = bb ? aim_mc_integrate_bie(ctx, mc, &bo, AIM_MC_BIE_MAX_BASINS, bb, &brep) : AIM_ERR_NOMEM;
        if (brc == AIM_ERR_UNSUPPORTED && brep.refusal_code[0]) {
            fprintf(stderr, "ERROR: refused %s: %s\n", brep.refusal_code, brep.refusal_reason);
            printf("  BIE refused partition=%s field=%s code=%s\n", brep.partition, info.field_label, brep.refusal_code);
            rc_out = 2;
        } else if (brc != AIM_OK && brc != AIM_ERR_CONVERGE) {
            fprintf(stderr, "ERROR: basin interaction energies failed (status %d)\n", (int)brc);
            cli_print_error_detail();
            rc_out = 1;
        } else {
            printf("  BIE partition=%s field=%s kinetic_form=%s frame=%s operator=%s provenance=%s species=%d classical=%d "
                   "product_declared=%d net_charge=%+g\n",
                   brep.partition, brep.field_label, brep.kinetic_form, brep.coordinate_frame, brep.operator_name,
                   brep.operator_provenance, (int)brep.n_species, (int)brep.n_classical, (int)brep.product_declared, brep.net_charge);
            printf("  BIE_RUNGS expectation=%s | %s\n", brep.expectation_definition, brep.rungs);
            if (bie_references_only) {
                double ref_T = 0.0;
                for (int32_t k = 0; k < brep.n_species && k < AIM_MC_MAX_SPECIES; ++k) ref_T += brep.ref_T_species[k];
                printf("  BIE_REFERENCES reference=%.12f host=%.12f reference_minus_host=%+.3e T=%.12f V_cc=%.12f V_ec=%.12f V_ee=%.12f V_sc=%.12f V_es=%.12f "
                       "V_ss=%.12f (nothing integrated)\n",
                       brep.ref_E_total, brep.host_energy_ha, brep.host_residual_ref, ref_T, brep.ref_V_cc, brep.ref_V_ec, brep.ref_V_ee, brep.ref_V_sc,
                       brep.ref_V_es, brep.ref_V_ss);
            }
            for (int32_t b = 0; b < brep.n_basins; ++b) {
                const aim_mc_bie_basin *x = &bb[b];
                printf("  BIE_BASIN %d attractor=(%.9f,%.9f,%.9f) classical_origin=%d classical_atom=%d converged=%d zero_flux=%d Gamma_N=%.12f "
                       "T_G=%.12f T_K=%.12f T_form_difference=%+.3e V_cc=%.12f V_ec=%.12f V_ee=%.12f V_sc=%.12f V_es=%.12f V_ss=%.12f "
                       "V_BIE=%.12f E_BIE=%.12f error=%.2e\n",
                       (int)b + 1, x->attractor_xyz[0], x->attractor_xyz[1], x->attractor_xyz[2], (int)x->classical_origin,
                       (int)x->classical_atom, (int)x->converged, (int)x->zero_flux, x->Gamma_N, x->T_G, x->T_K, x->T_form_difference, x->V_cc, x->V_ec,
                       x->V_ee, x->V_sc, x->V_es, x->V_ss, x->V_BIE, x->E_BIE, x->error_E);
                for (int32_t k = 0; k < x->n_species; ++k)
                    printf("    BIE_SPECIES %s N=%.12f G=%.12g K=%.12g L=%+.3e\n", x->species[k].symbol, x->species[k].N_s,
                           x->species[k].G_s, x->species[k].K_s, x->species[k].L_s);
            }
            if (!bie_references_only) {
            printf("  BIE_CLOSURE basins=%d unconverged=%d sum_E_BIE=%.12f reference=%.12f residual=%+.3e estimate=%.2e "
                   "host=%.12f host_residual=%+.3e reference_minus_host=%+.3e\n",
                   (int)brep.n_basins, (int)brep.n_unconverged_basins, brep.sum_E_BIE, brep.ref_E_total, brep.closure_residual_E,
                   brep.sum_error_E, brep.host_energy_ha, brep.host_residual_E, brep.host_residual_ref);
            printf("  BIE_SECTORS sum_minus_reference cc=%+.3e ec=%+.3e ee=%+.3e sc=%+.3e es=%+.3e ss=%+.3e T=%+.3e "
                   "max_abs_T_form_difference=%.3e\n",
                   brep.closure_residual_V[0], brep.closure_residual_V[1], brep.closure_residual_V[2], brep.closure_residual_V[3],
                   brep.closure_residual_V[4], brep.closure_residual_V[5], brep.closure_residual_T, brep.max_abs_T_form_difference);
            printf("  RESULT partition=%s field=%s %s\n", brep.partition, brep.field_label, cli_mc_result_status(brep.selector_tier));
            }
            if (brc == AIM_ERR_CONVERGE || brep.n_unconverged_basins > 0) rc_out = 1;
        }
        free(bb);
        free(basins);
        aim_ctx_destroy(ctx);
        aim_mc_state_destroy(mc);
        return rc_out;
    }
    aim_mc_report rep;
    /* --finer: a second quadrature level (population tolerance and step tolerance ten times tighter, larger budgets), to
     * report a difference between two fields only where it exceeds the spread between the levels of each */
    aim_basin_flow_options fine;
    memset(&fine, 0, sizeof(fine));
    fine.population_tolerance = 5e-6;
    fine.flow_step_tolerance = 2e-9;
    fine.max_angular_patches = 2048;
    fine.max_radial_panels = 4096;
    printf("  QUADRATURE level=%s\n", finer ? "finer (population tolerance 5e-6, flow step 2e-9)" : "default (population tolerance 5e-5)");
    const int32_t brc = aim_mc_integrate_basins(ctx, mc, NULL, finer ? &fine : NULL, max_basins, basins, &rep);
    if (brc != AIM_OK && brc != AIM_ERR_CONVERGE) {
        fprintf(stderr, "ERROR: basin integration failed (status %d)\n", (int)brc);
        cli_print_error_detail();
        rc_out = 1;
    } else {
        for (int32_t b = 0; b < rep.n_basins; ++b) {
            const aim_mc_basin_result *r = &basins[b];
            printf("  BASIN %d field=%s attractor=(%.9f,%.9f,%.9f) atom=%d converged=%d Gamma_N=%.12f volume=%.9g G=%.12g K=%.12g L=%.12g\n",
                   (int)b + 1, rep.field_label, r->attractor_xyz[0], r->attractor_xyz[1], r->attractor_xyz[2], (int)r->atom_index,
                   (int)r->converged, r->Gamma_N, r->volume, r->G_mc, r->K_mc, r->L_mc);
            for (int32_t k = 0; k < r->n_species; ++k) {
                const aim_mc_species_basin *sb = &r->species[k];
                printf("    SPECIES %s N=%.12f weighted=%.12g G=%.12g K=%.12g L=%.12g\n", sb->symbol, sb->N_s, sb->Gamma_N_s, sb->G_s,
                       sb->K_s, sb->L_s);
            }
        }
        printf("  CLOSURE field=%s basins=%d unconverged=%d sum_Gamma_N=%.12f reference=%.12f residual=%+.3e points=%d\n", rep.field_label,
               (int)rep.n_basins, (int)rep.n_unconverged_basins, rep.sum_Gamma_N, rep.ref_Gamma_N, rep.closure_residual_Gamma_N,
               (int)rep.n_sample_points);
        for (int32_t k = 0; k < rep.n_species; ++k) {
            aim_mc_species_info si;
            const int ok = aim_mc_state_get_species_info(mc, k, &si) == AIM_OK;
            printf("  CLOSURE species=%s sum_N=%.12f reference=%.12f residual=%+.3e\n", ok ? si.symbol : "?", rep.sum_N_species[k],
                   rep.ref_N_species[k], rep.sum_N_species[k] - rep.ref_N_species[k]);
        }
        if (diagnostics_on && (rep.diagnostics & AIM_MC_DIAG_SMALL_COMPONENT_FLUX)) {
            printf("  DIAGNOSTIC small_component_boundary_flux field=%s quantity=sum_s m_s^-1 d_n rho_S,s moment=eps=1 unit=electron/bohr "
                   "normal=outward-from-basin surface=closed-basin-boundary status=L2-boundary-term-of-the-J0-zero-flux-surface-never-rescaled\n",
                   rep.field_label);
            for (int32_t b = 0; b < rep.n_basins; ++b) {
                const aim_mc_basin_result *r = &basins[b];
                printf("  DIAGNOSTIC small_component_boundary_flux basin=%d atom=%d value=%+.6e small_component_N=%.9e "
                       "total_field_boundary_flux=%+.3e\n",
                       (int)b + 1, (int)r->atom_index, r->small_component_boundary_flux, r->small_component_N,
                       r->total_field_boundary_flux);
            }
            printf("  DIAGNOSTIC small_component_boundary_flux sum=%+.3e small_component_N=%.9e total_field_boundary_flux=%+.3e "
                   "(the sum of the fluxes is zero in exact arithmetic: it is the quadrature error of the total)\n",
                   rep.sum_small_component_boundary_flux, rep.sum_small_component_N, rep.sum_total_field_boundary_flux);
        }
        printf("  RESULT field=%s %s\n", rep.field_label, cli_mc_result_status(rep.selector_tier));
        if (brc == AIM_ERR_CONVERGE || rep.n_unconverged_basins > 0) rc_out = 1;
    }
    free(basins);
    aim_ctx_destroy(ctx);
    aim_mc_state_destroy(mc);
    return rc_out;
}

/* The stamp of a state given as a path (CONVENTIONS.md 4.13): an AIM-H5 container as it is, a WFX or JSON file through the
 * container that its import makes in the run's scratch directory. It reads records, not the wavefunction, so it is printed
 * whether or not the state itself loads. */
static int cli_print_theory_cell_of_path(const char *path)
{
    if (!aim_has_hdf5()) {
        printf("  THEORY_CELL unreadable reason=no_hdf5\n");
        return 1;
    }
    if (aim_is_h5_file(path)) return cli_print_theory_cell(path);
    const int json = ends_with_ci(path, ".json");
    if (!json && !ends_with_ci(path, ".wfx") && !aim_is_molden_file(path)) {
        printf("  THEORY_CELL unreadable reason=format_without_records\n");
        return 1;
    }
    char scratch[2048], tmp_h5[2200];
    if (!aim_cli_scratch_create(scratch, sizeof(scratch))) {
        printf("  THEORY_CELL unreadable reason=no_scratch_directory\n");
        return 1;
    }
    const int n = snprintf(tmp_h5, sizeof(tmp_h5), "%s/stamp.aimh5", scratch);
    if (n < 0 || (size_t)n >= sizeof(tmp_h5) || !cli_reserve_file(tmp_h5)) {
        printf("  THEORY_CELL unreadable reason=no_scratch_file\n");
        aim_cli_scratch_remove(scratch, NULL);
        return 1;
    }
    int bad = 1;
    const int32_t rc = json ? aim_json_import_to_h5(path, tmp_h5) : aim_wfx_to_h5(path, tmp_h5);
    if (rc != AIM_OK) printf("  THEORY_CELL unreadable reason=import_failed rc=%d\n", (int)rc);
    else bad = cli_print_theory_cell(tmp_h5);
    aim_cli_scratch_remove(scratch, tmp_h5);
    return bad;
}

static int cmd_inspect_state(int argc, char **argv);

/* aim inspect <path> prints what the state is, then its stamp; aim inspect --stamp <path> prints the stamp alone, from the
 * records, without loading the wavefunction (CONVENTIONS.md 4.13) */
static int cmd_inspect(int argc, char **argv)
{
    if (argc == 4 && strcmp(argv[2], "--stamp") == 0) return cli_print_theory_cell_of_path(argv[3]);
    const int rc = cmd_inspect_state(argc, argv);
    if (argc == 3) (void)cli_print_theory_cell_of_path(argv[2]);
    return rc;
}

static int cmd_inspect_state(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr, "ERROR: usage: %s inspect [--stamp] <path>\n", AIM_CLI_NAME);
        return 2;
    }
    const char *path = argv[2];
    cli_notice_assumed_c(path);
    if (aim_has_hdf5() && aim_is_h5_file(path)) {
        aim_cli_summary sum;
        if (collect_summary(path, AIM_OK, &sum) == AIM_OK) {
            print_mol_line(path, &sum);
            print_multinuclear(&sum);
            return 0;
        }
        int32_t g_cps = 0, g_bonds = 0;
        if (aim_h5_read_molecular_graph(path, &g_cps, &g_bonds, 0, NULL, NULL) == AIM_OK) {
            printf("GRAPH-ONLY %s (cps=%d, bonds=%d)\n", path, (int)g_cps, (int)g_bonds);
            return 0;
        }
    }
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(path, NULL);
    if (d) {
        cli_spinor_state info;
        int32_t rc = cli_spinor_state_info(d, &info);
        aim_wfx_4c_density_destroy(d);
        if (rc != AIM_OK) return 1;
        printf("INSPECT %s (centers=%d, spinors=%d, nelec=%.4f, state=%d, kind=%s, rdm_trace=%.9g)\n",
               path, (int)info.n_centers, (int)info.n_spinors, info.electrons,
               (int)info.state, info.kind, info.trace);
        return 0;
    }
    aim_wfn *w = cli_load_any_wfn(NULL, path);
    if (!w) {
        fprintf(stderr, "ERROR: failed to load %s\n", path);
        cli_print_error_detail();
        return 1;
    }
    printf("INSPECT %s (atoms=%d, nao=%d, nelec=%.4f)\n",
           path, (int)aim_wfn_natoms(w), (int)aim_wfn_nao(w), aim_wfn_nelec(w));
    aim_wfn_destroy(w);
    return 0;
}

static int cmd_graph(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s graph <path.aimh5> [--df ...] [--cartoon] [--df-* ...] [--cpus N]\n",
                AIM_CLI_NAME);
        return 2;
    }
    if (!aim_has_hdf5()) {
        fprintf(stderr, "ERROR: aim graph requires HDF5 support\n");
        return 1;
    }
    aim_cli_env_caps caps;
    aim_cli_probe_env(&caps);
    int32_t cpus = caps.default_cpus;
    int explicit_threads = 0;
    int32_t df_mode = -1;
    aim_gaussian_df_options df_opt;
    int32_t has_df_opt = 0;
    memset(&df_opt, 0, sizeof(df_opt));
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    const uint32_t graph_doms = CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_CP | CLI_DOM_MAD |
                                CLI_DOM_DF | CLI_DOM_IAS | CLI_DOM_CRYSTAL | CLI_DOM_SYM | CLI_DOM_JET;
    for (int i = 3; i < argc; ++i) {
        int drc = cli_parse_df_arg(argc, argv, &i, &df_mode, &df_opt, &has_df_opt, &bag);
        if (drc < 0) { cli_param_bag_free(&bag); return 2; }
        if (drc > 0) continue;
        int prc = cli_param_bag_try_parse(&bag, graph_doms, argc, argv, &i);
        if (prc < 0) { cli_param_bag_free(&bag); return 2; }
        if (prc > 0) continue;
        if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "-j") == 0 || strcmp(argv[i], "--threads") == 0) &&
            i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &cpus)) { cli_param_bag_free(&bag); return 2; }
            explicit_threads = 1;
        } else {
            cli_param_bag_free(&bag);
            return 2;
        }
    }
    (void)df_mode;
    (void)df_opt;
    (void)has_df_opt;
    aim_ctx *ctx = cli_ctx_create_with_bag(cpus, explicit_threads, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) return 1;
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = AIM_H5_BIE_OFF;
    opt.graph_only = 1;
    opt.store_cartesian_ias = 1;
    opt.scale_factor = 1.0;
    int32_t ncps = 0, nat = 0;
    if (cli_symmetry_flags_conflict(ctx)) { aim_ctx_destroy(ctx); return 2; }
    int32_t rc = aim_h5_run_project_ext(ctx, argv[2], &opt, &ncps, &nat);
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        fprintf(stderr, "ERROR: aim graph failed (rc=%d)\n", (int)rc);
        return 1;
    }
    cli_print_symmetry_summary(argv[2]);
    int32_t gc = 0, gb = 0;
    (void)aim_h5_read_molecular_graph(argv[2], &gc, &gb, 0, NULL, NULL);
    printf("GRAPH %s (cps=%d, bonds=%d, nat=%d)\n", argv[2], (int)ncps, (int)gb, (int)nat);
    return 0;
}

static int cmd_refine(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s refine <path.aimh5> [--basins 1,2] [--finer|--coarser|--scale S] [--density-cutoff <au>] [--pop-tol <tol>] [--df exact|polish|only|cartoon|off] [--cartoon] [--df-* ...] [--symmetry auto|report|off] [--c1] [--cpus N]\n",
                AIM_CLI_NAME);
        return 2;
    }
    if (!aim_has_hdf5()) {
        fprintf(stderr, "ERROR: aim refine requires HDF5 support\n");
        return 1;
    }
    aim_cli_env_caps caps;
    aim_cli_probe_env(&caps);
    int32_t cpus = caps.default_cpus;
    int explicit_threads = 0;
    int32_t df_mode = -1;
    aim_gaussian_df_options df_opt;
    int32_t has_df_opt = 0;
    memset(&df_opt, 0, sizeof(df_opt));
    int32_t *sel = NULL;
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = AIM_H5_BIE_AUTO;
    opt.scale_factor = 1.0;
    opt.store_cartesian_ias = 1;
    int suppress_cost = caps.quiet;
    int bie_explicit = 0;
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    const uint32_t ref_doms = CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_CP | CLI_DOM_MAD |
                              CLI_DOM_DF | CLI_DOM_BASIN | CLI_DOM_IAS | CLI_DOM_OBS |
                              CLI_DOM_CRYSTAL | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET;

    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--basins") == 0 && i + 1 < argc) {
            free(sel);
            sel = NULL;
            opt.n_selected_basins = 0;
            if (!parse_basin_csv_alloc(argv[++i], &opt.n_selected_basins, &sel)) {
                cli_param_bag_free(&bag);
                return 2;
            }
            opt.selected_basins = sel;
        } else if (strcmp(argv[i], "--c1") == 0) {
            const char *nxt = (i + 1 < argc) ? argv[i + 1] : NULL;
            const char *bval = (nxt && cli_is_bool_literal(nxt)) ? argv[++i] : "on";
            if (!cli_param_bag_push(&bag, "basin.c1_symmetry", bval)) { free(sel); cli_param_bag_free(&bag); return 2; }
            opt.force_c1_symmetry = (strcmp(bval, "off") && strcmp(bval, "0") && strcmp(bval, "false") && strcmp(bval, "no")) ? 1 : 0;
        } else if (cli_reject_iqa_flag(argv[i])) {
            free(sel);
            cli_param_bag_free(&bag);
            return 2;
        } else if (strcmp(argv[i], "--bie") == 0 && i + 1 < argc) {
            if (!parse_bie_arg(argv[++i], &opt.compute_bie)) { free(sel); cli_param_bag_free(&bag); return 2; }
            bie_explicit = 1;
            {
                const char *iqs = (opt.compute_bie == AIM_H5_BIE_ON) ? "on"
                                : (opt.compute_bie == AIM_H5_BIE_OFF) ? "off" : "auto";
                if (!cli_param_bag_push(&bag, "basin.bie_mode", iqs)) { free(sel); cli_param_bag_free(&bag); return 2; }
            }
        } else if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "-j") == 0 || strcmp(argv[i], "--threads") == 0) &&
                   i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &cpus)) { free(sel); cli_param_bag_free(&bag); return 2; }
            explicit_threads = 1;
        } else if (strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--quiet") == 0) {
            suppress_cost = 1;
        } else {
            int prc = cli_parse_project_opt_arg(argc, argv, &i, &opt, &df_mode, &df_opt, &has_df_opt,
                                                &bag, ref_doms);
            if (prc < 0) { free(sel); cli_param_bag_free(&bag); return 2; }
            if (prc > 0) continue;
            free(sel);
            cli_param_bag_free(&bag);
            return 2;
        }
    }
    print_cost_notice(&caps, suppress_cost);
    (void)df_mode;
    (void)df_opt;
    (void)has_df_opt;
    aim_ctx *ctx = cli_ctx_create_with_bag(cpus, explicit_threads, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) { free(sel); return 1; }
    if (!bie_explicit && aim_ctx_param_is_set(ctx, aim_param_find("basin.bie_mode"))) {
        char iq_buf[16] = {0};
        if (aim_ctx_get_param_str(ctx, "basin.bie_mode", iq_buf, (int32_t)sizeof(iq_buf)) == AIM_OK) {
            if (strcmp(iq_buf, "on") == 0) opt.compute_bie = AIM_H5_BIE_ON;
            else if (strcmp(iq_buf, "off") == 0) opt.compute_bie = AIM_H5_BIE_OFF;
            else opt.compute_bie = AIM_H5_BIE_AUTO;
        }
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.scale_factor"))) {
        (void)aim_ctx_get_param_f64(ctx, "basin.scale_factor", &opt.scale_factor);
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.density_cutoff"))) {
        (void)aim_ctx_get_param_f64(ctx, "basin.density_cutoff", &opt.density_cutoff);
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.population_tolerance"))) {
        (void)aim_ctx_get_param_f64(ctx, "basin.population_tolerance", &opt.population_tolerance);
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("basin.c1_symmetry"))) {
        int64_t bv = 0;
        if (aim_ctx_get_param_i64(ctx, "basin.c1_symmetry", &bv) == AIM_OK) opt.force_c1_symmetry = bv ? 1 : 0;
    }
    int32_t ncps = 0, nat = 0;
    if (cli_symmetry_flags_conflict(ctx)) { free(sel); aim_ctx_destroy(ctx); return 2; }
    char before[48] = {0}, after[48] = {0};
    int32_t before_inferred = 0, after_inferred = 0;
    const int had_before = aim_h5_read_bie_partition(argv[2], before, sizeof(before), &before_inferred) == AIM_OK;
    int32_t rc = aim_h5_run_project_ext(ctx, argv[2], &opt, &ncps, &nat);
    aim_ctx_destroy(ctx);
    free(sel); /* the list of --basins is the command's: the run has read it and keeps nothing of it */
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        fprintf(stderr, "ERROR: aim refine failed (rc=%d)\n", (int)rc);
        return 1;
    }
    cli_print_symmetry_summary(argv[2]);
    const int has_after = aim_h5_read_bie_partition(argv[2], after, sizeof(after), &after_inferred) == AIM_OK;
    printf("REFINED %s (cps=%d, basins=%d, scale=%.2f, c1=%d%s%s)\n",
           argv[2], (int)ncps, (int)nat, opt.scale_factor, (int)opt.force_c1_symmetry,
           has_after ? ", partition=" : "", has_after ? after : "");
    /* The energies of a refined table are those of the integrator that refined it. Where that is not the partition the
     * table had, its rows are not comparable with the rows it replaces. */
    if (has_after && had_before && strcmp(before, after) != 0)
        printf("NOTE: the partition of the energies changed from %s to %s: the rows of the two are not comparable "
               "(both add up to the energy of the molecule)\n", before, after);
    return 0;
}

static int cmd_grid(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s grid <path.aimh5> --field <f> [--spacing h] [--name g] [--cube out.cube]\n",
                AIM_CLI_NAME);
        return 2;
    }
    if (!aim_has_hdf5()) {
        fprintf(stderr, "ERROR: aim grid requires HDF5 support\n");
        return 1;
    }
    const char *field = "rho";
    const char *gname = "default_grid";
    const char *cube = NULL;
    double spacing = 0.5;
    int spacing_explicit = 0;
    int32_t cpus = 0;
    int explicit_threads = 0;
    int32_t df_mode = -1;
    aim_gaussian_df_options df_opt;
    int32_t has_df_opt = 0;
    memset(&df_opt, 0, sizeof(df_opt));
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    const uint32_t grid_doms = CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_DF | CLI_DOM_GRID | CLI_DOM_CRYSTAL | CLI_DOM_SYM | CLI_DOM_JET;
    for (int i = 3; i < argc; ++i) {
        int drc = cli_parse_df_arg(argc, argv, &i, &df_mode, &df_opt, &has_df_opt, &bag);
        if (drc < 0) { cli_param_bag_free(&bag); return 2; }
        if (drc > 0) continue;
        if (strcmp(argv[i], "--field") == 0 && i + 1 < argc) field = argv[++i];
        else if (strcmp(argv[i], "--name") == 0 && i + 1 < argc) gname = argv[++i];
        else if (strcmp(argv[i], "--cube") == 0 && i + 1 < argc) cube = argv[++i];
        else if (strcmp(argv[i], "--spacing") == 0 && i + 1 < argc) {
            const char *sval = argv[++i];
            if (!cli_parse_real(sval, &spacing) || spacing <= 0.0 ||
                !cli_param_bag_push(&bag, "grid.spacing", sval)) {
                cli_param_bag_free(&bag);
                return 2;
            }
            spacing_explicit = 1;
        } else if (strncmp(argv[i], "--spacing=", 10) == 0) {
            const char *sval = argv[i] + 10;
            if (!cli_parse_real(sval, &spacing) || spacing <= 0.0 ||
                !cli_param_bag_push(&bag, "grid.spacing", sval)) {
                cli_param_bag_free(&bag);
                return 2;
            }
            spacing_explicit = 1;
        } else if ((strcmp(argv[i], "--cpus") == 0 || strcmp(argv[i], "-j") == 0 || strcmp(argv[i], "--threads") == 0) &&
                 i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &cpus)) { cli_param_bag_free(&bag); return 2; }
            explicit_threads = 1;
        } else {
            int prc = cli_param_bag_try_parse(&bag, grid_doms, argc, argv, &i);
            if (prc < 0) { cli_param_bag_free(&bag); return 2; }
            if (prc > 0) continue;
            cli_param_bag_free(&bag);
            return 2;
        }
    }
    (void)df_mode;
    (void)df_opt;
    (void)has_df_opt;
    aim_ctx *ctx = cli_ctx_create_with_bag(cpus, explicit_threads, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) return 1;
    if (!spacing_explicit) (void)aim_ctx_get_param_f64(ctx, "grid.spacing", &spacing);
    int32_t rc = aim_h5_generate_grid(ctx, argv[2], gname, field, spacing, cube);
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: aim_h5_generate_grid rc=%d%s%s\n", (int)rc, aim_last_error_detail()[0] ? ": " : "", aim_last_error_detail());
        return 1;
    }
    printf("GRID %s name=%s field=%s spacing=%.4f cube=%s\n",
           argv[2], gname, field, spacing, cube ? cube : "none");
    return 0;
}

static int cmd_transition(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s transition <wfn0.{wfx,xyz}> [<wfn1.{wfx,xyz}>] [--de AU]\n", AIM_CLI_NAME);
        return 2;
    }
    const char *p0 = argv[2];
    const char *p1 = NULL;
    double de = 0.0;
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--de") == 0 && i + 1 < argc) {
            if (!cli_parse_real(argv[++i], &de)) { cli_param_bag_free(&bag); return 2; }
        } else {
            int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_OBS | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET, argc, argv, &i);
            if (prc < 0) { cli_param_bag_free(&bag); return 2; }
            if (prc > 0) continue;
            if (!p1 && argv[i][0] != '-') p1 = argv[i];
            else { cli_param_bag_free(&bag); return 2; }
        }
    }
    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    aim_wfn *w0 = cli_load_any_wfn(ctx, p0);
    aim_wfn *w1 = p1 ? cli_load_any_wfn(ctx, p1) : NULL;
    if (!ctx || !w0 || (p1 && !w1)) {
        if (w1) aim_wfn_destroy(w1);
        if (w0) aim_wfn_destroy(w0);
        if (ctx) aim_ctx_destroy(ctx);
        return 1;
    }
    int32_t nat = aim_wfn_natoms(w0);
    aim_state_interaction_atom *ats = (aim_state_interaction_atom *)calloc((size_t)(nat > 0 ? nat : 1), sizeof(*ats));
    aim_state_interaction_report rep = {0};
    int32_t rc = ats ? aim_eval_state_interaction(ctx, w0, w1, NULL, de, ats, &rep) : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        printf("TRANSITION <Psi0|Op|Psi1> dE=%.6f Ha ov=%.2e sum_q=%.2e f=%.6f R=%.6e closure_mu=%.2e closure_mag=%.2e\n",
               rep.delta_E_au, rep.overlap_01, rep.sum_q_trans, rep.oscillator_strength_len,
               rep.rotatory_strength_cgs_au, rep.closure_error_mu, rep.closure_error_mag);
        for (int32_t a = 0; a < nat; ++a) {
            printf("  atom %d: q=%.5f mu_loc=(%.4f,%.4f,%.4f) mu_ct=(%.4f,%.4f,%.4f)\n",
                   (int)(a + 1), ats[a].q_trans,
                   ats[a].dipole_local[0], ats[a].dipole_local[1], ats[a].dipole_local[2],
                   ats[a].dipole_flux_ct[0], ats[a].dipole_flux_ct[1], ats[a].dipole_flux_ct[2]);
        }
    }
    free(ats);
    if (w1) aim_wfn_destroy(w1);
    aim_wfn_destroy(w0);
    aim_ctx_destroy(ctx);
    return (rc == AIM_OK) ? 0 : 1;
}

static const char *cli_codata_name(int preset)
{
    return preset == AIM_ION_CONSTANTS_CODATA2014 ? "2014" : (preset == AIM_ION_CONSTANTS_CODATA2022 ? "2022" : "2018");
}

/* The text of a value lives in a ring of buffers so that one printf can take every value of a line; the command line
 * is single threaded. */
static char *cli_text_slot(size_t *cap)
{
    static char ring[16][48];
    static unsigned next;
    *cap = sizeof(ring[0]);
    return ring[next++ % 16u];
}

/* An observable that a rung of a series does not compute is printed as n/a, never as nan. */
static const char *cli_val(const char *fmt, double v)
{
    size_t cap;
    char *out = cli_text_slot(&cap);
    if (isnan(v)) (void)snprintf(out, cap, "n/a");
    else (void)snprintf(out, cap, fmt, v);
    return out;
}

/* value(u) in the notation of the CODATA listings: u, the standard uncertainty, to one significant digit rounded up,
 * and the value to the decimal place of that digit, so that no digit is printed that the uncertainty does not
 * support: +0.12(2) is 0.12 with a standard uncertainty of 0.02. No uncertainty (u <= 0) prints the value as it is. */
static const char *cli_val_unc(double v, double u)
{
    size_t cap;
    char *out = cli_text_slot(&cap);
    if (isnan(v)) {
        (void)snprintf(out, cap, "n/a");
    } else if (!(u > 0.0) || !isfinite(u)) {
        (void)snprintf(out, cap, "%+.4g", v);
    } else {
        int e = (int)floor(log10(u));
        double unit = pow(10.0, (double)e);
        double lead = ceil(u / unit - 1.0e-9);
        if (lead > 9.5) { lead = 1.0; unit *= 10.0; ++e; }
        int decimals = e < 0 ? (-e > 12 ? 12 : -e) : 0;
        if (e > 0) v = round(v / unit) * unit; /* an uncertainty of tens or more leaves the units of the value open */
        (void)snprintf(out, cap, "%+.*f(%.0f)", decimals, v, e < 0 ? lead : lead * unit);
    }
    return out;
}

/* A reference that does not exist for a constants set is not printed as nan */
static void cli_ref_text(double v, const char *fmt, char *out, size_t cap)
{
    if (isnan(v)) (void)snprintf(out, cap, "none published for this set");
    else (void)snprintf(out, cap, fmt, v);
}

/* The benchmark runs with the constants of its published references (CODATA 2018 by default); aim's own set is CODATA
 * AIM_CODATA_EDITION. Its effect on the fundamental frequency is a second evaluation, printed on a line of its own.
 *
 * The shift is the difference of two evaluations, and a frequency is reproducible only to the rounding of the
 * arithmetic: the energies near 0.6 Ha that the threaded BLAS and LAPACK return change in their last digits with the
 * number of BLAS threads (by up to 4e-15 Ha), and nu01 = (E1 - E0) E_h/h with them by about 10 Hz of 6.6e13 Hz. An
 * evaluation is bit-identical at fixed BLAS thread settings, so repeating it estimates nothing. The standard
 * uncertainty of the shift is its standard deviation over BLAS thread settings, 0.013 kHz pooled over H2+ (6
 * settings) and HD+ (3), rounded up to one digit (CONVENTIONS.md Section 3.1, exception 1). The convergence estimate
 * of the runs, coarse against fine grid, is not a separate term: their shifts differ by 0.0205 kHz (H2+), as rounding
 * alone would give. Only the nonrelativistic frequency carries the noise of the shift: the O(alpha^2) term of it does
 * not change with the BLAS thread count and the O(alpha^3) term by 0.0004 kHz (standard deviation). */
#define CLI_ION_SHIFT_UNC_KHZ 0.02

typedef struct cli_codata_shift {
    int32_t status;
    double  total_khz, nr_khz, alpha2_khz;
    double  unc_khz; /* standard uncertainty of total_khz and nr_khz */
} cli_codata_shift;

static void cli_codata_shift_eval(aim_ctx *ctx, int32_t is_hd, int preset, const aim_ion_precision_report *base,
                                  cli_codata_shift *out)
{
    memset(out, 0, sizeof(*out));
    out->status = AIM_ERR_UNSUPPORTED; /* the set in use is aim's own: no shift to report */
    if (preset == AIM_ION_CONSTANTS_CODATA2022) return;
    aim_ion_precision_config cfg;
    aim_ion_precision_report own;
    aim_ion_precision_config_default(&cfg, is_hd);
    cfg.constants_preset = AIM_ION_CONSTANTS_CODATA2022;
    out->status = aim_eval_ion_precision_benchmark(ctx, &cfg, &own);
    if (out->status != AIM_OK) return;
    out->total_khz = (own.nu01_total_mhz - base->nu01_total_mhz) * 1.0e3;
    out->nr_khz = (own.nu01_nr_mhz - base->nu01_nr_mhz) * 1.0e3;
    out->alpha2_khz = (own.nu01_alpha2_total_mhz - base->nu01_alpha2_total_mhz) * 1.0e3;
    out->unc_khz = CLI_ION_SHIFT_UNC_KHZ;
}

static void cli_codata_shift_print(int preset, const cli_codata_shift *s)
{
    if (s->status == AIM_ERR_UNSUPPORTED) return;
    if (s->status != AIM_OK) {
        printf("  Constants shift, CODATA %d minus CODATA %s: unavailable (benchmark status %d)\n",
               (int)AIM_CODATA_EDITION, cli_codata_name(preset), (int)s->status);
        return;
    }
    printf("  Constants shift, CODATA %d minus CODATA %s: nu01_total %s kHz (nu01_nr %s kHz, O(alpha^2) %+.3f kHz)\n"
           "    (n) is the standard uncertainty of the difference of two evaluations: the rounding of the arithmetic,\n"
           "    which changes with the BLAS thread count (set in the environment of the BLAS library;\n"
           "    --threads does not change it)\n",
           (int)AIM_CODATA_EDITION, cli_codata_name(preset), cli_val_unc(s->total_khz, s->unc_khz),
           cli_val_unc(s->nr_khz, s->unc_khz), s->alpha2_khz);
}

static int cli_fci_atom(int argc, char **argv, cli_param_bag *bag)
{
    aim_atomic_ci_config cfg = {0};
    int32_t norb[AIM_ATOMIC_CI_MAX_SPATIAL], lo[AIM_ATOMIC_CI_MAX_SPATIAL], hi[AIM_ATOMIC_CI_MAX_SPATIAL];
    int32_t spectrum_state_id = -1;
    double response_frequency = 0.0;
    int have_response_frequency = 0;
    const char *gas = NULL;
    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--Z") == 0 && i+1 < argc && !cfg.atomic_number) {
            if (!cli_parse_int_range(argv[++i], 1, INT32_MAX, &cfg.atomic_number)) goto usage;
        } else if (strcmp(argv[i], "--electrons") == 0 && i+1 < argc && !cfg.n_electrons) {
            if (!cli_parse_int_range(argv[++i], 1, 2*AIM_ATOMIC_CI_MAX_SPATIAL, &cfg.n_electrons)) goto usage;
        } else if (strcmp(argv[i], "--isotope") == 0 && i+1 < argc && !cfg.mass_number) {
            if (!cli_parse_int_range(argv[++i], 1, INT32_MAX, &cfg.mass_number)) goto usage;
        } else if (strcmp(argv[i], "--nuclear-mass-me") == 0 && i+1 < argc && cfg.nuclear_mass_me == 0.0) {
            if (!cli_parse_positive_real(argv[++i], &cfg.nuclear_mass_me)) goto usage;
        } else if (strcmp(argv[i], "--basis") == 0 && i+1 < argc && !cfg.basis_name) {
            cfg.basis_name = argv[++i];
        } else if (strcmp(argv[i], "--gas") == 0 && i+1 < argc && !gas) {
            gas = argv[++i];
            if (!cli_parse_gas_groups(gas, AIM_ATOMIC_CI_MAX_SPATIAL, AIM_ATOMIC_CI_MAX_SPATIAL,
                                      &cfg.n_gas, norb, lo, hi) || gas[strlen(gas)-1] == ',') goto usage;
            cfg.gas_norb = norb;
            cfg.cum_min = lo;
            cfg.cum_max = hi;
        } else if (strcmp(argv[i], "--spectrum-state") == 0 && i+1 < argc && spectrum_state_id < 0) {
            if (!cli_parse_int_range(argv[++i], 0, INT32_MAX, &spectrum_state_id)) goto usage;
        } else if (strcmp(argv[i], "--response-frequency") == 0 && i+1 < argc && !have_response_frequency) {
            if (!cli_parse_real(argv[++i], &response_frequency) || response_frequency < 0.0) goto usage;
            have_response_frequency = 1;
        } else {
            if (cli_param_bag_try_parse(bag, CLI_DOM_EXEC, argc, argv, &i) <= 0) goto usage;
            if (!bag->n || strncmp(bag->items[bag->n-1].key, "exec.", 5) != 0) goto usage;
        }
    }
    if (!cfg.atomic_number || !cfg.n_electrons || !cfg.basis_name || !*cfg.basis_name ||
        (have_response_frequency && spectrum_state_id < 0)) goto usage;
    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, bag);
    if (!ctx) return 1;
    aim_atomic_ci_result r = {0};
    const int32_t rc = aim_run_atomic_ci(ctx, &cfg, &r);
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: atomic LS CI failed (rc=%d). Require an embedded basis, whole-shell GAS "
                        "groups, at most %d spatial orbitals and %d retained determinants.\n",
                (int)rc, AIM_ATOMIC_CI_MAX_SPATIAL, AIM_ATOMIC_CI_MAX_DETERMINANTS);
        return 1;
    }
    printf("Atomic LS %s Z=%d N=%d basis=%s Hamiltonian=%s isotope_A=%d nuclear_mass_me=%.12g\n"
           "  mass_source=\"%s\" mass_uncertainty_me=%.6g mass_systematic_rms_me=%.6g flags=0x%08" PRIx32 "\n"
           "  atomic_mass_u=%.12g atomic_mass_uncertainty_u=%.6g electron_binding_Ha=%.12g "
           "electron_binding_model_rms_Ha=%.6g spin_model=spin_free\n",
           r.gas_restricted ? "GAS-CI" : "FCI", (int)r.atomic_number, (int)r.n_electrons,
           cfg.basis_name, r.hamiltonian, (int)r.mass_number, r.nuclear_mass_me,
           r.nuclear_mass_source, r.nuclear_mass_uncertainty_me, r.nuclear_mass_systematic_rms_me,
           r.nuclear_mass_flags, r.atomic_mass_u, r.atomic_mass_uncertainty_u,
           r.electron_binding_ha, r.electron_binding_model_rms_ha);
    printf("Fixed orthonormal orbitals, gas=%s spatial=%d parent=%" PRIu64
           " retained=%d states=%d multiplets=%d complete_roots=%d\n",
           gas ? gas : "none", (int)(r.n_spin_orbitals/2), r.full_dimension, (int)r.n_det,
           (int)r.n_states, (int)r.n_multiplets, (int)r.complete_roots);
    printf("Defects overlap=%.3e scalar_Ha=%.3e reconstruction_Ha=%.3e identity=%.3e\n",
           r.overlap_defect, r.scalar_defect, r.reconstruction_defect, r.identity_defect);
    for (int i = 0; i < r.n_states; ++i) {
        const aim_atomic_spectrum_state *s = r.state + i;
        const int mult = s->two_s + 1;
        printf("state=%" PRId64 " multiplet=%" PRId64 " member=%d L=%d 2S=%d parity=%+d "
               "M_L=%d 2M_S=%d E_Ha=%.16g E_recoil_kinetic=%.12g E_mass_polarization=%.12g\n",
               s->state_id, s->multiplet_id, (int)s->member_index,
               (int)s->l, (int)s->two_s, (int)s->parity, (int)(s->member_index/mult - s->l),
               (int)(2*(s->member_index % mult) - s->two_s), s->energy_hartree,
               s->recoil_kinetic_hartree, s->recoil_mass_polarization_hartree);
    }
    if (spectrum_state_id >= 0) {
        int64_t selected_multiplet_id = -1;
        for (int i = 0; i < r.n_states; ++i) {
            if (r.state[i].state_id == (int64_t)spectrum_state_id) {
                selected_multiplet_id = r.state[i].multiplet_id;
                break;
            }
        }
        if (selected_multiplet_id < 0) {
            fprintf(stderr, "ERROR: atomic spectrum state ID %d is absent from this solver result\n",
                    (int)spectrum_state_id);
            aim_atomic_ci_result_free(&r);
            return 2;
        }
        aim_atomic_spectrum *spectrum = NULL;
        int32_t spectrum_rc = aim_atomic_spectrum_build_ci(&r, 1e-10, 1e-10, &spectrum);
        if (spectrum_rc != AIM_OK) {
            fprintf(stderr, "ERROR: atomic spectrum construction failed (rc=%d)\n", (int)spectrum_rc);
            aim_atomic_ci_result_free(&r);
            return 1;
        }
        aim_atomic_spectrum_report spectrum_report;
        spectrum_rc = aim_atomic_spectrum_get_report(spectrum, &spectrum_report);
        if (spectrum_rc != AIM_OK) {
            fprintf(stderr, "ERROR: atomic spectrum report failed (rc=%d)\n", (int)spectrum_rc);
            aim_atomic_spectrum_destroy(spectrum);
            aim_atomic_ci_result_free(&r);
            return 1;
        }
        printf("spectrum selected_state_id=%d initial_multiplet_id=%" PRId64
               " solver=%s method=%s Hamiltonian=%s basis=%s state_space_kind=%d"
               " complete_within_declared_space=%d rdm_basis_scope=%s solver_space_dimension=%" PRIu64
               " states=%zu transitions=%zu operators=%zu\n",
               (int)spectrum_state_id, selected_multiplet_id, spectrum_report.solver_id,
               spectrum_report.method_id, spectrum_report.hamiltonian_id, spectrum_report.basis_id,
               (int)spectrum_report.state_space_kind, (int)spectrum_report.state_space_complete,
               spectrum_report.rdm_basis_scope, spectrum_report.solver_state_space_dimension,
               spectrum_report.n_states, spectrum_report.n_transitions, spectrum_report.n_operators);
        for (size_t operator_index = 0u; operator_index < spectrum_report.n_operators; ++operator_index) {
            aim_atomic_operator_info operator_info;
            spectrum_rc = aim_atomic_spectrum_operator_info(spectrum, operator_index, &operator_info);
            if (spectrum_rc != AIM_OK) break;
            printf("spectrum_operator index=%zu id=%s units=%s rank=%d parity=%+d basis=%s\n",
                   operator_index, operator_info.operator_id, operator_info.units, (int)operator_info.rank,
                   (int)operator_info.parity, operator_info.basis_id);
            size_t selected_transition_count = 0u;
            for (size_t transition_index = 0u; transition_index < spectrum_report.n_transitions;
                 ++transition_index) {
                aim_atomic_transition_info transition;
                spectrum_rc = aim_atomic_spectrum_transition_info(spectrum, transition_index, &transition);
                if (spectrum_rc != AIM_OK) break;
                if (transition.operator_index != operator_index ||
                    transition.initial_state_id != (int64_t)spectrum_state_id) continue;
                printf("transition operator=%s initial_state_id=%" PRId64 " final_state_id=%" PRId64
                       " initial_multiplet_id=%" PRId64 " final_multiplet_id=%" PRId64
                       " delta_energy_hartree=%+.16e line_strength=%.16e",
                       operator_info.operator_id, transition.initial_state_id, transition.final_state_id,
                       transition.initial_multiplet_id, transition.final_multiplet_id,
                       transition.delta_energy_hartree, transition.line_strength);
                for (int q = -transition.rank; q <= transition.rank; ++q) {
                    size_t component = (size_t)(q + transition.rank);
                    printf(" M_q%d=(%+.12e,%+.12e)", q,
                           transition.matrix_element_real[component], transition.matrix_element_imag[component]);
                }
                if (transition.has_oscillator_strength)
                    printf(" oscillator_strength=%.16e", transition.oscillator_strength);
                else
                    printf(" oscillator_strength=unavailable");
                putchar('\n');
                ++selected_transition_count;
            }
            if (spectrum_rc != AIM_OK) break;
            if (selected_transition_count == 0u)
                printf("transition operator=%s initial_state_id=%d status=no_allowed_lines\n",
                       operator_info.operator_id, (int)spectrum_state_id);
            if (have_response_frequency) {
                aim_atomic_response_report response;
                int32_t response_rc = aim_atomic_spectrum_response(spectrum, selected_multiplet_id,
                                                                   operator_index, response_frequency,
                                                                   1e-10, &response);
                if (response_rc != AIM_OK) {
                    printf("response selected_state_id=%d initial_multiplet_id=%" PRId64
                           " ensemble=multiplet_average operator=%s frequency_hartree=%.16g"
                           " status=%s rc=%d\n",
                           (int)spectrum_state_id, selected_multiplet_id, operator_info.operator_id,
                           response_frequency, response_rc == AIM_ERR_UNSUPPORTED ? "refused" : "error",
                           (int)response_rc);
                    if (response_rc != AIM_ERR_UNSUPPORTED) {
                        spectrum_rc = response_rc;
                        break;
                    }
                    continue;
                }
                printf("response selected_state_id=%d initial_multiplet_id=%" PRId64
                       " ensemble=multiplet_average operator=%s frequency_hartree=%.16g"
                       " status=available response_isotropic=(%+.12e,%+.12e)"
                       " paramagnetic_isotropic=(%+.12e,%+.12e) units=%s"
                       " complete_within_declared_space=%d n_terms=%zu nuclear_mass_scope=%s\n",
                       (int)spectrum_state_id, selected_multiplet_id, operator_info.operator_id,
                       response_frequency, response.response, response.response_imag,
                       response.paramagnetic_response, response.paramagnetic_response_imag, response.response_units,
                       (int)response.complete_within_declared_space, response.n_terms, response.nuclear_mass_scope);
                printf("response_tensor_real=[");
                for (size_t component = 0u; component < 9u; ++component)
                    printf("%s%+.12e", component == 0u ? "" : ",", response.response_tensor_real[component]);
                printf("] response_tensor_imag=[");
                for (size_t component = 0u; component < 9u; ++component)
                    printf("%s%+.12e", component == 0u ? "" : ",", response.response_tensor_imag[component]);
                printf("] has_diamagnetic_term=%d diamagnetic_isotropic=%+.12e",
                       (int)response.has_diamagnetic_term, response.diamagnetic_response);
                if (response.has_electron_g_factor)
                    printf(" finite_mass_M1_corrections_available=%d",
                           (int)response.finite_mass_magnetic_corrections_available);
                putchar('\n');
            }
        }
        aim_atomic_spectrum_destroy(spectrum);
        if (spectrum_rc != AIM_OK) {
            fprintf(stderr, "ERROR: atomic spectrum record lookup failed (rc=%d)\n", (int)spectrum_rc);
            aim_atomic_ci_result_free(&r);
            return 1;
        }
    }
    aim_atomic_ci_result_free(&r);
    return 0;
usage:
    fprintf(stderr, "Usage: %s fci atom --Z Z --electrons N --basis NAME [--isotope A] [--nuclear-mass-me M] [--gas norb:min:max,...]\n"
                    "       [--spectrum-state STATE_ID [--response-frequency AU]]\n",
            AIM_CLI_NAME);
    return 2;
}

static int cli_fci_eto_jets(aim_ctx *ctx, const char *isotope, const double mass[2], double c_au)
{
    int64_t finite = 1, m_max = 0;
    if (aim_ctx_param_is_set(ctx, aim_param_find("fci.finite_nucleus")) &&
        aim_ctx_get_param_i64(ctx, "fci.finite_nucleus", &finite) != AIM_OK) return 2;
    if (aim_ctx_param_is_set(ctx, aim_param_find("eto.m_max")) &&
        (aim_ctx_get_param_i64(ctx, "eto.m_max", &m_max) != AIM_OK || m_max != 0)) {
        fprintf(stderr, "ERROR: --eto-jets requires the axial m=0 basis\n");
        return 2;
    }
    aim_eto_vib_jets jets;
    int32_t rc = aim_eval_eto_vibrational_isotope_jets(
        ctx, mass[0], mass[1], c_au, finite ? 1 : 0, NULL, &jets);
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: analytic clamped ETO derivatives unavailable for %s (status=%d)\n",
                isotope, (int)rc);
        return rc == AIM_ERR_UNSUPPORTED ? 2 : 1;
    }
    printf("ETO_ANALYTIC_JETS isotope=%s model=clamped_one_electron axial_m=0"
           " n_xi=%d n_eta=%d nuclear_attraction=%s kinetics=%s requested_c_au=%.16g"
           " R_eq_bohr=%.16g alpha_par_au=%.16g alpha_par_stark_au=%.16g"
           " d2E_dR2_ha_bohr2=%.16g d3E_dR3_ha_bohr3=%.16g d2alpha_par_dR2_au_bohr2=%.16g"
           " transverse_RR=unavailable shielding_RR=unavailable vibration_average=not_evaluated\n",
           isotope, (int)jets.n_xi, (int)jets.n_eta, finite ? "gaussian" : "point",
           c_au >= 1e7 ? "nonrelativistic" : "dirac", c_au,
           jets.R_eq_bohr, jets.alpha_par_bo, jets.alpha_par_stark_au, jets.d2E_dR2_ha_bohr2,
           jets.d3E_dR3_ha_bohr3, jets.d2alpha_par_dR2_au_bohr2);
    return 0;
}

static int cmd_fci_with_bag(int argc, char **argv, cli_param_bag *bag)
{
    if (argc < 3) {
        fprintf(stderr, "ERROR: usage: %s fci <mol.xyz|h|h2+|d2+|hd+|h2> [options]\n", AIM_CLI_NAME);
        return 2;
    }
    if (strcmp(argv[2], "atom") == 0) return cli_fci_atom(argc, argv, bag);
    const char *spec = argv[2];
    const char *basis = NULL;
    const char *neo_basis = "prot-sp-iso";
    const char *out_path = NULL;
    int use_eto = 0, use_neo = 0, use_rel = 0, do_series = 0, do_precision = 0, clamped = 1, clamped_set = 0;
    int do_eto_jets = 0, codata_set = 0, neo_solver = 0;
    int codata_preset = AIM_ION_CONSTANTS_CODATA2018; /* the set of the published references (Korobov et al.) */
    double c_au = AIM_C_AU;
    double ef[3] = {0.0, 0.0, 0.0}, bf[3] = {0.0, 0.0, 0.0};
    double R = 2.0;
    int r_set = 0, c_set = 0;
    const uint32_t fci_doms = CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_CP | CLI_DOM_BASIN |
                              CLI_DOM_FCI | CLI_DOM_ETO | CLI_DOM_ION | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET;

    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--basis") == 0 && i + 1 < argc) basis = argv[++i];
        else if (strcmp(argv[i], "--neo-basis") == 0 && i + 1 < argc) { neo_basis = argv[++i]; use_neo = 1; }
        else if (strcmp(argv[i], "--eto") == 0) use_eto = 1;
        else if (strcmp(argv[i], "--eto-jets") == 0) do_eto_jets = 1;
        else if (strcmp(argv[i], "--neo") == 0) use_neo = 1;
        else if (strcmp(argv[i], "--rel") == 0) use_rel = 1;
        else if (strcmp(argv[i], "--breit") == 0) use_rel = AIM_FCI_REL_DIRAC_COULOMB_BREIT;
        else if (strcmp(argv[i], "--neo-matrix-free") == 0) neo_solver = 1;
        else if (strcmp(argv[i], "--series") == 0) do_series = 1;
        else if (strcmp(argv[i], "--precision") == 0) do_precision = 1;
        else if (strcmp(argv[i], "--codata") == 0 && i + 1 < argc) {
            const char *yr = argv[++i];
            codata_set = 1;
            if (strcmp(yr, "2022") == 0) codata_preset = AIM_ION_CONSTANTS_CODATA2022;
            else if (strcmp(yr, "2018") == 0) codata_preset = AIM_ION_CONSTANTS_CODATA2018;
            else if (strcmp(yr, "2014") == 0) codata_preset = AIM_ION_CONSTANTS_CODATA2014;
            else {
                fprintf(stderr, "ERROR: --codata expects 2022, 2018 or 2014\n");
                return 2;
            }
        }
        else if (strcmp(argv[i], "--clamped") == 0) { clamped = 1; clamped_set = 1; }
        else if (strcmp(argv[i], "--cm") == 0) { clamped = 0; clamped_set = 1; }
        else if (strcmp(argv[i], "--c") == 0 && i + 1 < argc) {
            const char *cv = argv[++i];
            if (!cli_parse_real(cv, &c_au) || c_au <= 0.0 ||
                !cli_param_bag_push(bag, "fci.c_au", cv)) return 2;
            c_set = 1;
        }
        else if (strcmp(argv[i], "--R") == 0 && i + 1 < argc) {
            if (!cli_parse_real(argv[++i], &R) || R <= 0.0) return 2;
            r_set = 1;
        }
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_path = argv[++i];
        else if (strcmp(argv[i], "--field") == 0 && i + 1 < argc) {
            if (!cli_parse_vector(argv[++i], ef)) return 2;
        } else if (strcmp(argv[i], "--bfield") == 0 && i + 1 < argc) {
            if (!cli_parse_vector(argv[++i], bf)) return 2;
        } else {
            int prc = cli_param_bag_try_parse(bag, fci_doms, argc, argv, &i);
            if (prc < 0) return 2;
            if (prc > 0) continue;
            fprintf(stderr, "ERROR: unknown or incomplete fci option %s\n", argv[i]);
            return 2;
        }
    }

    if (do_eto_jets && (basis || use_neo || out_path || do_series || do_precision || codata_set ||
                        r_set || !clamped || ef[0] || ef[1] || ef[2] || bf[0] || bf[1] || bf[2])) {
        fprintf(stderr, "ERROR: --eto-jets solves a clamped zero-field equilibrium in the ETO basis\n");
        return 2;
    }
    if (!basis) basis = do_series ? "cc-pvdz" : "epr-iii";
    if (do_series && (out_path || c_set || use_rel || use_eto || clamped_set ||
                      ef[0] || ef[1] || ef[2] || bf[0] || bf[1] || bf[2])) {
        fprintf(stderr, "ERROR: --series runs all four rungs at prescribed fields and c\n");
        return 2;
    }
    if (do_series && (strcmp(spec, "h2+") == 0 || strcmp(spec, "H2+") == 0 ||
                      strcmp(spec, "hd+") == 0 || strcmp(spec, "HD+") == 0)) {
        int is_hd = (strcmp(spec, "hd+") == 0 || strcmp(spec, "HD+") == 0) ? 1 : 0;
        aim_ctx *sctx = cli_ctx_create_with_bag(0, 0, bag);
        if (!sctx) return 1;
        aim_h2p_series_report rep;
        int32_t rc_s = aim_eval_h2p_hd_series(sctx, is_hd, R, basis, neo_basis, &rep);
        if (rc_s == AIM_OK) {
            printf("H2+/HD+ 4-Rung Series (%s) | Classical Comparator Line R_cl=%.4f (z_A=%.4f, z_B=%.4f) | E0 (spectroscopic threshold)=%.8f Ha <R> (variational reference)=%.5f bohr nu01 (measured)=%.4f cm^-1\n",
                   is_hd ? "HD+" : "H2+", rep.classical_R_bohr,
                   rep.classical_nuclei_z_bohr[0], rep.classical_nuclei_z_bohr[1],
                   rep.E_exp_ha, rep.R_exp_bohr, rep.nu01_exp_cm1);
            printf("  Unavailable observables are printed as n/a, unavailable CP counts and ranks as -1.\n");
            printf("  Lab-Pinned GTO NEO-FCI (%s / %s): NR E0=%.8f Ha | positive-energy Dirac-Coulomb-Gaunt E0=%.8f Ha\n",
                   basis, neo_basis, rep.gto_neo_fci_nr_E0_ha, rep.gto_neo_fci_4c_E0_ha);
            printf("  Independent spin-averaged three-body Pauli benchmark, order alpha^2\n"
                   "    Lowest J=0 energy %.10f Ha | %d nuclear sine modes | %d xi x %d eta electronic functions\n"
                   "    Isotropic shielding from the direct spin-field term and J=1 current response\n"
                   "    H(A) %.6f ppm | %s(B) %.6f ppm | electron 1-|g_bound|/2 %.6f ppm\n",
                   rep.sigma_pauli_ground_energy_ha, rep.sigma_pauli_modes_radial,
                   rep.sigma_pauli_nxi, rep.sigma_pauli_neta, rep.sigma_pauli_ppm[0],
                   is_hd ? "D" : "H", rep.sigma_pauli_ppm[1], rep.sigma_pauli_electron_ppm);
            for (int r = 0; r < 4; ++r) {
                const aim_h2p_series_rung *rg = &rep.rungs[r];
                printf("  [%d] %-34s | Joint=%d | E0=%.8f Ha (|dE_exp|=%.2e Ha, %.3f cm^-1) | <R>=%.5f <1/R>=%.5f\n"
                       "      Expectation: %s\n"
                       "      JointCP(R*=%s, ze*=%s, rank=%d, sig=%d) joint(NA=%s NB=%s dN=%s) | CompLine(NA=%s NB=%s zBCP=%s)\n"
                       "      SpaceCP={%d,%d,%d,%d} | Spacetime(statRank=%d, evtRank=%d, evtSig=%d) | Stark c2_ex=%s c2_mod=%s shiftErr=%s | NMR(%s, %s) ppm\n",
                       r, rg->label, rg->is_joint_manifold, rg->E0_ha, rg->abs_err_vs_exp_ha, rg->abs_err_vs_exp_cm1,
                       rg->exp_R_bohr, rg->exp_inv_R_au, rg->expectation_definition,
                       cli_val("%.5f", rg->joint_R_star_bohr), cli_val("%.5f", rg->joint_ze_rel_star_bohr),
                       rg->joint_hess_rank, rg->joint_hess_sig,
                       cli_val("%.6f", rg->joint_N_A), cli_val("%.6f", rg->joint_N_B), cli_val("%.3e", rg->joint_delta_N_BA),
                       cli_val("%.6f", rg->comp_line_N_A), cli_val("%.6f", rg->comp_line_N_B),
                       cli_val("%.5f", rg->comp_line_z_bcp_bohr),
                       rg->space_cp_nbrc[0], rg->space_cp_nbrc[1], rg->space_cp_nbrc[2], rg->space_cp_nbrc[3],
                       rg->spacetime_stationary_rank4, rg->spacetime_event_rank4, rg->spacetime_event_sig4,
                       cli_val("%.4f", rg->stark_c2_exact_par), cli_val("%.4f", rg->stark_c2_model_par),
                       cli_val("%.2e", rg->origin_shift_10bohr_err),
                       cli_val("%.3f", rg->nmr_sigma_A_ppm), cli_val("%.3f", rg->nmr_sigma_B_ppm));
                printf("      nu01=%s cm^-1 | coherent event time=%s au, midpoint z=%s bohr, gap=%s Ha\n"
                       "      Shielding contributions (ppm): diamagnetic=(%s, %s), clamped electronic=(%s, %s)\n",
                       cli_val("%.4f", rg->nu01_cm1), cli_val("%.8g", rg->spacetime_event_txyz[0]),
                       cli_val("%.8g", rg->spacetime_event_txyz[3]), cli_val("%.8g", rg->spacetime_gap_ha),
                       cli_val("%.6f", rg->nmr_sigma_dia_A_ppm), cli_val("%.6f", rg->nmr_sigma_dia_B_ppm),
                       cli_val("%.6f", rg->nmr_sigma_clamped_A_ppm), cli_val("%.6f", rg->nmr_sigma_clamped_B_ppm));
            }
            {
                aim_ion_precision_config pcfg;
                aim_ion_precision_report prep;
                aim_ion_precision_config_default(&pcfg, is_hd);
                pcfg.constants_preset = codata_preset;
                if (aim_eval_ion_precision_benchmark(sctx, &pcfg, &prep) == AIM_OK) {
                    const aim_ion_level_report *l0 = &prep.levels[0], *l1 = &prep.levels[1];
                    char korobov_text[64];
                    cli_ref_text(prep.nu01_diff_korobov_mhz, "%+.4f MHz", korobov_text, sizeof(korobov_text));
                    printf("  Three-body QED precision benchmark (Rows 1-3, CODATA %s)\n"
                           "    Row 1 NR (v=0,1): E0=%.12f Ha, E1=%.12f Ha | nu01_nr=%.4f MHz (%.6f cm^-1)\n"
                           "      Closures v=0: N=(%.6f, %.6f) sum=%.12f | L_tot(IAS)=%.3e Ha | 2T+V=%.3e Ha | <R>=%.6f <1/R>=%.6f (gap=%.6f)\n"
                           "    Row 2 O(alpha^2): delta(A,B)=(%.8f, %.8f) | <p_e^4>=%.6f | -E_a2=%+.7f cm^-1 | nu01_a2=%.4f MHz (FNS=%.4f MHz)\n"
                           "    Row 3 O(alpha^3+): dynamic 3-body beta(0,1)=(%.7f, %.7f) vs fixed-nuc %.7f | chi_pair sum-tot=%.2e\n"
                           "      Araki-Sucher Q(IBP)=(%.6f, %.6f) | ball_diff=%.2e | nu01_tot[CODATA %s]=%.4f MHz (diff Korobov: %s, exp=%+.4f MHz)\n",
                           cli_codata_name(codata_preset),
                           l0->energy_nr_au, l1->energy_nr_au, prep.nu01_nr_mhz,
                           (l1->energy_nr_au - l0->energy_nr_au) * prep.ha_to_cm1,
                           l0->electron_norm_omega[0], l0->electron_norm_omega[1], l0->electron_norm_sum,
                           l0->dilation_flux_l_surface, l0->virial_2t_plus_v_au,
                           l0->r_joint_au, l0->inv_r_joint_au, l0->jensen_gap_au,
                           l0->delta_ea.total, l0->delta_eb.total, l0->pe4.total,
                           l0->e_alpha2_neg_cm1, prep.nu01_alpha2_total_mhz, prep.nu01_alpha2_fns_mhz,
                           l0->bethe_lnk0_3body, l1->bethe_lnk0_3body, l0->bethe_lnk0_fixed_control,
                           l0->bethe_chi_pair_residual,
                           l0->araki_q_ea_ibp, l0->araki_q_eb_ibp, l0->araki_ball_regulator_diff,
                           cli_codata_name(codata_preset), prep.nu01_total_mhz, korobov_text, prep.nu01_diff_exp_mhz);
                    cli_codata_shift shift;
                    cli_codata_shift_eval(sctx, is_hd, codata_preset, &prep, &shift);
                    cli_codata_shift_print(codata_preset, &shift);
                }
            }
        }
        if (rc_s != AIM_OK) fprintf(stderr, "ERROR: %s series failed (rc=%d)\n", spec, (int)rc_s);
        aim_ctx_destroy(sctx);
        return (rc_s == AIM_OK) ? 0 : 1;
    }

    if (do_series) {
        fprintf(stderr, "ERROR: --series supports h2+ and hd+\n");
        return 2;
    }
    if (do_precision) {
        if (strcmp(spec, "h2+") != 0 && strcmp(spec, "H2+") != 0 &&
            strcmp(spec, "hd+") != 0 && strcmp(spec, "HD+") != 0) {
            fprintf(stderr, "ERROR: --precision supports h2+ and hd+\n");
            return 2;
        }
        int32_t is_hd = (strcmp(spec, "hd+") == 0 || strcmp(spec, "HD+") == 0) ? 1 : 0;
        aim_ctx *pctx = cli_ctx_create_with_bag(0, 0, bag);
        if (!pctx) return 1;
        aim_ion_precision_config pcfg;
        aim_ion_precision_report prep;
        aim_ion_precision_config_default(&pcfg, is_hd);
        pcfg.constants_preset = codata_preset;
        int32_t rc_p = aim_eval_ion_precision_benchmark(pctx, &pcfg, &prep);
        cli_codata_shift shift;
        if (rc_p == AIM_OK) cli_codata_shift_eval(pctx, is_hd, codata_preset, &prep, &shift);
        aim_ctx_destroy(pctx);
        if (rc_p != AIM_OK) {
            fprintf(stderr, "ERROR: %s precision benchmark failed (rc=%d)\n", spec, (int)rc_p);
            return 1;
        }
        printf("AIM Three-Body Precision QED Benchmark: %s (CODATA %s)\n",
               is_hd ? "HD+" : "H2+", cli_codata_name(codata_preset));
        printf("  Masses (m_e=1): m_A=%.8f, m_B=%.8f | alpha^-1=%.9f | R_inf=%.4f MHz\n",
               prep.m_a_au, prep.m_b_au, prep.alpha_inv, prep.rydberg_mhz);
        printf("  Max IAS collocation mass-conormal flux residual: %.3e\n", prep.ias_max_flux_residual);
        for (int32_t v = 0; v < 2; ++v) {
            const aim_ion_level_report *l = &prep.levels[v];
            printf("  Level (J=0, v=%d):\n", v);
            printf("    [Row 1 NR] E=%.15f Ha (coarse=%.12f, d=%.2e) | 2T+V=%.3e | <R>=%.9f <1/R>=%.9f Jensen=%.6f\n",
                   l->energy_nr_au, l->energy_nr_coarse_au, l->energy_nr_diff_au,
                   l->virial_2t_plus_v_au, l->r_joint_au, l->inv_r_joint_au, l->jensen_gap_au);
            printf("      Basin norm IAS=(%.8f, %.8f) sum=%.12f | geom=(%.8f, %.8f)\n",
                   l->electron_norm_omega[0], l->electron_norm_omega[1], l->electron_norm_sum,
                   l->electron_norm_geom[0], l->electron_norm_geom[1]);
            printf("      T_e=%.10f (res=%.2e) | T_A=%.10f (res=%.2e) | T_B=%.10f (res=%.2e)\n",
                   l->t_e.total, l->t_e.residual, l->t_a.total, l->t_a.residual, l->t_b.total, l->t_b.residual);
            printf("      V_eA=%.10f | V_eB=%.10f | V_AB=%.10f | L_s(e,A,B)=(%.2e, %.2e, %.2e) L_IAS=(%.2e, %.2e)\n",
                   l->v_ea.total, l->v_eb.total, l->v_ab.total,
                   l->t_e_l_au, l->t_a_l_au, l->t_b_l_au,
                   l->dilation_flux_l_omega[0], l->dilation_flux_l_omega[1]);
            printf("    [Row 2 a^2] delta(A,B)=(%.9f, %.9f) DrachmanDiff=(%.2e, %.2e)\n",
                   l->delta_ea.total, l->delta_eb.total,
                   l->delta_ea_drachman_diff, l->delta_eb_drachman_diff);
            printf("      <pe^4>=%.9f (DrDiff=%.2e) | <PA^4>=%.6f <PB^4>=%.6f\n",
                   l->pe4.total, l->pe4_drachman_diff, l->pa4.total, l->pb4.total);
            printf("      R_Ae=%.8f R_Be=%.8f R_AB=%.8f | Darwin_p=(%.3e, %.3e) | FNS=%.3e | -E_a2=%+.7f cm^-1\n",
                   l->r_ae.total, l->r_be.total, l->r_ab.total,
                   l->bp_darwin_p_omega[0], l->bp_darwin_p_omega[1], l->fns_total_au, l->e_alpha2_neg_cm1);
            printf("    [Row 3 a^3+] beta(v,0)=%.8f (fixed-nuc=%.8f, cutoff_diff=%.2e) | D_v=%.8f <J^2>=%.8f (dJ2=%.2e)\n",
                   l->bethe_lnk0_3body, l->bethe_lnk0_fixed_control, l->bethe_cutoff_match_diff,
                   l->bethe_dv_au, l->bethe_j2_au, l->bethe_dv_ratio_diff);
            printf("      Basin-pair chi=[%.6f, %.6f; %.6f, %.6f] sum=%.8f (res=%.2e)\n",
                   l->bethe_chi_pair[0][0], l->bethe_chi_pair[0][1],
                   l->bethe_chi_pair[1][0], l->bethe_chi_pair[1][1],
                   l->bethe_chi_pair_sum, l->bethe_chi_pair_residual);
            printf("      Araki-Sucher Q(A,B)=(%.8f, %.8f) ball_diff=%.2e Q_AB=%.8f | -E_a3=%+.7f cm^-1\n",
                   l->araki_q_ea_ibp, l->araki_q_eb_ibp, l->araki_ball_regulator_diff,
                   l->araki_q_ab, l->e_alpha3_neg_cm1);
            printf("    [Topology] 3D z0=%.5f | 4D R*=%.5f dE=%.8f Ha | Comp BO E=%.10f Ha (R=%.2f)\n",
                   l->topo_3d_spatial_z0, l->topo_4d_worldline_r_bohr, l->topo_4d_worldline_gap,
                   l->topo_comp_clamped_e_au, l->topo_comp_r_cl_bohr);
        }
        printf("  Fundamental Transition (J=0, v=0 -> 1) Order-by-Order [MHz | kHz]:\n");
        char nr_ref_text[64], nr_err_text[64], tot_ref_text[64], tot_err_text[64];
        cli_ref_text(prep.nu01_nr_ref_mhz, "%.4f", nr_ref_text, sizeof(nr_ref_text));
        cli_ref_text(prep.nu01_nr_mhz - prep.nu01_nr_ref_mhz, "%+.4f MHz", nr_err_text, sizeof(nr_err_text));
        cli_ref_text(prep.nu01_korobov_ref_mhz, "%.4f", tot_ref_text, sizeof(tot_ref_text));
        cli_ref_text(prep.nu01_diff_korobov_mhz, "%+.4f MHz", tot_err_text, sizeof(tot_err_text));
        printf("    NR [CODATA %s]: %15.4f MHz (ref %s, err %s)\n",
               cli_codata_name(codata_preset), prep.nu01_nr_mhz, nr_ref_text, nr_err_text);
        printf("    O(alpha^2)  : %+15.4f MHz (pure=%.4f kHz, FNS=%.4f kHz)\n",
               prep.nu01_alpha2_total_mhz, prep.nu01_alpha2_mhz * 1.0e3, prep.nu01_alpha2_fns_mhz * 1.0e3);
        printf("    O(alpha^3)  : %+15.4f MHz (SE+VP=%.4f kHz, recoil=%.4f kHz; fixed-BL ctrl=%.4f kHz)\n",
               prep.nu01_alpha3_se_vp_mhz + prep.nu01_alpha3_recoil_mhz,
               prep.nu01_alpha3_se_vp_mhz * 1.0e3, prep.nu01_alpha3_recoil_mhz * 1.0e3,
               prep.nu01_alpha3_bethe_fixed_ctrl_mhz * 1.0e3);
        printf("    O(alpha^4..6): a4=%+.4f kHz, a5=%+.4f kHz, a6=%+.4f kHz\n",
               prep.nu01_alpha4_mhz * 1.0e3, prep.nu01_alpha5_mhz * 1.0e3, prep.nu01_alpha6_mhz * 1.0e3);
        printf("    TOTAL [CODATA %s]: %15.4f MHz (Korobov=%s diff=%s | Exp=%.4f diff=%+.4f MHz)\n",
               cli_codata_name(codata_preset), prep.nu01_total_mhz, tot_ref_text, tot_err_text,
               prep.nu01_exp_ref_mhz, prep.nu01_diff_exp_mhz);
        cli_codata_shift_print(codata_preset, &shift);
        return 0;
    }
    int32_t nat = 2, net_chg = 0, mult = 2;
    double *Z = (double *)calloc(2u, sizeof(double));
    double *mass = (double *)calloc(2u, sizeof(double));
    double *xyz = (double *)calloc(6u, sizeof(double));
    if (!Z || !mass || !xyz) {
        free(Z); free(mass); free(xyz);
        return 1;
    }
    Z[0] = 1.0; Z[1] = 1.0;
    mass[0] = AIM_M_PROTON_AU; mass[1] = AIM_M_PROTON_AU;
    xyz[2] = -0.5 * R; xyz[5] = 0.5 * R;
    int preset = 0;

    if (strcmp(spec, "h") == 0 || strcmp(spec, "H") == 0) {
        preset = 1; nat = 1; Z[0] = 1.0; Z[1] = 0.0; net_chg = 0; mult = 2;
        xyz[0] = xyz[1] = xyz[2] = 0.0;
    } else if (strcmp(spec, "h2+") == 0 || strcmp(spec, "H2+") == 0) {
        preset = 1; nat = 2; Z[0] = 1.0; Z[1] = 1.0; net_chg = 1; mult = 2;
    } else if (strcmp(spec, "d2+") == 0 || strcmp(spec, "D2+") == 0) {
        preset = 1; nat = 2; Z[0] = 1.0; Z[1] = 1.0;
        mass[0] = mass[1] = AIM_M_DEUTERON_AU; net_chg = 1; mult = 2;
        if (!clamped_set) clamped = 0;
    } else if (strcmp(spec, "hd+") == 0 || strcmp(spec, "HD+") == 0) {
        preset = 1; nat = 2; Z[0] = 1.0; Z[1] = 1.0;
        mass[0] = AIM_M_PROTON_AU; mass[1] = AIM_M_DEUTERON_AU; net_chg = 1; mult = 2;
        if (!clamped_set) clamped = 0;
    } else if (strcmp(spec, "h2") == 0 || strcmp(spec, "H2") == 0) {
        preset = 1; nat = 2; Z[0] = 1.0; Z[1] = 1.0; net_chg = 0; mult = 1;
        if (!r_set) R = 1.4;
        xyz[2] = -0.5 * R; xyz[5] = 0.5 * R;
    }

    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, bag);
    if (!ctx) {
        free(Z); free(mass); free(xyz);
        return 1;
    }
    if (!c_set && aim_ctx_param_is_set(ctx, aim_param_find("fci.c_au"))) {
        (void)aim_ctx_get_param_f64(ctx, "fci.c_au", &c_au);
        c_set = 1;
    }

    if (do_eto_jets) {
        int status = 2;
        if (preset && nat == 2 && net_chg == 1)
            status = cli_fci_eto_jets(ctx, spec, mass, use_rel || c_set ? c_au : 1e8);
        else
            fprintf(stderr, "ERROR: --eto-jets supports the H2+, D2+ and HD+ presets\n");
        aim_ctx_destroy(ctx);
        free(Z); free(mass); free(xyz);
        return status;
    }

    if (!preset) {
        aim_xyz_geometry geo = {0};
        if (aim_xyz_parse_file(spec, 0, &geo) != AIM_OK || geo.n_atoms <= 0) {
            aim_xyz_geometry_free(&geo);
            aim_ctx_destroy(ctx);
            free(Z); free(mass); free(xyz);
            fprintf(stderr, "ERROR: cannot parse XYZ file %s\n", spec);
            return 1;
        }
        nat = geo.n_atoms;
        net_chg = geo.net_charge;
        mult = geo.multiplicity;
        double *z_new = (double *)calloc((size_t)nat, sizeof(double));
        double *m_new = (double *)calloc((size_t)nat, sizeof(double));
        double *x_new = (double *)calloc(3u * (size_t)nat, sizeof(double));
        if (!z_new || !m_new || !x_new) {
            free(z_new); free(m_new); free(x_new);
            aim_xyz_geometry_free(&geo);
            aim_ctx_destroy(ctx);
            free(Z); free(mass); free(xyz);
            return 1;
        }
        free(Z); free(mass); free(xyz);
        Z = z_new; mass = m_new; xyz = x_new;
        for (int32_t a = 0; a < nat; ++a) {
            Z[a] = geo.atomic_Z[a];
            mass[a] = geo.nuclear_mass_au[a];
            xyz[3 * a + 0] = geo.atom_xyz_bohr[3 * a + 0];
            xyz[3 * a + 1] = geo.atom_xyz_bohr[3 * a + 1];
            xyz[3 * a + 2] = geo.atom_xyz_bohr[3 * a + 2];
        }
        aim_xyz_geometry_free(&geo);
    }

    if (use_eto) {
        int64_t nelec = -(int64_t)net_chg;
        for (int32_t a = 0; a < nat; ++a) nelec += (int)Z[a];
        if (nat > 2 || use_neo || out_path || (nelec != 1 && nelec != 2)) {
            fprintf(stderr, "ERROR: unsupported ETO geometry, sector, or output request\n");
            free(Z); free(mass); free(xyz);
            aim_ctx_destroy(ctx);
            return 2;
        }
        if (mult && mult != (nelec == 1 ? 2 : 1)) {
            fprintf(stderr, "ERROR: ETO requires a one-electron doublet or two-electron singlet\n");
            free(Z); free(mass); free(xyz);
            aim_ctx_destroy(ctx);
            return 2;
        }
        if (!preset && nat == 2) {
            /* The ETO interface places the two foci on z about the origin. */
            double dz = xyz[5] - xyz[2];
            double dx = xyz[3] - xyz[0], dy = xyz[4] - xyz[1];
            R = hypot(hypot(dx, dy), dz);
            if ((ef[0] || ef[1] || ef[2] || bf[0] || bf[1] || bf[2]) &&
                (dx || dy || dz < 0.0 || xyz[0] || xyz[1] || xyz[2] != -0.5 * dz)) {
                fprintf(stderr, "ERROR: ETO field calculations require centered axial XYZ coordinates\n");
                free(Z); free(mass); free(xyz);
                aim_ctx_destroy(ctx);
                return 2;
            }
        }
        if (nelec == 2) {
            if (use_rel || !clamped || c_set || ef[0] || ef[1] || bf[0] || bf[1] || bf[2]) {
                fprintf(stderr, "ERROR: two-electron ETO supports the clamped axial NR singlet only\n");
                free(Z); free(mass); free(xyz);
                aim_ctx_destroy(ctx);
                return 2;
            }
            double energy = 0.0, cusp = 0.0;
            int32_t status = aim_run_eto_2e_fci(ctx, R, Z[0], nat == 2 ? Z[1] : 0.0, ef[2], 0, 0, &energy, &cusp);
            if (status == AIM_OK) printf("ETO_2E_FCI E=%.10f Ha | cusp=%.4f\n", energy, cusp);
            free(Z); free(mass); free(xyz);
            aim_ctx_destroy(ctx);
            return status == AIM_OK ? 0 : 1;
        }
        aim_eto_dm_config ecfg;
        aim_eto_dm_config_default(&ecfg);
        ecfg.R_bohr = (nat == 1) ? 2.0 : R;
        ecfg.Z_A = Z[0];
        ecfg.Z_B = (nat == 1) ? 0.0 : Z[1];
        ecfg.mass_A_me = mass[0];
        ecfg.mass_B_me = (nat == 2) ? mass[1] : 0.0;
        ecfg.c_au = use_rel || c_set ? c_au : 1e8;
        ecfg.clamped_bo = clamped;
        ecfg.m_max = 1;
        if (aim_ctx_param_is_set(ctx, aim_param_find("eto.m_max"))) {
            int64_t mv = 1;
            if (aim_ctx_get_param_i64(ctx, "eto.m_max", &mv) == AIM_OK) ecfg.m_max = (int32_t)mv;
        }
        memcpy(ecfg.e_field_au, ef, sizeof(ef));
        memcpy(ecfg.b_field_au, bf, sizeof(bf));

        aim_eto_dm_result eres;
        int32_t erc = aim_run_eto_dirac_maxwell(ctx, &ecfg, &eres);
        free(Z); free(mass); free(xyz);
        if (erc != AIM_OK) {
            aim_ctx_destroy(ctx);
            return 1;
        }
        printf("ETO_DIRAC_MAXWELL E=%.10f Ha | T_beta=%.8f | N_A=%.6f N_B=%.6f | sigma_A=%.4f ppm sigma_B=%.4f ppm | cusp=%.4f\n",
               eres.E_total_ha, eres.T_beta_ha, eres.N_A, eres.N_B,
               eres.sigma_iso_A_ppm, eres.sigma_iso_B_ppm, eres.cusp_slope_ratio_A);
        aim_ctx_destroy(ctx);
        return 0;
    }

    if (aim_ctx_param_is_set(ctx, aim_param_find("fci.charge"))) {
        int64_t chg = net_chg;
        if (aim_ctx_get_param_i64(ctx, "fci.charge", &chg) == AIM_OK) net_chg = (int32_t)chg;
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("fci.multiplicity"))) {
        int64_t mv = mult;
        if (aim_ctx_get_param_i64(ctx, "fci.multiplicity", &mv) == AIM_OK) mult = (int32_t)mv;
    }

    aim_fci_config fcfg;
    aim_fci_config_default(&fcfg);
    fcfg.basis_name = basis;
    fcfg.neo_basis_name = neo_basis;
    fcfg.net_charge = net_chg;
    fcfg.multiplicity = mult;
    fcfg.c_au = c_au;
    fcfg.clamped_bo = clamped;
    fcfg.enable_neo_fci = use_neo;
    fcfg.enable_relativistic = use_rel;
    fcfg.neo_solver = neo_solver;
    if (aim_ctx_param_is_set(ctx, aim_param_find("fci.n_roots"))) {
        int64_t nr = fcfg.n_roots;
        if (aim_ctx_get_param_i64(ctx, "fci.n_roots", &nr) == AIM_OK) fcfg.n_roots = (int32_t)nr;
    }
    if (aim_ctx_param_is_set(ctx, aim_param_find("fci.finite_nucleus"))) {
        int64_t fv = 0;
        if (aim_ctx_get_param_i64(ctx, "fci.finite_nucleus", &fv) == AIM_OK) fcfg.finite_nucleus = fv ? 1 : 0;
    }
    memcpy(fcfg.e_field_au, ef, sizeof(ef));
    memcpy(fcfg.b_field_au, bf, sizeof(bf));

    aim_fci_result fres = {0};
    int32_t rc = aim_run_fci(ctx, nat, Z, mass, xyz, &fcfg, &fres);
    free(Z); free(mass); free(xyz);
    if (rc == AIM_OK) {
        printf("AIM_FCI basis=%s neo=%d rel=%d ndet=%d E0=%.10f Ha | mu_z=%.6f | alpha_zz_sos=%.5f | cusp=%.4f | sigma=(%.3f,%.3f) ppm\n",
               basis, use_neo, use_rel, (int)fres.n_det, fres.energies_ha[0],
               fres.dipole_au[2], fres.alpha_sos_au[8], fres.cusp_slope_ratio,
               fres.nmr_sigma_iso_ppm[0], fres.nmr_sigma_iso_ppm[1]);
        if (out_path && !fres.root_wfn[0]) rc = AIM_ERR_UNSUPPORTED;
        if (out_path && fres.state_4c) {
            /* A clamped Dirac run exports its four-component spinor state, not the scalar J^0 handle, so that
             * `aim run` partitions the Dirac four-current (is_4c) and not a nonrelativistic density. */
            size_t olen = strlen(out_path);
            if (olen >= 4 && strcmp(out_path + olen - 4, ".wfx") == 0) {
                rc = aim_fci_write_state_wfx(&fres, 0, out_path);
            } else if (is_foreign_existing_file(out_path)) {
                rc = AIM_ERR_ARG;
            } else {
                char staged[4096];
                if (snprintf(staged, sizeof(staged), "%s.4c.wfx", out_path) >= (int)sizeof(staged)) {
                    rc = AIM_ERR_RANGE;
                } else {
                    rc = aim_fci_write_state_wfx(&fres, 0, staged);
                    if (rc == AIM_OK) rc = aim_wfx_to_h5(staged, out_path);
                    (void)remove(staged);
                }
            }
        } else if (out_path && fres.root_wfn[0]) {
            size_t olen = strlen(out_path);
            aim_em_field_spec london_spec;
            const int london_state = aim_wfn_get_em_field(fres.root_wfn[0], &london_spec) == AIM_OK && london_spec.london_giao;
            if (olen >= 4 && strcmp(out_path + olen - 4, ".wfx") == 0) {
                rc = aim_wfn_write_wfx3(fres.root_wfn[0], out_path);
            } else if (london_state) {
                /* complex London orbitals and their field travel in the WFX records; the container is made from them */
                char staged[4096];
                if (is_foreign_existing_file(out_path)) rc = AIM_ERR_ARG;
                else if (snprintf(staged, sizeof(staged), "%s.london.wfx", out_path) >= (int)sizeof(staged)) rc = AIM_ERR_RANGE;
                else {
                    rc = aim_wfn_write_wfx3(fres.root_wfn[0], staged);
                    if (rc == AIM_OK) rc = aim_wfx_to_h5(staged, out_path);
                    (void)remove(staged);
                }
            } else {
                rc = is_foreign_existing_file(out_path) ? AIM_ERR_ARG : aim_h5_project_create(out_path, "AIM Full CI");
                if (rc == AIM_OK) rc = aim_h5_add_wfn_molecule(out_path, "aim_fci", fres.root_wfn[0], "AIM Full CI");
            }
        }
    }
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: FCI calculation or export failed (rc=%d)\n", (int)rc);
        cli_print_error_detail(); /* the refusal of aim_run_fci, when it has words for it */
    }
    aim_fci_result_free(&fres);
    aim_ctx_destroy(ctx);
    return (rc == AIM_OK) ? 0 : 1;
}

static int cmd_fci(int argc, char **argv)
{
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    int rc = cmd_fci_with_bag(argc, argv, &bag);
    cli_param_bag_free(&bag);
    return rc;
}

/* aim magnetic --gasscf: the symmetric or lowest GASSCF state of a geometry or a seed wavefunction and its static magnetic response
 * (aim_wfn_run_gasscf_ensemble_magnetic: London orbitals, coupled-perturbed state-averaged GASSCF), then the current moment, the
 * basin chi and the shieldings of aim_eval_magnetic_response, and, with --h5, the response and the tables in an aim_h5 file. */
typedef struct cli_gas_magnetic {
    int on, symmetric_ground, london, has_charge, has_origin, resolvent;
    int32_t charge;
    double origin[3];
    const char *h5_out;
    aim_gasscf_spec spec;
} cli_gas_magnetic;

static int cli_gas_magnetic_run(aim_ctx *ctx, const char *path, const cli_gas_magnetic *g, aim_gasscf_ensemble_result **res_out,
                                aim_wfn **w_out)
{
    aim_wfn *seed = NULL;
    int32_t mult = g->spec.multiplicity > 0 ? g->spec.multiplicity : 0;
    if (ends_with_ci(path, ".xyz")) {
        aim_xyz_geometry geo;
        if (aim_xyz_parse_file(path, 0, &geo) != AIM_OK) {
            fprintf(stderr, "ERROR: failed to parse %s\n", path);
            return 1;
        }
        const int32_t q = g->has_charge ? g->charge : geo.net_charge;
        if (mult == 0) mult = geo.multiplicity;
        seed = aim_wfn_from_geometry_target(ctx, geo.n_atoms, geo.atomic_Z, geo.atom_xyz_bohr, q, mult,
                                            g->symmetric_ground ? AIM_SCF_TARGET_FULL_GROUP : AIM_SCF_TARGET_LOWEST, NULL);
        aim_xyz_geometry_free(&geo);
        if (!seed) {
            fprintf(stderr, "ERROR: no %s determinant of the compact basis for the seed of %s\n",
                    g->symmetric_ground ? "cylindrical (full-group)" : "lowest", path);
            cli_print_error_detail();
            return 1;
        }
    } else {
        seed = cli_load_any_wfn(ctx, path);
        if (!seed) { fprintf(stderr, "ERROR: failed to load %s\n", path); cli_print_error_detail(); return 1; }
    }
    if (mult == 0) mult = (aim_wfn_nelec(seed) > 0.5 && ((int32_t)llround(aim_wfn_nelec(seed)) & 1)) ? 2 : 1;
    aim_gasscf_spec common = g->spec;
    common.multiplicity = 0;
    aim_gasscf_ensemble_spec *spec = NULL;
    int32_t rc = AIM_OK;
    if (g->symmetric_ground) {
        rc = aim_gasscf_ensemble_spec_create_symmetric_ground(seed, &common, mult, &spec);
    } else {
        aim_gasscf_state_request request;
        memset(&request, 0, sizeof(request));
        request.has_multiplicity = 1;
        request.multiplicity = mult;
        request.irrep_component = -1;
        request.ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL;
        request.ordinal = 0;
        request.ordinal_index_base = 0;
        request.raw_weight = 1.0;
        request.selected = 1;
        aim_gasscf_ensemble_options options;
        memset(&options, 0, sizeof(options));
        rc = aim_gasscf_ensemble_spec_create(&common, 1u, &request, &options, &spec);
    }
    if (rc != AIM_OK || !spec) {
        fprintf(stderr, "ERROR: the GASSCF state request was refused (status %d)\n", (int)rc);
        cli_print_error_detail();
        aim_wfn_destroy(seed);
        return 1;
    }
    aim_gasscf_magnetic_options opt;
    aim_gasscf_magnetic_options_default(&opt);
    opt.london = g->london;
    opt.use_gauge_origin = g->has_origin;
    for (int d = 0; d < 3; ++d) opt.gauge_origin[d] = g->origin[d];
    opt.resolvent = g->resolvent;
    aim_gasscf_magnetic_report mrep;
    aim_gasscf_ensemble_report solve;
    memset(&solve, 0, sizeof(solve));
    aim_gasscf_ensemble_result *res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, seed, spec, &opt, &mrep, &solve);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(seed);
    if (!res) {
        fprintf(stderr, "ERROR: GASSCF magnetic response failed: %s (status %d)\n",
                mrep.detail[0] ? mrep.detail : solve.detail, (int)(mrep.status ? mrep.status : solve.status));
        return 1;
    }
    printf("GASSCF_MAGNETIC converged=%d iter=%d E=%.10f n_pairs=%d n_negative_curvatures=%d min_abs_curvature=%.6g"
           " london=%d origin=%.6f,%.6f,%.6f moment_origin=%.6f,%.6f,%.6f grad=%.2e residual=%.2e hessian_asym=%.2e ci_residual=%.2e"
           " diag=0x%x n_multiplets=%d",
           (int)solve.converged, (int)solve.iterations, solve.aggregate_energy_hartree, (int)mrep.n_orbital_pairs,
           (int)mrep.negative_orbital_curvatures, mrep.minimum_abs_orbital_curvature, (int)mrep.london, mrep.gauge_origin[0],
           mrep.gauge_origin[1], mrep.gauge_origin[2], mrep.moment_origin[0], mrep.moment_origin[1], mrep.moment_origin[2],
           mrep.orbital_gradient_max, mrep.max_equation_residual, mrep.hessian_asymmetry, mrep.max_ci_residual,
           (unsigned)mrep.diagnostics, (int)mrep.n_multiplets);
    if (mrep.n_multiplets > 0) printf(" max_multiplet_zeeman_norm=%.3e", mrep.max_multiplet_zeeman_norm);
    if (isfinite(mrep.outside_min_gap)) printf(" outside_min_gap=%.3e", mrep.outside_min_gap);
    if (mrep.orbital_only) printf(" orbital_only=1 spin_zeeman=excluded");
    putchar('\n');
    *res_out = res;
    *w_out = (aim_wfn *)aim_gasscf_ensemble_result_aggregate_wfn(res);
    return *w_out ? 0 : 1;
}

static int cmd_magnetic(int argc, char **argv)
{
    int qc = 0;
    const char *comp_tok = NULL;
    const char *path = NULL;
    cli_qc_reference ref;
    memset(&ref, 0, sizeof(ref));
    cli_gas_magnetic gm;
    memset(&gm, 0, sizeof(gm));
    gm.london = 1;
    gm.spec.n_inactive = -1;
    gm.spec.grad_tol = 1e-8;      /* the response refuses a state above 1e-6, and the default of the solver leaves 3e-6 (HF CAS(2,2)) */
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    for (int i = 2; i < argc; ++i) {
        int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_OBS | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET, argc, argv, &i);
        if (prc < 0) { cli_param_bag_free(&bag); return 2; }
        if (prc > 0) continue;
        if (strcmp(argv[i], "--qc-current-moment") == 0) {
            if (i + 5 >= argc || qc) { cli_param_bag_free(&bag); path = NULL; break; }
            comp_tok = argv[++i];
            if ((strcmp(comp_tok, "iso") != 0 && strcmp(comp_tok, "zz") != 0) ||
                !cli_parse_qc_reference(argv + i + 1, &ref)) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --qc-current-moment requires iso or zz, a finite reference, and three positive tolerances\n");
                return 2;
            }
            i += 4;
            qc = 1;
        } else if (strcmp(argv[i], "--gasscf") == 0) {
            gm.on = 1;
        } else if (strcmp(argv[i], "--symmetric-ground") == 0) {
            gm.on = gm.symmetric_ground = 1;
        } else if (strcmp(argv[i], "--no-london") == 0) {
            gm.on = 1;
            gm.london = 0;
        } else if (strcmp(argv[i], "--inactive") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 0, 1024, &gm.spec.n_inactive)) { cli_param_bag_free(&bag); return 2; }
            gm.on = 1;
        } else if (strcmp(argv[i], "--gas") == 0 && i + 1 < argc) {
            if (!cli_parse_gas_spec(argv[++i], &gm.spec)) { cli_param_bag_free(&bag); return 2; }
            gm.on = 1;
        } else if (strcmp(argv[i], "--mult") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 1, 16, &gm.spec.multiplicity)) { cli_param_bag_free(&bag); return 2; }
            gm.on = 1;
        } else if (strcmp(argv[i], "--charge") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], -16, 16, &gm.charge)) { cli_param_bag_free(&bag); return 2; }
            gm.has_charge = gm.on = 1;
        } else if (strcmp(argv[i], "--max-iter") == 0 && i + 1 < argc) {
            if (!cli_parse_int_range(argv[++i], 1, 500, &gm.spec.max_iterations)) { cli_param_bag_free(&bag); return 2; }
            gm.on = 1;
        } else if (strcmp(argv[i], "--grad-tol") == 0 && i + 1 < argc) {
            if (!cli_parse_positive_real(argv[++i], &gm.spec.grad_tol)) { cli_param_bag_free(&bag); return 2; }
            gm.on = 1;
        } else if (strcmp(argv[i], "--origin") == 0 && i + 1 < argc) {
            if (!cli_parse_vector(argv[++i], gm.origin)) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --origin requires x,y,z bohr coordinates\n");
                return 2;
            }
            gm.has_origin = gm.on = 1;
        } else if (strcmp(argv[i], "--resolvent") == 0 && i + 1 < argc) {
            const char *v = argv[++i];
            gm.resolvent = strcmp(v, "auto") == 0 ? 0 : strcmp(v, "dense") == 0 ? 1 : strcmp(v, "matrix-free") == 0 ? 2 : -1;
            if (gm.resolvent < 0) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --resolvent expects auto, dense or matrix-free\n");
                return 2;
            }
            gm.on = 1;
        } else if ((strcmp(argv[i], "--h5") == 0 || strcmp(argv[i], "--aim_h5") == 0 || strcmp(argv[i], "--aim-h5") == 0 ||
                    strcmp(argv[i], "--aimh5") == 0) && i + 1 < argc) {
            gm.h5_out = argv[++i];
        } else if (argv[i][0] != '-' && !path) {
            path = argv[i];
        } else {
            cli_param_bag_free(&bag);
            path = NULL;
            break;
        }
    }
    if (!path || (gm.on && (gm.spec.n_gas < 1 || gm.spec.n_inactive < 0))) {
        cli_param_bag_free(&bag);
        fprintf(stderr, "Usage: %s magnetic [--qc-current-moment <iso|zz> <native_field_au>"
                        " <tol_mol> <tol_reg> <tol_end>] <path>\n"
                        "       %s magnetic --gasscf [--symmetric-ground] --inactive N --gas n:min:max[,...] [--mult M]"
                        " [--charge Q] [--max-iter N] [--grad-tol T] [--no-london] [--origin x,y,z]"
                        " [--resolvent <auto|dense|matrix-free>] [--h5 out.aimh5] <geometry.xyz|wavefunction>\n",
                AIM_CLI_NAME, AIM_CLI_NAME);
        return 2;
    }
    if (gm.h5_out && !gm.on) {
        cli_param_bag_free(&bag);
        fprintf(stderr, "ERROR: --h5 stores the response of a GASSCF run: give --gasscf\n");
        return 2;
    }
    int zz = qc && strcmp(comp_tok, "zz") == 0;
    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    aim_wfn *w = NULL;
    aim_gasscf_ensemble_result *gas_result = NULL;
    if (gm.on) {
        if (!ctx || cli_gas_magnetic_run(ctx, path, &gm, &gas_result, &w) != 0) {
            if (gas_result) aim_gasscf_ensemble_result_destroy(gas_result);
            if (ctx) aim_ctx_destroy(ctx);
            return 1;
        }
    } else {
        w = cli_load_any_wfn(ctx, path);
    }
    if (!ctx || !w) {
        if (w && !gas_result) aim_wfn_destroy(w);
        if (gas_result) aim_gasscf_ensemble_result_destroy(gas_result);
        if (ctx) aim_ctx_destroy(ctx);
        return 1;
    }
    int32_t nat = aim_wfn_natoms(w);
    aim_magnetic_atom_result *ats = (aim_magnetic_atom_result *)calloc((size_t)(nat > 0 ? nat : 1), sizeof(*ats));
    double *basin_matrix = gm.h5_out ? (double *)calloc((size_t)(nat > 0 ? nat : 1) * (size_t)(nat > 0 ? nat : 1), sizeof(double)) : NULL;
    aim_magnetic_response_report rep = {0};
    int32_t rc = ats && (!gm.h5_out || basin_matrix) ? aim_eval_magnetic_response(ctx, w, ats, basin_matrix, &rep) : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        if (gm.on) {
            /* the chi of the response of a correlated state is always named for what it is: the current-moment magnetizability
             * (London), (1/2c) int (r - R_charge) x j, not the energy curvature d2E/dB2 (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF) */
            printf("GIAO_GASSCF_CURRENT_MOMENT quantity=\"current-moment magnetizability (%s)\" chi_current_moment_iso=%.9g Gaussian_au"
                   " (local=%.9g + flux=%.9g) keith_frac=%.3f closure=%.2e n_negative_rotation_curvatures=%d\n",
                   gm.london ? "London" : "common gauge",
                   rep.chi_iso_mol_au, rep.chi_iso_keith_local_sum_au, rep.chi_iso_flux_corr_sum_au,
                   rep.keith_local_fraction, rep.closure_error_chi, (int)rep.n_negative_rotation_curvatures);
            for (int32_t a = 0; a < nat; ++a)
                printf("  atom %d: chi_current_moment_iso=%.6f nmr_sigma_iso=%.4f ppm (intra=%.4f + neigh_flux=%.4f)\n",
                       (int)(a + 1), ats[a].chi_iso_total_au, ats[a].nmr_sigma_iso_ppm,
                       ats[a].nmr_sigma_intra_basin_ppm, ats[a].nmr_sigma_neighbor_flux_ppm);
        } else {
            printf("GIAO_CPHF_CURRENT_MOMENT chi_iso=%.9g Gaussian_au (local=%.9g + flux=%.9g) keith_frac=%.3f closure=%.2e n_negative_rotation_curvatures=%d\n",
                   rep.chi_iso_mol_au, rep.chi_iso_keith_local_sum_au, rep.chi_iso_flux_corr_sum_au,
                   rep.keith_local_fraction, rep.closure_error_chi, (int)rep.n_negative_rotation_curvatures);
            for (int32_t a = 0; a < nat; ++a) {
                printf("  atom %d: chi_iso=%.6f nmr_sigma_iso=%.4f ppm (intra=%.4f + neigh_flux=%.4f)\n",
                       (int)(a + 1), ats[a].chi_iso_total_au, ats[a].nmr_sigma_iso_ppm,
                       ats[a].nmr_sigma_intra_basin_ppm, ats[a].nmr_sigma_neighbor_flux_ppm);
            }
        }
        if (gm.h5_out) {
            int32_t hrc = aim_has_hdf5() ? aim_h5_project_create(gm.h5_out, "aim magnetic GASSCF response") : AIM_ERR_UNSUPPORTED;
            if (hrc == AIM_OK) hrc = aim_h5_add_wfn_molecule(gm.h5_out, "state", w, "GASSCF state with its magnetic response");
            if (hrc == AIM_OK) hrc = aim_h5_write_magnetic_response(gm.h5_out, w, nat, ats, basin_matrix, &rep);
            if (hrc != AIM_OK) {
                fprintf(stderr, "ERROR: failed to write %s (status %d)\n", gm.h5_out, (int)hrc);
                rc = hrc;
            } else {
                printf("MAGNETIC_RESPONSE_H5 file=%s molecule=state group=/response/magnetic\n", gm.h5_out);
            }
        }
        if (qc) {
            double regional = 0.0;
            for (int32_t a = 0; a < nat; ++a)
                regional += zz ? ats[a].chi_zz_total_au : ats[a].chi_iso_total_au;
            const double c_state = aim_wfn_speed_of_light(w); /* the c of the state the response was computed with */
            double c2 = c_state * c_state;
            double molecular = c2 * (zz ? rep.chi_zz_mol_au : rep.chi_iso_mol_au);
            regional *= c2;
            double residuals[3];
            int pass = cli_qc_residuals(&ref, molecular, regional, residuals);
            int stable = rep.n_negative_rotation_curvatures == 0 &&
                         (isnan(rep.smallest_rotation_curvature_ha) || rep.smallest_rotation_curvature_ha > 0.0);
            printf("QC_CURRENT_MOMENT status=%s component=%s units=field_au native_reference=caller_supplied"
                   " native=%.17g AIM_molecular=%.17g AIM_regional=%.17g"
                   " d_mol_native=%+.9g tol_mol=%.9g d_reg_mol=%+.9g tol_reg=%.9g"
                   " d_reg_native=%+.9g tol_end=%.9g min_magnetic_rotation_curvature_Ha=%.9g\n",
                   !stable ? "unresolved_magnetic_instability" : pass ? "passed" : "failed",
                   comp_tok, ref.native, molecular, regional, residuals[0], ref.molecular_tolerance,
                   residuals[1], ref.regional_tolerance, residuals[2], ref.end_to_end_tolerance,
                   rep.smallest_rotation_curvature_ha);
            if (!stable || !pass) rc = AIM_ERR_CONVERGE;
        }
    }
    free(ats);
    free(basin_matrix);
    if (gas_result) aim_gasscf_ensemble_result_destroy(gas_result);
    else aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return (rc == AIM_OK) ? 0 : 1;
}

static int cmd_polarizability(int argc, char **argv)
{
    int qc = 0;
    const char *comp_tok = NULL;
    const char *path = NULL;
    cli_qc_reference ref;
    memset(&ref, 0, sizeof(ref));
    double origin[3] = {0.0, 0.0, 0.0};
    int has_origin = 0;
    int32_t legacy_mask = 0;
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    for (int i = 2; i < argc; ++i) {
        int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_OBS | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET, argc, argv, &i);
        if (prc < 0) { cli_param_bag_free(&bag); return 2; }
        if (prc > 0) continue;
        if (strcmp(argv[i], "--origin") == 0) {
            if (i + 1 >= argc || !cli_parse_vector(argv[++i], origin)) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --origin requires x,y,z bohr coordinates\n");
                return 2;
            }
            has_origin = 1;
        } else if (strcmp(argv[i], "--legacy") == 0) {
            if (i + 1 >= argc || !cli_parse_legacy_mask(argv[++i], &legacy_mask)) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --legacy expects keith-response or all\n");
                return 2;
            }
            if ((legacy_mask & 4) == 0) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: polarizability --legacy supports keith-response or all\n");
                return 2;
            }
        } else if (strcmp(argv[i], "--qc-polarizability") == 0) {
            if (i + 5 >= argc || qc) { cli_param_bag_free(&bag); path = NULL; break; }
            comp_tok = argv[++i];
            if ((strcmp(comp_tok, "iso") != 0 && strcmp(comp_tok, "zz") != 0) ||
                !cli_parse_qc_reference(argv + i + 1, &ref)) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --qc-polarizability requires iso or zz, a finite reference, and three positive tolerances\n");
                return 2;
            }
            i += 4;
            qc = 1;
        } else if (argv[i][0] != '-' && !path) {
            path = argv[i];
        } else {
            cli_param_bag_free(&bag);
            path = NULL;
            break;
        }
    }
    if (!path) {
        cli_param_bag_free(&bag);
        fprintf(stderr, "Usage: %s polarizability [--origin x,y,z]"
                        " [--legacy <keith-response|all>] [--qc-polarizability <iso|zz> <native_au>"
                        " <tol_mol> <tol_reg> <tol_end>] <path>\n", AIM_CLI_NAME);
        return 2;
    }
    if (legacy_mask != 0 && !aim_has_legacy_literature()) {
        cli_param_bag_free(&bag);
        fprintf(stderr, "ERROR: --legacy literature comparisons require -DAIM_ENABLE_LEGACY_LITERATURE=ON at build time.\n");
        return 2;
    }
    int zz = qc && strcmp(comp_tok, "zz") == 0;
    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    aim_wfn *w = cli_load_any_wfn(ctx, path);
    if (!ctx || !w) {
        if (w) aim_wfn_destroy(w);
        if (ctx) aim_ctx_destroy(ctx);
        return 1;
    }
    int32_t nat = aim_wfn_natoms(w);
    int32_t max_basins = nat + 16;
    aim_electric_basin_result *bas = (aim_electric_basin_result *)calloc((size_t)max_basins, sizeof(*bas));
    aim_electric_response_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = bas ? aim_eval_electric_response(ctx, w, max_basins, bas, NULL, &rep) : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        double sum_iso = 0.0;
        for (int32_t b = 0; b < rep.n_basins; ++b) sum_iso += bas[b].alpha_iso;
        printf("CPHF_MOVING_IAS_POLARIZABILITY natoms=%d nbasins=%d n_non_nuclear=%d alpha_iso_mol=%.9g"
               " basin_sum_iso=%.9g closure_alpha=%.2e closure_dq=%.2e n_negative_rotation_curvatures=%d",
               (int)rep.n_atoms, (int)rep.n_basins, (int)rep.n_non_nuclear,
               rep.alpha_iso_mol_exact, sum_iso, rep.closure_error_alpha,
               rep.closure_error_charge_deriv, (int)rep.n_negative_rotation_curvatures);
        if (has_origin) printf(" origin=(%.3f,%.3f,%.3f)", origin[0], origin[1], origin[2]);
        putchar('\n');
        for (int32_t b = 0; b < rep.n_basins; ++b) {
            double pol_iso = (bas[b].alpha_pol[0] + bas[b].alpha_pol[4] + bas[b].alpha_pol[8]) / 3.0;
            double flux_iso = (bas[b].alpha_ct_flux[0] + bas[b].alpha_ct_flux[4] + bas[b].alpha_ct_flux[8]) / 3.0;
            double ias_iso = (bas[b].alpha_ias_surface[0] + bas[b].alpha_ias_surface[4] + bas[b].alpha_ias_surface[8]) / 3.0;
            if (bas[b].atom_index >= 0) {
                printf("  basin %d (atom %d Z=%.0f): q=%+.6f alpha_iso=%.6f (pol=%.6f [ias=%.6f] + flux=%.6f)\n",
                       (int)(b + 1), (int)(bas[b].atom_index + 1), bas[b].nuclear_charge,
                       bas[b].q, bas[b].alpha_iso, pol_iso, ias_iso, flux_iso);
            } else {
                printf("  basin %d (NNA): q=%+.6f alpha_iso=%.6f (pol=%.6f [ias=%.6f] + flux=%.6f)\n",
                       (int)(b + 1), bas[b].q, bas[b].alpha_iso, pol_iso, ias_iso, flux_iso);
            }
        }
#ifdef AIM_ENABLE_LEGACY_LITERATURE
        if ((legacy_mask & 4) != 0 && rep.n_basins > 0) {
            aim_legacy_keith_polarizability_reconcile *krec =
                (aim_legacy_keith_polarizability_reconcile *)calloc((size_t)rep.n_basins, sizeof(*krec));
            int32_t krc = krec
                ? aim_legacy_reconcile_keith_polarizability(1, rep.n_basins, bas, has_origin ? origin : NULL, krec)
                : AIM_ERR_NOMEM;
            if (krc == AIM_OK) {
                double sum_leg = 0.0, sum_aim = 0.0;
                for (int32_t b = 0; b < rep.n_basins; ++b) {
                    sum_leg += (krec[b].alpha_total_legacy[0] + krec[b].alpha_total_legacy[4] + krec[b].alpha_total_legacy[8]) / 3.0;
                    sum_aim += (krec[b].alpha_total_aim[0] + krec[b].alpha_total_aim[4] + krec[b].alpha_total_aim[8]) / 3.0;
                }
                printf("LEGACY_KEITH_POLARIZABILITY nbasins=%d origin=(%.3f,%.3f,%.3f) sum_alpha_iso_legacy=%.6f sum_alpha_iso_aim=%.6f\n",
                       (int)rep.n_basins, origin[0], origin[1], origin[2], sum_leg, sum_aim);
            } else {
                fprintf(stderr, "ERROR: legacy Keith polarizability reconciliation failed (rc=%d)\n", (int)krc);
                rc = krc;
            }
            free(krec);
        }
#endif
        if (rc == AIM_OK && qc) {
            double regional = 0.0;
            for (int32_t b = 0; b < rep.n_basins; ++b)
                regional += zz ? bas[b].alpha_total[8] : bas[b].alpha_iso;
            double molecular = zz ? rep.alpha_mol_exact[8] : rep.alpha_iso_mol_exact;
            double residuals[3];
            int pass = cli_qc_residuals(&ref, molecular, regional, residuals);
            int stable = rep.n_negative_rotation_curvatures == 0 &&
                         (isnan(rep.smallest_rotation_curvature_ha) || rep.smallest_rotation_curvature_ha > 0.0);
            printf("QC_POLARIZABILITY status=%s component=%s units=au native_reference=caller_supplied"
                   " native=%.17g AIM_molecular=%.17g AIM_regional=%.17g"
                   " d_mol_native=%+.9g tol_mol=%.9g d_reg_mol=%+.9g tol_reg=%.9g"
                   " d_reg_native=%+.9g tol_end=%.9g min_electric_rotation_curvature_Ha=%.9g\n",
                   !stable ? "unresolved_electronic_instability" : pass ? "passed" : "failed",
                   comp_tok, ref.native, molecular, regional, residuals[0], ref.molecular_tolerance,
                   residuals[1], ref.regional_tolerance, residuals[2], ref.end_to_end_tolerance,
                   rep.smallest_rotation_curvature_ha);
            if (!stable || !pass) rc = AIM_ERR_CONVERGE;
        }
    } else {
        fprintf(stderr, "ERROR: electric polarizability evaluation failed (rc=%d)\n", (int)rc);
    }
    free(bas);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return (rc == AIM_OK) ? 0 : 1;
}

static void cli_print_corpus_entry(const aim_corpus_entry_spec *sp, const aim_corpus_entry_result *res)
{
    printf("CORPUS_ENTRY class=%d slug=%s nat=%d nbas=%d nna=%d cp={%d,%d,%d,%d} euler=%d"
           " scf=%.9f dN=%.2e max|L|=%.2e dE_BIE=%.2e bcp_ell=%.4f lap=[%.4f,%.4f]"
           " z_rms=%.2e alpha_iso=%.6f alpha_err=%.2e shift_diff=%.2e\n",
           (int)sp->corpus_class, sp->slug, (int)res->n_atoms, (int)res->n_basins, (int)res->n_non_nuclear,
           (int)res->cp_counts_nbrc[0], (int)res->cp_counts_nbrc[1],
           (int)res->cp_counts_nbrc[2], (int)res->cp_counts_nbrc[3], (int)res->cp_euler,
           res->scf_energy_ha, res->closure_residual_N, res->max_abs_L_ha, res->closure_residual_bie_ha,
           res->max_bcp_ellipticity, res->min_bcp_laplacian, res->max_bcp_laplacian,
           res->zero_ode_rms_zf_cos, res->alpha_iso_mol_au, res->alpha_closure_err,
           res->max_origin_shift_basin_diff);
}

static int cmd_corpus(int argc, char **argv)
{
    int want_list = 0;
    int32_t class_filter = 0;
    const char *entry_slug = NULL;
    int want_ch2 = 0;
    int32_t compute_bie = 1;
    int32_t compute_zero_ode = 0;
    int32_t compute_electric = 1;
    int32_t verify_origin_shift = 0;
    int32_t compute_bie_curvature = 0;
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    for (int i = 2; i < argc; ++i) {
        int prc = cli_param_bag_try_parse(&bag, CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_OBS | CLI_DOM_SYM | CLI_DOM_QUAD | CLI_DOM_JET, argc, argv, &i);
        if (prc < 0) { cli_param_bag_free(&bag); return 2; }
        if (prc > 0) continue;
        if (strcmp(argv[i], "--list") == 0) want_list = 1;
        else if (strcmp(argv[i], "--ch2") == 0) want_ch2 = 1;
        else if (cli_reject_iqa_flag(argv[i])) { cli_param_bag_free(&bag); return 2; }
        else if (strcmp(argv[i], "--no-bie") == 0) compute_bie = 0;
        else if (strcmp(argv[i], "--zero-ode") == 0) compute_zero_ode = 1;
        else if (strcmp(argv[i], "--no-electric") == 0) compute_electric = 0;
        else if (strcmp(argv[i], "--origin-shift") == 0) verify_origin_shift = 1;
        else if (strcmp(argv[i], "--bie-curvature") == 0) compute_bie_curvature = 1;
        else if (strcmp(argv[i], "--class") == 0) {
            if (i + 1 >= argc || !cli_parse_int_range(argv[++i], 1, 5, &class_filter)) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --class requires integer in 1..5\n");
                return 2;
            }
        } else if (strcmp(argv[i], "--entry") == 0) {
            if (i + 1 >= argc) {
                cli_param_bag_free(&bag);
                fprintf(stderr, "ERROR: --entry requires a corpus slug\n");
                return 2;
            }
            entry_slug = argv[++i];
        } else {
            cli_param_bag_free(&bag);
            fprintf(stderr, "ERROR: unknown or incomplete corpus option %s\n", argv[i]);
            return 2;
        }
    }
    if (!want_list && !want_ch2 && !entry_slug && class_filter == 0) {
        cli_param_bag_free(&bag);
        fprintf(stderr, "Usage: %s corpus [--list] [--class 1..5] [--entry <slug>] [--ch2] [--no-bie]"
                        " [--zero-ode] [--no-electric] [--origin-shift] [--bie-curvature]\n", AIM_CLI_NAME);
        return 2;
    }

    int32_t total = aim_corpus_count();
    if (want_list) {
        cli_param_bag_free(&bag);
        for (int32_t i = 0; i < total; ++i) {
            aim_corpus_entry_spec sp;
            if (aim_corpus_get(i, &sp) != AIM_OK) continue;
            if (class_filter > 0 && sp.corpus_class != class_filter) continue;
            printf("[%2d] class=%d slug=%-14s formula=%-10s nat=%2d q=%+d exp_nna=%d  %s\n",
                   (int)sp.index, (int)sp.corpus_class, sp.slug, sp.formula,
                   (int)sp.n_atoms, (int)sp.net_charge, (int)sp.expected_nna, sp.focus_note);
        }
        return 0;
    }

    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) return 1;

    int32_t rc = AIM_OK;
    if (want_ch2) {
        aim_ch2_transferability_report ch2;
        rc = aim_corpus_eval_ch2_transferability(ctx, compute_bie, &ch2);
        if (rc == AIM_OK) {
            printf("CORPUS_CH2_TRANSFERABILITY SCF(CH4=%.6f C2H6=%.6f C3H8=%.6f C4H10=%.6f C6H6=%.6f Ha)\n",
                   ch2.ch4_scf_ha, ch2.c2h6_scf_ha, ch2.c3h8_scf_ha, ch2.c4h10_scf_ha, ch2.c6h6_scf_ha);
            printf("  CH2_propene N=%.6f | CH2_butane N=%.6f | dN_32=%.2e dN_43=%.2e | spread_N=%.2e\n",
                   ch2.c3h8_ch2_N, ch2.c4h10_ch2_N, ch2.diff_32_N, ch2.diff_43_N, ch2.transfer_spread_N);
            printf("  CH2_propene G=%.6f E_BIE=%.6f | CH2_butane G=%.6f E_BIE=%.6f | spread_G=%.2e\n",
                   ch2.c3h8_ch2_G_ha, ch2.c3h8_ch2_E_bie_ha, ch2.c4h10_ch2_G_ha, ch2.c4h10_ch2_E_bie_ha,
                   ch2.transfer_spread_G_ha);
            printf("  CH2_propene alpha_iso=%.6f | CH2_butane alpha_iso=%.6f | spread_alpha=%.2e\n",
                   ch2.c3h8_ch2_alpha_iso, ch2.c4h10_ch2_alpha_iso, ch2.transfer_spread_alpha_iso);
            printf("  Benzene(CH) N=%.6f G=%.6f E_BIE=%.6f alpha_iso=%.6f\n",
                   ch2.c6h6_ch_unit_N, ch2.c6h6_ch_unit_G_ha, ch2.c6h6_ch_unit_E_bie_ha, ch2.c6h6_ch_unit_alpha_iso);
        } else {
            fprintf(stderr, "ERROR: CH2 transferability evaluation failed (rc=%d)\n", (int)rc);
        }
    } else if (entry_slug) {
        aim_corpus_entry_spec sp;
        if (aim_corpus_find(entry_slug, class_filter, &sp) != AIM_OK) {
            fprintf(stderr, "ERROR: corpus entry %s not found\n", entry_slug);
            aim_ctx_destroy(ctx);
            return 2;
        }
        aim_corpus_entry_result *res = (aim_corpus_entry_result *)calloc(1, sizeof(*res));
        rc = res ? aim_corpus_evaluate_entry(ctx, sp.index, compute_bie, compute_zero_ode, compute_electric,
                                             verify_origin_shift, compute_bie_curvature, res) : AIM_ERR_NOMEM;
        if (rc == AIM_OK) cli_print_corpus_entry(&sp, res);
        else fprintf(stderr, "ERROR: corpus evaluation of %s failed (rc=%d)\n", sp.slug, (int)rc);
        free(res);
    } else {
        aim_corpus_entry_result *res = (aim_corpus_entry_result *)calloc(1, sizeof(*res));
        if (!res) rc = AIM_ERR_NOMEM;
        for (int32_t i = 0; i < total && rc == AIM_OK; ++i) {
            aim_corpus_entry_spec sp;
            if (aim_corpus_get(i, &sp) != AIM_OK || sp.corpus_class != class_filter) continue;
            memset(res, 0, sizeof(*res));
            rc = aim_corpus_evaluate_entry(ctx, i, compute_bie, compute_zero_ode, compute_electric,
                                           verify_origin_shift, compute_bie_curvature, res);
            if (rc == AIM_OK) cli_print_corpus_entry(&sp, res);
            else fprintf(stderr, "ERROR: corpus evaluation of %s failed (rc=%d)\n", sp.slug, (int)rc);
        }
        free(res);
    }

    aim_ctx_destroy(ctx);
    return (rc == AIM_OK) ? 0 : 1;
}

static int32_t cli_scene_export_one(const aim_scene *sc, const char *fmt, const char *out_path)
{
    if (strcmp(fmt, "js") == 0) return aim_scene_export_web_js(sc, "mol", 0, out_path);
    if (strcmp(fmt, "svg") == 0) return aim_scene_export_svg(sc, out_path);
    if (strcmp(fmt, "u3d") == 0) return aim_scene_export_u3d(sc, out_path);
    return aim_scene_export_json(sc, out_path);
}

static int cmd_scene(int argc, char **argv)
{
    enum { MAX_SCENE_OUTS = 16 };
    if (argc < 3) {
        fprintf(stderr, "Usage: %s scene <path> [--format js|json|svg|u3d] [--out file]... [--title title] [--df exact|polish|only|cartoon|off] [--cartoon] [--df-* ...]\n", AIM_CLI_NAME);
        return 2;
    }
    const char *in_path = argv[2];
    const char *fmts[MAX_SCENE_OUTS];
    const char *outs[MAX_SCENE_OUTS];
    int n_fmts = 0, n_outs = 0;
    const char *title = NULL;
    int32_t df_mode = -1;
    aim_gaussian_df_options df_opt;
    int32_t has_df_opt = 0;
    memset(&df_opt, 0, sizeof(df_opt));
    char out_buf[2048];
    cli_param_bag bag;
    cli_param_bag_init(&bag);
    const uint32_t scene_doms = CLI_DOM_EXEC | CLI_DOM_INTS | CLI_DOM_CP | CLI_DOM_MAD |
                                CLI_DOM_DF | CLI_DOM_IAS | CLI_DOM_SCENE | CLI_DOM_CRYSTAL | CLI_DOM_SYM | CLI_DOM_JET;
    for (int i = 3; i < argc; ++i) {
        int drc = cli_parse_df_arg(argc, argv, &i, &df_mode, &df_opt, &has_df_opt, &bag);
        if (drc < 0) { cli_param_bag_free(&bag); return 2; }
        if (drc > 0) continue;
        if (strcmp(argv[i], "--format") == 0 && i + 1 < argc) {
            if (n_fmts >= MAX_SCENE_OUTS) { cli_param_bag_free(&bag); return 2; }
            fmts[n_fmts++] = argv[++i];
        } else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) {
            if (n_outs >= MAX_SCENE_OUTS) { cli_param_bag_free(&bag); return 2; }
            outs[n_outs++] = argv[++i];
        } else if (strcmp(argv[i], "--title") == 0 && i + 1 < argc) {
            title = argv[++i];
        } else {
            int prc = cli_param_bag_try_parse(&bag, scene_doms, argc, argv, &i);
            if (prc < 0) { cli_param_bag_free(&bag); return 2; }
            if (prc > 0) continue;
            cli_param_bag_free(&bag);
            return 2;
        }
    }
    (void)df_mode;
    (void)df_opt;
    (void)has_df_opt;
    if (n_fmts == 0) fmts[n_fmts++] = "json";
    for (int k = 0; k < n_fmts; ++k) {
        if (strcmp(fmts[k], "json") && strcmp(fmts[k], "js") && strcmp(fmts[k], "svg") && strcmp(fmts[k], "u3d")) {
            cli_param_bag_free(&bag);
            return 2;
        }
    }
    if (n_fmts > 1 || n_outs > 1) {
        if (n_fmts != n_outs) {
            fprintf(stderr, "ERROR: multiple scene outputs require matching --format and --out pairs\n");
            cli_param_bag_free(&bag);
            return 2;
        }
    } else if (n_outs == 0) {
        int n = snprintf(out_buf, sizeof(out_buf), "%s.%s", in_path, fmts[0]);
        if (n < 0 || (size_t)n >= sizeof(out_buf)) { cli_param_bag_free(&bag); return 2; }
        outs[n_outs++] = out_buf;
    }
    int has_svg = 0, has_nonsvg = 0;
    for (int k = 0; k < n_fmts; ++k) {
        if (strcmp(fmts[k], "svg") == 0) has_svg = 1;
        else has_nonsvg = 1;
    }
    aim_ctx *ctx = cli_ctx_create_with_bag(0, 0, &bag);
    cli_param_bag_free(&bag);
    if (!ctx) return 1;
    const int explicit_flow_rings = aim_ctx_param_is_set(ctx, aim_param_find("scene.flow_rings"));
    /* A flat SVG figure shows the regular in-plane fan only, unless the rings are asked for. */
    if (has_svg && !has_nonsvg && !explicit_flow_rings)
        (void)aim_ctx_set_param_i64(ctx, "scene.flow_rings", 0);
    aim_wfn *wfn = NULL;
    aim_gaussian_df *gdf = NULL;
    const aim_wfn *eval_wfn = NULL;
    if (ctx && is_h5_path_like(in_path) && aim_ctx_df_mode(ctx) == AIM_DF_MODE_ONLY &&
        !cli_ctx_has_explicit_df_refit(ctx)) {
        gdf = aim_h5_load_gaussian_df(in_path, NULL);
        if (gdf) eval_wfn = aim_gaussian_df_cartoon_wfn(gdf);
    }
    if (!eval_wfn) {
        wfn = cli_load_any_wfn(ctx, in_path);
        eval_wfn = wfn;
    }
    if (!wfn && !gdf && ctx && is_h5_path_like(in_path)) {
        gdf = aim_h5_load_gaussian_df(in_path, NULL);
        if (gdf) {
            int bad_mode = 0;
            if (aim_ctx_param_is_set(ctx, aim_param_find("df.mode"))) {
                char ms[16] = {0};
                if (aim_ctx_get_param_str(ctx, "df.mode", ms, (int32_t)sizeof(ms)) == AIM_OK &&
                    strcmp(ms, "only") != 0) {
                    bad_mode = 1;
                }
            }
            if (bad_mode || cli_ctx_has_explicit_df_refit(ctx)) {
                aim_gaussian_df_destroy(gdf);
                aim_ctx_destroy(ctx);
                fprintf(stderr, "ERROR: stripped DF container %s requires --df only/--cartoon without refit options\n", in_path);
                return 1;
            }
            (void)aim_ctx_set_df_mode(ctx, AIM_DF_MODE_ONLY);
            eval_wfn = aim_gaussian_df_cartoon_wfn(gdf);
        }
    }
    if (ctx && !eval_wfn && is_h5_path_like(in_path)) {
        /* A four-component project has no scalar wavefunction to evaluate: its scene is the graph the run stored
         * (nuclei, critical points, bond paths), and the line below says so. */
        int32_t st4 = AIM_ERR_ARG;
        aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_project_state(in_path, &st4);
        const int is_4c = d4 != NULL && st4 == AIM_OK;
        aim_wfx_4c_density_destroy(d4);
        if (is_4c) {
            aim_scene sc;
            memset(&sc, 0, sizeof(sc));
            int32_t rc = aim_scene_build_stored(in_path, title, AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS, &sc);
            aim_ctx_destroy(ctx);
            for (int k = 0; rc == AIM_OK && k < n_fmts; ++k) {
                rc = cli_scene_export_one(&sc, fmts[k], outs[k]);
            }
            const int32_t ncps = sc.n_cps, nlines = sc.n_lines;
            aim_scene_free(&sc);
            if (rc != AIM_OK) {
                fprintf(stderr, "ERROR: scene export of the stored four-component graph of %s failed (rc=%d)\n",
                        in_path, (int)rc);
                return 1;
            }
            for (int k = 0; k < n_fmts; ++k) {
                printf("SCENE %s -> %s (format=%s, cps=%d, lines=%d, layers=stored_graph: four-component J0 project)\n",
                       in_path, outs[k], fmts[k], (int)ncps, (int)nlines);
            }
            return 0;
        }
    }
    if (!ctx || !eval_wfn) {
        aim_gaussian_df_destroy(gdf);
        if (wfn) aim_wfn_destroy(wfn);
        if (ctx) aim_ctx_destroy(ctx);
        fprintf(stderr, "ERROR: failed to load %s for scene export\n", in_path);
        return 1;
    }
    aim_scene sc;
    int64_t eff_layers_i64 = AIM_SCENE_ALL;
    (void)aim_ctx_get_param_i64(ctx, "scene.layers", &eff_layers_i64);
    uint32_t eff_flags = (uint32_t)eff_layers_i64;
    /* The scene command has no independent state selector; both readers consume this exact H5 molecule spec. */
    ctx->scene_saved_topology_spec = is_h5_path_like(in_path) ? in_path : NULL;
    int32_t rc = aim_scene_build(ctx, eval_wfn, in_path, AIM_SCENE_ALL, &sc);
    ctx->scene_saved_topology_spec = NULL;
    if (rc == AIM_OK && title) {
        size_t length = strlen(title);
        if (length >= sizeof(sc.title)) rc = AIM_ERR_RANGE;
        else memcpy(sc.title, title, length + 1);
    }
    aim_scene sc_svg;
    int have_svg_clone = 0;
    memset(&sc_svg, 0, sizeof(sc_svg));
    if (rc == AIM_OK && has_svg && has_nonsvg && !explicit_flow_rings) {
        (void)aim_ctx_set_param_i64(ctx, "scene.flow_rings", 0);
        ctx->scene_reuse_base = &sc;
        rc = aim_scene_build(ctx, eval_wfn, in_path, eff_flags, &sc_svg);
        ctx->scene_reuse_base = NULL;
        if (rc == AIM_OK) have_svg_clone = 1;
    }
    int32_t out_cps[MAX_SCENE_OUTS], out_lines[MAX_SCENE_OUTS];
    for (int k = 0; rc == AIM_OK && k < n_fmts; ++k) {
        const aim_scene *use_sc = (have_svg_clone && strcmp(fmts[k], "svg") == 0) ? &sc_svg : &sc;
        out_cps[k] = use_sc->n_cps;
        out_lines[k] = use_sc->n_lines;
        rc = cli_scene_export_one(use_sc, fmts[k], outs[k]);
    }
    if (have_svg_clone) aim_scene_free(&sc_svg);
    aim_scene_free(&sc);
    aim_gaussian_df_destroy(gdf);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK) {
        fprintf(stderr, "ERROR: scene export failed (rc=%d)\n", (int)rc);
        return 1;
    }
    for (int k = 0; k < n_fmts; ++k) {
        printf("SCENE %s -> %s (format=%s, cps=%d, lines=%d)\n",
               in_path, outs[k], fmts[k], (int)out_cps[k], (int)out_lines[k]);
    }
    return 0;
}

/* JSON-RPC IDs are echoed as complete validated tokens, preserving escaped
 * strings and numeric IDs without converting through floating point. */
static void mcp_begin(const char *id)
{
    fputs("{\"jsonrpc\":\"2.0\",\"id\":", stdout);
    if (id) fwrite(id, 1, (size_t)(aim_json_value_end(id, 0) - id), stdout);
    else fputs("null", stdout);
}

static void mcp_error(const char *id, int code, const char *message)
{
    mcp_begin(id);
    printf(",\"error\":{\"code\":%d,\"message\":", code);
    write_json_str(stdout, message);
    fputs("}}\n", stdout);
}

static void mcp_tool_result(const char *id, const char *text, int is_error)
{
    mcp_begin(id);
    fputs(",\"result\":{\"content\":[{\"type\":\"text\",\"text\":", stdout);
    write_json_str(stdout, text);
    fputs("}]", stdout);
    if (is_error) fputs(",\"isError\":true", stdout);
    else { fputs(",\"structuredContent\":", stdout); fputs(text, stdout); }
    fputs("}}\n", stdout);
}

static const char *mcp_member(const char *obj, const char *key)
{
    if (!obj || *obj != '{') return NULL;
    return aim_json_find_key_in_section(obj, aim_json_value_end(obj, 0), key);
}

static void cli_json_number(char buf[32], double value)
{
    if (isfinite(value)) snprintf(buf, 32, "%.17g", value);
    else memcpy(buf, "null", sizeof("null"));
}

/* A graph-only file or raw wavefunction may have no integrated populations. */
static int cli_summary_json(const char *path, char *buf, size_t cap)
{
    aim_cli_summary s;
    if (aim_has_hdf5() && aim_is_h5_file(path) && collect_summary(path, AIM_OK, &s) == AIM_OK) {
        char pop[32], lap[32];
        cli_json_number(pop, s.sum_N);
        cli_json_number(lap, s.sum_L);
        snprintf(buf, cap, "{\"status\":\"ok\",\"n_atoms\":%d,\"n_cps\":%d,\"euler\":%d,\"sum_N\":%s,\"sum_L\":%s%s%s%s}",
                 (int)s.nat, (int)s.ncps, (int)s.euler, pop, lap,
                 s.n_aom > 0 ? ",\"aom_status\":\"" : "", s.n_aom > 0 ? AIM_AOM_STATUS : "", s.n_aom > 0 ? "\"" : "");
        return 1;
    }
    aim_wfn *w = cli_load_any_wfn(NULL, path);
    if (!w) return 0;
    snprintf(buf, cap, "{\"status\":\"ok\",\"n_atoms\":%d}", (int)aim_wfn_natoms(w));
    aim_wfn_destroy(w);
    return 1;
}

static void mcp_list_selectors(const char *id)
{
    mcp_begin(id);
    fputs(",\"result\":{\"content\":[", stdout);
    int first = 1;
    for (int32_t i = 0; i < aim_selector_count(); ++i) {
        aim_selector_info s;
        if (aim_selector_get(i, &s) != AIM_OK) continue;
        if (!first) putchar(',');
        first = 0;
        char desc[512];
        snprintf(desc, sizeof(desc), "%s (tier %d): %s", s.id, (int)s.tier, s.verdict);
        fputs("{\"type\":\"text\",\"text\":", stdout);
        write_json_str(stdout, desc);
        putchar('}');
    }
    printf("],\"structuredContent\":{\"n_selectors\":%d}}}\n", (int)aim_selector_count());
}

static int mcp_object_member(const char *obj, const char *key, const char **value_out)
{
    if (value_out) *value_out = NULL;
    if (!obj || *aim_json_ws(obj) != '{') return -1;
    const char *end = aim_json_value_end(obj, 0u);
    if (!end) return -1;
    const char *p = aim_json_ws(obj) + 1;
    p = aim_json_ws(p);
    size_t matches = 0u;
    const char *matched_value = NULL;
    while (p < end && *p != '}') {
        const char *key_start = p;
        const char *key_end = aim_json_string_end(p);
        if (!key_end) return -1;
        p = aim_json_ws(key_end);
        if (*p++ != ':') return -1;
        p = aim_json_ws(p);
        const char *value = p;
        const char *value_end = aim_json_value_end(p, 1u);
        if (!value_end || value_end > end) return -1;
        if (aim_json_string_equal(key_start, key)) {
            matched_value = value;
            if (matches == SIZE_MAX) return -1;
            ++matches;
        }
        p = aim_json_ws(value_end);
        if (*p == '}') break;
        if (*p++ != ',') return -1;
        p = aim_json_ws(p);
    }
    if (matches > 1u) return 2;
    if (matches == 1u) {
        if (value_out) *value_out = matched_value;
        return 1;
    }
    return 0;
}

static int mcp_object_has_only_keys(const char *obj, const char *const *keys, size_t key_count)
{
    if (!obj || *aim_json_ws(obj) != '{') return 0;
    const char *end = aim_json_value_end(obj, 0u);
    if (!end) return 0;
    const char *p = aim_json_ws(obj) + 1;
    p = aim_json_ws(p);
    while (p < end && *p != '}') {
        const char *key_start = p;
        const char *key_end = aim_json_string_end(p);
        if (!key_end) return 0;
        int allowed = 0;
        for (size_t i = 0u; i < key_count; ++i)
            if (aim_json_string_equal(key_start, keys[i])) allowed = 1;
        if (!allowed) return 0;
        p = aim_json_ws(key_end);
        if (*p++ != ':') return 0;
        p = aim_json_ws(p);
        const char *value_end = aim_json_value_end(p, 1u);
        if (!value_end || value_end > end) return 0;
        p = aim_json_ws(value_end);
        if (*p == '}') break;
        if (*p++ != ',') return 0;
        p = aim_json_ws(p);
    }
    return p < end && *p == '}';
}

static int mcp_json_i64(const char *value, int64_t *out)
{
    if (!value || !out) return 0;
    const char *p = aim_json_ws(value);
    const char *digits = p;
    if (*digits == '-') ++digits;
    if (*digits < '0' || *digits > '9') return 0;
    if (*digits == '0') {
        ++digits;
        if (*digits >= '0' && *digits <= '9') return 0;
    } else {
        do { ++digits; } while (*digits >= '0' && *digits <= '9');
    }
    const char *tail = aim_json_ws(digits);
    if (*tail != ',' && *tail != '}' && *tail != ']' && *tail != '\0') return 0;
    errno = 0;
    char *end = NULL;
    long long parsed = strtoll(p, &end, 10);
    if (errno == ERANGE || end != digits) return 0;
    *out = (int64_t)parsed;
    return 1;
}

static const char *mcp_density_kind_name(int32_t density_kind)
{
    return aim_wfx_density_kind_token(density_kind);
}

static void mcp_state_tool_error(const char *id, const char *code, const char *message, int32_t status)
{
    mcp_begin(id);
    fputs(",\"result\":{\"content\":[{\"type\":\"text\",\"text\":", stdout);
    write_json_str(stdout, message);
    fputs("}],\"isError\":true,\"structuredContent\":{\"status\":\"error\",\"code\":", stdout);
    write_json_str(stdout, code);
    fprintf(stdout, ",\"aim_status\":%d}}}\n", (int)status);
}

static int mcp_state_resolve_path(const char *path, char *resolved, size_t capacity,
                                  const char **error_code, const char **error_message)
{
    if (!path || !*path || !resolved || capacity == 0u) return 0;
    const char *hash = strchr(path, '#');
    size_t file_len = hash ? (size_t)(hash - path) : strlen(path);
    if (file_len == 0u || file_len >= capacity) return 0;
    char file_path[16384];
    if (file_len >= sizeof(file_path)) return 0;
    memcpy(file_path, path, file_len);
    file_path[file_len] = '\0';
    if (!aim_has_hdf5() || !aim_is_h5_file(file_path)) {
        size_t len = strlen(path);
        if (len >= capacity) return 0;
        memcpy(resolved, path, len + 1u);
        return 1;
    }

    int32_t molecule_count = 0;
    int32_t rc = aim_h5_molecule_count(file_path, &molecule_count);
    if (rc != AIM_OK || molecule_count < 1) {
        if (error_code) *error_code = "invalid_aimh5";
        if (error_message) *error_message = "AIM-H5 has no addressable molecule";
        return 0;
    }
    if (hash) {
        const char *molecule_id = hash + 1;
        if (!*molecule_id) {
            if (error_code) *error_code = "molecule_id_required";
            if (error_message) *error_message = "Expected a nonempty AIM-H5 molecule ID after #";
            return 0;
        }
        int found = 0;
        char candidate[256];
        for (int32_t i = 0; i < molecule_count; ++i) {
            rc = aim_h5_molecule_id(file_path, i, (int32_t)sizeof(candidate), candidate);
            if (rc != AIM_OK) break;
            if (strcmp(candidate, molecule_id) == 0) found = 1;
        }
        if (rc != AIM_OK || !found) {
            if (error_code) *error_code = "molecule_not_found";
            if (error_message) *error_message = "AIM-H5 molecule ID was not found";
            return 0;
        }
        size_t len = strlen(path);
        if (len >= capacity) return 0;
        memcpy(resolved, path, len + 1u);
        return 1;
    }
    if (molecule_count != 1) {
        if (error_code) *error_code = "molecule_id_required";
        if (error_message) *error_message = "Address a multi-molecule AIM-H5 as file.aimh5#mol_id";
        return 0;
    }
    char molecule_id[256];
    rc = aim_h5_molecule_id(file_path, 0, (int32_t)sizeof(molecule_id), molecule_id);
    if (rc != AIM_OK) {
        if (error_code) *error_code = "invalid_aimh5";
        if (error_message) *error_message = "Could not resolve the AIM-H5 molecule ID";
        return 0;
    }
    int n = snprintf(resolved, capacity, "%s#%s", file_path, molecule_id);
    if (n < 0 || (size_t)n >= capacity) return 0;
    return 1;
}

static int32_t mcp_state_load_archive(const char *resolved_path, aim_rdm_archive **archive_out)
{
    int32_t rc = aim_rdm_archive_load(resolved_path, archive_out);
    if (rc != AIM_OK) return rc;
    if (aim_rdm_archive_state_count(*archive_out) == 0u) {
        aim_rdm_archive_destroy(*archive_out);
        *archive_out = NULL;
        return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

static void mcp_write_state_json(FILE *fp, const aim_rdm_archive *archive, const aim_rdm_state *state)
{
    fprintf(fp, "{\"state_id\":%" PRId64, state->state_id);
    if (state->producer) { fputs(",\"producer\":", fp); write_json_str(fp, state->producer); }
    if (state->method) { fputs(",\"method\":", fp); write_json_str(fp, state->method); }
    fprintf(fp, ",\"has_native_root\":%s", state->has_native_root ? "true" : "false");
    if (state->has_native_root) {
        fprintf(fp, ",\"native_root\":%" PRId64 ",\"native_root_index_base\":%d,\"native_root_resolved\":%s",
                state->native_root, (int)state->root_index_base, state->root_resolved ? "true" : "false");
    }
    if (state->symmetry) { fputs(",\"symmetry\":", fp); write_json_str(fp, state->symmetry); }
    if (state->spin_sector) { fputs(",\"spin_sector\":", fp); write_json_str(fp, state->spin_sector); }
    fprintf(fp, ",\"has_multiplicity\":%s", state->has_multiplicity ? "true" : "false");
    if (state->has_multiplicity) fprintf(fp, ",\"multiplicity\":%d", (int)state->multiplicity);
    fprintf(fp, ",\"has_spin_projection\":%s", state->has_spin_projection ? "true" : "false");
    if (state->has_spin_projection) { fputs(",\"spin_projection\":", fp); write_json_f64(fp, state->spin_projection); }
    if (state->label) { fputs(",\"label\":", fp); write_json_str(fp, state->label); }
    fprintf(fp, ",\"has_energy\":%s", state->has_energy ? "true" : "false");
    if (state->has_energy) { fputs(",\"energy_hartree\":", fp); write_json_f64(fp, state->energy); }
    fprintf(fp, ",\"has_ensemble_id\":%s", state->has_ensemble_id ? "true" : "false");
    if (state->has_ensemble_id) fprintf(fp, ",\"ensemble_id\":%" PRId64, state->ensemble_id);
    if (state->ensemble_label) { fputs(",\"ensemble_label\":", fp); write_json_str(fp, state->ensemble_label); }
    fprintf(fp, ",\"has_ensemble_member\":%s", state->has_ensemble_member ? "true" : "false");
    if (state->has_ensemble_member) fprintf(fp, ",\"ensemble_member\":%s", state->ensemble_member ? "true" : "false");
    fprintf(fp, ",\"has_ensemble_weight\":%s", state->has_ensemble_weight ? "true" : "false");
    if (state->has_ensemble_weight) { fputs(",\"ensemble_weight\":", fp); write_json_f64(fp, state->ensemble_weight); }
    fprintf(fp, ",\"solved\":%s,\"converged\":%s,\"selected\":%s",
            state->solved ? "true" : "false", state->converged ? "true" : "false",
            state->selected ? "true" : "false");
    if (state->data_status) { fputs(",\"data_status\":", fp); write_json_str(fp, state->data_status); }

    fputs(",\"rdm_records\":[", fp);
    int first = 1;
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK ||
            (record.bra_state_id != state->state_id && record.ket_state_id != state->state_id)) continue;
        if (!first) fputc(',', fp);
        first = 0;
        fprintf(fp, "{\"record_id\":%" PRId64 ",\"bra_state_id\":%" PRId64
                ",\"ket_state_id\":%" PRId64 ",\"rank\":%" PRIu64 ",\"density_kind\":",
                record.record_id, record.bra_state_id, record.ket_state_id, record.rank);
        write_json_str(fp, record.density_kind);
        fputs(",\"normalization\":", fp); write_json_str(fp, record.normalization);
        fputs(",\"basis_scope\":", fp); write_json_str(fp, record.basis_scope);
        fputs(",\"representation\":", fp); write_json_str(fp, record.representation);
        fputs(",\"index_convention\":", fp); write_json_str(fp, record.index_convention);
        fputs(",\"metric_convention\":", fp); write_json_str(fp, record.metric_convention);
        if (record.source_index_convention) {
            fputs(",\"source_index_convention\":", fp);
            write_json_str(fp, record.source_index_convention);
        }
        if (record.label) { fputs(",\"label\":", fp); write_json_str(fp, record.label); }
        fputs(",\"axes\":[", fp);
        for (size_t axis = 0u; axis < record.n_axes; ++axis) {
            if (axis) fputc(',', fp);
            fprintf(fp, "{\"dimension\":%" PRIu64 ",\"species\":", record.dimensions[axis]);
            write_json_str(fp, record.species_by_axis[axis]);
            fputs(",\"basis\":", fp); write_json_str(fp, record.basis_by_axis[axis]);
            fputs(",\"spin_component\":", fp);
            write_json_str(fp, record.spin_component_by_axis ? record.spin_component_by_axis[axis] : NULL);
            fputc('}', fp);
        }
        fputs("],\"has_trace\":", fp); fputs(record.has_trace ? "true" : "false", fp);
        if (record.has_trace) {
            fputs(",\"trace\":[", fp); write_json_f64(fp, record.trace_real);
            fputc(',', fp); write_json_f64(fp, record.trace_imag); fputc(']', fp);
        }
        fputs(",\"has_expected_trace\":", fp);
        fputs(record.has_expected_trace ? "true" : "false", fp);
        if (record.has_expected_trace) {
            fputs(",\"expected_trace\":[", fp); write_json_f64(fp, record.expected_trace_real);
            fputc(',', fp); write_json_f64(fp, record.expected_trace_imag); fputc(']', fp);
        }
        fprintf(fp, ",\"trace_verified\":%s,\"trace_tolerance\":", record.trace_verified ? "true" : "false");
        write_json_f64(fp, record.trace_tolerance);
        fputc('}', fp);
    }
    fputs("],\"wfx_links\":[", fp);
    first = 1;
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK || link.state_id != state->state_id) continue;
        if (!first) fputc(',', fp);
        first = 0;
        fprintf(fp, "{\"record_id\":%" PRId64 ",\"rank\":%" PRIu64 ",\"wfx_ordinal\":%d,\"density_kind\":",
                link.record_id, link.rank, (int)link.wfx_ordinal);
        write_json_str(fp, link.density_kind);
        fputs(",\"storage\":", fp);
        write_json_str(fp, link.storage);
        fputc('}', fp);
    }
    fputs("],\"coverage\":[", fp);
    first = 1;
    for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
        aim_rdm_coverage coverage;
        if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK ||
            coverage.state_id != state->state_id) continue;
        if (!first) fputc(',', fp);
        first = 0;
        fprintf(fp, "{\"rank\":%" PRIu64 ",\"density_kind\":", coverage.rank);
        write_json_str(fp, coverage.density_kind);
        fputs(",\"status\":", fp);
        write_json_str(fp, coverage.status);
        if (coverage.reason) { fputs(",\"reason\":", fp); write_json_str(fp, coverage.reason); }
        fputs(",\"species_by_leg\":[", fp);
        for (size_t leg = 0u; leg < coverage.species_count; ++leg) {
            if (leg) fputc(',', fp);
            write_json_str(fp, coverage.species_by_leg[leg]);
        }
        fputs("]}", fp);
    }
    fputs("]}", fp);
}

static void mcp_state_list_result(const char *id, const char *path, const char *resolved_path,
                                  const aim_rdm_archive *archive)
{
    size_t count = aim_rdm_archive_state_count(archive);
    char summary[128];
    (void)snprintf(summary, sizeof(summary), "Archived state catalog contains %zu state records", count);
    mcp_begin(id);
    fputs(",\"result\":{\"content\":[{\"type\":\"text\",\"text\":", stdout);
    write_json_str(stdout, summary);
    fputs("}],\"structuredContent\":{\"status\":\"ok\",\"path\":", stdout);
    write_json_str(stdout, path);
    fputs(",\"resolved_path\":", stdout);
    write_json_str(stdout, resolved_path);
    fprintf(stdout, ",\"state_count\":%zu,\"states\":[", count);
    int first = 1;
    for (size_t i = 0u; i < count; ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) continue;
        if (!first) fputc(',', stdout);
        first = 0;
        mcp_write_state_json(stdout, archive, &state);
    }
    fputs("]}}}\n", stdout);
}

static int mcp_parse_state_selector(const char *args, char *path, size_t path_cap,
                                    aim_wfx_state_selector *selector, char *symmetry, size_t symmetry_cap)
{
    const char *path_value = NULL, *state_id_value = NULL, *root_value = NULL;
    const char *base_value = NULL, *symmetry_value = NULL, *density_value = NULL;
    int path_found = mcp_object_member(args, "path", &path_value);
    int id_found = mcp_object_member(args, "state_id", &state_id_value);
    int root_found = mcp_object_member(args, "native_root", &root_value);
    int base_found = mcp_object_member(args, "native_root_index_base", &base_value);
    int symmetry_found = mcp_object_member(args, "symmetry", &symmetry_value);
    int density_found = mcp_object_member(args, "density_kind", &density_value);
    int ordinal_found = mcp_object_member(args, "wfx_ordinal", NULL);
    static const char *const allowed[] = {
        "path", "state_id", "native_root", "native_root_index_base", "symmetry", "density_kind"
    };
    if (path_found != 1 || id_found < 0 || root_found < 0 || base_found < 0 ||
        symmetry_found < 0 || density_found < 0 || ordinal_found < 0 || ordinal_found != 0 ||
        id_found == 2 || root_found == 2 || base_found == 2 || symmetry_found == 2 || density_found == 2 ||
        !mcp_object_has_only_keys(args, allowed, sizeof(allowed) / sizeof(allowed[0])) ||
        !aim_json_decode_string(path_value, path, path_cap) || !path[0]) return 0;
    int root_fields = (root_found == 1) + (base_found == 1) + (symmetry_found == 1);
    if ((id_found == 1 && root_fields != 0) || (id_found == 0 && root_fields != 3)) return 0;
    memset(selector, 0, sizeof(*selector));
    selector->density_kind = AIM_WFX_DEFAULT_ORBITALS;
    selector->state_id = -1;
    selector->native_root = -1;
    selector->native_root_index_base = -1;
    if (density_found == 1) {
        if (aim_json_string_equal(density_value, "PRIMARY_ORBITALS")) selector->density_kind = AIM_WFX_DEFAULT_ORBITALS;
        else if (aim_json_string_equal(density_value, "CI_UNRELAXED")) selector->density_kind = AIM_WFX_CI_UNRELAXED;
        else if (aim_json_string_equal(density_value, "ZVEC_RELAXED")) selector->density_kind = AIM_WFX_ZVEC_RELAXED;
        else if (aim_json_string_equal(density_value, "CC_LAMBDA_UNRELAXED"))
            selector->density_kind = AIM_WFX_CC_LAMBDA_UNRELAXED;
        else if (aim_json_string_equal(density_value, "EOM_CC_UNRELAXED"))
            selector->density_kind = AIM_WFX_EOM_CC_UNRELAXED;
        else return 0;
    }
    if (id_found == 1) {
        selector->mode = AIM_WFX_SELECT_STATE_ID;
        if (!mcp_json_i64(state_id_value, &selector->state_id) || selector->state_id < 0) return 0;
        return 1;
    }
    int64_t base = -1;
    selector->mode = AIM_WFX_SELECT_NATIVE_ROOT;
    if (!mcp_json_i64(root_value, &selector->native_root) || selector->native_root < 0 ||
        !mcp_json_i64(base_value, &base) || (base != 0 && base != 1) ||
        !aim_json_decode_string(symmetry_value, symmetry, symmetry_cap) || !symmetry[0]) return 0;
    selector->native_root_index_base = (int32_t)base;
    selector->symmetry = symmetry;
    return 1;
}

static int mcp_state_tool(const char *id, const char *name, const char *args)
{
    int list_states = aim_json_string_equal(name, "aim_list_states");
    int select_state = aim_json_string_equal(name, "aim_select_state");
    if (!list_states && !select_state) return 0;

    char path[16384], resolved_path[16384];
    const char *path_value = NULL, *error_code = "invalid_path", *error_message = "Expected a nonempty path";
    int member_status = mcp_object_member(args, "path", &path_value);
    if (member_status != 1 || !aim_json_decode_string(path_value, path, sizeof(path)) || !path[0]) {
        mcp_error(id, -32602, "Expected one nonempty path in arguments");
        return 1;
    }
    if (select_state) {
        aim_wfx_state_selector selector;
        char symmetry[128] = {0};
        if (!mcp_parse_state_selector(args, path, sizeof(path), &selector, symmetry, sizeof(symmetry))) {
            mcp_error(id, -32602,
                      "Select by state_id or by native_root, native_root_index_base and exact symmetry; provide at most one density_kind");
            return 1;
        }
        error_code = "invalid_aimh5_path";
        error_message = "Could not resolve the AIM-H5 molecule path";
        if (!mcp_state_resolve_path(path, resolved_path, sizeof(resolved_path), &error_code, &error_message)) {
            mcp_state_tool_error(id, error_code, error_message, AIM_ERR_ARG);
            return 1;
        }
        aim_rdm_archive *catalog = NULL;
        int32_t rc = mcp_state_load_archive(resolved_path, &catalog);
        if (rc != AIM_OK) {
            const char *code = rc == AIM_ERR_UNSUPPORTED ? "state_catalog_unavailable" : "state_catalog_invalid";
            const char *message = rc == AIM_ERR_UNSUPPORTED ? "No archived state catalog is available" :
                                  rc == AIM_ERR_IO ? "Could not read the WFX or AIM-H5 file" :
                                  "The archived state catalog is invalid";
            mcp_state_tool_error(id, code, message, rc);
            return 1;
        }
        size_t identity_matches = 0u;
        for (size_t i = 0u; i < aim_rdm_archive_state_count(catalog); ++i) {
            aim_rdm_state state;
            if (aim_rdm_archive_state_info(catalog, i, &state) != AIM_OK) { rc = AIM_ERR_PARSE; break; }
            int match = selector.mode == AIM_WFX_SELECT_STATE_ID ? state.state_id == selector.state_id :
                (state.has_native_root && state.root_resolved && state.native_root == selector.native_root &&
                 state.root_index_base == selector.native_root_index_base && state.symmetry &&
                 strcmp(state.symmetry, selector.symmetry) == 0);
            if (match) ++identity_matches;
        }
        if (rc != AIM_OK || identity_matches != 1u) {
            int32_t error_status = identity_matches > 1u ? AIM_ERR_PARSE :
                                   rc == AIM_OK ? AIM_ERR_UNSUPPORTED : rc;
            const char *code = identity_matches > 1u ? "ambiguous_state_identity" : "state_identity_not_found";
            const char *message = identity_matches > 1u ? "The exact archived state identity matches multiple records" :
                                  "No archived state matches the exact requested identity";
            aim_rdm_archive_destroy(catalog);
            mcp_state_tool_error(id, code, message, error_status);
            return 1;
        }
        aim_wfx_state_identity identity;
        aim_wfn *selected_wfn = aim_wfn_load_wfx_state_identity(resolved_path, &selector, &rc);
        if (selected_wfn) {
            rc = aim_wfn_get_wfx_state_identity(selected_wfn, &identity);
            aim_wfn_destroy(selected_wfn);
        } else {
            int32_t spinor_rc = AIM_OK;
            aim_wfx_4c_density *d = aim_wfx_4c_density_load_state_identity(
                resolved_path, &selector, &identity, &spinor_rc);
            if (d || spinor_rc != AIM_ERR_UNSUPPORTED) rc = spinor_rc;
            aim_wfx_4c_density_destroy(d);
        }
        if (rc != AIM_OK) {
            aim_rdm_archive_destroy(catalog);
            mcp_state_tool_error(id, rc == AIM_ERR_PARSE ? "invalid_state_density" :
                                 rc == AIM_ERR_UNSUPPORTED ? "state_density_unavailable" : "state_selection_failed",
                                 rc == AIM_ERR_PARSE ? "The exact state has an invalid or inconsistent density binding" :
                                 rc == AIM_ERR_UNSUPPORTED ? "The exact state lacks the requested linked density kind" :
                                 "Could not load the exact archived state",
                                 rc);
            return 1;
        }
        aim_rdm_state selected;
        int found = 0;
        for (size_t i = 0u; i < aim_rdm_archive_state_count(catalog); ++i) {
            if (aim_rdm_archive_state_info(catalog, i, &selected) == AIM_OK &&
                selected.state_id == identity.state_id) { found = 1; break; }
        }
        if (!found) {
            aim_rdm_archive_destroy(catalog);
            mcp_state_tool_error(id, "selected_state_unavailable", "Selected state ID is absent from the archive", AIM_ERR_PARSE);
            return 1;
        }
        int32_t selected_ordinal = identity.wfx_state;
        if (selected_ordinal <= 0) {
            for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(catalog); ++i) {
                aim_rdm_wfx_link link;
                if (aim_rdm_archive_wfx_link_info(catalog, i, &link) == AIM_OK &&
                    link.state_id == identity.state_id && link.rank == 1u &&
                    strcmp(link.density_kind, mcp_density_kind_name(identity.density_kind)) == 0 &&
                    strcmp(link.storage, "PRIMARY_ORBITALS") == 0) {
                    selected_ordinal = link.wfx_ordinal;
                    break;
                }
            }
        }
        mcp_begin(id);
        fputs(",\"result\":{\"content\":[{\"type\":\"text\",\"text\":\"Resolved exact archived state\"}],"
              "\"structuredContent\":{\"status\":\"ok\",\"path\":", stdout);
        write_json_str(stdout, path);
        fputs(",\"resolved_path\":", stdout);
        write_json_str(stdout, resolved_path);
        fputs(",\"selection\":{\"mode\":", stdout);
        write_json_str(stdout, selector.mode == AIM_WFX_SELECT_STATE_ID ? "state_id" : "native_root");
        fputs(",\"density_kind\":", stdout);
        write_json_str(stdout, mcp_density_kind_name(identity.density_kind));
        if (selected_ordinal > 0) fprintf(stdout, ",\"wfx_ordinal\":%d", (int)selected_ordinal);
        if (selector.mode == AIM_WFX_SELECT_STATE_ID) fprintf(stdout, ",\"state_id\":%" PRId64, selector.state_id);
        else {
            fprintf(stdout, ",\"native_root\":%" PRId64 ",\"native_root_index_base\":%d,\"symmetry\":",
                    selector.native_root, (int)selector.native_root_index_base);
            write_json_str(stdout, selector.symmetry);
        }
        fputs("},\"selected_state\":", stdout);
        mcp_write_state_json(stdout, catalog, &selected);
        fputs("}}}\n", stdout);
        aim_rdm_archive_destroy(catalog);
        return 1;
    }

    static const char *const list_keys[] = {"path"};
    if (!mcp_object_has_only_keys(args, list_keys, sizeof(list_keys) / sizeof(list_keys[0]))) {
        mcp_error(id, -32602, "aim_list_states accepts only a path argument");
        return 1;
    }
    if (!mcp_state_resolve_path(path, resolved_path, sizeof(resolved_path), &error_code, &error_message)) {
        mcp_state_tool_error(id, error_code, error_message, AIM_ERR_ARG);
        return 1;
    }
    aim_rdm_archive *archive = NULL;
    int32_t rc = mcp_state_load_archive(resolved_path, &archive);
    if (rc != AIM_OK) {
        const char *code = rc == AIM_ERR_UNSUPPORTED ? "state_catalog_unavailable" : "state_catalog_invalid";
        const char *message = rc == AIM_ERR_UNSUPPORTED ? "No archived state catalog is available" :
                              rc == AIM_ERR_IO ? "Could not read the WFX or AIM-H5 file" :
                              "The archived state catalog is invalid";
        mcp_state_tool_error(id, code, message, rc);
        return 1;
    }
    mcp_state_list_result(id, path, resolved_path, archive);
    aim_rdm_archive_destroy(archive);
    return 1;
}

static void mcp_call(const char *id, const char *params)
{
    const char *name = NULL, *args = NULL;
    int name_found = mcp_object_member(params, "name", &name);
    int args_found = mcp_object_member(params, "arguments", &args);
    if (name_found != 1 || args_found != 1 || !name || *name != '"' || *args != '{') {
        mcp_error(id, -32602, "Expected a tool name and an arguments object");
        return;
    }
    if (mcp_state_tool(id, name, args)) return;
    char tool_name[128];
    if (!aim_json_decode_string(name, tool_name, sizeof(tool_name))) {
        mcp_error(id, -32602, "Tool name is invalid or too long");
        return;
    }
    char host_result[24576];
    int host_error = 0;
    host_result[0] = '\0';
    int host_handled = aim_cli_mcp_host_tool(tool_name, args, host_result, sizeof(host_result), &host_error);
    if (host_handled) {
        if (!host_result[0]) {
            mcp_error(id, -32603, "MCP host tool returned no result object");
            return;
        }
        mcp_tool_result(id, host_result, host_error);
        return;
    }
    if (aim_json_string_equal(name, "aim_selectors")) {
        mcp_list_selectors(id);
        return;
    }
    int inspect = aim_json_string_equal(name, "aim_inspect");
    if (!inspect && !aim_json_string_equal(name, "aim_gasscf")) {
        mcp_error(id, -32602, "Unknown tool");
        return;
    }
    char path[16384], body[512];
    if (!aim_json_decode_string(mcp_member(args, "path"), path, sizeof(path)) || !path[0]) {
        mcp_error(id, -32602, "Expected a nonempty path in arguments");
        return;
    }
    if (inspect) {
        if (cli_summary_json(path, body, sizeof(body))) mcp_tool_result(id, body, 0);
        else mcp_tool_result(id, "Unable to read wavefunction or AIM summary", 1);
        return;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_wfn *wfn = ctx ? cli_load_any_wfn(ctx, path) : NULL;
    aim_gasscf_plan plan = {0};
    int32_t rc = wfn ? aim_select_gasscf_active_space(ctx, wfn, 0, NULL, 6, "dirac", &plan, 0, NULL)
                     : AIM_ERR_IO;
    if (wfn) aim_wfn_destroy(wfn);
    if (ctx) aim_ctx_destroy(ctx);
    if (rc != AIM_OK) {
        mcp_tool_result(id, "Could not compute an active-space plan from this wavefunction", 1);
        return;
    }
    snprintf(body, sizeof(body), "{\"n_orb\":%d,\"n_active_orb\":%d,\"n_active_elec\":%d,\"aom_status\":\"%s\"}",
             (int)plan.n_orb, (int)plan.n_active_orb, (int)plan.n_active_elec, AIM_AOM_STATUS);
    mcp_tool_result(id, body, 0);
}

static void mcp_list_tools(const char *id)
{
    mcp_begin(id);
    fputs(",\"result\":{\"tools\":["
          "{\"name\":\"aim_inspect\",\"description\":\"Inspect AIM HDF5/WFX/XYZ summary\","
          "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"path\":{\"type\":\"string\"}},\"required\":[\"path\"]}},"
          "{\"name\":\"aim_selectors\",\"description\":\"List selector fields and tiers\","
          "\"inputSchema\":{\"type\":\"object\",\"properties\":{}}},"
          "{\"name\":\"aim_gasscf\",\"description\":\"Compute an AIM active-space plan\","
          "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"path\":{\"type\":\"string\"}},\"required\":[\"path\"]}},"
          "{\"name\":\"aim_list_states\",\"description\":\"List archived state identity, root indexing, spin, symmetry, ensemble weights, WFX rank links, and explicit RDM coverage\","
          "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"path\":{\"type\":\"string\"}},\"required\":[\"path\"],\"additionalProperties\":false}},"
          "{\"name\":\"aim_select_state\",\"description\":\"Resolve one exact state by file-local state_id or native_root plus explicit index base and exact symmetry; WFX ordinal is reported separately\","
          "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"path\":{\"type\":\"string\"},"
          "\"state_id\":{\"type\":\"integer\",\"minimum\":0},\"native_root\":{\"type\":\"integer\",\"minimum\":0},"
          "\"native_root_index_base\":{\"type\":\"integer\",\"enum\":[0,1]},\"symmetry\":{\"type\":\"string\",\"minLength\":1},"
          "\"density_kind\":{\"type\":\"string\",\"enum\":[\"PRIMARY_ORBITALS\",\"CI_UNRELAXED\",\"ZVEC_RELAXED\","
          "\"CC_LAMBDA_UNRELAXED\",\"EOM_CC_UNRELAXED\"]}},"
          "\"oneOf\":[{\"required\":[\"path\",\"state_id\"]},{\"required\":[\"path\",\"native_root\",\"native_root_index_base\",\"symmetry\"]}],\"additionalProperties\":false}},"
          "{\"name\":\"aim_reserve\",\"description\":\"Atomically reserve fresh paired AIM-H5 and receipt paths\","
          "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"out_aimh5\":{\"type\":\"string\"},\"receipt_json\":{\"type\":\"string\"}},"
          "\"required\":[\"out_aimh5\",\"receipt_json\"],\"additionalProperties\":false}},"
          "{\"name\":\"aim_run\",\"description\":\"Run AIM on one exactly identified archived state. Output and receipt paths may be supplied together or generated beside the input; without native energy/operator evidence native comparison is unresolved.\","
          "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"input_path\":{\"type\":\"string\"},"
          "\"state_id\":{\"type\":\"integer\",\"minimum\":0},\"native_root\":{\"type\":\"integer\",\"minimum\":0},"
          "\"native_root_index_base\":{\"type\":\"integer\",\"enum\":[0,1]},\"symmetry\":{\"type\":\"string\",\"minLength\":1},"
          "\"density_kind\":{\"type\":\"string\",\"enum\":[\"PRIMARY_ORBITALS\",\"CI_UNRELAXED\","
          "\"CC_LAMBDA_UNRELAXED\",\"EOM_CC_UNRELAXED\"]},"
          "\"out_aimh5\":{\"type\":\"string\"},\"receipt_json\":{\"type\":\"string\"},\"reservation_id\":{\"type\":\"string\"},"
          "\"bie\":{\"type\":\"string\",\"enum\":[\"off\",\"on\",\"auto\"]},"
          "\"integrals\":{\"type\":\"string\",\"enum\":[\"auto\",\"none\",\"one_electron\",\"one_electron_and_two_electron\"]},"
          "\"selector\":{\"type\":\"string\"},\"scale_factor\":{\"type\":\"number\",\"exclusiveMinimum\":0},"
          "\"force_c1_symmetry\":{\"type\":\"boolean\"},\"store_cartesian_ias\":{\"type\":\"boolean\"},"
          "\"threads\":{\"type\":\"integer\",\"minimum\":1,\"maximum\":256},"
          "\"native_operator\":{\"type\":\"string\",\"enum\":[\"nonrelativistic_coulomb\"]},"
          "\"tol_molecular_hartree\":{\"type\":\"number\",\"exclusiveMinimum\":0},"
          "\"tol_regional_hartree\":{\"type\":\"number\",\"exclusiveMinimum\":0},"
          "\"tol_end_to_end_hartree\":{\"type\":\"number\",\"exclusiveMinimum\":0}},"
          "\"required\":[\"input_path\"],\"oneOf\":[{\"required\":[\"state_id\"]},{\"required\":[\"native_root\",\"native_root_index_base\",\"symmetry\"]}],"
          "\"allOf\":[{\"if\":{\"required\":[\"out_aimh5\"]},\"then\":{\"required\":[\"receipt_json\"]}},"
          "{\"if\":{\"required\":[\"receipt_json\"]},\"then\":{\"required\":[\"out_aimh5\"]}}],\"additionalProperties\":false}}]}}\n", stdout);
}

static void mcp_dispatch(const char *line)
{
    const char *obj = aim_json_ws(line);
    const char *end = aim_json_value_end(obj, 0);
    if (!end || *aim_json_ws(end)) { mcp_error(NULL, -32700, "Parse error"); return; }
    const char *id = NULL, *method = NULL, *params = NULL, *jsonrpc = NULL;
    int id_status = mcp_object_member(obj, "id", &id);
    int method_status = mcp_object_member(obj, "method", &method);
    int params_status = mcp_object_member(obj, "params", &params);
    int version_status = mcp_object_member(obj, "jsonrpc", &jsonrpc);
    if (id_status < 0 || id_status > 1 || method_status != 1 || params_status < 0 || params_status > 1 ||
        version_status != 1 || !aim_json_string_equal(jsonrpc, "2.0") || !method || *method != '"' ||
        (id_status == 1 && *id != '"' && *id != '-' && !isdigit((unsigned char)*id))) {
        mcp_error(NULL, -32600, "Invalid Request");
        return;
    }
    if (id_status == 0) return; /* Notifications never receive a response on stdio. */
    if (params && *params != '{') {
        mcp_error(id, -32602, "Expected an object for params");
    } else if (aim_json_string_equal(method, "initialize")) {
        mcp_begin(id);
        printf(",\"result\":{\"protocolVersion\":\"2024-11-05\",\"capabilities\":{\"tools\":{}},"
               "\"serverInfo\":{\"name\":");
        write_json_str(stdout, AIM_CLI_NAME);
        printf(",\"version\":\"%s\"}}}\n", aim_version_string());
    } else if (aim_json_string_equal(method, "ping")) {
        mcp_begin(id); fputs(",\"result\":{}}\n", stdout);
    } else if (aim_json_string_equal(method, "tools/list")) {
        mcp_list_tools(id);
    } else if (aim_json_string_equal(method, "tools/call")) {
        mcp_call(id, params);
    } else {
        mcp_error(id, -32601, "Method not found");
    }
}

static int cmd_mcp(void)
{
    char line[16384];
    for (;;) {
        size_t len = 0;
        int c, invalid = 0;
        while ((c = fgetc(stdin)) != EOF && c != '\n') {
            if (c == 0 || len + 1 >= sizeof(line)) invalid = 1;
            else line[len++] = (char)c;
        }
        if (ferror(stdin)) return 1;
        line[len] = '\0';
        if (invalid) mcp_error(NULL, -32700, "Invalid or oversized message");
        else if (*aim_json_ws(line)) mcp_dispatch(line);
        if (fflush(stdout) == EOF || ferror(stdout)) return 1;
        if (c == EOF) return 0;
    }
}

#ifndef _WIN32
static int http_send_all(int fd, const char *p, size_t len)
{
    while (len) {
        ssize_t n = send(fd, p, len, 0);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return 0;
        p += n;
        len -= (size_t)n;
    }
    return 1;
}

static int http_token_char(unsigned char c)
{
    return (c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z') ||
           (c >= 'a' && c <= 'z') || (c && strchr("!#$%&'*+-.^_`|~", c));
}

static int http_headers_ok(const char *p, int need_host)
{
    int has_host = 0;
    while (*p != '\r') {
        const char *name = p;
        while (http_token_char((unsigned char)*p)) ++p;
        if (p == name || *p != ':') return 0;
        int host = p - name == 4 && tolower((unsigned char)name[0]) == 'h' &&
                   tolower((unsigned char)name[1]) == 'o' && tolower((unsigned char)name[2]) == 's' &&
                   tolower((unsigned char)name[3]) == 't';
        ++p;
        while (*p == ' ' || *p == '\t') ++p;
        if (host && (has_host || *p == '\r')) return 0;
        if (host) has_host = 1;
        while (*p != '\r') {
            unsigned char c = (unsigned char)*p++;
            if ((c < 0x20 && c != '\t') || c == 0x7f) return 0;
        }
        if (*++p != '\n') return 0;
        ++p;
    }
    return p[1] == '\n' && (has_host || !need_host);
}

static const char *http_route(char *request, const char *path, char *body, size_t cap)
{
    char *eol = strstr(request, "\r\n");
    if (!eol) return "400 Bad Request";
    *eol = '\0';
    char *target = strchr(request, ' ');
    if (!target) return "400 Bad Request";
    *target++ = '\0';
    if (!*request) return "400 Bad Request";
    for (const char *p = request; *p; ++p)
        if (!http_token_char((unsigned char)*p)) return "400 Bad Request";
    char *version = strchr(target, ' ');
    if (!version || *target != '/') return "400 Bad Request";
    *version++ = '\0';
    if (strcmp(version, "HTTP/1.0") && strcmp(version, "HTTP/1.1")) return "400 Bad Request";
    for (const char *p = target; *p; ++p)
        if ((unsigned char)*p < 0x21 || (unsigned char)*p > 0x7e) return "400 Bad Request";
    if (!http_headers_ok(eol + 2, strcmp(version, "HTTP/1.1") == 0)) return "400 Bad Request";
    if (strcmp(request, "GET")) return "405 Method Not Allowed";
    if (strcmp(target, "/selectors") == 0) {
        snprintf(body, cap, "{\"n_selectors\":%d,\"primary\":\"J0_space\"}", (int)aim_selector_count());
    } else if (strcmp(target, "/summary") == 0 && path) {
        if (!cli_summary_json(path, body, cap)) return "422 Unprocessable Content";
    } else if (strcmp(target, "/") == 0 || strcmp(target, "/summary") == 0) {
        snprintf(body, cap, "{\"status\":\"ok\",\"version\":\"%s\"}", aim_version_string());
    } else return "404 Not Found";
    return "200 OK";
}

static int http_respond(int fd, const char *path)
{
    char req[8192], body[512], head[256];
    size_t used = 0;
    const char *status = "431 Request Header Fields Too Large";
    while (used + 1 < sizeof(req)) {
        ssize_t n = recv(fd, req + used, sizeof(req) - 1 - used, 0);
        if (n < 0 && errno == EINTR) continue;
        if (n < 0) return 0;
        if (n == 0 || memchr(req + used, '\0', (size_t)n)) {
            status = "400 Bad Request";
            break;
        }
        used += (size_t)n;
        req[used] = '\0';
        if (strstr(req, "\r\n\r\n")) {
            status = http_route(req, path, body, sizeof(body));
            break;
        }
    }
    if (status[0] != '2') snprintf(body, sizeof(body), "{\"error\":\"%s\"}", status);
    int len = snprintf(head, sizeof(head), "HTTP/1.1 %s\r\nContent-Type: application/json\r\n"
                       "Content-Length: %zu\r\n%sConnection: close\r\n\r\n", status, strlen(body),
                       strncmp(status, "405", 3) == 0 ? "Allow: GET\r\n" : "");
    return len > 0 && (size_t)len < sizeof(head) && http_send_all(fd, head, (size_t)len) &&
           http_send_all(fd, body, strlen(body));
}
#endif

static int cmd_serve(int argc, char **argv)
{
#if defined(_WIN32)
    (void)argc; (void)argv;
    fprintf(stderr, "ERROR: aim serve POSIX socket server not built on Windows\n");
    return 1;
#else
    int32_t port = 8765;
    int once = 0;
    const char *path = NULL;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--port") == 0 && i + 1 < argc) {
            if (!cli_parse_count(argv[++i], &port) || port < 1 || port > 65535) return 2;
        } else if (strcmp(argv[i], "--once") == 0) once = 1;
        else if (strcmp(argv[i], "--file") == 0 && i + 1 < argc) path = argv[++i];
        else return 2;
    }
    int srv = socket(AF_INET, SOCK_STREAM, 0);
    if (srv < 0) { perror("serve socket"); return 1; }
    int yes = 1;
    (void)setsockopt(srv, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof(yes));
    struct sockaddr_in addr = {0};
    addr.sin_family = AF_INET;
    if (inet_pton(AF_INET, "127.0.0.1", &addr.sin_addr) != 1) { close(srv); return 1; }
    addr.sin_port = htons((uint16_t)port);
    if (bind(srv, (struct sockaddr *)&addr, sizeof(addr)) != 0 || listen(srv, 16) != 0) {
        perror("serve listen"); close(srv); return 1;
    }
    if (signal(SIGPIPE, SIG_IGN) == SIG_ERR) { close(srv); return 1; }
    int rc = 0;
    for (;;) {
        int cli = accept(srv, NULL, NULL);
        if (cli < 0 && errno == EINTR) continue;
        if (cli < 0) { perror("serve accept"); rc = 1; break; }
        struct timeval timeout = {10, 0};
        int ready = setsockopt(cli, SOL_SOCKET, SO_RCVTIMEO, &timeout, sizeof(timeout)) == 0 &&
                    setsockopt(cli, SOL_SOCKET, SO_SNDTIMEO, &timeout, sizeof(timeout)) == 0;
        int ok = ready && http_respond(cli, path);
        close(cli);
        if (once) { rc = ok ? 0 : 1; break; }
    }
    close(srv);
    return rc;
#endif
}

int main(int argc, char **argv)
{
    if (argc >= 2 && (strcmp(argv[1], "--version") == 0 || strcmp(argv[1], "-V") == 0)) {
        printf("%s %s (hdf5=%d)\n", AIM_CLI_NAME, aim_version_string(), (int)aim_has_hdf5());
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

    for (int i = 2; i < argc; ++i) {
        if (cli_reject_iqa_flag(argv[i])) return 2;
    }

    if (strcmp(argv[1], "run") == 0) return cmd_run(argc, argv);
    if (strcmp(argv[1], "scf") == 0) return cmd_scf(argc, argv);
    if (strcmp(argv[1], "bundle") == 0) return cmd_bundle(argc, argv);
    if (strcmp(argv[1], "convert") == 0) return cmd_convert(argc, argv);
    if (strcmp(argv[1], "verify") == 0) return cmd_verify(argc, argv);
    if (strcmp(argv[1], "drivers") == 0) return cmd_drivers();
    if (strcmp(argv[1], "selectors") == 0) return cmd_selectors();
    if (strcmp(argv[1], "integrals") == 0) return cmd_integrals();
    if (strcmp(argv[1], "params") == 0) return cmd_params(argc, argv);
    if (strcmp(argv[1], "energy") == 0) return cmd_energy(argc, argv);
    if (strcmp(argv[1], "gasscf") == 0) return cmd_gasscf(argc, argv);
    if (strcmp(argv[1], "epr") == 0) return cmd_epr(argc, argv);
    if (strcmp(argv[1], "nmr-j") == 0) return cmd_nmr_j(argc, argv);
    if (strcmp(argv[1], "fci") == 0) return cmd_fci(argc, argv);
    if (strcmp(argv[1], "transition") == 0) return cmd_transition(argc, argv);
    if (strcmp(argv[1], "magnetic") == 0) return cmd_magnetic(argc, argv);
    if (strcmp(argv[1], "polarizability") == 0) return cmd_polarizability(argc, argv);
    if (strcmp(argv[1], "corpus") == 0) return cmd_corpus(argc, argv);
    if (strcmp(argv[1], "compute") == 0) return cmd_compute(argc, argv);
    if (strcmp(argv[1], "inspect") == 0) return cmd_inspect(argc, argv);
    if (strcmp(argv[1], "mc") == 0) return cmd_mc(argc, argv);
    if (strcmp(argv[1], "graph") == 0) return cmd_graph(argc, argv);
    if (strcmp(argv[1], "refine") == 0) return cmd_refine(argc, argv);
    if (strcmp(argv[1], "grid") == 0) return cmd_grid(argc, argv);
    if (strcmp(argv[1], "scene") == 0) return cmd_scene(argc, argv);
    if (strcmp(argv[1], "mcp") == 0) return cmd_mcp();
    if (strcmp(argv[1], "serve") == 0) return cmd_serve(argc, argv);

    fprintf(stderr, "ERROR: unknown subcommand %s\n", argv[1]);
    print_usage(stderr);
    return 2;
}
