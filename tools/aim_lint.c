/*
 * aim_lint.c — MIT-Licensed Pure ISO C17 Repository Linter & Static Policy Gate
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_tool_files.h"

#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int ci_contains_word(const char *buf, size_t len, const char *word)
{
    size_t wn = strlen(word);
    if (len < wn) return 0;
    for (size_t i = 0; i <= len - wn; ++i) {
        size_t j = 0;
        while (j < wn && tolower((unsigned char)buf[i + j]) == tolower((unsigned char)word[j])) ++j;
        if (j == wn) return 1;
    }
    return 0;
}

static int ci_contains_bounded(const char *buf, size_t len, const char *word)
{
    size_t wn = strlen(word);
    if (wn == 0 || len < wn) return 0;
    for (size_t i = 0; i <= len - wn; ++i) {
        if (i > 0 && isalnum((unsigned char)buf[i - 1])) continue;
        if (i + wn < len && isalnum((unsigned char)buf[i + wn])) continue;
        size_t j = 0;
        while (j < wn && tolower((unsigned char)buf[i + j]) == tolower((unsigned char)word[j])) ++j;
        if (j == wn) return 1;
    }
    return 0;
}

static int str_eq_ci_or_underscore_suffix(const char *ident, size_t n, const char *suffix)
{
    size_t sn = strlen(suffix);
    if (n == sn && memcmp(ident, suffix, sn) == 0) return 1;
    if (n > sn && ident[n - sn - 1u] == '_' && memcmp(ident + (n - sn), suffix, sn) == 0) return 1;
    return 0;
}

static int is_banned_ode_subtoken(const char *tok, size_t n)
{
    static const char *const banned[] = {
        "rk2", "rk3", "rk4", "rk23", "rk45", "rk54", "rkf45",
        "dopri", "dopri5", "bs23", "dormand", "bogacki", "shampine",
        "fehlberg", "heun", "verlet"
    };
    for (size_t i = 0; i < sizeof(banned) / sizeof(banned[0]); ++i) {
        size_t bn = strlen(banned[i]);
        if (n == bn && memcmp(tok, banned[i], bn) == 0) return 1;
    }
    return 0;
}

/* C removes backslash-newline pairs before recognizing comments and literals. */
static void strip_comments(char *buf)
{
    char *w = buf;
    for (const char *r = buf; *r; ++r) {
        if (r[0] == '\\' && r[1] == '\n') ++r;
        else *w++ = *r;
    }
    *w = '\0';

    char quote = 0;
    for (char *p = buf; *p; ++p) {
        if (quote) {
            if (*p == '\\' && p[1]) ++p;
            else if (*p == quote) quote = 0;
        } else if (*p == '"' || *p == '\'') {
            quote = *p;
        } else if (p[0] == '/' && p[1] == '/') {
            while (*p && *p != '\n') *p++ = ' ';
            if (!*p) break;
        } else if (p[0] == '/' && p[1] == '*') {
            *p++ = ' ';
            *p++ = ' ';
            while (*p && !(p[0] == '*' && p[1] == '/')) {
                if (*p != '\n') *p = ' ';
                ++p;
            }
            if (!*p) break;
            *p++ = ' ';
            *p = ' ';
        }
    }
}

static const char *skip_horizontal(const char *p)
{
    while (*p && *p != '\n' && isspace((unsigned char)*p)) ++p;
    return p;
}

/* Match only include directives. Text and comments may discuss these APIs. */
static int includes(const char *p, const char *header)
{
    p = skip_horizontal(p);
    if (*p++ != '#') return 0;
    p = skip_horizontal(p);
    if (strncmp(p, "include", 7) != 0) return 0;
    p = skip_horizontal(p + 7);
    if (*p != '<' && *p != '"') return 0;
    char close = (*p++ == '<') ? '>' : '"';
    size_t n = strlen(header);
    return strncmp(p, header, n) == 0 && p[n] == close;
}

static int lint_file(const char *path, const char *rel, int strict_runtime, size_t *files_checked)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) { perror(path); return 1; }
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 1; }
    long sz = ftell(fp);
    if (sz < 0 || (uintmax_t)sz >= SIZE_MAX || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return 1; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return 1; }
    size_t nr = fread(buf, 1u, (size_t)sz, fp);
    fclose(fp);
    if (nr != (size_t)sz) { free(buf); return 1; }
    buf[nr] = '\0';
    ++(*files_checked);

    int errs = 0;
    if (memchr(buf, '\r', nr) != NULL) {
        fprintf(stderr, "LINT CR_BYTE: %s contains CRLF carriage return\n", path);
        ++errs;
    }
    if (memchr(buf, '\0', nr)) {
        fprintf(stderr, "LINT NUL_BYTE: %s contains a NUL byte\n", path);
        free(buf);
        return errs + 1;
    }
    /* files added from the 0.0.2 cycle carry the full name; older headers keep theirs until one coordinated rewrite */
    if (!strstr(buf, "Copyright (C) 2026 Eric C. Brown") && !strstr(buf, "Copyright (C) 2026 Eric Brown")) {
        fprintf(stderr, "LINT COPYRIGHT: %s missing copyright notice\n", path);
        ++errs;
    }
    if (strict_runtime) {
        static const char *const banned_phrases[] = {
            "runge-kutta", "runge_kutta", "runge kutta",
            "dormand-prince", "dormand_prince", "dormand prince",
            "dopri", "bogacki-shampine", "bogacki_shampine", "bogacki shampine",
            "cash-karp", "cash_karp", "cash karp",
            "fehlberg", "heun", "verlet",
            "fixed-step", "fixed_step", "fixed step",
            "forward euler", "backward euler", "explicit euler", "implicit euler",
            "euler step", "euler half-step", "euler half step",
            "midpoint step", "midpoint method", "midpoint ode", "exponential midpoint",
            "aim_ascent_stiff"
        };
        static const char *const quad_banned_phrases[] = {
            "gauss_legendre", "gauss_laguerre", "sym_gl_rule",
            "trapezoid_rule", "trapezoidal_rule", "trapezoidal rule",
            "composite_midpoint", "midpoint_rule", "simpson_rule"
        };
        static const char *const fd_banned_phrases[] = {
            "finite_diff", "central_diff", "central difference",
            "central-difference", "secant_deriv",
            "finite-field step", "finite field step"
        };
        int ode_policy = 0, ode_tableau = 0, quad_policy = 0, fd_policy = 0;
        for (size_t i = 0; i < sizeof(banned_phrases) / sizeof(banned_phrases[0]); ++i) {
            if (ci_contains_bounded(buf, nr, banned_phrases[i])) {
                ode_policy = 1;
                break;
            }
        }
        for (size_t i = 0; i < sizeof(quad_banned_phrases) / sizeof(quad_banned_phrases[0]); ++i) {
            if (ci_contains_bounded(buf, nr, quad_banned_phrases[i])) {
                quad_policy = 1;
                break;
            }
        }
        for (size_t i = 0; i < sizeof(fd_banned_phrases) / sizeof(fd_banned_phrases[0]); ++i) {
            if (ci_contains_bounded(buf, nr, fd_banned_phrases[i])) {
                fd_policy = 1;
                break;
            }
        }
        strip_comments(buf);
        int portability = 0, complex_type = 0, threads = 0, tmp_path = 0, sym_policy = 0, mach_macro = 0;
        /* <mach/error.h> of the Apple SDK defines these as macros (err_local broke the hosted bundle on macOS) */
        static const char *const mach_error_macros[] = {
            "err_none", "err_system", "err_sub", "err_get_system", "err_get_sub", "err_get_code", "err_kern", "err_us",
            "err_server", "err_ipc", "err_mach_ipc", "err_dipc", "err_local", "err_ipc_compat", "err_max_system",
            "system_emask", "sub_emask", "code_emask"
        };
        for (char *line = buf; *line; ) {
            portability |= includes(line, "strings.h");
            complex_type |= includes(line, "complex.h");
            threads |= includes(line, "threads.h");
            char *end = strchr(line, '\n');
            if (!end) break;
            line = end + 1;
        }
        /* Names are constrained in both API identifiers and runtime aliases. */
        if (strcmp(rel, "src/aim_legacy.c") != 0 && strcmp(rel, "include/aim/legacy.h") != 0 &&
            strcmp(rel, "src/aim_selector.c") != 0 && ci_contains_word(buf, strlen(buf), "qtaim")) {
            fprintf(stderr, "LINT NAMING: %s contains legacy identifier\n", path);
            ++errs;
        }
        const int is_ode_core = (strcmp(rel, "src/aim_ode.c") == 0);
        const int is_quad_core = (strcmp(rel, "src/aim_lebedev.c") == 0 ||
                                  strcmp(rel, "src/aim_quad.c") == 0 ||
                                  strcmp(rel, "src/aim_internal.h") == 0);
        for (const char *p = buf; *p;) {
            if (*p == '"' || *p == '\'') {
                char quote = *p++;
                if (quote == '"') {
                    if (strncmp(p, "/tmp/", 5) == 0) tmp_path = 1;
                    static const char *const old_flags[] = {
                        "cp.path_step\"", "--path-step\"", "scene.path_step\"", "--scene-path-step\""
                    };
                    for (size_t k = 0; k < sizeof(old_flags) / sizeof(old_flags[0]); ++k) {
                        if (strncmp(p, old_flags[k], strlen(old_flags[k])) == 0) ode_policy = 1;
                    }
                    static const char *const old_quad_exact[] = {
                        "--radial\"", "--lebedev\"",
                        "basin.ray_ntheta\"", "basin.ray_nphi\"",
                        "obs.aom_radial\"", "obs.aom_lebedev\"",
                        "obs.transition_radial\"", "obs.transition_lebedev\"",
                        "obs.magnetic_radial\"", "obs.magnetic_lebedev\"",
                        "eto.radial_points\"", "ion.np_u\"", "ion.np_th\""
                    };
                    for (size_t k = 0; k < sizeof(old_quad_exact) / sizeof(old_quad_exact[0]); ++k) {
                        if (strncmp(p, old_quad_exact[k], strlen(old_quad_exact[k])) == 0) quad_policy = 1;
                    }
                    static const char *const old_fd_flags[] = {
                        "fci.field_step\"", "--field-step\"",
                        "eto.b_step\"", "--b-step\""
                    };
                    for (size_t k = 0; k < sizeof(old_fd_flags) / sizeof(old_fd_flags[0]); ++k) {
                        if (strncmp(p, old_fd_flags[k], strlen(old_fd_flags[k])) == 0) fd_policy = 1;
                    }
                    static const char *const old_quad_prefix[] = {
                        "box_trapezoidal", "composite_midpoint"
                    };
                    for (size_t k = 0; k < sizeof(old_quad_prefix) / sizeof(old_quad_prefix[0]); ++k) {
                        if (strncmp(p, old_quad_prefix[k], strlen(old_quad_prefix[k])) == 0) quad_policy = 1;
                    }
                }
                while (*p && *p != quote) {
                    if (*p == '\\' && p[1]) ++p;
                    ++p;
                }
                if (*p) ++p;
            } else if (isalnum((unsigned char)*p) || *p == '_') {
                const char *start = p++;
                while (isalnum((unsigned char)*p) || *p == '_') ++p;
                size_t n = (size_t)(p - start);
                if ((n == 11 && memcmp(start, "strncasecmp", n) == 0) ||
                    (n == 10 && memcmp(start, "strcasecmp", n) == 0)) portability = 1;
                for (size_t k = 0; k < sizeof(mach_error_macros) / sizeof(mach_error_macros[0]); ++k) {
                    if (n == strlen(mach_error_macros[k]) && memcmp(start, mach_error_macros[k], n) == 0) mach_macro = 1;
                }
                if (n == 8 && memcmp(start, "_Complex", n) == 0) complex_type = 1;
                if (n == 10 && memcmp(start, "AIM_SYM_C1", n) == 0) {
                    const char *q = start;
                    while (q > buf && isspace((unsigned char)q[-1])) --q;
                    if (q > buf && q[-1] == '=' && !(q - buf >= 2 && (q[-2] == '=' || q[-2] == '!'))) {
                        sym_policy = 1;
                    }
                }
                if (n < 256u) {
                    char lower_id[256];
                    for (size_t i = 0; i < n; ++i) lower_id[i] = (char)tolower((unsigned char)start[i]);
                    lower_id[n] = '\0';
                    if (strcmp(lower_id, "step_bohr") == 0) ode_policy = 1;
                    size_t seg = 0;
                    for (size_t i = 0; i <= n; ++i) {
                        if (i == n || lower_id[i] == '_') {
                            if (i > seg && is_banned_ode_subtoken(lower_id + seg, i - seg)) ode_policy = 1;
                            seg = i + 1u;
                        }
                    }
                    if (!is_ode_core) {
                        static const char *const tableau_syms[] = {
                            "tsit_a", "tsit_b", "tsit_btilde",
                            "rodas_a", "rodas_c", "rodas_gamma"
                        };
                        for (size_t k = 0; k < sizeof(tableau_syms) / sizeof(tableau_syms[0]); ++k) {
                            if (str_eq_ci_or_underscore_suffix(lower_id, n, tableau_syms[k])) ode_tableau = 1;
                        }
                    }
                    static const char *const banned_quad_ids[] = {
                        "radial_n", "lebedev_n", "n_theta", "n_phi",
                        "n_rad", "n_grid_per_face", "box_trapezoidal_integral"
                    };
                    for (size_t k = 0; k < sizeof(banned_quad_ids) / sizeof(banned_quad_ids[0]); ++k) {
                        if (strcmp(lower_id, banned_quad_ids[k]) == 0) quad_policy = 1;
                    }
                    static const char *const banned_fd_ids[] = {
                        "field_step", "field_step_au", "b_step", "fd_step",
                        "finite_diff", "central_diff", "secant_deriv",
                        "aim_fci_series_c2",
                        "e_par_plus_ha", "e_par_minus_ha",
                        "e_perp_plus_ha", "e_perp_minus_ha"
                    };
                    for (size_t k = 0; k < sizeof(banned_fd_ids) / sizeof(banned_fd_ids[0]); ++k) {
                        if (strcmp(lower_id, banned_fd_ids[k]) == 0) fd_policy = 1;
                    }
                    if (!is_quad_core && strcmp(lower_id, "aim_lebedev_sphere") == 0) {
                        quad_policy = 1;
                    }
                }
            } else ++p;
        }
        if (ode_policy) {
            fprintf(stderr, "LINT ODE_POLICY: %s uses banned ODE stepper, legacy step flag, or fixed-step method\n",
                    path);
            ++errs;
        }
        if (ode_tableau) {
            fprintf(stderr, "LINT ODE_TABLEAU: %s defines ODE tableau symbols outside src/aim_ode.c\n", path);
            ++errs;
        }
        if (quad_policy) {
            fprintf(stderr,
                    "LINT QUAD_POLICY: %s uses banned fixed quadrature, fixed grid count, legacy quad flag, or unguarded aim_lebedev_sphere\n",
                    path);
            ++errs;
        }
        if (fd_policy) {
            fprintf(stderr,
                    "LINT FD_POLICY: %s uses banned runtime finite-difference step, identifier, or flag\n",
                    path);
            ++errs;
        }
        if (sym_policy) {
            fprintf(stderr, "LINT SYM_POLICY: %s hardcodes AIM_SYM_C1 assignment instead of AIM_SYM_MAXIMAL default\n",
                    path);
            ++errs;
        }
        if (portability) {
            fprintf(stderr, "LINT PORTABILITY: %s uses non-ISO strings.h functions\n", path);
            ++errs;
        }
        if (mach_macro) {
            fprintf(stderr, "LINT MACH_MACRO: %s uses an identifier that <mach/error.h> defines as a macro on macOS\n", path);
            ++errs;
        }
        if (complex_type) {
            fprintf(stderr, "LINT COMPLEX: %s uses _Complex or complex.h\n", path);
            ++errs;
        }
        if (threads) {
            fprintf(stderr, "LINT THREADS: %s uses threads.h\n", path);
            ++errs;
        }
        if (tmp_path) {
            fprintf(stderr, "LINT TMP_PATH: %s hardcodes /tmp/ in library/runtime code\n", path);
            ++errs;
        }
    }
    free(buf);
    return errs;
}

int main(int argc, char **argv)
{
    const char *root = (argc >= 2) ? argv[1] : ".";
    size_t errs = 0, checked = 0;
    for (size_t i = 0; i < sizeof(aim_tool_files) / sizeof(aim_tool_files[0]); ++i) {
        const char *rel = aim_tool_files[i];
        int strict = strncmp(rel, "src/", 4) == 0 || strncmp(rel, "include/", 8) == 0;
        char path[4096];
        int n = snprintf(path, sizeof(path), "%s/%s", root, rel);
        if (n < 0 || (size_t)n >= sizeof(path)) return 1;
        errs += (size_t)lint_file(path, rel, strict, &checked);
    }
    if (errs != 0) {
        fprintf(stderr, "FAIL: aim_lint reported %zu violations across %zu C/H files.\n", errs, checked);
        return 1;
    }
    printf("PASS: aim_lint checked %zu C/H files with 0 violations.\n", checked);
    return 0;
}
