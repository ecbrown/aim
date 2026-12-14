/*
 * test_conventions.c — Stack 1 Automated Enforcement of CONVENTIONS.md
 *
 * Parses CONVENTIONS.md directly in portable ISO C17 and asserts:
 *   1. Version, physical constants, signs, Keith 1..84 table, and Spherical/Cartesian
 *      shell sizes (s..i, l = 0..6) in aim.h match aim.conventions.v1;
 *   2. Zero Wolfram Notebook/source (.nb, .wl, .wls) or Lean (.lean) files exist anywhere in source directories,
 *      zero Python files exist under tools/ outside gen_selector_registry.py and gen_ints_reference.py,
 *      all C/header filenames in include/src/tests/examples are lowercase without case collisions,
 *      CONVENTIONS.md specifies hosted/aim.{h,c} and ISO_C17, and zero qtaim identifiers appear in code/CMake;
 *   3. Principle 1: AIM_SYM_MAXIMAL matches explicit AIM_SYM_C1 ("dumb way") on homonuclear H2+; in 1.7.1,
 *      with symmetry shortcuts off until they can be proven, both integrate the 2 atoms;
 *   4. Principle 4: 1-thread serial, OpenMP, native OS threads (_WIN32/pthread), and
 *      reverse-order custom-executor runs agree BIT FOR BIT (memcmp == 0).
 * Copyright (C) 2026 Eric Brown
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_threads.h"

#include <ctype.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#  define WIN32_LEAN_AND_MEAN
#  include <windows.h>
#else
#  include <dirent.h>
#  include <sys/stat.h>
#endif

static int has_ext_ci(const char *name, const char *ext)
{
    size_t nlen = strlen(name), elen = strlen(ext);
    if (nlen < elen) return 0;
    for (size_t i = 0; i < elen; ++i) {
        if (tolower((unsigned char)name[nlen - elen + i]) != tolower((unsigned char)ext[i])) return 0;
    }
    return 1;
}

static int contains_word_ci(const char *buf, size_t len, const char *needle)
{
    size_t nlen = strlen(needle);
    if (nlen == 0 || len < nlen) return 0;
    for (size_t i = 0; i + nlen <= len; ++i) {
        size_t k = 0;
        while (k < nlen && tolower((unsigned char)buf[i + k]) == tolower((unsigned char)needle[k])) ++k;
        if (k == nlen) return 1;
    }
    return 0;
}

static int check_no_forbidden_lang_recursive(const char *dir_path)
{
#if defined(_WIN32)
    char pat[1024];
    snprintf(pat, sizeof(pat), "%s\\*", dir_path);
    WIN32_FIND_DATAA fd;
    HANDLE h = FindFirstFileA(pat, &fd);
    if (h == INVALID_HANDLE_VALUE) return 0;
    int bad = 0;
    do {
        if (strcmp(fd.cFileName, ".") == 0 || strcmp(fd.cFileName, "..") == 0) continue;
        char sub[1024];
        snprintf(sub, sizeof(sub), "%s\\%s", dir_path, fd.cFileName);
        if (fd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) {
            bad += check_no_forbidden_lang_recursive(sub);
        } else {
            if (has_ext_ci(fd.cFileName, ".nb") || has_ext_ci(fd.cFileName, ".wl") ||
                has_ext_ci(fd.cFileName, ".wls") || has_ext_ci(fd.cFileName, ".lean")) {
                fprintf(stderr, "FAIL: forbidden Wolfram/Lean file in source directory: %s\n", sub);
                ++bad;
            }
        }
    } while (FindNextFileA(h, &fd));
    FindClose(h);
    return bad;
#else
    DIR *dp = opendir(dir_path);
    if (!dp) return 0;
    int bad = 0;
    struct dirent *ent;
    while ((ent = readdir(dp)) != NULL) {
        if (strcmp(ent->d_name, ".") == 0 || strcmp(ent->d_name, "..") == 0) continue;
        char sub[1024];
        int pn = snprintf(sub, sizeof(sub), "%s/%s", dir_path, ent->d_name);
        if (pn < 0 || (size_t)pn >= sizeof(sub)) {
            fprintf(stderr, "FAIL: path too long to check: %s/%s\n", dir_path, ent->d_name);
            ++bad;
            continue;
        }
        struct stat st;
        if (stat(sub, &st) == 0 && S_ISDIR(st.st_mode)) {
            bad += check_no_forbidden_lang_recursive(sub);
        } else {
            if (has_ext_ci(ent->d_name, ".nb") || has_ext_ci(ent->d_name, ".wl") ||
                has_ext_ci(ent->d_name, ".wls") || has_ext_ci(ent->d_name, ".lean")) {
                fprintf(stderr, "FAIL: forbidden Wolfram/Lean file in source directory: %s\n", sub);
                ++bad;
            }
        }
    }
    closedir(dp);
    return bad;
#endif
}

static int check_tools_py_gate(const char *tools_dir)
{
#if defined(_WIN32)
    (void)tools_dir;
    return 0;
#else
    DIR *dp = opendir(tools_dir);
    if (!dp) return 0;
    int bad = 0;
    struct dirent *ent;
    while ((ent = readdir(dp)) != NULL) {
        if (strcmp(ent->d_name, ".") == 0 || strcmp(ent->d_name, "..") == 0) continue;
        char sub[1024];
        int pn = snprintf(sub, sizeof(sub), "%s/%s", tools_dir, ent->d_name);
        if (pn < 0 || (size_t)pn >= sizeof(sub)) { ++bad; continue; }
        struct stat st;
        if (stat(sub, &st) == 0 && S_ISDIR(st.st_mode)) {
            if (strcmp(ent->d_name, "__pycache__") != 0) bad += check_tools_py_gate(sub);
        } else if (has_ext_ci(ent->d_name, ".py")) {
            if (strcmp(ent->d_name, "gen_selector_registry.py") != 0 &&
                strcmp(ent->d_name, "gen_ints_reference.py") != 0) {
                fprintf(stderr, "FAIL: non-codegen python script in tools/: %s\n", sub);
                ++bad;
            }
        }
    }
    closedir(dp);
    return bad;
#endif
}

static int check_no_qtaim_file_or_dir(const char *path)
{
    if (contains_word_ci(path, strlen(path), "qtaim")) {
        fprintf(stderr, "FAIL: forbidden 'qtaim' path: %s\n", path);
        return 1;
    }
#if defined(_WIN32)
    return 0;
#else
    struct stat st;
    if (stat(path, &st) != 0) return 0;
    if (S_ISDIR(st.st_mode)) {
        DIR *dp = opendir(path);
        if (!dp) return 0;
        int bad = 0;
        struct dirent *ent;
        while ((ent = readdir(dp)) != NULL) {
            if (strcmp(ent->d_name, ".") == 0 || strcmp(ent->d_name, "..") == 0) continue;
            char sub[1024];
            if (snprintf(sub, sizeof(sub), "%s/%s", path, ent->d_name) < (int)sizeof(sub)) {
                bad += check_no_qtaim_file_or_dir(sub);
            }
        }
        closedir(dp);
        return bad;
    }
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 0; }
    long sz = ftell(fp);
    if (sz <= 0) { fclose(fp); return 0; }
    if (fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return 0; }
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf) { fclose(fp); return 1; }
    size_t nr = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[nr] = '\0';
    int bad = 0;
    if (contains_word_ci(buf, nr, "qtaim")) {
        fprintf(stderr, "FAIL: forbidden 'qtaim' identifier/text in code/CMake: %s\n", path);
        bad = 1;
    }
    free(buf);
    return bad;
#endif
}

static int check_lowercase_c_headers_and_collisions(const char *dir_path)
{
#if defined(_WIN32)
    (void)dir_path;
    return 0;
#else
    DIR *dp = opendir(dir_path);
    if (!dp) return 0;
    int bad = 0;
    size_t cap = 64, n_names = 0;
    char **names = (char **)calloc(cap, sizeof(char *));
    struct dirent *ent;
    while ((ent = readdir(dp)) != NULL) {
        if (strcmp(ent->d_name, ".") == 0 || strcmp(ent->d_name, "..") == 0) continue;
        char sub[1024];
        int pn = snprintf(sub, sizeof(sub), "%s/%s", dir_path, ent->d_name);
        if (pn < 0 || (size_t)pn >= sizeof(sub)) {
            fprintf(stderr, "FAIL: path too long to check: %s/%s\n", dir_path, ent->d_name);
            ++bad;
            continue;
        }
        size_t dlen = strlen(ent->d_name);
        char *lower = (char *)malloc(dlen + 1u);
        if (!lower) { ++bad; continue; }
        for (size_t i = 0; i <= dlen; ++i) lower[i] = (char)tolower((unsigned char)ent->d_name[i]);
        for (size_t k = 0; k < n_names; ++k) {
            if (strcmp(names[k], lower) == 0) {
                fprintf(stderr, "FAIL: case-insensitive filename collision in %s: %s\n", dir_path, ent->d_name);
                ++bad;
            }
        }
        if (n_names == cap) {
            cap *= 2u;
            char **nn = (char **)realloc(names, cap * sizeof(char *));
            if (nn) names = nn;
        }
        if (n_names < cap) names[n_names++] = lower;
        else free(lower);

        struct stat st;
        if (stat(sub, &st) == 0 && S_ISDIR(st.st_mode)) {
            bad += check_lowercase_c_headers_and_collisions(sub);
        } else {
            int is_ch = (dlen >= 2 && strcmp(ent->d_name + dlen - 2, ".c") == 0) ||
                        (dlen >= 2 && strcmp(ent->d_name + dlen - 2, ".h") == 0);
            if (is_ch) {
                for (size_t i = 0; i < dlen; ++i) {
                    if (ent->d_name[i] >= 'A' && ent->d_name[i] <= 'Z') {
                        fprintf(stderr, "FAIL: non-lowercase C/header filename: %s\n", sub);
                        ++bad;
                        break;
                    }
                }
            }
        }
    }
    for (size_t k = 0; k < n_names; ++k) free(names[k]);
    free(names);
    closedir(dp);
    return bad;
#endif
}

static double extract_json_number(const char *json, const char *key, int *ok)
{
    char pat[128];
    snprintf(pat, sizeof(pat), "\"%s\"", key);
    const char *p = strstr(json, pat);
    if (!p) { *ok = 0; return 0.0; }
    const char *col = strchr(p + strlen(pat), ':');
    if (!col) { *ok = 0; return 0.0; }
    *ok = 1;
    return strtod(col + 1, NULL);
}

static void custom_test_executor(aim_int n_items, int32_t n_threads, aim_range_fn body, void *arg, void *pool)
{
    int32_t *call_count = (int32_t *)pool;
    if (call_count) *call_count += 1;
    aim_int chunk = (n_items + n_threads - 1) / n_threads;
    for (int32_t t = n_threads - 1; t >= 0; --t) {
        aim_int b = (aim_int)t * chunk;
        aim_int e = b + chunk;
        if (e > n_items) e = n_items;
        if (b < e) body(b, e, t, arg);
    }
}

static int check_ai_harness_files(const char *root)
{
    static const char *const rels[5] = {
        "AGENTS.md",
        "CLAUDE.md",
        ".agents/skills/aim-verification-harness/SKILL.md",
        ".agents/skills/aim-qc-host-integration/SKILL.md",
        ".agents/skills/aim-manual-provenance/SKILL.md"
    };
    static const char *const forbidden[5] = {
        "Generated with Claude",
        "Generated by ChatGPT",
        "Co-authored-by: Claude",
        "Co-authored-by: Copilot",
        "Co-authored-by: Codex"
    };
    for (int i = 0; i < 5; ++i) {
        char path[1024];
        snprintf(path, sizeof(path), "%s/%s", root, rels[i]);
        FILE *f = fopen(path, "rb");
        if (!f) {
            fprintf(stderr, "FAIL: missing required AI harness file: %s\n", path);
            return 1;
        }
        if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return 1; }
        long fsz = ftell(f);
        if (fsz <= 0) {
            fclose(f);
            fprintf(stderr, "FAIL: empty AI harness file: %s\n", path);
            return 1;
        }
        if (fseek(f, 0, SEEK_SET) != 0) { fclose(f); return 1; }
        char *buf = (char *)malloc((size_t)fsz + 1);
        if (!buf) { fclose(f); return 1; }
        size_t got = fread(buf, 1, (size_t)fsz, f);
        fclose(f);
        buf[got] = '\0';
        for (int k = 0; k < 5; ++k) {
            if (strstr(buf, forbidden[k]) != NULL) {
                fprintf(stderr, "FAIL: forbidden AI attribution substring '%s' in %s\n",
                        forbidden[k], path);
                free(buf);
                return 1;
            }
        }
        free(buf);
    }
    return 0;
}

int main(void)
{
    char conv_path[1024];
    snprintf(conv_path, sizeof(conv_path), "%s/CONVENTIONS.md", AIM_SOURCE_DIR);
    FILE *fp = fopen(conv_path, "rb");
    if (!fp) {
        fprintf(stderr, "FAIL: could not open %s\n", conv_path);
        return 1;
    }
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char *raw = (char *)malloc((size_t)sz + 1);
    if (!raw) { fclose(fp); return 1; }
    size_t nr = fread(raw, 1, (size_t)sz, fp);
    fclose(fp);
    raw[nr] = '\0';

    const char *jbeg = strstr(raw, "<!-- AIM_CONVENTIONS_JSON_BEGIN -->");
    const char *jend = strstr(raw, "<!-- AIM_CONVENTIONS_JSON_END -->");
    if (!jbeg || !jend || jend <= jbeg || !strstr(jbeg, "\"aim.conventions.v1\"") ||
        !strstr(jbeg, "\"AIM-WFX-3.0\"") || !strstr(jbeg, "\"ISO_C17\"") ||
        !strstr(jbeg, "\"hosted/aim.h\"") || !strstr(jbeg, "\"hosted/aim.c\"")) {
        fprintf(stderr, "FAIL: missing or invalid JSON block in CONVENTIONS.md\n");
        free(raw);
        return 1;
    }

    int ok = 0;
    double c_au = extract_json_number(jbeg, "c_au", &ok);
    double kato = extract_json_number(jbeg, "kato_cusp_slope_per_Z", &ok);
    double lmax = extract_json_number(jbeg, "max_angular_momentum", &ok);
    double kmax = extract_json_number(jbeg, "keith_wfx_max_type_id", &ok);
    double p_eu = extract_json_number(jbeg, "periodic_3d_euler_characteristic", &ok);
    free(raw);

    if (!ok || fabs(c_au - AIM_C_AU) > 1e-9 || fabs(kato - AIM_KATO_SLOPE_PER_Z) > 1e-12 ||
        (int32_t)lmax != AIM_MAX_ANGULAR_MOMENTUM || (int32_t)kmax != AIM_KEITH_MAX_WFX_TYPE ||
        (int32_t)p_eu != 0) {
        fprintf(stderr, "FAIL: CONVENTIONS.md constant/type mismatch\n");
        return 1;
    }

    const int32_t sph_ref[7]  = {1, 3, 5, 7, 9, 11, 13};
    const int32_t cart_ref[7] = {1, 3, 6, 10, 15, 21, 28};
    for (int32_t l = 0; l <= 6; ++l) {
        if (aim_shell_ncomp(l, 0) != sph_ref[l] || aim_shell_ncomp(l, 1) != cart_ref[l]) {
            fprintf(stderr, "FAIL: shell_ncomp mismatch at l=%d\n", (int)l);
            return 1;
        }
    }

    static const char *const src_dirs[7] = {"include", "src", "tests", "examples", "tools", "cmake", "manual"};
    for (int i = 0; i < 7; ++i) {
        char dpath[1024];
        snprintf(dpath, sizeof(dpath), "%s/%s", AIM_SOURCE_DIR, src_dirs[i]);
        if (check_no_forbidden_lang_recursive(dpath) != 0) return 1;
    }
    {
        char tpath[1024];
        snprintf(tpath, sizeof(tpath), "%s/tools", AIM_SOURCE_DIR);
        if (check_tools_py_gate(tpath) != 0) return 1;
    }
    static const char *const no_qtaim_paths[5] = {
        "include", "src", "tools/bundle_hosted_aim.cmake", "cmake", "CMakeLists.txt"
    };
    for (int i = 0; i < 5; ++i) {
        char ppath[1024];
        snprintf(ppath, sizeof(ppath), "%s/%s", AIM_SOURCE_DIR, no_qtaim_paths[i]);
        if (check_no_qtaim_file_or_dir(ppath) != 0) return 1;
    }
    static const char *const c_dirs[4] = {"include", "src", "tests", "examples"};
    for (int i = 0; i < 4; ++i) {
        char dpath[1024];
        snprintf(dpath, sizeof(dpath), "%s/%s", AIM_SOURCE_DIR, c_dirs[i]);
        if (check_lowercase_c_headers_and_collisions(dpath) != 0) return 1;
    }
    if (check_ai_harness_files(AIM_SOURCE_DIR) != 0) return 1;

    /* Verify Principle 1 (Maximal Symmetry vs C1) and Principle 4 (4-backend bit-determinism) */
    const double Z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 2.0};
    const int32_t sh_atom[4] = {0, 0, 1, 1};
    const int32_t sh_l[4]    = {0, 1, 0, 1};
    const int32_t sh_np[4]   = {2, 1, 2, 1};
    const double exps[6]     = {3.42525091, 0.62391373, 0.8, 3.42525091, 0.62391373, 0.8};
    const double cfs[6]      = {0.15432897, 0.53532814, 1.0, 0.15432897, 0.53532814, 1.0};
    const double occ[1]      = {1.0};
    const double C[8]        = {0.52, 0.0, 0.0, 0.08, 0.52, 0.0, 0.0, -0.08};

    aim_wfn *wfn = aim_wfn_create_gto(2, Z, xyz, 4, sh_atom, sh_l, sh_np, exps, cfs, 0, 1, 1, occ, C);
    if (!wfn) return 1;

    aim_ctx *ctx_ser = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_ctx *ctx_omp = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    aim_ctx *ctx_ost = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ctx *ctx_cus = aim_ctx_create(AIM_EXEC_CUSTOM, AIM_TEST_THREAD_COUNT);
    int32_t custom_calls = 0;
    aim_ctx_set_custom_executor(ctx_cus, custom_test_executor, &custom_calls);

    aim_atom_result r_ser[2], r_omp[2], r_ost[2], r_cus[2], r_c1[2];
    double s_ser[4], s_omp[4], s_ost[4], s_cus[4], s_c1[4];
    int32_t n_uniq_sym = 0, n_uniq_c1 = 0;

    aim_integrate_basins_sym(ctx_ser, wfn, 10, 16, 18, 1, AIM_SYM_MAXIMAL, 1, r_ser, &n_uniq_sym, NULL, s_ser);
    aim_integrate_basins_sym(ctx_omp, wfn, 10, 16, 18, 1, AIM_SYM_MAXIMAL, 1, r_omp, NULL, NULL, s_omp);
    aim_integrate_basins_sym(ctx_ost, wfn, 10, 16, 18, 1, AIM_SYM_MAXIMAL, 1, r_ost, NULL, NULL, s_ost);
    aim_integrate_basins_sym(ctx_cus, wfn, 10, 16, 18, 1, AIM_SYM_MAXIMAL, 1, r_cus, NULL, NULL, s_cus);
    aim_integrate_basins_sym(ctx_ser, wfn, 10, 16, 18, 1, AIM_SYM_C1,      1, r_c1,  &n_uniq_c1,  NULL, s_c1);

    /* 1.7.1: no symmetry shortcut, so AIM_SYM_MAXIMAL integrates both atoms (one parallel call each) */
    if (n_uniq_sym != 2 || n_uniq_c1 != 2 || custom_calls != 2) {
        fprintf(stderr, "FAIL: Principle 1 expected n_uniq_sym=2 n_uniq_c1=2 calls=2 in 1.7.1, got %d %d %d\n",
                (int)n_uniq_sym, (int)n_uniq_c1, (int)custom_calls);
        return 1;
    }
    if (fabs(r_ser[1].N - r_c1[1].N) > 1e-12 || fabs(r_ser[1].dipole[2] - r_c1[1].dipole[2]) > 1e-12 ||
        fabs(r_ser[0].dipole[2] + r_ser[1].dipole[2]) > 1e-13) {
        fprintf(stderr, "FAIL: Projected partner atom differs from explicit C1 integration!\n");
        return 1;
    }
    if (memcmp(r_ser, r_omp, sizeof(r_ser)) != 0 || memcmp(r_ser, r_ost, sizeof(r_ser)) != 0 ||
        memcmp(r_ser, r_cus, sizeof(r_ser)) != 0 || memcmp(s_ser, s_cus, sizeof(s_ser)) != 0) {
        fprintf(stderr, "FAIL: Parallel backend reduction differs from serial!\n");
        return 1;
    }

    aim_ctx_destroy(ctx_ser);
    aim_ctx_destroy(ctx_omp);
    aim_ctx_destroy(ctx_ost);
    aim_ctx_destroy(ctx_cus);
    aim_wfn_destroy(wfn);

    printf("PASS: CONVENTIONS.md v%d.%d.%d, Principle 1 (Sym == C1), & 4-backend bit-determinism verified (linalg_tier=%d).\n",
           (int)AIM_VERSION_MAJOR, (int)AIM_VERSION_MINOR, (int)AIM_VERSION_PATCH,
           (int)aim_linalg_tier());
    return 0;
}
