/*
 * test_loader.c — what the wavefunction loader may and may not turn into numbers: four-component files are refused,
 * and BIE exchange is computed only where the data determine the pair density.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_4c_he_2e_fixture.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int n_fail = 0;

#define CHECK(cond, ...)                                  \
    do {                                                  \
        if (!(cond)) {                                    \
            ++n_fail;                                     \
            fprintf(stderr, "FAIL (line %d): ", __LINE__); \
            fprintf(stderr, __VA_ARGS__);                 \
            fprintf(stderr, "\n");                        \
        }                                                 \
    } while (0)

static char *read_all(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    fseek(fp, 0, SEEK_END);
    long n = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char *s = (char *)calloc((size_t)n + 1, 1);
    if (s && fread(s, 1, (size_t)n, fp) != (size_t)n) { free(s); s = NULL; }
    fclose(fp);
    return s;
}

/* Copy of the file text with [from, to] replaced (to == NULL: only from) and tail appended; loads the copy */
/* The text without its standalone <Speed of Light au> block. A WFX that aim writes always records the speed of light it
 * used (CONVENTIONS.md Section 3.2), and a test that appends a Hamiltonian header with a speed of its own must not leave
 * the recorded one beside it: two declarations of c have to agree. */
static char *without_speed_tag(const char *text)
{
    const char *open_tag = "<Speed of Light au>", *close_tag = "</Speed of Light au>\n";
    char *out = (char *)malloc(strlen(text) + 1u);
    if (!out) return NULL;
    const char *a = strstr(text, open_tag);
    const char *b = a ? strstr(a, close_tag) : NULL;
    if (a && b) {
        size_t head = (size_t)(a - text);
        memcpy(out, text, head);
        strcpy(out + head, b + strlen(close_tag));
    } else {
        strcpy(out, text);
    }
    return out;
}

static aim_wfn *load_edit(const char *text_in, const char *from, const char *to, const char *repl, const char *tail,
                            int32_t *status)
{
    const char *path = AIM_BINARY_DIR "/test_loader_edit.wfx";
    FILE *fp = fopen(path, "wb");
    if (!fp) return NULL;
    char *own = (tail && strstr(tail, "<Relativistic Hamiltonian>")) ? without_speed_tag(text_in) : NULL;
    const char *text = own ? own : text_in;
    const char *a = from ? strstr(text, from) : NULL;
    if (from && !a) {
        fclose(fp);
        free(own);
        CHECK(0, "marker %s not in file", from);
        return NULL;
    }
    if (a) {
        const char *b = to ? strstr(a, to) : a;
        b += strlen(to ? to : from);
        fwrite(text, 1, (size_t)(a - text), fp);
        fputs(repl, fp);
        fputs(b, fp);
    } else {
        fputs(text, fp);
    }
    if (tail) fputs(tail, fp);
    fclose(fp);
    free(own);
    return aim_wfn_load_wfx(path, status);
}

static void test_wfx_state_identity(aim_ctx *ctx, const char *base_text);
static char *with_extended_state_blocks_n(const char *text, int32_t n_mo, const char *blocks);

static int32_t write_text_file(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return AIM_ERR_IO;
    size_t len = strlen(text);
    size_t written = fwrite(text, 1, len, fp);
    int close_status = fclose(fp);
    return (written == len && close_status == 0) ? AIM_OK : AIM_ERR_IO;
}

static char *replace_text_once(const char *text, const char *from, const char *to)
{
    if (!text || !from || !*from || !to) return NULL;
    const char *where = strstr(text, from);
    if (!where) return NULL;
    size_t prefix = (size_t)(where - text), from_len = strlen(from), to_len = strlen(to);
    size_t suffix = strlen(where + from_len);
    if (prefix > SIZE_MAX - to_len || prefix + to_len > SIZE_MAX - suffix - 1) return NULL;
    char *out = (char *)malloc(prefix + to_len + suffix + 1);
    if (!out) return NULL;
    memcpy(out, text, prefix);
    memcpy(out + prefix, to, to_len);
    memcpy(out + prefix + to_len, where + from_len, suffix + 1);
    return out;
}

static const char IMAGINARY_D_WFX[] =
    "<Number of Nuclei>\n1\n</Number of Nuclei>\n"
    "<Number of Primitives>\n2\n</Number of Primitives>\n"
    "<Number of Electrons>\n1\n</Number of Electrons>\n"
    "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n"
    "<Nuclear Cartesian Coordinates>\n0 0 0\n</Nuclear Cartesian Coordinates>\n"
    "<Primitive Centers>\n1 1\n</Primitive Centers>\n"
    "<Primitive Types>\n1 2\n</Primitive Types>\n"
    "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n"
    "<Relativistic 4c and X2C Spinor Blocks>\n"
    "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n"
    "<Small Component Primitive Count>\n1\n</Small Component Primitive Count>\n"
    "</Relativistic 4c and X2C Spinor Blocks>\n"
    "<Small Component Primitive Centers>\n1\n</Small Component Primitive Centers>\n"
    "<Small Component Primitive Types>\n1\n</Small Component Primitive Types>\n"
    "<Small Component Primitive Exponents>\n1.0\n</Small Component Primitive Exponents>\n"
    "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
    "<Quaternion Kramers Spinor Basis>\n"
    "<Spinor Number>\n1\n</Spinor Number>\n"
    "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n1 0 0 0 0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "<Spinor Number>\n2\n</Spinor Number>\n"
    "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0 0 1 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "</Quaternion Kramers Spinor Basis>\n"
    "<Kramers State Specific Spinor 1-RDMs>\n"
    "<KRDM Block>\n1 IMAG_TEST 2\n"
    "<Real Part>\n0.5 0.3 0.3 0.5\n</Real Part>\n"
    "<Imag Part>\n0 0.2 -0.2 0\n</Imag Part>\n"
    "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
    "<COSCI TRDM Density Provenance>\n"
    "density_kind IMAG_TEST\nwfx_state 1\nstate_root 1\nstate_symmetry 1\n"
    "</COSCI TRDM Density Provenance>\n";

static void test_4c_imaginary_density_oracle(void)
{
    const char *path = AIM_BINARY_DIR "/test_loader_4c_imaginary.wfx";
    CHECK(write_text_file(path, IMAGINARY_D_WFX) == AIM_OK, "write synthetic complex 4C WFX fixture");
    int32_t st = 0;
    aim_wfn *scalar = aim_wfn_load_wfx(path, &st);
    CHECK(!scalar && st == AIM_ERR_UNSUPPORTED,
          "ordinary scalar loader retains explicit 4C unsupported guard (handle %p status %d)",
          (void *)scalar, (int)st);
    aim_wfn_destroy(scalar);

    aim_wfx_4c_density *density = aim_wfx_4c_density_load_state(path, 2, "IMAG_TEST", &st);
    CHECK(!density && st == AIM_ERR_UNSUPPORTED,
          "synthetic missing ordinal is refused without selecting another state (status %d)", (int)st);
    aim_wfx_4c_density_destroy(density);
    density = aim_wfx_4c_density_load_state(path, 1, "OTHER_KIND", &st);
    CHECK(!density && st == AIM_ERR_UNSUPPORTED,
          "synthetic missing density kind is refused without scalar fallback (status %d)", (int)st);
    aim_wfx_4c_density_destroy(density);
    density = aim_wfx_4c_density_load_state(path, 1, "IMAG_TEST", &st);
    CHECK(density && st == AIM_OK, "load synthetic complex 4C selected state (status %d)", (int)st);
    if (density) {
        int32_t ordinal = 0, root = 0, symmetry = 0;
        double electrons = 0.0, trace = 0.0;
        char kind[64] = {0};
        st = aim_wfx_4c_density_get_state(density, &ordinal, kind, (int32_t)sizeof(kind),
                                            &root, &symmetry, &electrons, &trace);
        CHECK(st == AIM_OK && ordinal == 1 && strcmp(kind, "IMAG_TEST") == 0 && root == 1 && symmetry == 1 &&
              fabs(electrons - 1.0) < 1e-14 && fabs(trace - 1.0) < 1e-14,
              "synthetic selected-state identity includes ordinal/kind/root/symmetry/N/trace (status %d)", (int)st);

        const double point[3] = {0.3, 0.2, 0.1};
        double rho = 0.0, grad[3] = {0.0}, hess[9] = {0.0};
        st = aim_wfx_4c_density_eval_point(density, point, 2, &rho, grad, hess);
        double r2 = point[0] * point[0] + point[1] * point[1] + point[2] * point[2];
        double gaussian2 = exp(-2.0 * r2);
        double expected = gaussian2 * (0.5 * (1.0 + point[0] * point[0]) - 0.4 * point[0]);
        double conjugated_D = gaussian2 * (0.5 * (1.0 + point[0] * point[0]) + 0.4 * point[0]);
        CHECK(st == AIM_OK && fabs(rho - expected) < 2e-15,
              "nonzero imaginary D off-diagonal contributes with direct complex convention: rho %.17g expected %.17g",
              rho, expected);
        CHECK(fabs(rho - conjugated_D) > 0.1,
              "imaginary-D oracle materially distinguishes conjugated/transposed selected density: rho %.17g alternate %.17g",
              rho, conjugated_D);
        aim_wfx_4c_density_destroy(density);
    }

    char *pair_alias = replace_text_once(IMAGINARY_D_WFX,
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>",
        "<Kramers Pair Spinor Count>\n1\n</Kramers Pair Spinor Count>");
    CHECK(pair_alias != NULL, "construct historical Kramers-pair-count spelling fixture");
    if (pair_alias) {
        const char *alias_path = AIM_BINARY_DIR "/test_loader_4c_pair_count_alias.wfx";
        CHECK(write_text_file(alias_path, pair_alias) == AIM_OK, "write Kramers-pair-count alias fixture");
        density = aim_wfx_4c_density_load_state(alias_path, 1, "IMAG_TEST", &st);
        CHECK(density && st == AIM_OK,
              "historical Kramers Pair Spinor Count spelling remains supported (status %d)", (int)st);
        aim_wfx_4c_density_destroy(density);
        free(pair_alias);
    }

    char *consistent_counts = replace_text_once(IMAGINARY_D_WFX,
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>",
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
        "<Kramers Pair Spinor Count>\n1\n</Kramers Pair Spinor Count>");
    CHECK(consistent_counts != NULL, "construct consistent dual Kramers spinor-count fixture");
    if (consistent_counts) {
        const char *consistent_path = AIM_BINARY_DIR "/test_loader_4c_consistent_count_aliases.wfx";
        CHECK(write_text_file(consistent_path, consistent_counts) == AIM_OK,
              "write consistent dual-count fixture");
        density = aim_wfx_4c_density_load_state(consistent_path, 1, "IMAG_TEST", &st);
        CHECK(density && st == AIM_OK,
              "consistent simultaneous spinor and pair counts remain supported (status %d)", (int)st);
        aim_wfx_4c_density_destroy(density);

        char *conflict = replace_text_once(consistent_counts,
            "<Kramers Pair Spinor Count>\n1\n</Kramers Pair Spinor Count>",
            "<Kramers Pair Spinor Count>\n2\n</Kramers Pair Spinor Count>");
        CHECK(conflict != NULL, "construct inconsistent dual Kramers spinor-count fixture");
        if (conflict) {
            const char *bad_path = AIM_BINARY_DIR "/test_loader_4c_conflicting_count_aliases.wfx";
            CHECK(write_text_file(bad_path, conflict) == AIM_OK, "write conflicting spinor-count fixture");
            density = aim_wfx_4c_density_load_state(bad_path, 1, "IMAG_TEST", &st);
            CHECK(!density && st == AIM_ERR_PARSE,
                  "inconsistent simultaneous Kramers counts are rejected (status %d)", (int)st);
            aim_wfx_4c_density_destroy(density);
            free(conflict);
        }
        free(consistent_counts);
    }

    char *duplicate_count = replace_text_once(IMAGINARY_D_WFX,
        "</Kramers Spinor Count>",
        "</Kramers Spinor Count>\n<Kramers Spinor Count>\n2\n</Kramers Spinor Count>");
    CHECK(duplicate_count != NULL, "construct duplicated Kramers spinor-count fixture");
    if (duplicate_count) {
        const char *bad_path = AIM_BINARY_DIR "/test_loader_4c_duplicate_spinor_count.wfx";
        CHECK(write_text_file(bad_path, duplicate_count) == AIM_OK, "write duplicate spinor-count fixture");
        density = aim_wfx_4c_density_load_state(bad_path, 1, "IMAG_TEST", &st);
        CHECK(!density && st == AIM_ERR_PARSE,
              "duplicate direct Kramers spinor-count tags are rejected (status %d)", (int)st);
        aim_wfx_4c_density_destroy(density);
        free(duplicate_count);
    }

    char *duplicate = replace_text_once(IMAGINARY_D_WFX, "density_kind IMAG_TEST\n",
                                        "density_kind IMAG_TEST\ndensity_kind OTHER_KIND\n");
    CHECK(duplicate != NULL, "construct duplicate density_kind provenance regression");
    if (duplicate) {
        const char *bad_path = AIM_BINARY_DIR "/test_loader_4c_duplicate_kind.wfx";
        CHECK(write_text_file(bad_path, duplicate) == AIM_OK, "write duplicate provenance fixture");
        density = aim_wfx_4c_density_load_state(bad_path, 1, "IMAG_TEST", &st);
        CHECK(!density && st == AIM_ERR_PARSE,
              "duplicate density_kind metadata is a parse error, not a last-wins identity (status %d)", (int)st);
        aim_wfx_4c_density_destroy(density);
        free(duplicate);
    }

    char *large_count = replace_text_once(IMAGINARY_D_WFX,
        "<Number of Primitives>\n2\n</Number of Primitives>",
        "<Number of Primitives>\n23000\n</Number of Primitives>");
    CHECK(large_count != NULL, "construct oversized claimed primitive-count regression");
    if (large_count) {
        size_t base_len = strlen(large_count), padding_len = 24000;
        char *padded = (char *)malloc(base_len + padding_len + 1);
        CHECK(padded != NULL, "allocate padded short-payload regression fixture");
        if (padded) {
            memcpy(padded, large_count, base_len);
            memset(padded + base_len, 'x', padding_len);
            padded[base_len + padding_len] = '\0';
            const char *bad_path = AIM_BINARY_DIR "/test_loader_4c_short_count_payload.wfx";
            CHECK(write_text_file(bad_path, padded) == AIM_OK, "write oversized-count short-payload fixture");
            density = aim_wfx_4c_density_load_state(bad_path, 1, "IMAG_TEST", &st);
            CHECK(!density && st == AIM_ERR_PARSE,
                  "claimed 23000 basis functions with only two coefficients is rejected before count-sized allocation (status %d)",
                  (int)st);
            aim_wfx_4c_density_destroy(density);
            free(padded);
        }
        free(large_count);
    }
}

/* Two normalized s Gaussians at z = +/-1, each occupied once in a different spin channel. */
static void test_large_only_spinor_operators(aim_ctx *ctx)
{
    const double pi = 3.14159265358979323846;
    const double norm = pow(2.0 / pi, 0.75);
    char body[2048];
    snprintf(body, sizeof(body),
        "<Number of Nuclei>2</Number of Nuclei>\n<Number of Electrons>2</Number of Electrons>\n"
        "<Number of Primitives>2</Number of Primitives>\n<Nuclear Charges>1 1</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>0 0 -1 0 0 1</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>1 2</Primitive Centers>\n<Primitive Types>1 1</Primitive Types>\n"
        "<Primitive Exponents>1 1</Primitive Exponents>\n<Relativistic Hamiltonian>2C-X2C</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>0</Small Component Primitive Count>\n<Kramers Spinor Count>2</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n<Spinor Number>1</Spinor Number>\n1 1 -0.5 10D-1 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>%.17g 0 0 0 0 0 0 0</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>2</Spinor Number>\n1 -1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>0 0 0 0 0 0 %.17g 0</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n", norm, norm);
    const char *path = AIM_BINARY_DIR "/test_loader_large_only.wfx";
    CHECK(write_text_file(path, body) == AIM_OK, "write large-component spinor fixture");
    int32_t status;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d && status == AIM_OK, "load large-component spinor fixture, status %d", (int)status);
    if (d) {
        double n, t, vne, dipole[3], energy;
        double expected_vne = -4.0 * sqrt(2.0 / pi) - erf(2.0 * sqrt(2.0));
        CHECK(aim_4c_mol_ref_1e(ctx, d, &n, &t, &vne, dipole) == AIM_OK &&
              fabs(n - 2.0) < 1e-12 && fabs(vne - expected_vne) < 1e-12 && fabs(dipole[2]) < 1e-12 &&
              isnan(t), "large-component N %.12f, Vne %.12f, T %.12f", n, vne, t);
        aim_kinetic_eval_fn eval = NULL;
        aim_int scratch = 0;
        aim_4c_atom_bie atoms[2];
        CHECK(aim_wfx_4c_density_as_kinetic_source(d, &eval, &scratch) == AIM_ERR_UNSUPPORTED && !eval,
              "large-component state cannot supply the Dirac kinetic callback");
        double pos[3] = {0}, j[3];
        aim_4c_ias_flux_result flux;
        CHECK(aim_wfx_4c_density_eval_current(d, pos, j) == AIM_ERR_UNSUPPORTED &&
              aim_wfx_4c_density_eval_current_batch(ctx, d, 1, pos, j) == AIM_ERR_UNSUPPORTED &&
              aim_wfx_4c_ias_current_flux(ctx, d, 0, 1, 1.0, 8, 8, &flux) == AIM_ERR_UNSUPPORTED,
              "large-component state cannot supply a Dirac current or its flux");
        CHECK(aim_wfx_4c_bie(ctx, d, NULL, 2, atoms, NULL, NULL) == AIM_ERR_UNSUPPORTED &&
              aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &energy) == AIM_ERR_UNSUPPORTED && isnan(energy),
              "large-component state cannot supply the Dirac Hamiltonian expectation");
        aim_wfx_4c_density_destroy(d);
    }
    const char *bad_occupations[] = {"1.0junk", "1.000000001", "0.999"};
    for (size_t i = 0; i < sizeof(bad_occupations) / sizeof(bad_occupations[0]); ++i) {
        char *bad = replace_text_once(body, "10D-1", bad_occupations[i]);
        CHECK(bad && write_text_file(path, bad) == AIM_OK, "write invalid spinor occupation %s", bad_occupations[i]);
        if (bad) {
            d = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
            CHECK(!d && status == AIM_ERR_PARSE, "refuse invalid spinor occupation %s", bad_occupations[i]);
            aim_wfx_4c_density_destroy(d);
            free(bad);
        }
    }
    remove(path);
}

static void test_4c_nuclear_repulsion(aim_ctx *ctx)
{
    /* Empty electronic sector isolates the classical nucleus-nucleus energy.
     * Deliberately diffuse nuclear densities distinguish the two operators. */
    static const struct { double radius, charge; int32_t status; double energy; } cases[] = {
        {2.0, 2.0, AIM_OK, 1.0}, {0.0, 2.0, AIM_ERR_RANGE, 0.0}, {0.0, 0.0, AIM_OK, 0.0}
    };
    const char *path = AIM_BINARY_DIR "/test_loader_4c_nuclear_repulsion.wfx";
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        char body[2048];
        snprintf(body, sizeof(body),
            "<Number of Nuclei>2</Number of Nuclei>\n<Number of Electrons>0</Number of Electrons>\n"
            "<Number of Primitives>1</Number of Primitives>\n<Nuclear Charges>1 %g</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>0 0 0 0 0 %g</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>1</Primitive Centers><Primitive Types>1</Primitive Types>\n"
            "<Primitive Exponents>1</Primitive Exponents>\n<Relativistic Hamiltonian>4C-DC</Relativistic Hamiltonian>\n"
            "<Nuclear Charge Distribution>GAUSSIAN</Nuclear Charge Distribution>\n"
            "<Nuclear Gaussian Exponents>0.01 0.04</Nuclear Gaussian Exponents>\n"
            "<Small Component Primitive Count>1</Small Component Primitive Count>\n"
            "<Small Component Primitive Centers>1</Small Component Primitive Centers>\n"
            "<Small Component Primitive Types>1</Small Component Primitive Types>\n"
            "<Small Component Primitive Exponents>1</Small Component Primitive Exponents>\n"
            "<Kramers Spinor Count>1</Kramers Spinor Count>\n<Quaternion Kramers Spinor Basis>\n"
            "<Spinor Number>1</Spinor Number>\n1 1 -0.5 0 -1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>1 0 0 0</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>0 0 0 0</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "</Quaternion Kramers Spinor Basis>\n", cases[i].charge, cases[i].radius);
        int32_t status;
        CHECK(write_text_file(path, body) == AIM_OK, "write finite nuclei %zu", i);
        aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
        CHECK(d && status == AIM_OK, "load finite nuclei %zu, status %d", i, (int)status);
        if (!d) continue;
        double e;
        status = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &e);
        CHECK(status == cases[i].status && (status == AIM_OK ? e == cases[i].energy : isnan(e)),
              "nuclear energy %zu, status %d E %.12f", i, (int)status, e);
        aim_4c_atom_bie atoms[2];
        aim_4c_bie_report rep;
        status = aim_wfx_4c_bie(ctx, d, NULL, 2, atoms, NULL, &rep);
        CHECK(status == cases[i].status && (status != AIM_OK || rep.sum_V_nn == cases[i].energy),
              "regional nuclear repulsion %zu, status %d", i, (int)status);
        aim_wfx_4c_density_destroy(d);
    }
    remove(path);
}

/* TODO (a later release): the fixture is absent (the DIRAC export of Li2, state COSCI_GOSCIP_UNRELAXED, ordinal 1, named by
 * AIM_TEST_4C_LI2_WFX; it is not in tests/data), so in 0.0.2 this case is Skipped wherever it runs. Supply the file and
 * let it run, or delete the case (CMakeLists.txt, c_loader_4c_li2) and this function. */
static void test_4c_selected_density(void)
{
    const char *path = getenv("AIM_TEST_4C_LI2_WFX");
    if (!path || !*path) {
        aim_test_skip("c_loader_4c_li2: the real DIRAC 4c Li2 export (state COSCI_GOSCIP_UNRELAXED, ordinal 1) is not "
                      "available: set AIM_TEST_4C_LI2_WFX; the fixture is not in tests/data");
        return;
    }
    FILE *probe = fopen(path, "rb");
    if (!probe) {
        aim_test_skip("c_loader_4c_li2: AIM_TEST_4C_LI2_WFX names a file that cannot be opened");
        return;
    }
    fclose(probe);

    int32_t st = 0;
    aim_wfn *scalar = aim_wfn_load_wfx(path, &st);
    CHECK(!scalar && st == AIM_ERR_UNSUPPORTED,
          "ordinary scalar WFX load of 4C Li2 returns unsupported (handle %p status %d)", (void *)scalar, (int)st);
    aim_wfn_destroy(scalar);

    aim_wfx_4c_density *density = aim_wfx_4c_density_load_state(
        path, 2, "COSCI_GOSCIP_UNRELAXED", &st);
    CHECK(!density && st == AIM_ERR_UNSUPPORTED,
          "missing 4C state ordinal has no fallback (handle %p status %d)", (void *)density, (int)st);
    aim_wfx_4c_density_destroy(density);
    density = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
    CHECK(!density && st == AIM_ERR_UNSUPPORTED,
          "missing 4C density kind has no fallback (handle %p status %d)", (void *)density, (int)st);
    aim_wfx_4c_density_destroy(density);

    char *text = read_all(path);
    CHECK(text != NULL, "read actual 4C Li2 WFX fixture");
    if (text) {
        const char *section = strstr(text, "<Kramers State Specific Spinor 1-RDMs>");
        char *real_tag = section ? strstr((char *)section, "<Real Part>") : NULL;
        CHECK(real_tag != NULL, "actual Li2 WFX has a selected Kramers RDM real block");
        if (real_tag) {
            * (real_tag + 1) = 'X';
            const char *bad_path = AIM_BINARY_DIR "/test_loader_4c_malformed.wfx";
            CHECK(write_text_file(bad_path, text) == AIM_OK, "write malformed selected 4C WFX fixture");
            density = aim_wfx_4c_density_load_state(bad_path, 1, "COSCI_GOSCIP_UNRELAXED", &st);
            CHECK(!density && st == AIM_ERR_PARSE,
                  "malformed selected block is rejected without fallback (handle %p status %d)",
                  (void *)density, (int)st);
            aim_wfx_4c_density_destroy(density);
        }
        free(text);
    }

    density = aim_wfx_4c_density_load_state(path, 1, "COSCI_GOSCIP_UNRELAXED", &st);
    CHECK(density && st == AIM_OK, "load selected Li2 COSCI 4C J0 field: status %d", (int)st);
    if (!density) return;

    int32_t ordinal = 0, root = 0, symmetry = 0;
    double electrons = 0.0, trace = 0.0;
    char kind[64] = {0};
    st = aim_wfx_4c_density_get_state(density, &ordinal, kind, (int32_t)sizeof(kind),
                                        &root, &symmetry, &electrons, &trace);
    CHECK(st == AIM_OK && ordinal == 1 && strcmp(kind, "COSCI_GOSCIP_UNRELAXED") == 0 &&
          root == 1 && symmetry == 3 && fabs(electrons - 6.0) < 1e-12 && fabs(trace - 6.0) < 1e-12,
          "selected Li2 state identity: status %d ordinal %d kind %s root %d symmetry %d N %.12f trace %.12f",
          (int)st, (int)ordinal, kind, (int)root, (int)symmetry, electrons, trace);

    static const double points[3][3] = {
        {0.13, 0.02, -0.07}, {0.4, -0.3, 0.2}, {0.0, 0.0, 0.0}
    };
    static const double reference[3][13] = {
        {0.003344269031922754, -0.00010377499024318366, -1.5966273738996337e-05, 2.2938249634720735e-06,
         -0.0007927228683010892, 8.533082454984473e-07, 1.6251416464022072e-05,
         8.533082454984473e-07, -0.0007981824130689804, 2.5002399654467703e-06,
         1.6251416464022072e-05, 2.5002399654467703e-06, 2.0160872064022093e-05},
        {0.003251214154640469, -0.000314514103424054, 0.00023589858116936752, -1.1552363649857813e-05,
         -0.000726377114917419, -4.493258426593117e-05, -0.00012307367812901525,
         -4.493258426593118e-05, -0.0007526280576898654, 9.230612034063127e-05,
         -0.00012307367812901525, 9.230612034063127e-05, 0.00028180873063331615},
        {0.0033512613022182026, 0.0, 1.8903116120298486e-13, 3.306010650045367e-20,
         -0.000796700303362888, 0.0, 0.0, 0.0, -0.0007967449160786222,
         5.418833323250682e-31, 0.0, 5.418833323250682e-31, -4.4021896463521354e-05}
    };
    for (int32_t p = 0; p < 3; ++p) {
        double rho = 0.0, grad[3] = {0.0}, hess[9] = {0.0};
        st = aim_wfx_4c_density_eval_point(density, points[p], 2, &rho, grad, hess);
        CHECK(st == AIM_OK, "analytic 4C J0 jet at probe %d status %d", (int)p, (int)st);
        double actual[13] = {rho, grad[0], grad[1], grad[2],
                             hess[0], hess[1], hess[2], hess[3], hess[4], hess[5],
                             hess[6], hess[7], hess[8]};
        for (int32_t k = 0; k < 13; ++k) {
            double tolerance = 2.0e-11 * fabs(reference[p][k]) + 2.0e-16;
            CHECK(fabs(actual[k] - reference[p][k]) <= tolerance,
                  "direct-complex Li2 J0 jet probe %d component %d: %.17g vs %.17g (tol %.3g)",
                  (int)p, (int)k, actual[k], reference[p][k], tolerance);
        }
    }

    aim_density_source source;
    st = aim_wfx_4c_density_as_source(density, &source);
    CHECK(st == AIM_OK && source.eval && source.user == density && source.n_centers == 2 && source.n_scratch > 0,
          "4C J0 adapts to generic density source: status %d centers %d scratch %lld",
          (int)st, (int)source.n_centers, (long long)source.n_scratch);
    if (st == AIM_OK) {
        double *scratch = (double *)calloc((size_t)source.n_scratch, sizeof(double));
        CHECK(scratch != NULL, "allocate generic density-source scratch");
        if (scratch) {
            double rho = 0.0, grad[3] = {0.0}, hess[9] = {0.0};
            st = source.eval(source.user, points[0], 2, scratch, &rho, grad, hess);
            CHECK(st == AIM_OK && fabs(rho - reference[0][0]) < 1e-13 &&
                  fabs(grad[0] - reference[0][1]) < 1e-13 && fabs(hess[0] - reference[0][4]) < 1e-13,
                  "generic density-source callback agrees with direct complex jets: status %d rho %.16g",
                  (int)st, rho);
            free(scratch);
        }
    }
    aim_wfx_4c_density_destroy(density);
}

static int32_t tier_of(const aim_wfn *w)
{
    int32_t t = -1;
    if (w) aim_wfn_xc_info(w, &t, NULL, NULL);
    return t;
}

#define NPT 4
static const double PTS[3 * NPT] = {0.13, 0.02, -0.07, 0.4, -0.3, 0.2, -0.9, 0.1, 0.5, 1.1, 1.2, -0.8};

static int32_t u_bie(aim_ctx *ctx, const aim_wfn *w, double *u)
{
    return aim_eval_maxwell_fields_batch(ctx, w, NPT, PTS, 0, NULL, NULL, NULL, NULL, u);
}

static void check_same_u(aim_ctx *ctx, const aim_wfn *w, const double *ref, const char *tag)
{
    double u[NPT] = {0};
    int32_t rc = w ? u_bie(ctx, w, u) : AIM_ERR_ARG;
    CHECK(rc == AIM_OK, "%s: BIE integrand status %d", tag, (int)rc);
    for (int i = 0; rc == AIM_OK && i < NPT; ++i) {
        CHECK(fabs(u[i] - ref[i]) <= 1e-9 * (fabs(ref[i]) + 1e-3), "%s: u[%d] = %.15e, expected %.15e", tag, i, u[i],
              ref[i]);
    }
}

static void check_unavailable(aim_ctx *ctx, aim_wfn *w, const char *tag)
{
    CHECK(w != NULL, "%s: not loaded", tag);
    if (!w) return;
    double u[NPT], rho[NPT];
    aim_atom_result ar[4];
    CHECK(tier_of(w) == AIM_XC_UNAVAILABLE, "%s: tier %d", tag, (int)tier_of(w));
    CHECK(u_bie(ctx, w, u) == AIM_ERR_UNSUPPORTED, "%s: BIE integrand not refused", tag);
    CHECK(aim_integrate_basins(ctx, w, 1, ar, NULL, NULL) == AIM_ERR_UNSUPPORTED,
          "%s: BIE basins not refused", tag);
    CHECK(aim_integrate_atom_adaptive(ctx, w, 0, 1e-3, 1e-2, 0, 1, ar, NULL) == AIM_ERR_UNSUPPORTED,
          "%s: BIE atom not refused", tag);
    double dir[3] = {0.0, 0.0, 1.0}, out[11];
    CHECK(aim_ray_basin_integrals(w, 0, dir, 1e-6, 1e-4, 1, out) == AIM_ERR_UNSUPPORTED, "%s: BIE ray not refused",
          tag);
    /* everything of the one-particle density stays available */
    CHECK(aim_ray_basin_integrals(w, 0, dir, 1e-6, 1e-4, 0, out) == AIM_OK, "%s: density ray refused", tag);
    CHECK(aim_eval_density_batch(ctx, w, NPT, PTS, 0, 0, rho, NULL, NULL, NULL, NULL, NULL) == AIM_OK && rho[0] > 0,
          "%s: density", tag);
}

/* Exchange modes written out by hand for two orbitals of the handle: lambda11, lambda22, lambda12 */
static void reference_u(aim_ctx *ctx, aim_wfn *w, const double *c1, const double *c2, double l11, double l22,
                        double l12, double *u)
{
    int nao = aim_wfn_nao(w);
    double *m = (double *)calloc((size_t)(3 * nao * nao), sizeof(double));
    double lam[3] = {l11, l22, l12};
    for (int i = 0; i < nao; ++i) {
        for (int j = 0; j < nao; ++j) {
            m[i * nao + j] = c1[i] * c1[j];
            m[nao * nao + i * nao + j] = c2[i] * c2[j];
            m[2 * nao * nao + i * nao + j] = sqrt(0.5) * (c1[i] * c2[j] + c2[i] * c1[j]);
        }
    }
    CHECK(aim_wfn_set_cumulant_modes(w, 3, lam, m) == AIM_OK, "reference modes");
    CHECK(u_bie(ctx, w, u) == AIM_OK, "reference integrand");
    free(m);
}

/* MO coefficients of orbital im (0-based) from the text of a .wfx written by this library */
static void mo_from_wfx(const char *text, int im, int n, double *c)
{
    const char *s = strstr(text, "<Molecular Orbital Primitive Coefficients>");
    for (int k = 0; s && k <= im; ++k) s = strstr(s, "</MO Number>") + 12;
    char *e = (char *)s;
    for (int i = 0; s && i < n; ++i) c[i] = strtod(e, &e);
}

static void check_total_energy(aim_ctx *ctx, const aim_wfn *w, double e_ref, const char *tag)
{
    aim_atom_result ar;
    aim_basin_report rep;
    memset(&ar, 0, sizeof(ar));
    int32_t rc = aim_integrate_atom_adaptive(ctx, w, 0, 5e-5, 3e-4, 400000, 1, &ar, &rep);
    printf("%s: N = %.6f  E_BIE = %.7f  E_SCF = %.7f  diff = %.2e\n", tag, ar.N, ar.E_BIE, e_ref, ar.E_BIE - e_ref);
    CHECK(rc == AIM_OK && fabs(ar.E_BIE - e_ref) < 1e-3, "%s: E_BIE %.7f vs SCF %.7f (rc %d)", tag, ar.E_BIE, e_ref,
          (int)rc);
}

static void test_open_shells(aim_ctx *ctx)
{
    const char *path = AIM_BINARY_DIR "/test_loader_he.wfx";
    double Z[1] = {2.0}, X[3] = {0.0, 0.0, 0.0}, e = 0.0;
    int32_t st = 0;

    /* He triplet: two parallel spins, so E_BIE of the one atom is the Hartree-Fock energy */
    aim_wfn *he = aim_wfn_from_geometry(ctx, 1, Z, X, 0, 3, &e);
    CHECK(he != NULL, "He triplet SCF");
    if (!he) return;
    CHECK(tier_of(he) == AIM_XC_HF_EXCHANGE, "He triplet tier %d", (int)tier_of(he));
    check_total_energy(ctx, he, e, "He triplet (Auto mode)");
    CHECK(aim_wfn_write_wfx3(he, path) == AIM_OK, "write");
    char *text = read_all(path);
    aim_wfn *w = aim_wfn_load_wfx(path, &st);
    CHECK(w && text, "He triplet reload %d", (int)st);
    if (!w || !text) return;
    check_total_energy(ctx, w, e, "He triplet (reloaded .wfx)");
    test_wfx_state_identity(ctx, text);

    int nao = aim_wfn_nao(w);
    double *c1 = (double *)calloc((size_t)nao, sizeof(double)), *c2 = (double *)calloc((size_t)nao, sizeof(double));
    mo_from_wfx(text, 0, nao, c1);
    mo_from_wfx(text, 1, nao, c2);
    double parallel[NPT], antiparallel[NPT];
    reference_u(ctx, w, c1, c2, -1.0, -1.0, -1.0, parallel);
    reference_u(ctx, w, c1, c2, -1.0, -1.0, 0.0, antiparallel);
    aim_wfn_destroy(w);

    const char *t0 = "<Number of Alpha Electrons>", *t1 = "</Molecular Orbital Spin Types>";
#define SPINS(na, nb, a, b)                                                                                     \
    "<Number of Alpha Electrons>\n " na "\n</Number of Alpha Electrons>\n<Number of Beta Electrons>\n " nb      \
    "\n</Number of Beta Electrons>\n<Molecular Orbital Spin Types>\n " a "\n " b "\n</Molecular Orbital Spin Types>"
    w = load_edit(text, t0, t1, SPINS("2", "0", "Alpha", "Alpha"), NULL, &st);
    check_same_u(ctx, w, parallel, "UHF labels, parallel");
    aim_wfn_destroy(w);
    w = load_edit(text, t0, t1, SPINS("2", "0", "Alpha and Beta", "Alpha and Beta"), NULL, &st);
    check_same_u(ctx, w, parallel, "restricted open shell, counts force parallel spins");
    aim_wfn_destroy(w);
    w = load_edit(text, t0, t1, SPINS("0", "2", "Alpha and Beta", "Alpha and Beta"), NULL, &st);
    check_same_u(ctx, w, parallel, "restricted open shell, beta");
    aim_wfn_destroy(w);
    w = load_edit(text, t0, t1, SPINS("1", "1", "Alpha", "Beta"), NULL, &st);
    check_same_u(ctx, w, antiparallel, "UHF labels, antiparallel");
    aim_wfn_destroy(w);
    w = load_edit(text, t0, t1, SPINS("1", "1", "Alpha and Beta", "Alpha and Beta"), NULL, &st);
    check_unavailable(ctx, w, "two unlabelled singles, Ms = 0");
    aim_wfn_destroy(w);
    w = load_edit(text, t0, t1, "", NULL, &st);
    check_unavailable(ctx, w, "two singles, no spin data");
    /* only a cumulant supplies a pair density; metadata does not */
    if (w) {
        CHECK(aim_wfn_set_xc_metadata(w, AIM_XC_HF_EXCHANGE, 0.0, 0.0) == AIM_OK, "metadata");
        check_unavailable(ctx, w, "after set_xc_metadata");
        CHECK(aim_wfn_set_rhf_exchange_cumulant(w) == AIM_ERR_UNSUPPORTED, "set_rhf accepted two singles");
        double u[NPT];
        reference_u(ctx, w, c1, c2, -1.0, -1.0, -1.0, u);
        check_same_u(ctx, w, parallel, "caller-supplied modes");
    }
    aim_wfn_destroy(w);
    w = load_edit(text, t0, t1, SPINS("2", "0", "Alpha", "Gamma"), NULL, &st);
    check_unavailable(ctx, w, "unreadable spin type");
    aim_wfn_destroy(w);

    /* DIRAC layout: spin types for the occupied orbitals only, more orbitals under <Extended MO Count> */
    {
        const char *m0 = strstr(text, "<Molecular Orbital Primitive Coefficients>");
        const char *m1 = strstr(text, "</Molecular Orbital Primitive Coefficients>");
        const char *n0 = strstr(text, "<Nuclear Charges>");
        CHECK(m0 && m1 && n0, "sections");
        size_t cap = 3 * strlen(text) + 4096;
        char *ext = (char *)calloc(cap, 1);
        m0 += strlen("<Molecular Orbital Primitive Coefficients>");
        snprintf(ext, cap,
                 "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n %d\n</Number of Primitives>\n"
                 "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
                 "<Molecular Orbital Spin Types>\n Alpha and Beta\n</Molecular Orbital Spin Types>\n"
                 "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
                 "%.*s<Molecular Orbital Primitive Coefficients>%.*s</Molecular Orbital Primitive Coefficients>\n"
                 "<Extended MO Count>\n 2\n</Extended MO Count>\n"
                 "<Extended MO Primitive Coefficients>%.*s</Extended MO Primitive Coefficients>\n"
                 "<State Specific 1-RDMs>\n<RDM Block>\n 1  CI_UNRELAXED\n 2.0 0.0 0.0 0.0\n</RDM Block>\n"
                 "</State Specific 1-RDMs>\n"
                 "<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n LEVY-LEBLOND 137.0\n"
                 "</Relativistic Hamiltonian>\n</Relativistic 4c and X2C Spinor Blocks>\n",
                 (int)strtol(strstr(text, "<Number of Primitives>") + strlen("<Number of Primitives>"), NULL, 10),
                 (int)(strstr(text, "<Molecular Orbital Occupation Numbers>") - n0), n0,
                 (int)(m1 - m0), m0, (int)(m1 - m0), m0);
        w = load_edit(ext, NULL, NULL, NULL, NULL, &st);
        CHECK(w && tier_of(w) == AIM_XC_HF_EXCHANGE, "extended-orbital spin-free file: status %d tier %d", (int)st,
              (int)tier_of(w));
        const char *out = AIM_BINARY_DIR "/test_loader_spinfree_speed.wfx";
        if (w && aim_wfn_write_wfx3(w, out) == AIM_OK) {
            char *roundtrip = read_all(out);
            CHECK(roundtrip && strstr(roundtrip, "<Speed of Light au>\n 137\n</Speed of Light au>"),
                  "spin-free WFX writer preserves source speed");
            free(roundtrip);
            remove(out);
        } else CHECK(0, "write spin-free speed round trip");
        aim_wfn_destroy(w);
        free(ext);
    }

    /* classic and wide .wfn carry no spins */
    const char *wpath = AIM_BINARY_DIR "/test_loader_he.wfn";
    CHECK(aim_wfn_write_wide_wfn(he, wpath) == AIM_OK, "write wide");
    w = aim_wfn_load_file(wpath, NULL, NULL, NULL, &st);
    check_unavailable(ctx, w, ".wfn with two singles");
    aim_wfn_destroy(w);

    /* fractional occupations without a 2-RDM */
    w = load_edit(text, "<Molecular Orbital Occupation Numbers>", "</Molecular Orbital Occupation Numbers>",
                  "<Molecular Orbital Occupation Numbers>\n 1.9\n 0.1\n</Molecular Orbital Occupation Numbers>", NULL,
                  &st);
    check_unavailable(ctx, w, "fractional occupations");
    aim_wfn_destroy(w);
    /* a closed shell, and the same with a correlated pair density that cannot be read */
    char *closed = NULL;
    w = load_edit(text, "<Molecular Orbital Occupation Numbers>", "</Molecular Orbital Occupation Numbers>",
                  "<Molecular Orbital Occupation Numbers>\n 2.0\n 0.0\n</Molecular Orbital Occupation Numbers>", NULL,
                  &st);
    check_unavailable(ctx, w, "occupation 2 labelled alpha");
    aim_wfn_destroy(w);
    aim_wfn_destroy(he);
    free(text);
    free(c1);
    free(c2);

    he = aim_wfn_from_geometry(ctx, 1, Z, X, 0, 1, &e);
    CHECK(he && tier_of(he) == AIM_XC_HF_EXCHANGE, "He singlet");
    if (!he) return;
    CHECK(aim_wfn_write_wfx3(he, path) == AIM_OK, "write");
    closed = read_all(path);
    /* writers that find no active orbitals still write the section (DALTON): the occupations decide */
    w = load_edit(closed, NULL, NULL, NULL, "<Active 2-RDMs>\n 0\n</Active 2-RDMs>\n", &st);
    CHECK(w && tier_of(w) == AIM_XC_HF_EXCHANGE, "empty active space on a closed shell: status %d", (int)st);
    aim_wfn_destroy(w);
    w = load_edit(closed, NULL, NULL, NULL, "<Active 2-RDMs>\n -1\n</Active 2-RDMs>\n", &st);
    check_unavailable(ctx, w, "unreadable <Active 2-RDMs>");
    aim_wfn_destroy(w);

    /* spinor files: four-component refused in both tag families */
    static const char *four[6] = {
        "<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n 4C-DC 137.0\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n 0\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n",
        "<Relativistic Hamiltonian>\n SF-DYALL 137.0\n</Relativistic Hamiltonian>\n",
        "<Relativistic4cSpinorBlocks>\n</Relativistic4cSpinorBlocks>\n",
        "<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n 4C-DC 137.0\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n 7\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n",
        "<Relativistic4cSpinorBlocks>\n<Spinor4c>\n 1\n<SmallQuaternionQ0QiQjQk>\n 0.0\n</SmallQuaternionQ0QiQjQk>\n"
        "</Spinor4c>\n</Relativistic4cSpinorBlocks>\n",
        "<Quaternion Kramers Spinor Basis>\n<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 0 0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n</Quaternion Kramers Spinor Basis>\n"};
    for (int k = 0; k < 6; ++k) {
        st = 0;
        w = load_edit(closed, NULL, NULL, NULL, four[k], &st);
        CHECK(!w && st == AIM_ERR_UNSUPPORTED, "four-component file %d: handle %p status %d", k, (void *)w, (int)st);
        aim_wfn_destroy(w);
    }
#define TWOC(ham)                                                                                           \
    "<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n " ham                            \
    " 137.0\n</Relativistic Hamiltonian>\n<Small Component Primitive Count>\n 0\n"                          \
    "</Small Component Primitive Count>\n</Relativistic 4c and X2C Spinor Blocks>\n"
    w = load_edit(closed, NULL, NULL, NULL, TWOC("2C-X2C"), &st);
    check_unavailable(ctx, w, "two-component with spin-orbit coupling");
    if (w) {
        /* the reason is not in the occupations: neither the setter nor a round trip may bring exchange back */
        CHECK(aim_wfn_set_rhf_exchange_cumulant(w) == AIM_ERR_UNSUPPORTED, "set_rhf on a spin-orbit handle");
        CHECK(aim_wfn_set_1e_exact_cumulant(w) == AIM_ERR_UNSUPPORTED, "one-electron cumulant on two electrons");
        check_unavailable(ctx, w, "after refused setters");
        const char *back = AIM_BINARY_DIR "/test_loader_back";
        CHECK(aim_wfn_write_wfx3(w, back) == AIM_OK, "write");
        aim_wfn *r = aim_wfn_load_file(back, NULL, NULL, NULL, &st);
        check_unavailable(ctx, r, "unavailable handle through .wfx");
        aim_wfn_destroy(r);
        CHECK(aim_wfn_write_wide_wfn(w, back) == AIM_OK, "write");
        r = aim_wfn_load_file(back, NULL, NULL, NULL, &st);
        check_unavailable(ctx, r, "unavailable handle through .wfn");
        aim_wfn_destroy(r);
    }
    aim_wfn_destroy(w);
    w = load_edit(closed, NULL, NULL, NULL, TWOC("LEVY-LEBLOND"), &st);
    CHECK(w && tier_of(w) == AIM_XC_HF_EXCHANGE, "spin-free closed-shell spinor file: status %d tier %d", (int)st,
          (int)tier_of(w));
    aim_wfn_destroy(w);

    /* a closed shell written as a one-orbital active space (P2 = 2) is the same pair density */
    double u_hf[NPT];
    CHECK(u_bie(ctx, he, u_hf) == AIM_OK, "He singlet integrand");
    char *closed_state = with_extended_state_blocks_n(
        closed, 1, "<RDM Block>\n 1 CI_UNRELAXED\n 2\n</RDM Block>\n");
    CHECK(closed_state != NULL, "state-linked closed-shell 1-RDM fixture");
    w = load_edit(closed_state, NULL, NULL, NULL,
                  "<Active 2-RDMs>\n 1\n 1\n<2RDM Block>\n 1\n 2.0\n</2RDM Block>\n</Active 2-RDMs>\n", &st);
    CHECK(w && tier_of(w) == AIM_XC_EXACT_2RDM, "one-orbital 2-RDM: tier %d", (int)tier_of(w));
    check_same_u(ctx, w, u_hf, "one-orbital 2-RDM");
    aim_wfn_destroy(w);
    free(closed_state);
    free(closed);
    aim_wfn_destroy(he);

    /* Li doublet: one singly occupied orbital needs no spin label */
    double Zli[1] = {3.0};
    aim_wfn *li = aim_wfn_from_geometry(ctx, 1, Zli, X, 0, 2, &e);
    CHECK(li != NULL, "Li SCF");
    if (!li) return;
    CHECK(aim_wfn_write_wide_wfn(li, wpath) == AIM_OK, "write wide");
    w = aim_wfn_load_file(wpath, NULL, NULL, NULL, &st);
    CHECK(w && tier_of(w) == AIM_XC_HF_EXCHANGE, "Li .wfn tier %d", (int)tier_of(w));
    if (w) check_total_energy(ctx, w, e, "Li doublet (.wfn)");
    aim_wfn_destroy(w);
    aim_wfn_destroy(li);
}

/* The file with extra text put before its end marker */
static char *with_section(const char *text, const char *section)
{
    const char *end = strstr(text, "<End of WFX File>");
    size_t cap = strlen(text) + strlen(section) + 1;
    char *s = (char *)calloc(cap, 1);
    if (s && end) snprintf(s, cap, "%.*s%s%s", (int)(end - text), text, section, end);
    return s;
}

#define STATE_RDM(state, kind, a, b, c, d) \
    "<RDM Block>\n " state " " kind "\n " a " " b "\n " c " " d "\n</RDM Block>\n"

static char *with_extended_state_blocks_n(const char *text, int32_t n_mo, const char *blocks)
{
    if (!text || !blocks || n_mo <= 0) return NULL;
    static const char *mo_open = "<Molecular Orbital Primitive Coefficients>";
    static const char *mo_close = "</Molecular Orbital Primitive Coefficients>";
    const char *mo = strstr(text, mo_open);
    if (!mo) return NULL;
    mo += strlen(mo_open);
    const char *end = strstr(mo, mo_close);
    if (!end) return NULL;
    char prefix[128], mo_number[64];
    if (snprintf(mo_number, sizeof(mo_number), "<MO Number>\n %d\n</MO Number>", (int)n_mo) < 0 ||
        !strstr(mo, mo_number) ||
        snprintf(prefix, sizeof(prefix), "<Extended MO Count>\n %d\n</Extended MO Count>\n"
                 "<Extended MO Primitive Coefficients>", (int)n_mo) < 0) return NULL;
    static const char between[] = "</Extended MO Primitive Coefficients>\n<State Specific 1-RDMs>\n";
    static const char suffix[] = "</State Specific 1-RDMs>\n";
    size_t coeff_n = (size_t)(end - mo);
    size_t extra_cap = strlen(prefix) + coeff_n + sizeof(between) - 1 + strlen(blocks) + sizeof(suffix);
    char *extra = (char *)calloc(extra_cap, 1);
    if (!extra) return NULL;
    snprintf(extra, extra_cap, "%s%.*s%s%s%s", prefix, (int)coeff_n, mo, between, blocks, suffix);
    char *result = with_section(text, extra);
    free(extra);
    return result;
}

static char *with_extended_state_blocks(const char *text, const char *blocks)
{
    return with_extended_state_blocks_n(text, 2, blocks);
}

#define STATE_WFX_PATH AIM_BINARY_DIR "/test_loader_state.wfx"

static aim_wfn *load_state_text(const char *text, int32_t state, int32_t kind, int32_t *status)
{
    FILE *fp = fopen(STATE_WFX_PATH, "wb");
    if (!fp) {
        if (status) *status = AIM_ERR_IO;
        return NULL;
    }
    size_t len = strlen(text);
    size_t written = fwrite(text, 1, len, fp);
    int close_status = fclose(fp);
    int ok = written == len && close_status == 0;
    if (!ok) {
        if (status) *status = AIM_ERR_IO;
        return NULL;
    }
    return aim_wfn_load_wfx_state(STATE_WFX_PATH, state, kind, status);
}

static void check_wfx_state(const aim_wfn *w, int32_t expected_state, int32_t expected_kind, const char *tag)
{
    int32_t state = -1, kind = -1;
    int32_t rc = aim_wfn_get_wfx_state(w, &state, &kind);
    CHECK(rc == AIM_OK && state == expected_state && kind == expected_kind,
          "%s: readback status %d state %d kind %d", tag, (int)rc, (int)state, (int)kind);
}

static void check_no_wfx_state(const aim_wfn *w, const char *tag)
{
    int32_t state = -1, kind = -1;
    int32_t rc = aim_wfn_get_wfx_state(w, &state, &kind);
    CHECK(rc == AIM_ERR_UNSUPPORTED && state == 0 && kind == 0,
          "%s: absent-state readback status %d state %d kind %d", tag, (int)rc, (int)state, (int)kind);
}

static void test_wfx_state_identity(aim_ctx *ctx, const char *base_text)
{
    static const char *blocks = STATE_RDM("1", "CI_UNRELAXED", "2", "0", "0", "0")
                                STATE_RDM("1", "ZVEC_RELAXED", "0", "0", "0", "2")
                                STATE_RDM("2", "CI_UNRELAXED", "1", "1", "1", "1")
                                STATE_RDM("2", "ZVEC_RELAXED", "1", "-1", "-1", "1");
    char *fixture = with_extended_state_blocks(base_text, blocks);
    CHECK(fixture != NULL, "construct extended state-specific WFX fixture");
    if (!fixture) return;

    /* Ordinary WFX data carry no state identity. */
    int32_t st = 0;
    aim_wfn *w = load_edit(base_text, NULL, NULL, NULL, NULL, &st);
    CHECK(w && st == AIM_OK, "load anonymous WFX: status %d", (int)st);
    if (w) {
        check_no_wfx_state(w, "anonymous WFX");
        double rho[NPT];
        int32_t absent = aim_eval_density_batch(ctx, w, NPT, PTS, 0, 0, rho, NULL, NULL, NULL, NULL, NULL);
        CHECK(absent == AIM_OK, "anonymous WFX density status %d", (int)absent);
    }
    aim_wfn_destroy(w);

    /* All four blocks have trace two; state and kind select four different densities. */
    const int32_t states[4] = {1, 1, 2, 2};
    const int32_t kinds[4] = {AIM_WFX_CI_UNRELAXED, AIM_WFX_ZVEC_RELAXED,
                              AIM_WFX_CI_UNRELAXED, AIM_WFX_ZVEC_RELAXED};
    double rho[4][NPT] = {{0}};
    for (int i = 0; i < 4; ++i) {
        st = 0;
        w = load_state_text(fixture, states[i], kinds[i], &st);
        CHECK(w && st == AIM_OK, "explicit state %d kind %d: status %d", (int)states[i], (int)kinds[i], (int)st);
        if (w) {
            check_wfx_state(w, states[i], kinds[i], "explicit state selection");
            CHECK(fabs(aim_wfn_nelec(w) - 2.0) < 1e-10, "state %d kind %d: nelec %.12f", (int)states[i],
                  (int)kinds[i], aim_wfn_nelec(w));
            int32_t rc = aim_eval_density_batch(ctx, w, NPT, PTS, 0, 0, rho[i], NULL, NULL, NULL, NULL, NULL);
            CHECK(rc == AIM_OK, "state %d kind %d density status %d", (int)states[i], (int)kinds[i], (int)rc);
        }
        aim_wfn_destroy(w);
    }
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            double delta = 0.0;
            for (int p = 0; p < NPT; ++p) delta = fmax(delta, fabs(rho[i][p] - rho[j][p]));
            CHECK(delta > 1e-7, "state blocks %d and %d have indistinguishable densities (max delta %.3e)", i, j,
                  delta);
        }
    }

    /* The legacy entry point prefers the first ZVEC block even though CI appears earlier. */
    w = load_edit(fixture, NULL, NULL, NULL, NULL, &st);
    CHECK(w && st == AIM_OK, "legacy load with state blocks: status %d", (int)st);
    if (w) {
        check_wfx_state(w, 1, AIM_WFX_ZVEC_RELAXED, "legacy ZVEC preference");
        double legacy_rho[NPT];
        int32_t rc = aim_eval_density_batch(ctx, w, NPT, PTS, 0, 0, legacy_rho, NULL, NULL, NULL, NULL, NULL);
        CHECK(rc == AIM_OK, "legacy state density status %d", (int)rc);
        for (int p = 0; p < NPT; ++p) {
            CHECK(fabs(legacy_rho[p] - rho[1][p]) < 1e-10 * (fabs(rho[1][p]) + 1.0),
                  "legacy ZVEC density[%d] %.12e differs from explicit %.12e", p, legacy_rho[p], rho[1][p]);
        }
    }
    aim_wfn_destroy(w);

    /* Without any ZVEC block, legacy loading reports the first CI block in file order. */
    static const char *ci_only = STATE_RDM("2", "CI_UNRELAXED", "2", "0", "0", "0")
                                 STATE_RDM("1", "CI_UNRELAXED", "0", "0", "0", "2");
    char *ci_fixture = with_extended_state_blocks(base_text, ci_only);
    CHECK(ci_fixture != NULL, "construct CI-only state fixture");
    if (ci_fixture) {
        w = load_edit(ci_fixture, NULL, NULL, NULL, NULL, &st);
        CHECK(w && st == AIM_OK, "legacy CI-only load: status %d", (int)st);
        if (w) check_wfx_state(w, 2, AIM_WFX_CI_UNRELAXED, "legacy first CI fallback");
        aim_wfn_destroy(w);
        st = 0;
        w = load_state_text(ci_fixture, 1, AIM_WFX_ZVEC_RELAXED, &st);
        CHECK(!w && st == AIM_ERR_UNSUPPORTED, "missing kind status %d", (int)st);
        aim_wfn_destroy(w);
        free(ci_fixture);
    }
    st = 0;
    w = load_state_text(fixture, 9, AIM_WFX_CI_UNRELAXED, &st);
    CHECK(!w && st == AIM_ERR_UNSUPPORTED, "missing state status %d", (int)st);
    aim_wfn_destroy(w);
    st = 0;
    w = load_state_text(base_text, 1, AIM_WFX_CI_UNRELAXED, &st);
    CHECK(!w && st == AIM_ERR_UNSUPPORTED, "explicit request from anonymous WFX status %d", (int)st);
    aim_wfn_destroy(w);

    /* Duplicate and malformed identities are parse errors, including ordinals too wide for int32_t. */
    static const char *duplicate = STATE_RDM("1", "CI_UNRELAXED", "2", "0", "0", "0")
                                   STATE_RDM("1", "CI_UNRELAXED", "0", "0", "0", "2");
    static const char *zero_ordinal = STATE_RDM("0", "CI_UNRELAXED", "2", "0", "0", "0");
    static const char *unknown_kind = STATE_RDM("1", "OTHER", "2", "0", "0", "0");
    static const char *overlong_ordinal = STATE_RDM("999999999999999999999999999999999999999999999999999",
                                                    "CI_UNRELAXED", "2", "0", "0", "0");
    static const char *asymmetric = STATE_RDM("1", "CI_UNRELAXED", "1", "0.25", "0", "1");
    const char *bad_blocks[] = {duplicate, zero_ordinal, unknown_kind, overlong_ordinal, asymmetric};
    const char *bad_tags[] = {"duplicate state/kind", "zero state ordinal", "unknown density kind",
                              "overlong state ordinal", "asymmetric selected 1-RDM"};
    for (size_t i = 0; i < sizeof(bad_blocks) / sizeof(bad_blocks[0]); ++i) {
        char *bad_fixture = with_extended_state_blocks(base_text, bad_blocks[i]);
        CHECK(bad_fixture != NULL, "%s fixture", bad_tags[i]);
        if (bad_fixture) {
            st = 0;
            w = load_state_text(bad_fixture, 1, AIM_WFX_CI_UNRELAXED, &st);
            CHECK(!w && st == AIM_ERR_PARSE, "%s: handle %p status %d", bad_tags[i], (void *)w, (int)st);
            aim_wfn_destroy(w);
            free(bad_fixture);
        }
    }

    /* A header may carry tokens after the kind, such as the dimension. Version 1.10 accepted such a header in a plain
     * load, and a plain load still does; explicit selection requires exactly "<ordinal> <kind>". */
    static const char *trailing = STATE_RDM("1", "CI_UNRELAXED 2", "2", "0", "0", "0");
    char *trailing_fixture = with_extended_state_blocks(base_text, trailing);
    CHECK(trailing_fixture != NULL, "construct trailing-token fixture");
    if (trailing_fixture) {
        st = 0;
        w = load_edit(trailing_fixture, NULL, NULL, NULL, NULL, &st);
        CHECK(w && st == AIM_OK, "plain load with a trailing header token: status %d", (int)st);
        if (w) check_wfx_state(w, 1, AIM_WFX_CI_UNRELAXED, "plain load with a trailing header token");
        aim_wfn_destroy(w);
        st = 0;
        w = load_state_text(trailing_fixture, 1, AIM_WFX_CI_UNRELAXED, &st);
        CHECK(!w && st == AIM_ERR_PARSE, "explicit selection with a trailing header token: status %d", (int)st);
        aim_wfn_destroy(w);
        free(trailing_fixture);
    }

    for (int pair_state = 1; pair_state <= 2; ++pair_state) {
        char pair_block[136];
        snprintf(pair_block, sizeof(pair_block), "<Active 2-RDMs>\n 1\n 1\n<2RDM Block>\n %d\n"
                 " 2.0\n</2RDM Block>\n</Active 2-RDMs>\n", pair_state);
        char *pair_fixture = with_section(fixture, pair_block);
        CHECK(pair_fixture != NULL, "state %d pair-density fixture", pair_state);
        if (!pair_fixture) continue;
        w = load_state_text(pair_fixture, 1, AIM_WFX_CI_UNRELAXED, &st);
        int32_t expected = pair_state == 1 ? AIM_XC_EXACT_2RDM : AIM_XC_UNAVAILABLE;
        CHECK(w && st == AIM_OK && tier_of(w) == expected,
              "active 2-RDM state %d with 1-RDM state 1: status %d tier %d", pair_state, (int)st, (int)tier_of(w));
        aim_wfn_destroy(w);
        free(pair_fixture);
    }

    /* A plain load uses a pair density only with the unrelaxed 1-RDM of the same state. With the relaxed block
     * preferred, or with the pair block of another state, the pair density is not used and every BIE request is
     * refused; the one-particle density stays available. */
    static const char *pair_state1 = "<Active 2-RDMs>\n 1\n 1\n<2RDM Block>\n 1\n 2.0\n</2RDM Block>\n</Active 2-RDMs>\n";
    static const char *pair_state2 = "<Active 2-RDMs>\n 1\n 1\n<2RDM Block>\n 2\n 2.0\n</2RDM Block>\n</Active 2-RDMs>\n";
    char *relaxed_pair = with_section(fixture, pair_state1);
    CHECK(relaxed_pair != NULL, "relaxed 1-RDM with a pair density fixture");
    if (relaxed_pair) {
        st = 0;
        w = load_edit(relaxed_pair, NULL, NULL, NULL, NULL, &st);
        CHECK(w && st == AIM_OK, "plain load, relaxed 1-RDM and a pair density: status %d", (int)st);
        if (w) check_wfx_state(w, 1, AIM_WFX_ZVEC_RELAXED, "plain load prefers the relaxed 1-RDM");
        check_unavailable(ctx, w, "plain load, relaxed 1-RDM and a pair density");
        aim_wfn_destroy(w);
        free(relaxed_pair);
    }
    char *ci_one = with_extended_state_blocks(base_text, STATE_RDM("1", "CI_UNRELAXED", "2", "0", "0", "0"));
    CHECK(ci_one != NULL, "single unrelaxed 1-RDM fixture");
    for (int pair_state = 1; ci_one && pair_state <= 2; ++pair_state) {
        char *pair_fixture = with_section(ci_one, pair_state == 1 ? pair_state1 : pair_state2);
        CHECK(pair_fixture != NULL, "plain load, pair density of state %d fixture", pair_state);
        if (!pair_fixture) continue;
        st = 0;
        w = load_edit(pair_fixture, NULL, NULL, NULL, NULL, &st);
        CHECK(w && st == AIM_OK, "plain load, pair density of state %d: status %d", pair_state, (int)st);
        if (pair_state == 1) {
            CHECK(w && tier_of(w) == AIM_XC_EXACT_2RDM, "plain load, matching pair density: tier %d",
                  w ? (int)tier_of(w) : -1);
        } else {
            check_unavailable(ctx, w, "plain load, pair density of another state");
        }
        aim_wfn_destroy(w);
        free(pair_fixture);
    }
    free(ci_one);

    /* Explicit API arguments are checked before file parsing. */
    CHECK(!aim_wfn_load_wfx_state(NULL, 1, AIM_WFX_CI_UNRELAXED, &st) && st == AIM_ERR_ARG,
          "NULL explicit WFX path status %d", (int)st);
    CHECK(!aim_wfn_load_wfx_state(STATE_WFX_PATH, 0, AIM_WFX_CI_UNRELAXED, &st) && st == AIM_ERR_ARG,
          "zero explicit state ordinal status %d", (int)st);
    CHECK(!aim_wfn_load_wfx_state(STATE_WFX_PATH, 1, 0, &st) && st == AIM_ERR_ARG,
          "invalid explicit density kind status %d", (int)st);
    CHECK(aim_wfn_get_wfx_state(NULL, &st, NULL) == AIM_ERR_ARG, "NULL WFX-state handle argument");

    free(fixture);
}

static void check_refused(const char *text, const char *from, const char *to, const char *repl, const char *tag)
{
    int32_t st = 0;
    aim_wfn *w = load_edit(text, from, to, repl, NULL, &st);
    CHECK(!w && st == AIM_ERR_PARSE, "%s: handle %p status %d", tag, (void *)w, (int)st);
    aim_wfn_destroy(w);
}

/* Cut the text after every line and in the middle of every line: refused, withheld, or the same numbers */
static void sweep_truncations(aim_ctx *ctx, const char *text, const char *path)
{
    int32_t st = 0;
    double ref[NPT], u[NPT];
    FILE *fp = fopen(path, "wb");
    fputs(text, fp);
    fclose(fp);
    aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
    CHECK(w && u_bie(ctx, w, ref) == AIM_OK, "sweep reference %s: status %d", path, (int)st);
    if (!w) return;
    double ne = aim_wfn_nelec(w);
    aim_wfn_destroy(w);
    size_t len = strlen(text), prev = 0;
    int n_cut = 0, n_loaded = 0;
    for (size_t i = 0; i < len; ++i) {
        if (text[i] != '\n') continue;
        size_t cut[2] = {i + 1, prev + (i - prev) / 2};
        prev = i + 1;
        for (int k = 0; k < 2; ++k) {
            if (cut[k] >= len) continue;
            fp = fopen(path, "wb");
            fwrite(text, 1, cut[k], fp);
            fclose(fp);
            ++n_cut;
            w = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
            if (!w) continue;
            ++n_loaded;
            CHECK(fabs(aim_wfn_nelec(w) - ne) < 1e-6, "cut at %lld: %.8f electrons of %.8f", (long long)cut[k],
                  aim_wfn_nelec(w), ne);
            if (tier_of(w) != AIM_XC_UNAVAILABLE) {
                CHECK(u_bie(ctx, w, u) == AIM_OK, "cut at %lld: integrand", (long long)cut[k]);
                for (int p = 0; p < NPT; ++p) {
                    CHECK(fabs(u[p] - ref[p]) <= 1e-9 * (fabs(ref[p]) + 1e-3), "cut at %lld: u %.12e not %.12e",
                          (long long)cut[k], u[p], ref[p]);
                }
            }
            aim_wfn_destroy(w);
        }
    }
    printf("sweep %s: %d cuts, %d loaded\n", strrchr(path, '/') + 1, n_cut, n_loaded);
}

/* <Active 2-RDMs> and missing data */
static void test_incomplete(aim_ctx *ctx)
{
    const char *path = AIM_BINARY_DIR "/test_loader_cas.wfx";
    double Z[1] = {2.0}, X[3] = {0.0, 0.0, 0.0}, e = 0.0;
    int32_t st = 0;
    aim_wfn *he = aim_wfn_from_geometry(ctx, 1, Z, X, 0, 3, &e);
    CHECK(he && aim_wfn_write_wfx3(he, path) == AIM_OK, "write");
    char *trip = read_all(path);
    if (!he || !trip) return;
    aim_wfn_destroy(he);

    /* two electrons in c1 |1 1| - c2 |2 2| with natural occupations 1.9 and 0.1: P2[1111] = 1.9, P2[2222] = 0.1,
     * P2[1212] = P2[2121] = -sqrt(0.19) in chemists' order, and trace 2 */
    char *occ = NULL;
    {
        const char *a = strstr(trip, "<Number of Alpha Electrons>");
        const char *b = strstr(trip, "</Molecular Orbital Spin Types>") + strlen("</Molecular Orbital Spin Types>");
        const char *c = strstr(trip, "<Molecular Orbital Occupation Numbers>");
        const char *d = strstr(trip, "</Molecular Orbital Occupation Numbers>");
        size_t cap = strlen(trip) + 256;
        occ = (char *)calloc(cap, 1);
        snprintf(occ, cap, "%.*s%.*s<Molecular Orbital Occupation Numbers>\n 1.9\n 0.1\n%s", (int)(a - trip), trip,
                 (int)(c - b), b, d);
    }
#define A2(body) "<Active 2-RDMs>\n 2\n 1 2\n" body "</Active 2-RDMs>\n"
#define P2_HEAD "<2RDM Block>\n 1\n"
#define P2_L1 " 1.9 0 0 0\n"
#define P2_REST " 0 -0.43588989435406735 0 0\n 0 0 -0.43588989435406735 0\n 0 0 0 0.1\n"
    char *occ_state = with_extended_state_blocks(
        occ, STATE_RDM("1", "CI_UNRELAXED", "1.9", "0", "0", "0.1"));
    char *cas = with_section(occ_state, A2(P2_HEAD P2_L1 P2_REST "</2RDM Block>\n"));
    free(occ_state);
    aim_wfn *w = load_edit(cas, NULL, NULL, NULL, NULL, &st);
    CHECK(w && tier_of(w) == AIM_XC_EXACT_2RDM, "complete 2-RDM: status %d tier %d", (int)st, (int)tier_of(w));
    double ref[NPT] = {0};
    if (w) {
        CHECK(u_bie(ctx, w, ref) == AIM_OK, "2-RDM integrand");
        /* a refused setter leaves the exact 2-RDM in place */
        CHECK(aim_wfn_set_rhf_exchange_cumulant(w) == AIM_ERR_UNSUPPORTED, "set_rhf on fractional occupations");
        CHECK(tier_of(w) == AIM_XC_EXACT_2RDM, "tier after refused set_rhf");
        check_same_u(ctx, w, ref, "after refused set_rhf");
        /* it cannot be stored in the file: the reader of the written file must not guess it */
        const char *back = AIM_BINARY_DIR "/test_loader_back";
        CHECK(aim_wfn_write_wfx3(w, back) == AIM_OK, "write");
        aim_wfn *r = aim_wfn_load_file(back, NULL, NULL, NULL, &st);
        check_unavailable(ctx, r, "2-RDM handle through .wfx");
        aim_wfn_destroy(r);
    }
    aim_wfn_destroy(w);

    static const struct { const char *tag, *section; } bad[] = {
        {"empty 2-RDM block", A2(P2_HEAD "</2RDM Block>\n")},
        {"2-RDM block cut after its first line", A2(P2_HEAD P2_L1 "</2RDM Block>\n")},
        {"garbage in the 2-RDM block", A2(P2_HEAD " no data here\n</2RDM Block>\n")},
        {"NaN in the 2-RDM block", A2(P2_HEAD " NaN 0 0 0\n" P2_REST "</2RDM Block>\n")},
        {"2-RDM with the wrong trace", A2(P2_HEAD " 0.7 0 0 0\n" P2_REST "</2RDM Block>\n")},
        {"2-RDM with a value too many", A2(P2_HEAD P2_L1 P2_REST " 0.5\n</2RDM Block>\n")},
        {"no 2-RDM block", A2("")},
        {"active orbital listed twice", "<Active 2-RDMs>\n 2\n 1 1\n" P2_HEAD P2_L1 P2_REST "</2RDM Block>\n</Active 2-RDMs>\n"},
        {"active space leaving an occupied orbital out",
         "<Active 2-RDMs>\n 1\n 1\n" P2_HEAD " 1.71\n</2RDM Block>\n</Active 2-RDMs>\n"},
    };
    for (size_t k = 0; k < sizeof(bad) / sizeof(bad[0]); ++k) {
        char *s = with_section(occ, bad[k].section);
        w = load_edit(s, NULL, NULL, NULL, NULL, &st);
        check_unavailable(ctx, w, bad[k].tag);
        CHECK(!w || fabs(aim_wfn_nelec(w) - 2.0) < 1e-9, "%s: %.6f electrons", bad[k].tag, aim_wfn_nelec(w));
        if (w) CHECK(aim_wfn_set_rhf_exchange_cumulant(w) == AIM_ERR_UNSUPPORTED, "%s: set_rhf", bad[k].tag);
        aim_wfn_destroy(w);
        free(s);
    }
    /* the He triplet with one of its two occupied orbitals as the whole active space */
    char *s = with_section(trip, "<Active 2-RDMs>\n 1\n 1\n" P2_HEAD " 0.0\n</2RDM Block>\n</Active 2-RDMs>\n");
    w = load_edit(s, NULL, NULL, NULL, NULL, &st);
    check_unavailable(ctx, w, "triplet with a one-orbital active space");
    CHECK(w && fabs(aim_wfn_nelec(w) - 2.0) < 1e-9, "both electrons kept");
    aim_wfn_destroy(w);
    free(s);

    /* one-particle data */
    check_refused(cas, "</2RDM Block>", "<End of WFX File>", "", "file ending inside the 2-RDM");
    check_refused(occ, "<Molecular Orbital Occupation Numbers>", "</Molecular Orbital Occupation Numbers>",
                  "<Molecular Orbital Occupation Numbers>\n</Molecular Orbital Occupation Numbers>", "no occupations");
    check_refused(occ, "<Molecular Orbital Occupation Numbers>", "</Molecular Orbital Occupation Numbers>",
                  "<Molecular Orbital Occupation Numbers>\n 1.9 NaN\n</Molecular Orbital Occupation Numbers>",
                  "NaN occupation");
    check_refused(occ, "<Molecular Orbital Occupation Numbers>", "</Molecular Orbital Occupation Numbers>",
                  "<Molecular Orbital Occupation Numbers>\n 0.9 0.1\n</Molecular Orbital Occupation Numbers>",
                  "electron count against the header");
    check_refused(occ, "<Nuclear Charges>", "</Nuclear Charges>", "<Nuclear Charges>\n</Nuclear Charges>",
                  "no nuclear charge");
    check_refused(occ, "<Primitive Exponents Lx Ly Lz>", "</Primitive Exponents Lx Ly Lz>",
                  "<Primitive Exponents Lx Ly Lz>\n 0 0 0\n</Primitive Exponents Lx Ly Lz>", "short Lx Ly Lz");
    {
        static const char label[] = "<Primitive Exponents Lx Ly Lz>";
        const char *l = strstr(occ, label);
        size_t len = strlen(occ);
        char *bad_l = (char *)malloc(len + 1);
        CHECK(l && bad_l, "prepare the invalid angular momentum fixture");
        if (l && bad_l) {
            memcpy(bad_l, occ, len + 1);
            memcpy(bad_l + (l - occ) + sizeof(label) - 1, "\n17 ", 4);
            check_refused(bad_l, NULL, NULL, NULL, "angular momentum out of range");
        }
        free(bad_l);
    }
    check_refused(occ, "<MO Number>\n 2\n</MO Number>", "</Molecular Orbital Primitive Coefficients>",
                  "</Molecular Orbital Primitive Coefficients>", "a missing orbital");
    check_refused(occ, "<End of WFX File>", NULL, "", "no end marker");
    /* a state-specific 1-RDM section cut short */
    s = with_section(occ, "<Extended MO Count>\n 2\n</Extended MO Count>\n<State Specific 1-RDMs>\n<RDM Block>\n"
                          " 1  CI_UNRELAXED\n 1.9 0\n</RDM Block>\n</State Specific 1-RDMs>\n");
    if (s) {
        const char *m0 = strstr(occ, "<Molecular Orbital Primitive Coefficients>") +
                         strlen("<Molecular Orbital Primitive Coefficients>");
        const char *m1 = strstr(occ, "</Molecular Orbital Primitive Coefficients>");
        size_t cap = strlen(s) + (size_t)(m1 - m0) + 256;
        char *x = (char *)calloc(cap, 1), *y;
        snprintf(x, cap, "<Extended MO Primitive Coefficients>%.*s</Extended MO Primitive Coefficients>\n",
                 (int)(m1 - m0), m0);
        y = with_section(s, x);
        check_refused(y, NULL, NULL, NULL, "short 1-RDM block");
        free(x);
        free(y);
        free(s);
    }
    sweep_truncations(ctx, cas, path);
    char *classic = read_all(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfn"); /* fixed columns */
    CHECK(classic != NULL, "test data");
    if (classic) sweep_truncations(ctx, classic, path);
    free(classic);
    aim_wfn *h = aim_wfn_from_geometry(ctx, 1, Z, X, 0, 1, &e);
    CHECK(h && aim_wfn_write_wide_wfn(h, path) == AIM_OK, "write wide");
    char *wide = read_all(path);
    if (wide) sweep_truncations(ctx, wide, path);
    aim_wfn_destroy(h);
    free(wide);
    free(cas);
    free(occ);

    /* labels that contradict the electron counts */
    const char *t0 = "<Number of Alpha Electrons>", *t1 = "</Molecular Orbital Spin Types>";
    w = load_edit(trip, t0, t1, SPINS("2", "0", "Alpha", "Beta"), NULL, &st);
    check_unavailable(ctx, w, "spin labels against the counts");
    aim_wfn_destroy(w);
    free(trip);
}

/* Triplet H2: two atoms, parallel spins, E_BIE summed over the basins against the Hartree-Fock energy */
static void test_open_shell_molecule(aim_ctx *ctx)
{
    double Z[2] = {1.0, 1.0}, X[6] = {0.0, 0.0, -1.25, 0.0, 0.0, 1.25}, e = 0.0, sum[4] = {0.0};
    aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, X, 0, 3, &e);
    aim_atom_result ar[2];
    CHECK(w && aim_integrate_basins(ctx, w, 1, ar, NULL, sum) == AIM_OK, "H2 triplet");
    printf("H2 triplet: sum E_BIE = %.6f  E_SCF = %.6f  diff = %.1e  sum N - 2 = %.1e\n", sum[2], e, sum[2] - e, sum[0]);
    CHECK(fabs(sum[2] - e) < 3e-3, "H2 triplet E_BIE %.6f vs %.6f", sum[2], e);
    aim_wfn_destroy(w);
}

/* Rows that are channels of spinors, not orbitals (check_unit_mos = 0) */
static void test_raw_channels(aim_ctx *ctx)
{
    const double Z[1] = {2.0}, X[3] = {0.0, 0.0, 0.0}, ex[2] = {1.5, 0.4}, occ[2] = {2.0, 2.0};
    const double C[4] = {0.7, 0.2, 0.1, 0.6};
    const int32_t cen[2] = {0, 0}, type[2] = {1, 1};
    int32_t st = 0;
    aim_wfn *w = aim_wfn_create_raw_prims(1, Z, X, 2, cen, type, NULL, ex, 2, occ, C, NULL, 0, NULL, NULL, &st);
    check_unavailable(ctx, w, "raw channel rows");
    aim_wfn_destroy(w);
    w = aim_wfn_create_raw_prims(1, Z, X, 2, cen, type, NULL, ex, 2, occ, C, NULL, 1, NULL, NULL, &st);
    check_unavailable(ctx, w, "non-orthonormal rows");
    aim_wfn_destroy(w);
}

static void test_4c_dhf_and_ghost(void)
{
    static const char DHF_GHOST_WFX[] =
        "<Number of Nuclei>\n2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n2\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n1.0 0.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n0.0 0.0 0.0\n0.0 0.0 10.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n1\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n1\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n1.0\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n3\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n"
        " 1 1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n1 0 0 0 0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0.5 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n2\n</Spinor Number>\n"
        " 1 -1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 1 0 0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0.5 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n3\n</Spinor Number>\n"
        " 2 1 0.5 0.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0 100 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n";

    const char *path = AIM_BINARY_DIR "/test_loader_4c_dhf_ghost.wfx";
    CHECK(write_text_file(path, DHF_GHOST_WFX) == AIM_OK, "write 4C DHF ghost fixture");

    int32_t st = 0;
    aim_wfn *scalar = aim_wfn_load_wfx(path, &st);
    CHECK(!scalar && st == AIM_ERR_UNSUPPORTED, "scalar load refuses 4C DHF fixture (status %d)", (int)st);
    aim_wfn_destroy(scalar);

    aim_wfx_4c_density *bad = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
    CHECK(!bad && st == AIM_ERR_UNSUPPORTED, "4C DHF refuses non-DHF kind (%d)", (int)st);
    aim_wfx_4c_density_destroy(bad);
    bad = aim_wfx_4c_density_load_state(path, 2, "DHF", &st);
    CHECK(!bad && st == AIM_ERR_UNSUPPORTED, "4C DHF refuses state ordinal 2 (%d)", (int)st);
    aim_wfx_4c_density_destroy(bad);

    aim_wfx_4c_density *scf = aim_wfx_4c_density_load_state(path, 1, "SCF", &st);
    CHECK(scf && st == AIM_OK, "4C DHF accepts SCF alias (%d)", (int)st);
    aim_wfx_4c_density_destroy(scf);

    aim_wfx_4c_density *dhf = aim_wfx_4c_density_load_state(path, 1, "DHF", &st);
    CHECK(dhf && st == AIM_OK, "load 4C DHF occupation density (%d)", (int)st);
    if (!dhf) return;

    int32_t ordinal = 0, root = 0, sym = 0, n = 0;
    double nelec = 0.0, trace = 0.0, d_re[9] = {0}, d_im[9] = {0};
    char kind[32] = {0};
    CHECK(aim_wfx_4c_density_get_state(dhf, &ordinal, kind, (int32_t)sizeof(kind), &root, &sym, &nelec, &trace) ==
              AIM_OK && ordinal == 1 && strcmp(kind, "DHF") == 0 && fabs(nelec - 2.0) < 1e-14 &&
              fabs(trace - 2.0) < 1e-14,
          "4C DHF state metadata: ord=%d kind=%s nelec=%.12f trace=%.12f", (int)ordinal, kind, nelec, trace);
    CHECK(aim_wfx_4c_density_get_rdm(dhf, &n, 9, d_re, d_im) == AIM_OK && n == 3, "4C DHF 3x3 1-RDM");
    CHECK(fabs(d_re[0] - 1.0) < 1e-15 && fabs(d_re[4] - 1.0) < 1e-15 && fabs(d_re[8]) < 1e-15 &&
              fabs(d_re[1]) < 1e-15 && fabs(d_im[0]) < 1e-15,
          "4C DHF 1-RDM diagonal occupations");

    aim_density_source src;
    memset(&src, 0, sizeof(src));
    CHECK(aim_wfx_4c_density_as_source(dhf, &src) == AIM_OK && src.n_centers == 1 && src.center_xyz &&
              fabs(src.center_xyz[0]) < 1e-15 && fabs(src.center_xyz[1]) < 1e-15 && fabs(src.center_xyz[2]) < 1e-15,
          "ghost Z=0 center filtered from source (n_centers=%d)", (int)src.n_centers);

    const double pts[3][3] = {{0.0, 0.0, 0.0}, {0.3, -0.2, 0.4}, {0.0, 0.0, 10.0}};
    for (int p = 0; p < 3; ++p) {
        double rho = 0.0, grad[3] = {0}, hess[9] = {0};
        CHECK(aim_wfx_4c_density_eval_point(dhf, pts[p], 2, &rho, grad, hess) == AIM_OK, "DHF eval point %d", p);
        const double r2 = pts[p][0] * pts[p][0] + pts[p][1] * pts[p][1] + pts[p][2] * pts[p][2];
        const double expect_rho = 2.5 * exp(-2.0 * r2);
        CHECK(fabs(rho - expect_rho) <= 1e-13 * (1.0 + expect_rho),
              "DHF rho[%d]=%.15e vs %.15e (virtual occ=0 excluded)", p, rho, expect_rho);
        if (p < 2) {
            for (int i = 0; i < 3; ++i) {
                const double expect_g = -4.0 * pts[p][i] * expect_rho;
                CHECK(fabs(grad[i] - expect_g) < 1e-13, "DHF grad[%d][%d]=%.15e vs %.15e", p, i, grad[i], expect_g);
                for (int j = 0; j < 3; ++j) {
                    const double expect_h = (16.0 * pts[p][i] * pts[p][j] - (i == j ? 4.0 : 0.0)) * expect_rho;
                    CHECK(fabs(hess[3 * i + j] - expect_h) < 1e-12, "DHF hess[%d][%d,%d]=%.15e vs %.15e",
                          p, i, j, hess[3 * i + j], expect_h);
                }
            }
        }
    }

    aim_kinetic_eval_fn keval = NULL;
    aim_int kscratch = 0;
    CHECK(aim_wfx_4c_density_as_kinetic_source(dhf, &keval, &kscratch) == AIM_OK && keval && kscratch > 0,
          "4C DHF kinetic source");
    if (keval && kscratch > 0) {
        double *ks = (double *)calloc((size_t)kscratch, sizeof(double));
        double Tdirac = NAN, Kdirac = NAN, jvec[3] = {NAN, NAN, NAN};
        CHECK(ks != NULL, "alloc DHF kinetic scratch");
        if (ks) {
            CHECK(keval(dhf, pts[1], ks, &Tdirac, &Kdirac) == AIM_OK && isfinite(Tdirac) && isfinite(Kdirac),
                  "4C DHF kinetic eval");
            free(ks);
        }
        CHECK(aim_wfx_4c_density_eval_current(dhf, pts[1], jvec) == AIM_OK &&
                  hypot(hypot(jvec[0], jvec[1]), jvec[2]) < 1e-14,
              "Kramers-paired real 4C DHF current vanishes");
    }
    aim_wfx_4c_density_destroy(dhf);

    /* All-zero charges fallback keeps n_atoms rather than leaving 0 centers */
    char *all_ghost = replace_text_once(DHF_GHOST_WFX, "<Nuclear Charges>\n1.0 0.0\n", "<Nuclear Charges>\n0.0 0.0\n");
    CHECK(all_ghost != NULL, "build all-ghost charges text");
    if (all_ghost) {
        const char *gpath = AIM_BINARY_DIR "/test_loader_4c_all_ghost.wfx";
        CHECK(write_text_file(gpath, all_ghost) == AIM_OK, "write all-ghost fixture");
        dhf = aim_wfx_4c_density_load_state(gpath, 1, "DHF", &st);
        CHECK(dhf && st == AIM_OK, "load all-ghost fixture");
        if (dhf) {
            CHECK(aim_wfx_4c_density_as_source(dhf, &src) == AIM_OK && src.n_centers == 2,
                  "all-ghost fallback preserves n_atoms=%d", (int)src.n_centers);
            aim_wfx_4c_density_destroy(dhf);
        }
        free(all_ghost);
    }
}

static void test_4c_dhf_flow_and_guide(aim_ctx *ctx)
{
    const double norm_1s = pow(2.0 / 3.14159265358979323846, 0.75);
    const double c_l = sqrt(0.8) * norm_1s;
    const double c_s = sqrt(0.2) * norm_1s;
    char wfx_buf[4096];
    int nw = snprintf(
        wfx_buf, sizeof(wfx_buf),
        "<Number of Nuclei>\n2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n2\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n1.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n0.0 0.0 -1.5\n0.0 0.0 1.5\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n2\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 2\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n1 1\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n1.0 1.0\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n"
        " 1 1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0  0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0  0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n2\n</Spinor Number>\n"
        " 1 -1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0  0 0 %.17g 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0  0 0 %.17g 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n",
        c_l, c_s, c_l, c_s);
    CHECK(nw > 0 && nw < (int)sizeof(wfx_buf), "format 4C DHF dimer fixture");

    const char *path = AIM_BINARY_DIR "/test_loader_4c_dhf_dimer.wfx";
    CHECK(write_text_file(path, wfx_buf) == AIM_OK, "write 4C DHF dimer fixture");

    int32_t st = 0;
    aim_wfx_4c_density *dhf = aim_wfx_4c_density_load_state(path, 1, "DHF", &st);
    CHECK(dhf && st == AIM_OK, "load 4C DHF dimer (%d)", (int)st);
    if (!dhf) return;

    aim_density_source src;
    memset(&src, 0, sizeof(src));
    CHECK(aim_wfx_4c_density_as_source(dhf, &src) == AIM_OK && src.n_centers == 2,
          "4C DHF dimer source (centers=%d)", (int)src.n_centers);

    aim_kinetic_eval_fn keval = NULL;
    aim_int kscratch = 0;
    CHECK(aim_wfx_4c_density_as_kinetic_source(dhf, &keval, &kscratch) == AIM_OK && keval && kscratch > 0,
          "4C DHF dimer kinetic source");
    CHECK(aim_ctx_set_basin_kinetic(ctx, keval, dhf, kscratch) == AIM_OK, "set 4C kinetic callback");

    aim_basin_flow_options fopts;
    memset(&fopts, 0, sizeof(fopts));
    fopts.density_cutoff = 1e-9;
    fopts.flow_step_tolerance = 1e-6;
    fopts.population_tolerance = 1e-4;
    fopts.max_angular_patches = 64;
    fopts.max_radial_panels = 512;

    aim_basin_flow_result plain[4], guided[4];
    aim_density_basins_report rep_plain, rep_guided;
    memset(plain, 0, sizeof(plain));
    memset(guided, 0, sizeof(guided));
    memset(&rep_plain, 0, sizeof(rep_plain));
    memset(&rep_guided, 0, sizeof(rep_guided));

    CHECK(aim_ctx_set_basin_guide(ctx, NULL) == AIM_OK, "clear guide before plain 4C flow");
    int32_t rc_plain = aim_integrate_density_basins_flow_source(ctx, &src, NULL, &fopts, 4, plain, &rep_plain);
    CHECK(rc_plain == AIM_OK && rep_plain.n_basins == 2,
          "plain 4C flow rc=%d basins=%d sum_N=%.9f", (int)rc_plain, (int)rep_plain.n_basins, rep_plain.sum_N);

    aim_multipole_approx_density_options copts;
    memset(&copts, 0, sizeof(copts));
    copts.lmax = 2;
    aim_multipole_approx_density *mad = aim_multipole_approx_density_build_source(ctx, &src, &copts, &st);
    CHECK(mad != NULL && st == AIM_OK, "build 4C multipole approximate density lmax=2 (st=%d)", (int)st);
    if (mad) {
        aim_density_source gsrc;
        memset(&gsrc, 0, sizeof(gsrc));
        CHECK(aim_multipole_approx_density_as_source(mad, &gsrc) == AIM_OK, "4C multipole approximate density as source");
        CHECK(aim_ctx_set_basin_guide(ctx, &gsrc) == AIM_OK, "set 4C basin guide");

        int32_t rc_guided = aim_integrate_density_basins_flow_source(ctx, &src, NULL, &fopts, 4, guided, &rep_guided);
        CHECK(rc_guided == AIM_OK && rep_guided.n_basins == 2,
              "guided 4C flow rc=%d basins=%d sum_N=%.9f", (int)rc_guided, (int)rep_guided.n_basins, rep_guided.sum_N);
        CHECK(fabs(rep_guided.sum_N - 2.0) < 1e-4, "4C guided sum_N=%.9f vs 2.0", rep_guided.sum_N);

        for (int32_t i = 0; i < 2; ++i) {
            CHECK(guided[i].status == AIM_OK && guided[i].converged == 1,
                  "4C basin %d converged (st=%d conv=%d)", (int)i, (int)guided[i].status, (int)guided[i].converged);
            CHECK(fabs(guided[i].N - 1.0) < 1e-4, "4C basin %d N=%.9f vs 1.0", (int)i, guided[i].N);
            CHECK(isfinite(guided[i].G) && isfinite(guided[i].K) && fabs(guided[i].G - guided[i].K) < 1e-12,
                  "4C basin %d G==K==T_Dirac (G=%.12g K=%.12g)", (int)i, guided[i].G, guided[i].K);
            CHECK(fabs(guided[i].N - plain[i].N) <= 1e-5,
                  "4C basin %d guided/plain N diff=%.3e", (int)i, fabs(guided[i].N - plain[i].N));
            CHECK(fabs(guided[i].G - plain[i].G) <= 1e-5 && fabs(guided[i].K - plain[i].K) <= 1e-5,
                  "4C basin %d guided/plain T_Dirac diff=(%.3e, %.3e)",
                  (int)i, fabs(guided[i].G - plain[i].G), fabs(guided[i].K - plain[i].K));
        }

        CHECK(aim_ctx_set_basin_guide(ctx, NULL) == AIM_OK, "clear 4C basin guide");
        aim_multipole_approx_density_destroy(mad);
    }

    CHECK(aim_ctx_set_basin_kinetic(ctx, NULL, NULL, 0) == AIM_OK, "clear 4C kinetic callback");
    aim_wfx_4c_density_destroy(dhf);
}

static void test_4c_bie_1e_self_interaction_and_complex(aim_ctx *ctx)
{
    /* Single complex 4c spinor on Z=1 atom (c=10.0), normalized across L (s, pz) and S (s, px, py). */
    const double alpha = 1.25;
    const double n_s = 1.0, n_pz = 0.3, s_s = 0.12, s_px = 0.18, s_py = 0.14;
    const double s_fac = 1.0 / (4.0 * alpha);
    const double g0 = pow(3.14159265358979323846 / (2.0 * alpha), 1.5);
    const double norm = 1.0 / sqrt(g0 * ((n_s * n_s + s_s * s_s) + s_fac * (n_pz * n_pz + s_px * s_px + s_py * s_py)));
    const double cLs_r = norm * n_s, cLpz_r = norm * 0.25, cLpz_i = norm * sqrt(n_pz * n_pz - 0.25 * 0.25);
    const double cSs_i = norm * s_s, cSpx_r = norm * 0.10, cSpx_i = norm * sqrt(s_px * s_px - 0.01);
    const double cSpy_i = norm * s_py;

    char wfx[4096];
    snprintf(wfx, sizeof(wfx),
        "<Number of Nuclei>\n1\n</Number of Nuclei>\n"
        "<Number of Primitives>\n4\n</Number of Primitives>\n"
        "<Number of Electrons>\n1\n</Number of Electrons>\n"
        "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 1 1 1\n</Primitive Centers>\n"
        "<Primitive Types>\n1 2 3 4\n</Primitive Types>\n"
        "<Primitive Exponents>\n%.16e %.16e %.16e %.16e\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DC 10.0\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n4\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 1 1 1\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n1 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n%.16e %.16e %.16e %.16e\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n1\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n"
        " 1 1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " %.16e 0.0  0.0 0.0  0.0 0.0  %.16e %.16e\n"
        " 0.0 0.0  0.0 0.0  0.0 0.0  0.0 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 %.16e  0.0 0.0  0.0 %.16e  0.0 0.0\n"
        " 0.0 0.0  %.16e %.16e  0.0 0.0  0.0 0.0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n",
        alpha, alpha, alpha, alpha, alpha, alpha, alpha, alpha,
        cLs_r, cLpz_r, cLpz_i, cSs_i, cSpy_i, cSpx_r, cSpx_i);

    const char *path = AIM_BINARY_DIR "/test_loader_4c_bie_1e.wfx";
    CHECK(write_text_file(path, wfx) == AIM_OK, "write 1e complex 4c fixture");
    int32_t st = 0;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &st);
    CHECK(d != NULL && st == AIM_OK, "load 1e complex 4c fixture (st=%d)", (int)st);
    if (!d) return;

    int32_t tier = -1; double res = -1.0, lamc = -1.0;
    CHECK(aim_wfx_4c_density_xc_info(d, &tier, &res, &lamc) == AIM_OK &&
          tier == AIM_XC_NONE && res == 0.0 && lamc == 0.0,
          "1e xc_info tier=%d res=%.3g", (int)tier, res);

    const double r1[9] = {0.1, -0.2, 0.3, -0.4, 0.15, -0.1, 0.0, 0.2, -0.35};
    const double r2[9] = {-0.25, 0.35, -0.15, 0.2, -0.3, 0.4, 0.1, -0.2, 0.3};
    double rho2[3], h2[3], xc2[3];
    CHECK(aim_wfx_4c_density_eval_pair_density(d, 3, r1, r2, rho2, h2, xc2) == AIM_OK, "1e eval pair density");
    for (int i = 0; i < 3; ++i) {
        CHECK(h2[i] > 0.0 && fabs(rho2[i]) < 1e-14 && fabs(h2[i] + xc2[i]) < 1e-14,
              "1e pair self-cancellation pt %d rho2=%.3e h=%.3e xc=%.3e", i, rho2[i], h2[i], xc2[i]);
    }

    aim_basin_flow_options fopts = {1e-12, 2e-8, 1e-6, 1024, 1024};
    aim_4c_bie_options iopts = {0, 0, AIM_SYM_C1, NULL, NULL, &fopts};
    aim_4c_atom_bie atom;
    aim_4c_bie_report rep;
    CHECK(aim_wfx_4c_bie(ctx, d, &iopts, 1, &atom, NULL, &rep) == AIM_OK, "1e 4c BIE");
    CHECK(fabs(atom.N - 1.0) < 1e-6, "1e BIE N=%.9f", atom.N);
    CHECK(atom.V_ee_coulomb_hartree > 0.1 && fabs(atom.V_ee_coulomb_total) < 1e-11,
          "1e Coulomb H=%.9f total=%.3e", atom.V_ee_coulomb_hartree, atom.V_ee_coulomb_total);
    CHECK(atom.V_ee_gaunt_hartree < -1e-4 && fabs(atom.V_ee_gaunt_total) < 1e-11,
          "1e Gaunt H=%.9f total=%.3e", atom.V_ee_gaunt_hartree, atom.V_ee_gaunt_total);
    CHECK(fabs(atom.V_ee_breit_retard_hartree) > 1e-6 && fabs(atom.V_ee_breit_retard_total) < 1e-11,
          "1e Breit retard H=%.9e total=%.3e", atom.V_ee_breit_retard_hartree, atom.V_ee_breit_retard_total);
    CHECK(fabs(atom.V_ee_breit_total) < 1e-11 && fabs(atom.lambda_loc - 1.0) < 1e-5,
          "1e Breit tot=%.3e lambda=%.8f", atom.V_ee_breit_total, atom.lambda_loc);

    aim_wfx_4c_density_destroy(d);
}

static void test_4c_bie_closed_shell_2e_analytical_breit(aim_ctx *ctx)
{
    /* Exact closed-form WL15 oracle (task-3997): 2 Kramers electrons, alpha=1.5, c=10.0, Z=2.0 */
    char wfx[4096];
    const int fixture_ok = aim_test_4c_he_2e_breit_wfx(wfx, sizeof(wfx));
    CHECK(fixture_ok, "format 2e DCB oracle fixture");
    if (!fixture_ok) return;

    const char *path = AIM_BINARY_DIR "/test_loader_4c_bie_2e_breit.wfx";
    CHECK(write_text_file(path, wfx) == AIM_OK, "write 2e DCB oracle fixture");
    int32_t st = 0;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &st);
    CHECK(d != NULL && st == AIM_OK, "load 2e DCB fixture");
    if (!d) return;

    int32_t tier = -1;
    CHECK(aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_HF_EXCHANGE,
          "2e xc_info HF_EXCHANGE (tier=%d)", (int)tier);
    char *ks = replace_text_once(wfx, "<Kramers Spinor Count>",
        "<AIM Exchange-Correlation Functional>LDA</AIM Exchange-Correlation Functional>\n<Kramers Spinor Count>");
    const char *ks_path = AIM_BINARY_DIR "/test_loader_4c_ks.wfx";
    CHECK(ks && write_text_file(ks_path, ks) == AIM_OK, "write KS orbitals without pair data");
    if (ks) {
        aim_wfx_4c_density *ks_density = aim_wfx_4c_density_load_state(ks_path, 1, "DHF", &st);
        double energy;
        CHECK(ks_density && aim_wfx_4c_density_xc_info(ks_density, &tier, NULL, NULL) == AIM_OK &&
              tier == AIM_XC_UNAVAILABLE &&
              aim_4c_mol_ref_energy(ctx, ks_density, AIM_4C_BIE_COULOMB, &energy) == AIM_ERR_UNSUPPORTED,
              "a KS projector alone cannot determine the interacting pair energy");
        aim_wfx_4c_density_destroy(ks_density);
        free(ks);
        remove(ks_path);
    }

    aim_basin_flow_options fopts = {1e-12, 2e-8, 1e-6, 1024, 1024};
    aim_4c_bie_options iopts = {0, 0, AIM_SYM_C1, NULL, NULL, &fopts};
    aim_4c_atom_bie atom;
    aim_4c_bie_report rep;
    CHECK(aim_wfx_4c_bie(ctx, d, &iopts, 1, &atom, NULL, &rep) == AIM_OK, "2e DCB 4c BIE");

    const double ref_T = 3.656633221850613;
    const double ref_Vne = -7.721771693127974;
    const double ref_coul_h = 2.762129646004307;
    const double ref_coul_x = -1.381064823002153;
    const double ref_gaunt = 0.03534083073653016;
    const double ref_ret = -0.001016019439526106;
    const double ref_breit = 0.03432481129700405;
    const double ref_dc = ref_T + ref_Vne + ref_coul_h + ref_coul_x;
    double energy;
    CHECK(aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &energy) == AIM_OK &&
          fabs(energy - ref_dc) < 1e-11, "analytic DC %.12f", energy);
    CHECK(aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_GAUNT, &energy) == AIM_OK &&
          fabs(energy - (ref_dc + ref_gaunt)) < 1e-11, "analytic DCG %.12f", energy);
    CHECK(aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_BREIT, &energy) == AIM_OK &&
          fabs(energy - (ref_dc + ref_breit)) < 1e-11, "analytic DCB %.12f", energy);
    CHECK(aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_BREIT | AIM_4C_BIE_COULOMB, &energy) == AIM_ERR_ARG &&
          isnan(energy), "refuse a bitmask as the single whole-molecule operator selector");

    CHECK(fabs(atom.N - 2.0) < 1e-6, "2e N=%.9f vs 2.0", atom.N);
    CHECK(fabs(atom.T_dirac - ref_T) < 1e-5, "2e T_Dirac=%.9f vs %.9f", atom.T_dirac, ref_T);
    CHECK(fabs(atom.V_ne_self - ref_Vne) < 1e-5, "2e Vne=%.9f vs %.9f", atom.V_ne_self, ref_Vne);
    CHECK(fabs(atom.V_ee_coulomb_hartree - ref_coul_h) < 1e-5 &&
          fabs(atom.V_ee_coulomb_xc - ref_coul_x) < 1e-5 &&
          fabs(atom.V_ee_coulomb_total - (ref_coul_h + ref_coul_x)) < 1e-5,
          "2e Coul H=%.9f X=%.9f", atom.V_ee_coulomb_hartree, atom.V_ee_coulomb_xc);
    CHECK(fabs(atom.V_ee_gaunt_hartree) < 1e-11 && fabs(atom.V_ee_gaunt_xc - ref_gaunt) < 1e-6,
          "2e Gaunt H=%.3e X=%.9f vs %.9f", atom.V_ee_gaunt_hartree, atom.V_ee_gaunt_xc, ref_gaunt);
    CHECK(fabs(atom.V_ee_breit_retard_hartree) < 1e-11 &&
          fabs(atom.V_ee_breit_retard_xc - ref_ret) < 1e-6 &&
          fabs(atom.V_ee_breit_total - ref_breit) < 1e-6,
          "2e Retard X=%.9f vs %.9f, BreitTot=%.9f vs %.9f",
          atom.V_ee_breit_retard_xc, ref_ret, atom.V_ee_breit_total, ref_breit);
    CHECK(fabs(atom.lambda_loc - 2.0) < 1e-5, "2e lambda=%.8f vs 2.0", atom.lambda_loc);
    CHECK(rep.finite_nucleus == 0 && rep.closure_verified == 1 && isnan(rep.ref_energy_total),
          "2e point nucleus & automatic closure flags");
    CHECK(fabs(rep.ref_N - 2.0) < 1e-13 && fabs(rep.ref_T_dirac - ref_T) < 1e-12 &&
          fabs(rep.ref_V_ne - ref_Vne) < 1e-12 &&
          fabs(rep.closure_residual_N) < 1e-6 && fabs(rep.closure_residual_T_dirac) < 1e-5 &&
          fabs(rep.closure_residual_V_ne) < 1e-5 &&
          fabs(rep.sum_dipole[2] - rep.ref_dipole[2]) < 1e-6,
          "2e exact whole-molecule trace closure (dN=%.2e dT=%.2e dV=%.2e dDz=%.2e)",
          rep.closure_residual_N, rep.closure_residual_T_dirac, rep.closure_residual_V_ne,
          rep.sum_dipole[2] - rep.ref_dipole[2]);

    aim_wfx_4c_density_destroy(d);
}

static int write_4c_state_catalog(FILE *fp, const double gam[256], int mismatch,
                                 const char *ensemble_metadata, int active_only_unavailable)
{
    const int n_spinors = gam ? 4 : 2;
    const int n_ranks = gam ? 2 : 1;
    const int n_pair = active_only_unavailable ? 2 : n_spinors;
    const char *identity = "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
        "<AIM State ID>\n 42\n</AIM State ID>\n"
        "<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n"
        "<AIM Native Root>\n 5\n</AIM Native Root>\n"
        "<AIM Native Root Index Base>\n 0\n</AIM Native Root Index Base>\n"
        "<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n"
        "<AIM State Symmetry>\n A1\n</AIM State Symmetry>\n"
        "<AIM Has State Multiplicity>\n 0\n</AIM Has State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 0\n</AIM Has State Spin Projection>\n"
        "<AIM Has State Energy>\n 1\n</AIM Has State Energy>\n"
        "<AIM State Energy Hartree>\n -2.75\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n 1\n</AIM Has Ensemble ID>\n"
        "<AIM Ensemble ID>\n 8\n</AIM Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n 1\n</AIM Has Ensemble Member>\n"
        "<AIM Ensemble Member>\n 1\n</AIM Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n 1\n</AIM Has Ensemble Weight>\n"
        "<AIM Ensemble Weight>\n 0\n</AIM Ensemble Weight>\n";
    if (fputs(identity, fp) == EOF) return 0;
    if (fprintf(fp, "<AIM State Solved>\n 1\n</AIM State Solved>\n"
                    "<AIM State Converged>\n %d\n</AIM State Converged>\n"
                    "<AIM State Selected>\n 1\n</AIM State Selected>\n",
                active_only_unavailable ? 0 : 1) < 0) return 0;
    for (int rank = 1; rank <= n_ranks; ++rank) {
        if (fprintf(fp,
            "<AIM RDM Block Link>\n<AIM RDM Record ID>\n %d\n</AIM RDM Record ID>\n"
            "<AIM RDM Rank>\n %d\n</AIM RDM Rank>\n"
            "<AIM WFX State Ordinal>\n %d\n</AIM WFX State Ordinal>\n"
            "<AIM Density Kind>\n CI_UNRELAXED\n</AIM Density Kind>\n"
            "<AIM RDM Storage>\n RDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n",
            rank, rank, rank == 1 ? (active_only_unavailable ? 1 : 2) : 1) < 0) return 0;
    }
    if (fprintf(fp, "</AIM State Identity Record>\n</AIM RDM State Catalog>\n") < 0 ||
        (ensemble_metadata && fputs(ensemble_metadata, fp) == EOF) ||
        fprintf(fp, "<AIM RDM Basis Maps>\n<AIM RDM Basis Root>\n"
              "<AIM RDM Basis ID>\n test_spinors\n</AIM RDM Basis ID>\n"
              "<AIM RDM Basis Function Count>\n %d\n</AIM RDM Basis Function Count>\n"
              "</AIM RDM Basis Root>\n", n_spinors) < 0)
        return 0;
    if (active_only_unavailable && fputs(
        "<AIM RDM Basis Map>\n<AIM RDM Basis ID>\n test_active\n</AIM RDM Basis ID>\n"
        "<AIM RDM Parent Basis ID>\n test_spinors\n</AIM RDM Parent Basis ID>\n"
        "<AIM State ID>\n -1\n</AIM State ID>\n"
        "<AIM RDM Parent Function Count>\n 4\n</AIM RDM Parent Function Count>\n"
        "<AIM RDM Function Count>\n 2\n</AIM RDM Function Count>\n"
        "<AIM RDM Coefficients Real>\n 1 0 0 1 0 0 0 0\n</AIM RDM Coefficients Real>\n"
        "<AIM Active-to-Parent Map>\n 0 1\n</AIM Active-to-Parent Map>\n</AIM RDM Basis Map>\n", fp) == EOF) return 0;
    if (fputs("</AIM RDM Basis Maps>\n<AIM RDM Tensor Blocks>\n", fp) == EOF) return 0;
    const double occupations[] = {0.9, 0.9, 0.1, 0.1};
    for (int rank = 1; rank <= n_ranks; ++rank) {
        const int dim = rank == 2 && active_only_unavailable ? n_pair : n_spinors;
        const char *basis_id = rank == 2 && active_only_unavailable ? "test_active" : "test_spinors";
        if (fprintf(fp,
            "<AIM RDM Tensor Block>\n<AIM RDM Record ID>\n %d\n</AIM RDM Record ID>\n"
            "<AIM Bra State ID>\n 42\n</AIM Bra State ID>\n"
            "<AIM Ket State ID>\n 42\n</AIM Ket State ID>\n"
            "<AIM RDM Rank>\n %d\n</AIM RDM Rank>\n", rank, rank) < 0) return 0;
        for (int axis = 0; axis < 2 * rank; ++axis) {
            if (fprintf(fp, "<AIM RDM Species Axis>\n electron\n</AIM RDM Species Axis>\n"
                      "<AIM RDM Basis Axis>\n %s\n</AIM RDM Basis Axis>\n"
                      "<AIM RDM Axis Dimension>\n %d\n</AIM RDM Axis Dimension>\n", basis_id, dim) < 0) return 0;
        }
        if (fprintf(fp,
            "<AIM RDM Density Kind>\n CI_UNRELAXED\n</AIM RDM Density Kind>\n"
            "<AIM RDM Normalization>\n particle_counting\n</AIM RDM Normalization>\n"
            "<AIM RDM Basis Scope>\n %s\n</AIM RDM Basis Scope>\n"
            "<AIM RDM Representation>\n real\n</AIM RDM Representation>\n"
            "<AIM RDM Index Convention>\n aim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
            "<AIM RDM Metric Convention>\n orthonormal_delta\n</AIM RDM Metric Convention>\n"
            "<AIM RDM Has Trace>\n 0\n</AIM RDM Has Trace>\n"
            "<AIM RDM Has Expected Trace>\n 0\n</AIM RDM Has Expected Trace>\n"
            "<AIM RDM Trace Tolerance>\n 0\n</AIM RDM Trace Tolerance>\n"
            "<AIM RDM Trace Verified>\n 0\n</AIM RDM Trace Verified>\n"
            "<AIM RDM Real Values>\n", rank == 2 && active_only_unavailable ? "active_space" : "full_basis") < 0) return 0;
        if (rank == 1) {
            for (int p = 0; p < n_spinors; ++p)
                for (int q = 0; q < n_spinors; ++q) {
                    double rho = p == q ? (gam ? occupations[p] : 0.5) : 0.0;
                    if (gam && p == q && mismatch) rho = occupations[(p + 2) % 4];
                    if (fprintf(fp, " %.17g", rho) < 0) return 0;
                }
        } else {
            for (int p = 0; p < dim; ++p)
                for (int r = 0; r < dim; ++r)
                    for (int q = 0; q < dim; ++q)
                        for (int s = 0; s < dim; ++s)
                            if (fprintf(fp, " %.17g", gam[((p * 4 + q) * 4 + r) * 4 + s]) < 0) return 0;
        }
        if (fputs("\n</AIM RDM Real Values>\n</AIM RDM Tensor Block>\n", fp) == EOF) return 0;
    }
    if (fputs("</AIM RDM Tensor Blocks>\n", fp) == EOF) return 0;
    if (active_only_unavailable && fputs("<AIM RDM Coverage>\n<AIM RDM Coverage Record>\n"
        "<AIM State ID>\n 42\n</AIM State ID>\n<AIM RDM Rank>\n 2\n</AIM RDM Rank>\n"
        "<AIM Density Kind>\n CI_UNRELAXED\n</AIM Density Kind>\n"
        "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n"
        "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n"
        "<AIM RDM Coverage Status>\n ACTIVE_SPACE_ONLY\n</AIM RDM Coverage Status>\n"
        "</AIM RDM Coverage Record>\n</AIM RDM Coverage>\n", fp) == EOF) return 0;
    if (!gam && fputs("<AIM RDM Coverage>\n<AIM RDM Coverage Record>\n"
        "<AIM State ID>\n 42\n</AIM State ID>\n<AIM RDM Rank>\n 2\n</AIM RDM Rank>\n"
        "<AIM Density Kind>\n CI_UNRELAXED\n</AIM Density Kind>\n"
        "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n"
        "<AIM RDM Species Leg>\n electron\n</AIM RDM Species Leg>\n"
        "<AIM RDM Coverage Status>\n NOT_APPLICABLE\n</AIM RDM Coverage Status>\n"
        "</AIM RDM Coverage Record>\n</AIM RDM Coverage>\n", fp) == EOF) return 0;
    if (active_only_unavailable && fputs(
        "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n", fp) == EOF) return 0;
    return fputs("<End of WFX File>\n", fp) != EOF;
}

static int write_active_pair_block(FILE *fp, const double gam[256])
{
    if (fputs("<Kramers State Specific Active 2-RDMs>\n 1 2 4\n"
              "<Active Spinor Map>\n 1 2\n</Active Spinor Map>\n"
              "<K2RDM Block>\n 1 CI_UNRELAXED 2\n<Real Part>\n", fp) == EOF) return 0;
    for (int p = 0; p < 2; ++p)
        for (int q = 0; q < 2; ++q)
            for (int r = 0; r < 2; ++r)
                for (int s = 0; s < 2; ++s)
                    if (fprintf(fp, " %.17g", gam[((p * 4 + q) * 4 + r) * 4 + s]) < 0) return 0;
    if (fputs("\n</Real Part>\n<Imag Part>\n", fp) == EOF) return 0;
    for (int i = 0; i < 16; ++i)
        if (fprintf(fp, " 0%s", i % 4 == 3 ? "\n" : "") < 0) return 0;
    return fputs("</Imag Part>\n</K2RDM Block>\n</Kramers State Specific Active 2-RDMs>\n", fp) != EOF;
}

static void test_4c_catalog_active_only_pair_unavailable(aim_ctx *ctx, const char *base, const double gam[256])
{
    const char *wfx = AIM_BINARY_DIR "/test_loader_4c_active_pair_unavailable.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_loader_4c_active_pair_unavailable.aimh5";
    FILE *fp = fopen(wfx, "wb");
    CHECK(fp != NULL, "open active-only pair fixture");
    if (!fp) return;
    const size_t base_len = strlen(base);
    const int wrote = fwrite(base, 1u, base_len, fp) == base_len &&
                      write_active_pair_block(fp, gam) && write_4c_state_catalog(fp, gam, 0, NULL, 1);
    const int closed = fclose(fp) == 0;
    CHECK(wrote && closed, "write selected active-only pair fixture");
    if (!wrote || !closed) return;

    const double p1[3] = {0.2, -0.3, 0.45}, p2[3] = {-0.15, 0.25, -0.6};
    int32_t status = AIM_OK, tier = -1;
    aim_wfx_4c_density *density = aim_wfx_4c_density_load_project_state(wfx, &status);
    aim_wfx_state_identity identity;
    double rho_wfx = 0.0, pair = 0.0;
    CHECK(density && status == AIM_OK &&
          aim_wfx_4c_density_get_state_identity(density, &identity) == AIM_OK &&
          identity.identity_record_present && identity.state_id == 42 && identity.native_root == 5 &&
          identity.selected && identity.solved && !identity.converged,
          "catalog-bound nonconverged 4C one-RDM loads and keeps exact state status (rc=%d)", (int)status);
    CHECK(density && aim_wfx_4c_density_eval_point(density, p1, 0, &rho_wfx, NULL, NULL) == AIM_OK && rho_wfx > 0.0 &&
          aim_wfx_4c_density_xc_info(density, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE &&
          aim_wfx_4c_density_eval_pair_density(density, 1, p1, p2, &pair, NULL, NULL) == AIM_ERR_UNSUPPORTED,
          "active-only unavailable pair leaves one-body field usable and pair observables refused");
    aim_4c_atom_bie atoms[2];
    CHECK(density && aim_wfx_4c_bie(ctx, density, NULL, 2, atoms, NULL, NULL) == AIM_ERR_UNSUPPORTED,
          "active-only unavailable pair refuses full-space 4C BIE");
    aim_wfx_4c_density_destroy(density);

    char *valid_text = read_all(wfx);
    char *full_claim = valid_text ? replace_text_once(valid_text, "ACTIVE_SPACE_ONLY", "AVAILABLE") : NULL;
    const char *contradictory = AIM_BINARY_DIR "/test_loader_4c_active_pair_contradictory.wfx";
    CHECK(full_claim && write_text_file(contradictory, full_claim) == AIM_OK,
          "write contradictory full-pair coverage fixture");
    free(full_claim);
    status = AIM_OK;
    density = aim_wfx_4c_density_load_project_state(contradictory, &status);
    CHECK(!density && status != AIM_OK,
          "active-space tensor cannot be relabelled as complete full-space pair coverage");
    aim_wfx_4c_density_destroy(density);
    (void)remove(contradictory);

    const char *unmarked = AIM_BINARY_DIR "/test_loader_4c_active_pair_unmarked.wfx";
    char *without_marker = valid_text ? replace_text_once(
        valid_text, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n", "") : NULL;
    CHECK(without_marker && write_text_file(unmarked, without_marker) == AIM_OK,
          "write active-only pair fixture without explicit unavailability marker");
    free(without_marker);
    status = AIM_OK;
    density = aim_wfx_4c_density_load_project_state(unmarked, &status);
    CHECK(!density && status != AIM_OK,
          "active-space pair coverage without an explicit unavailable marker remains refused");
    aim_wfx_4c_density_destroy(density);
    (void)remove(unmarked);
    free(valid_text);

    if (aim_has_hdf5()) {
        CHECK(aim_wfx_to_h5(wfx, h5) == AIM_OK, "convert active-only pair fixture to native AIM-H5");
        status = AIM_OK;
        density = aim_wfx_4c_density_load_project_state(h5, &status);
        double rho_h5 = 0.0;
        CHECK(density && status == AIM_OK &&
              aim_wfx_4c_density_get_state_identity(density, &identity) == AIM_OK &&
              identity.identity_record_present && identity.state_id == 42 && identity.native_root == 5 &&
              identity.selected && identity.solved && !identity.converged &&
              aim_wfx_4c_density_eval_point(density, p1, 0, &rho_h5, NULL, NULL) == AIM_OK &&
              fabs(rho_wfx - rho_h5) <= 1e-13,
              "native AIM-H5 retains the exact selected nonconverged one-RDM (rc=%d)", (int)status);
        CHECK(density && aim_wfx_4c_density_xc_info(density, &tier, NULL, NULL) == AIM_OK &&
              tier == AIM_XC_UNAVAILABLE &&
              aim_wfx_4c_density_eval_pair_density(density, 1, p1, p2, &pair, NULL, NULL) == AIM_ERR_UNSUPPORTED &&
              aim_wfx_4c_bie(ctx, density, NULL, 2, atoms, NULL, NULL) == AIM_ERR_UNSUPPORTED,
              "native AIM-H5 retains pair unavailability and refuses full-space pair analysis");
        aim_wfx_4c_density_destroy(density);
        (void)remove(h5);
    }
    (void)remove(wfx);
}

static void test_4c_catalog_selection(const char *base, const double gam[256])
{
    const char *paths[] = {AIM_BINARY_DIR "/test_loader_4c_catalog.wfx",
                           AIM_BINARY_DIR "/test_loader_4c_catalog_mismatch.wfx",
                           AIM_BINARY_DIR "/test_loader_4c_catalog_nested_ensemble.wfx"};
    static const char nested_ensemble[] =
        "<State Ensemble Metadata>\n"
        "<state_average>\n 1\n</state_average>\n"
        "<n_roots>\n 1\n</n_roots>\n"
        "<n_sa_weights>\n 1\n</n_sa_weights>\n"
        "<weights_state_mapping_resolved>\n 1\n</weights_state_mapping_resolved>\n"
        "<state_ids>\n 0\n</state_ids>\n"
        "<sa_weights>\n 1.0\n</sa_weights>\n"
        "</State Ensemble Metadata>\n";
    size_t base_len = strlen(base);
    const char *base_end = strstr(base, "<End of WFX File>");
    if (base_end) base_len = (size_t)(base_end - base);
    for (int i = 0; i < 3; ++i) {
        FILE *fp = fopen(paths[i], "wb");
        CHECK(fp != NULL, "open spinor catalog fixture");
        if (!fp) return;
        int wrote = fwrite(base, 1, base_len, fp) == base_len &&
                    write_4c_state_catalog(fp, gam, i == 1, i == 2 ? nested_ensemble : NULL, 0);
        const int closed = fclose(fp) == 0;
        CHECK(wrote && closed, "write spinor catalog fixture");
        if (!wrote || !closed) return;
    }

    int32_t rc = AIM_OK, tier = 0, state = 0, root = 0, symmetry = 0;
    double nelec = 0.0, trace = 0.0;
    char kind[64];
    aim_wfx_state_identity identity;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(paths[0], &rc);
    CHECK(d && rc == AIM_OK &&
          aim_wfx_4c_density_get_state(d, &state, kind, sizeof(kind), &root, &symmetry, &nelec, &trace) == AIM_OK &&
          state == 2 && strcmp(kind, "CI_UNRELAXED") == 0 &&
          aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM,
          "catalog-selected spinor state binds its independent pair ordinal, rc=%d", (int)rc);
    CHECK(d && aim_wfx_4c_density_get_state_identity(d, &identity) == AIM_OK &&
          identity.identity_record_present && identity.state_id == 42 && identity.native_root == 5 &&
          identity.selected && identity.solved && identity.converged &&
          identity.has_energy && identity.energy_hartree == -2.75,
          "project spinor handle retains the selected native identity and energy");
    aim_wfx_4c_density_destroy(d);

    d = aim_wfx_4c_density_load_project_state(paths[2], &rc);
    CHECK(d && rc == AIM_OK && aim_wfx_4c_density_get_state_identity(d, &identity) == AIM_OK &&
          identity.state_id == 42 && identity.has_energy && identity.energy_hartree == -2.75,
          "catalog-bound 4C selection accepts nested producer ensemble metadata and uses catalog energy, rc=%d",
          (int)rc);
    aim_wfx_4c_density_destroy(d);

    const char *no_catalog_path = AIM_BINARY_DIR "/test_loader_4c_nested_ensemble_without_catalog.wfx";
    FILE *fp = fopen(no_catalog_path, "wb");
    CHECK(fp != NULL, "open unbound nested ensemble fixture");
    if (fp) {
        int wrote = fwrite(base, 1, base_len, fp) == base_len && fputs(nested_ensemble, fp) != EOF &&
                    fputs("<End of WFX File>\n", fp) != EOF;
        int closed = fclose(fp) == 0;
        CHECK(wrote && closed, "write unbound nested ensemble fixture");
        d = aim_wfx_4c_density_load_state(no_catalog_path, 2, "CI_UNRELAXED", &rc);
        CHECK(!d && rc == AIM_ERR_PARSE,
              "nested ensemble metadata without a bound catalog remains invalid for legacy selection, rc=%d",
              (int)rc);
        aim_wfx_4c_density_destroy(d);
        remove(no_catalog_path);
    }

    char *nested_text = read_all(paths[2]);
    const char *duplicate_path = AIM_BINARY_DIR "/test_loader_4c_duplicate_ensemble_outer.wfx";
    char *duplicate_outer = nested_text ? replace_text_once(nested_text, "</State Ensemble Metadata>",
        "</State Ensemble Metadata>\n<State Ensemble Metadata>\n<n_roots>\n1\n</n_roots>\n"
        "</State Ensemble Metadata>") : NULL;
    CHECK(duplicate_outer && write_text_file(duplicate_path, duplicate_outer) == AIM_OK,
          "write duplicate ensemble wrapper fixture");
    free(duplicate_outer);
    d = aim_wfx_4c_density_load_project_state(duplicate_path, &rc);
    CHECK(!d && rc == AIM_ERR_PARSE, "duplicate ensemble outer blocks are refused, rc=%d", (int)rc);
    aim_wfx_4c_density_destroy(d);
    remove(duplicate_path);

    const char *malformed_catalog_path = AIM_BINARY_DIR "/test_loader_4c_malformed_catalog_ensemble.wfx";
    char *malformed_catalog = nested_text ? replace_text_once(nested_text,
        "<AIM State ID>\n 42\n</AIM State ID>",
        "<AIM State ID>\n 42\n</AIM State ID>\n<AIM State ID>\n 42\n</AIM State ID>") : NULL;
    CHECK(malformed_catalog && write_text_file(malformed_catalog_path, malformed_catalog) == AIM_OK,
          "write malformed catalog with nested ensemble fixture");
    free(malformed_catalog);
    d = aim_wfx_4c_density_load_project_state(malformed_catalog_path, &rc);
    CHECK(!d && rc == AIM_ERR_PARSE, "malformed state catalog remains refused, rc=%d", (int)rc);
    aim_wfx_4c_density_destroy(d);
    remove(malformed_catalog_path);
    free(nested_text);

    aim_wfx_state_selector request = {.mode = AIM_WFX_SELECT_NATIVE_ROOT,
        .density_kind = AIM_WFX_CI_UNRELAXED, .native_root = 5, .native_root_index_base = 0, .symmetry = "A1"};
    d = aim_wfx_4c_density_load_state_identity(paths[0], &request, &identity, &rc);
    CHECK(d && rc == AIM_OK && identity.state_id == 42 && identity.native_root == 5 && identity.wfx_state == 2 &&
          identity.has_ensemble_weight && identity.ensemble_weight == 0.0 &&
          strcmp(identity.symmetry, "A1") == 0, "exact native root and file ordinal remain distinct, rc=%d", (int)rc);
    aim_wfx_4c_density_destroy(d);
    if (aim_has_hdf5()) {
        const char *container = AIM_BINARY_DIR "/test_loader_4c_catalog.aimh5";
        remove(container);
        rc = aim_wfx_to_h5(paths[0], container);
        CHECK(rc == AIM_OK, "store spinor state catalog as AIM-H5, rc=%d", (int)rc);
        if (rc == AIM_OK) {
            d = aim_wfx_4c_density_load_state_identity(container, &request, NULL, &rc);
            CHECK(d && rc == AIM_OK && aim_wfx_4c_density_get_state_identity(d, &identity) == AIM_OK &&
                  identity.state_id == 42 && identity.has_energy && identity.energy_hartree == -2.75 &&
                  identity.has_ensemble_weight && identity.ensemble_weight == 0.0 &&
                  aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM,
                  "AIM-H5 retains the selected spinor pair binding, rc=%d", (int)rc);
            aim_wfx_4c_density_destroy(d);
            remove(container);
        }
    }
    request.symmetry = "B1";
    d = aim_wfx_4c_density_load_state_identity(paths[0], &request, NULL, &rc);
    CHECK(!d && rc == AIM_ERR_UNSUPPORTED, "absent exact root refuses legacy fallback, rc=%d", (int)rc);
    aim_wfx_4c_density_destroy(d);
    d = aim_wfx_4c_density_load_project_state(paths[1], &rc);
    CHECK(!d && rc == AIM_ERR_PARSE, "spinor tensor/compatibility block mismatch refuses project selection, rc=%d", (int)rc);
    aim_wfx_4c_density_destroy(d);
    for (int i = 0; i < 3; ++i) remove(paths[i]);
}

static void test_4c_fixed_number_ensemble(aim_ctx *ctx)
{
    const char *path = AIM_BINARY_DIR "/test_loader_fixed_number_kramers.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_loader_fixed_number_kramers.aimh5";
    const double alpha = 1.25, small_weight = 0.0025, pi = 3.14159265358979323846;
    const double norm = pow(2.0 * alpha / pi, 0.75);
    const double large = norm * sqrt(1.0 - small_weight), small = norm * sqrt(small_weight);
    /* Both partners have the same charge density. Their s-type small
     * component makes the momentum cross term odd in the molecular trace. */
    const double reference = -2.0 * 100.0 * small_weight - 2.0 * sqrt(2.0 * alpha / pi);
    FILE *fp = fopen(path, "wb");
    CHECK(fp != NULL, "open fixed-N Kramers fixture");
    if (!fp) return;
    int wrote = fprintf(fp,
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Electrons>\n 1\n</Number of Electrons>\n"
        "<Number of Primitives>\n 1\n</Number of Primitives>\n<Nuclear Charges>\n 1\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0 0 0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n %.17g\n</Primitive Exponents>\n"
        "<Relativistic Hamiltonian>\n 4C-DC 10\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n 1\n</Small Component Primitive Count>\n"
        "<Small Component Primitive Centers>\n 1\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n 1\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n %.17g\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n 1\n</Spinor Number>\n 1 1 -0.5 0.5 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.17g 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 %.17g 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n 2\n</Spinor Number>\n 1 -1 -0.5 0.5 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0 0 %.17g 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.17g 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n<Kramers State Specific Spinor 1-RDMs>\n"
        "<KRDM Block>\n 2 CI_UNRELAXED 2\n<Real Part>\n 0.5 0 0 0.5\n</Real Part>\n"
        "<Imag Part>\n 0 0 0 0\n</Imag Part>\n</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n",
        alpha, alpha, large, small, large, -small) > 0 && write_4c_state_catalog(fp, NULL, 0, NULL, 0);
    int closed = fclose(fp) == 0;
    CHECK(wrote && closed, "write fixed-N Kramers fixture");
    if (!wrote || !closed) return;
    int have_h5 = aim_has_hdf5();
    if (have_h5) {
        int32_t rc = aim_wfx_to_h5(path, h5);
        CHECK(rc == AIM_OK, "convert fixed-N Kramers fixture (%d)", (int)rc);
        have_h5 = rc == AIM_OK;
    }

    const char *paths[] = {path, h5};
    for (int i = 0; i <= have_h5; ++i) {
        int32_t rc = AIM_OK;
        aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(paths[i], &rc);
        CHECK(d && rc == AIM_OK, "load Kramers ensemble (%d)", (int)rc);
        if (!d) continue;
        const double p[3] = {0.1, -0.2, 0.3}, q[3] = {-0.5, 0.2, -0.1};
        double pair = NAN, hartree = NAN, xc = NAN, energy = NAN;
        CHECK(aim_wfx_4c_density_eval_pair_density(d, 1, p, q, &pair, &hartree, &xc) == AIM_OK &&
              pair == 0.0 && hartree > 0.0 && xc == -hartree, "fixed-N point pair %.9g, H %.9g, XC %.9g", pair, hartree, xc);
        for (unsigned op = AIM_4C_BIE_COULOMB; op <= AIM_4C_BIE_BREIT; op *= 2u) {
            CHECK(aim_4c_mol_ref_energy(ctx, d, op, &energy) == AIM_OK && fabs(energy - reference) < 1e-11,
                  "fixed-N spinor molecular energy %.15g vs %.15g", energy, reference);
        }
        if (i == 0) {
            aim_4c_atom_bie atom;
            aim_4c_bie_report report;
            memset(&atom, 0, sizeof(atom));
            CHECK(aim_wfx_4c_bie(ctx, d, NULL, 1, &atom, NULL, &report) == AIM_OK &&
                  fabs(atom.N - 1.0) < 1e-12 && fabs(atom.lambda_loc - 1.0) < 1e-12 &&
                  atom.V_ee_coulomb_hartree > 0.0 && atom.V_ee_coulomb_xc == -atom.V_ee_coulomb_hartree &&
                  atom.E_coulomb == atom.E_dcg && atom.E_dcg == atom.E_dcb && fabs(atom.E_dcb - reference) < 1e-11,
                  "fixed-N regional energy %.15g, population %.15g, localization %.15g", atom.E_dcb, atom.N, atom.lambda_loc);
        }
        aim_wfx_4c_density_destroy(d);
    }
    aim_wfx_4c_density *legacy = aim_wfx_4c_density_load_state(path, 2, "CI_UNRELAXED", NULL);
    double energy = NAN;
    CHECK(legacy && aim_4c_mol_ref_energy(ctx, legacy, AIM_4C_BIE_COULOMB, &energy) == AIM_ERR_UNSUPPORTED,
          "legacy ordinal selection leaves an unqualified fractional pair unavailable");
    aim_wfx_4c_density_destroy(legacy);
    remove(path);
    if (have_h5) remove(h5);
}

static void test_project_state_with_second_state_pair(const char *one_state_wfx, const double gam[256])
{
    /* Move the correlated state, including its 2-RDM, to ordinal two. The
     * first state's complementary occupations can arise from the orthogonal CI state. */
    char *second = replace_text_once(one_state_wfx, "\n 1 CI_UNRELAXED 4\n", "\n 2 CI_UNRELAXED 4\n");
    char *paired = replace_text_once(second, "\n 1 CI_UNRELAXED_GAMMA_APRQ 4\n",
                                     "\n 2 CI_UNRELAXED_GAMMA_APRQ 4\n");
    free(second);
    char *two_roots = replace_text_once(paired, "\n 1 4 4\n<Active Spinor Map>",
                                        "\n 2 4 4\n<Active Spinor Map>");
    free(paired);
    const char ci_projector[] = "<Real Part>\n1 0 0 0  0 1 0 0  0 0 0 0  0 0 0 0\n</Real Part>\n"
                                "<Imag Part>\n0 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0\n</Imag Part>\n";
    const char relaxed[] = "<Real Part>\n0.1 0 0 0  0 0.1 0 0  0 0 0.9 0  0 0 0 0.9\n</Real Part>\n"
                           "<Imag Part>\n0 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0\n</Imag Part>\n";
    char extra[512];
    snprintf(extra, sizeof(extra), "<KRDM Block>\n 1 CI_UNRELAXED 4\n%s</KRDM Block>\n"
             "<KRDM Block>\n 1 ZVEC_RELAXED 4\n%s</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>",
             ci_projector, relaxed);
    char *mixed = replace_text_once(two_roots, "</Kramers State Specific Spinor 1-RDMs>", extra);
    free(two_roots);
    char *without_functional = replace_text_once(mixed,
        "<AIM Exchange-Correlation Functional>LDA</AIM Exchange-Correlation Functional>\n", "");
    free(mixed);
    const char *path = AIM_BINARY_DIR "/test_loader_4c_second_state_pair.wfx";
    char *independent_pair = without_functional ? replace_text_once(
        without_functional,
        "<K2RDM Block>\n 2 CI_UNRELAXED_GAMMA_APRQ 4\n",
        "<K2RDM Block>\n 1 CI_UNRELAXED_GAMMA_APRQ 4\n") : NULL;
    int wrote = without_functional && write_text_file(path, without_functional) == AIM_OK;
    free(without_functional);
    CHECK(wrote, "write both state-one densities and the state-two pair");
    if (!wrote) { free(independent_pair); return; }

    int32_t st = 0, state = 0, root = 0, sym = 0, tier = -1;
    char kind[64];
    double n, trace;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(path, &st);
    CHECK(d && st == AIM_OK && aim_wfx_4c_density_get_state(d, &state, kind, sizeof(kind), &root, &sym,
          &n, &trace) == AIM_OK && state == 1 && strcmp(kind, "ZVEC_RELAXED") == 0 &&
          aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE,
          "prefer the first state's relaxed density when only the second state supplies its 2-RDM");
    aim_wfx_4c_density_destroy(d);
    d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
    const double p1[3] = {0.2, -0.3, 0.45}, p2[3] = {-0.15, 0.25, -0.6};
    double rho2 = 0.0;
    CHECK(d && st == AIM_OK && aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK &&
          tier == AIM_XC_UNAVAILABLE &&
          aim_wfx_4c_density_eval_pair_density(d, 1, p1, p2, &rho2, NULL, NULL) == AIM_ERR_UNSUPPORTED,
          "an idempotent first-state 1-RDM cannot borrow the second state's active 2-RDM");
    aim_wfx_4c_density_destroy(d);
    d = aim_wfx_4c_density_load_state(path, 2, "CI_UNRELAXED", &st);
    CHECK(d && st == AIM_OK && aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK &&
          tier == AIM_XC_EXACT_2RDM, "the second state's explicit selection retains its exact pair");
    aim_wfx_4c_density_destroy(d);

    /* The AIM state catalog can link state 2's rank-1 block at ordinal 2 to its
     * rank-2 block at ordinal 1. The new pair-aware API must honor both links. */
    const char *path_independent = AIM_BINARY_DIR "/test_loader_4c_independent_rdm_ordinals.wfx";
    int wrote_independent = independent_pair &&
        write_text_file(path_independent, independent_pair) == AIM_OK;
    CHECK(wrote_independent, "write state-2 1-RDM ordinal 2 / 2-RDM ordinal 1 fixture");
    if (wrote_independent) {
        d = aim_wfx_4c_density_load_state_pair(path_independent, 2, "CI_UNRELAXED", 1, &st);
        double pair_rho = 0.0;
        CHECK(d && st == AIM_OK && aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK &&
              tier == AIM_XC_EXACT_2RDM &&
              aim_wfx_4c_density_eval_pair_density(d, 1, p1, p2, &pair_rho, NULL, NULL) == AIM_OK &&
              fabs(pair_rho - 0.5069231980921238) < 1e-12,
              "state 2 links rank-1 ordinal 2 to rank-2 ordinal 1 (tier=%d rho=%.15f)",
              tier, pair_rho);
        aim_wfx_4c_density_destroy(d);

        d = aim_wfx_4c_density_load_state_pair(path_independent, 2, "CI_UNRELAXED", 0, &st);
        CHECK(d && st == AIM_OK && aim_wfx_4c_density_xc_info(d, &tier, NULL, NULL) == AIM_OK &&
              tier == AIM_XC_UNAVAILABLE,
              "an explicit zero pair ordinal does not borrow another rank's ordinal");
        aim_wfx_4c_density_destroy(d);
        test_4c_catalog_selection(independent_pair, gam);
    }
    free(independent_pair);
}

static char *make_k2rdm_fixture(const char *header, const double gamma[256], int include_functional)
{
    size_t cap = strlen(header) + 8192;
    char *text = (char *)malloc(cap);
    if (!text) return NULL;
    int n = snprintf(text, cap, "%s<Kramers State Specific Active 2-RDMs>\n 1 4 4\n"
                     "<Active Spinor Map>\n 1 2 3 4\n</Active Spinor Map>\n"
                     "<K2RDM Block>\n 1 CI_UNRELAXED_GAMMA_APRQ 4\n<Real Part>\n", header);
    if (n < 0 || (size_t)n >= cap) goto fail;
    size_t used = (size_t)n;
    for (int i = 0; i < 256; ++i) {
        n = snprintf(text + used, cap - used, " %.16e%s", gamma[i], i % 8 == 7 ? "\n" : "");
        if (n < 0 || (size_t)n >= cap - used) goto fail;
        used += (size_t)n;
    }
    n = snprintf(text + used, cap - used, "</Real Part>\n<Imag Part>\n");
    if (n < 0 || (size_t)n >= cap - used) goto fail;
    used += (size_t)n;
    for (int i = 0; i < 32; ++i) {
        static const char zeros[] = " 0 0 0 0 0 0 0 0\n";
        if (sizeof(zeros) > cap - used) goto fail;
        memcpy(text + used, zeros, sizeof(zeros) - 1);
        used += sizeof(zeros) - 1;
    }
    n = snprintf(text + used, cap - used, "</Imag Part>\n</K2RDM Block>\n"
                 "</Kramers State Specific Active 2-RDMs>\n%s",
                 include_functional ? "<AIM Exchange-Correlation Functional>LDA</AIM Exchange-Correlation Functional>\n" : "");
    if (n >= 0 && (size_t)n < cap - used) return text;
fail:
    free(text);
    return NULL;
}

static void test_4c_bie_correlated_k2rdm_and_unavailable(aim_ctx *ctx)
{
    /* 2-center H2-like correlated 2e CI |Psi> = c0 |0,0bar> + c1 |2,2bar>, Z=1 at z=+/-0.7, c=10.0 */
    const double alpha = 2.0, kS = 0.2;
    const double n0 = 0.78856415620452667, n1 = 0.90618277649267778;
    const double c0 = sqrt(0.9), c1 = -sqrt(0.1), w0 = 0.9, w1 = 0.1, cross = c0 * c1;
    double gam[256];
    memset(gam, 0, sizeof(gam));
    #define G4(p,q,r,s,v) gam[(((p)*4 + (q))*4 + (r))*4 + (s)] = (v)
    G4(0,0,1,1, w0); G4(1,1,0,0, w0); G4(0,1,1,0, -w0); G4(1,0,0,1, -w0);
    G4(2,2,3,3, w1); G4(3,3,2,2, w1); G4(2,3,3,2, -w1); G4(3,2,2,3, -w1);
    G4(0,2,1,3, cross); G4(1,3,0,2, cross); G4(0,3,1,2, -cross); G4(1,2,0,3, -cross);
    G4(2,0,3,1, cross); G4(3,1,2,0, cross); G4(2,1,3,0, -cross); G4(3,0,2,1, -cross);
    #undef G4

    char hdr[16384];
    snprintf(hdr, sizeof(hdr),
        "<Number of Nuclei>\n2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n8\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n1.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n0.0 0.0 -0.7\n0.0 0.0 0.7\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 1 1 1 2 2 2 2\n</Primitive Centers>\n"
        "<Primitive Types>\n1 2 3 4 1 2 3 4\n</Primitive Types>\n"
        "<Primitive Exponents>\n2.0 2.0 2.0 2.0 2.0 2.0 2.0 2.0\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB 10.0\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n8\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 1 1 1 2 2 2 2\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n1 2 3 4 1 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n2.0 2.0 2.0 2.0 2.0 2.0 2.0 2.0\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n4\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n 1 1 -0.5 0.9 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " %.16e 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0  %.16e 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0 0 0 0  0 0 0 %.16e  0 0 %.16e 0  0 %.16e 0 0\n"
        " 0 0 0 0  0 0 0 %.16e  0 0 %.16e 0  0 %.16e 0 0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n2\n</Spinor Number>\n 1 -1 -0.5 0.9 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0 0 %.16e 0  0 0 0 0  0 0 0 0  0 0 0 0  0 0 %.16e 0  0 0 0 0  0 0 0 0  0 0 0 0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0 0 0 0  0 %.16e 0 0  %.16e 0 0 0  0 0 0 %.16e\n"
        " 0 0 0 0  0 %.16e 0 0  %.16e 0 0 0  0 0 0 %.16e\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n3\n</Spinor Number>\n 1 1 0.5 0.1 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " %.16e 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0  %.16e 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0 0 0 0  0 0 0 %.16e  0 0 %.16e 0  0 %.16e 0 0\n"
        " 0 0 0 0  0 0 0 %.16e  0 0 %.16e 0  0 %.16e 0 0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n4\n</Spinor Number>\n 1 -1 0.5 0.1 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0 0 %.16e 0  0 0 0 0  0 0 0 0  0 0 0 0  0 0 %.16e 0  0 0 0 0  0 0 0 0  0 0 0 0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0 0 0 0  0 %.16e 0 0  %.16e 0 0 0  0 0 0 %.16e\n"
        " 0 0 0 0  0 %.16e 0 0  %.16e 0 0 0  0 0 0 %.16e\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n"
        "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 4\n"
        "<Real Part>\n0.9 0 0 0  0 0.9 0 0  0 0 0.1 0  0 0 0 0.1\n</Real Part>\n"
        "<Imag Part>\n0 0 0 0  0 0 0 0  0 0 0 0  0 0 0 0\n</Imag Part>\n"
        "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n",
        n0, n0, n0 * kS, -n0 * kS, n0 * kS, n0 * kS, -n0 * kS, n0 * kS,
        n0, n0, n0 * kS, n0 * kS, -n0 * kS, n0 * kS, n0 * kS, -n0 * kS,
        n1, -n1, n1 * kS, -n1 * kS, n1 * kS, -n1 * kS, n1 * kS, -n1 * kS,
        n1, -n1, n1 * kS, n1 * kS, -n1 * kS, -n1 * kS, -n1 * kS, n1 * kS);

    const char *path_unavail = AIM_BINARY_DIR "/test_loader_4c_k2_unavail.wfx";
    CHECK(write_text_file(path_unavail, hdr) == AIM_OK, "write fractional 1-RDM wfx");
    int32_t st = 0;
    aim_wfx_4c_density *du = aim_wfx_4c_density_load_state(path_unavail, 1, "CI_UNRELAXED", &st);
    CHECK(du != NULL && st == AIM_OK, "load fractional 4c wfx without 2-RDM");
    if (du) {
        int32_t utier = -1; double rhot = 0.0;
        CHECK(aim_wfx_4c_density_xc_info(du, &utier, NULL, NULL) == AIM_OK && utier == AIM_XC_UNAVAILABLE,
              "fractional 1-RDM reports AIM_XC_UNAVAILABLE (%d)", (int)utier);
        const double x0[3] = {0.2, -0.3, 0.45};
        CHECK(aim_wfx_4c_density_eval_point(du, x0, 0, &rhot, NULL, NULL) == AIM_OK && rhot > 0.0,
              "fractional 1-RDM point density stays available");
        double r2v = 0.0;
        CHECK(aim_wfx_4c_density_eval_pair_density(du, 1, x0, x0, &r2v, NULL, NULL) == AIM_ERR_UNSUPPORTED,
              "fractional 1-RDM refuses pair density");
        aim_4c_atom_bie ua[2];
        CHECK(aim_wfx_4c_bie(ctx, du, NULL, 2, ua, NULL, NULL) == AIM_ERR_UNSUPPORTED,
              "fractional 1-RDM refuses 4c BIE");
        aim_wfx_4c_density_destroy(du);
    }
    const char *original_diagonal = "0.9 0 0 0  0 0.9 0 0  0 0 0.1 0  0 0 0 0.1";
    static const struct { const char *matrix; int32_t tier; } projectors[] = {
        {"0.9999 0 0 0  0 0.9999 0 0  0 0 0.0001 0  0 0 0 0.0001", AIM_XC_UNAVAILABLE},
        {"0.666666666666667 0.471404520791032 0 0  0.471404520791032 0.333333333333333 0 0  "
         "0 0 1 0  0 0 0 0", AIM_XC_HF_EXCHANGE}
    };
    for (size_t k = 0; k < sizeof(projectors) / sizeof(projectors[0]); ++k) {
        char *text = replace_text_once(hdr, original_diagonal, projectors[k].matrix);
        CHECK(text && write_text_file(path_unavail, text) == AIM_OK, "write pair projector %zu", k);
        if (!text) continue;
        free(text);
        du = aim_wfx_4c_density_load_state(path_unavail, 1, "CI_UNRELAXED", &st);
        int32_t tier;
        CHECK(du && aim_wfx_4c_density_xc_info(du, &tier, NULL, NULL) == AIM_OK && tier == projectors[k].tier,
              "classify pair density for projector %zu", k);
        if (du && projectors[k].tier == AIM_XC_UNAVAILABLE) {
            double energy;
            CHECK(aim_4c_mol_ref_energy(ctx, du, AIM_4C_BIE_COULOMB, &energy) == AIM_ERR_UNSUPPORTED && isnan(energy),
                  "nearly occupied spinors do not fix the pair energy");
        }
        aim_wfx_4c_density_destroy(du);
    }

    char *full = make_k2rdm_fixture(hdr, gam, 1);
    CHECK(full != NULL, "alloc full K2RDM wfx");
    if (!full) return;

    const char *path_k2 = AIM_BINARY_DIR "/test_loader_4c_k2rdm.wfx";
    CHECK(write_text_file(path_k2, full) == AIM_OK, "write correlated K2RDM wfx");
    test_project_state_with_second_state_pair(full, gam);
    free(full);

    aim_wfx_4c_density *dk = aim_wfx_4c_density_load_state(path_k2, 1, "CI_UNRELAXED", &st);
    CHECK(dk != NULL && st == AIM_OK, "load correlated K2RDM wfx (st=%d)", (int)st);
    if (!dk) return;

    int32_t ktier = -1;
    CHECK(aim_wfx_4c_density_xc_info(dk, &ktier, NULL, NULL) == AIM_OK && ktier == AIM_XC_EXACT_2RDM,
          "explicit physical K2RDM determines the pair even with a functional label (tier=%d)", (int)ktier);

    const double p1[3] = {0.2, -0.3, 0.45}, p2[3] = {-0.15, 0.25, -0.6};
    double rho2 = 0.0, rho2_h = 0.0, rho2_xc = 0.0;
    CHECK(aim_wfx_4c_density_eval_pair_density(dk, 1, p1, p2, &rho2, &rho2_h, &rho2_xc) == AIM_OK,
          "K2RDM pair density eval");
    /* Exact WL15 oracle: 2 |Psi(x1,x2)|^2 = 0.5069231980921238 */
    CHECK(fabs(rho2 - 0.5069231980921238) < 1e-12, "K2RDM rho2=%.15f vs 0.5069231980921238", rho2);

    aim_basin_flow_options fopts = {1e-12, 2e-8, 2e-5, 1024, 1024};
    aim_4c_bie_options iopts = {0, 0, AIM_SYM_C1, NULL, NULL, &fopts};
    aim_4c_atom_bie atoms[2];
    double delta[4];
    aim_4c_bie_report rep;
    CHECK(aim_wfx_4c_bie(ctx, dk, &iopts, 2, atoms, delta, &rep) == AIM_OK, "correlated K2RDM 4c BIE");
    CHECK(rep.n_atoms == 2 && rep.n_basins == 2 && fabs(rep.sum_N - 2.0) < 1e-4,
          "K2RDM BIE sum_N=%.9f", rep.sum_N);
    CHECK(fabs(atoms[0].N - 1.0) < 1e-4 && fabs(atoms[1].N - 1.0) < 1e-4,
          "K2RDM BIE N=(%.6f, %.6f)", atoms[0].N, atoms[1].N);
    CHECK(fabs(atoms[0].V_nn_half - 0.5 * 0.7142857142857143) < 1e-12 &&
          fabs(rep.sum_V_nn - 0.7142857142857143) < 1e-12, "K2RDM V_nn=%.9f", rep.sum_V_nn);
    CHECK(fabs(rep.sum_V_ee_gaunt) > 1e-5 && fabs(rep.sum_V_ee_breit_retard) > 1e-7 &&
          fabs(atoms[0].V_ee_gaunt_hartree) < 1e-10,
          "K2RDM Gaunt=%.6e Retard=%.6e H_gaunt=%.3e",
          rep.sum_V_ee_gaunt, rep.sum_V_ee_breit_retard, atoms[0].V_ee_gaunt_hartree);
    CHECK(delta[0] == 0.0 && delta[3] == 0.0 && delta[1] > 0.3 && fabs(delta[1] - delta[2]) < 1e-12,
          "K2RDM delta(0,1)=%.9f", delta[1]);
    CHECK(fabs(atoms[0].lambda_loc + 0.5 * delta[1] - atoms[0].N) < 1e-4 &&
          fabs(rep.sum_lambda_plus_half_delta - rep.sum_N) < 1e-4,
          "K2RDM AOM identity lambda+0.5*delta=%.9f vs N=%.9f",
          atoms[0].lambda_loc + 0.5 * delta[1], atoms[0].N);
    CHECK(rep.closure_verified == 1 && fabs(rep.closure_residual_N) < 1e-4 &&
          fabs(rep.closure_residual_T_dirac) < 1e-4 && fabs(rep.closure_residual_V_ne) < 1e-4,
          "K2RDM 2-center closure verified (dN=%.2e dT=%.2e dV=%.2e)",
          rep.closure_residual_N, rep.closure_residual_T_dirac, rep.closure_residual_V_ne);

    /* Guide-assisted 4c BIE matches unguided cleanly */
    aim_4c_bie_options gopts = {0, 0, AIM_SYM_C1, dk, NULL, &fopts};
    aim_4c_atom_bie gatoms[2];
    aim_4c_bie_report grep;
    CHECK(aim_wfx_4c_bie(ctx, dk, &gopts, 2, gatoms, NULL, &grep) == AIM_OK &&
          fabs(gatoms[0].E_dcb - atoms[0].E_dcb) < 1e-5 &&
          fabs(gatoms[0].N - atoms[0].N) < 1e-5,
          "guided 4c K2RDM BIE matches unguided (dE=%.3e)", fabs(gatoms[0].E_dcb - atoms[0].E_dcb));

    /* Maximal 4c symmetry projection matches explicit C1 cleanly. The nuclei lie on the axis of a D_inf_h state, so
     * the flow integrates a quarter sphere (the planes x = 0 and y = 0; until the inversion stopped being taken for
     * the x mirror it took a half sphere). The populations agree to 2e-8; the electron-nucleus energy, whose
     * 1/r weight is not among the properties that the angular refinement watches (N, dipole, G, K), differs by
     * 3.6e-5 from the C1 value, which the closure residual of V_ne (7.5e-5, tolerance 1e-4) shows to be the error of
     * the sector chart and not a symmetry defect: the sample sums of rho, rho^2, x^2 rho and rho/r_B agree to 3e-8,
     * and only rho/r_A differs. The energy is compared at the closure tolerance of the report. */
    aim_4c_bie_options sopts = {0, 0, AIM_SYM_MAXIMAL, NULL, NULL, &fopts};
    aim_4c_atom_bie satoms[2];
    aim_4c_bie_report srep;
    CHECK(aim_wfx_4c_bie(ctx, dk, &sopts, 2, satoms, NULL, &srep) == AIM_OK &&
          fabs(satoms[0].N - atoms[0].N) < 1e-6 &&
          fabs(satoms[1].N - atoms[1].N) < 1e-6 &&
          fabs(satoms[0].E_dcb - atoms[0].E_dcb) < 1e-4 &&
          fabs(satoms[1].E_dcb - atoms[1].E_dcb) < 1e-4 &&
          srep.closure_verified == 1,
          "4c K2RDM AIM_SYM_MAXIMAL matches AIM_SYM_C1 parity");

    /* Corrupt-trace K2RDM block refuses pair density and BIE cleanly with AIM_XC_UNAVAILABLE */
    gam[0] = 2.5;
    char *badk2 = make_k2rdm_fixture(hdr, gam, 0);
    CHECK(badk2 != NULL, "alloc corrupt K2RDM wfx");
    if (!badk2) {
        aim_wfx_4c_density_destroy(dk);
        return;
    }
    const char *path_badk2 = AIM_BINARY_DIR "/test_loader_4c_k2_badtrace.wfx";
    CHECK(write_text_file(path_badk2, badk2) == AIM_OK, "write corrupt-trace K2RDM wfx");
    free(badk2);
    aim_wfx_4c_density *dkbad = aim_wfx_4c_density_load_state(path_badk2, 1, "CI_UNRELAXED", &st);
    int32_t btier = -1;
    CHECK(dkbad != NULL && st == AIM_OK &&
          aim_wfx_4c_density_xc_info(dkbad, &btier, NULL, NULL) == AIM_OK && btier == AIM_XC_UNAVAILABLE &&
          aim_wfx_4c_density_eval_pair_density(dkbad, 1, p1, p2, &rho2, NULL, NULL) == AIM_ERR_UNSUPPORTED &&
          aim_wfx_4c_bie(ctx, dkbad, NULL, 2, atoms, NULL, NULL) == AIM_ERR_UNSUPPORTED,
          "corrupt-trace K2RDM reports AIM_XC_UNAVAILABLE (%d) and refuses BIE", (int)btier);
    aim_wfx_4c_density_destroy(dkbad);
    test_4c_catalog_active_only_pair_unavailable(ctx, hdr, gam);
    (void)alpha; (void)rho2_h; (void)rho2_xc;
    aim_wfx_4c_density_destroy(dk);
}

static void test_4c_bie_finite_nucleus_and_closure(aim_ctx *ctx)
{
    const double alpha = 1.5, kL = 1.0 / 3.0, kS1 = 0.25, kS2 = 1.0 / 6.0;
    const double norm = 0.9480673409303200907;
    char body[4096];
    snprintf(body, sizeof(body),
        "<Number of Nuclei>\n1\n</Number of Nuclei>\n"
        "<Number of Primitives>\n4\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 1 1 1\n</Primitive Centers>\n"
        "<Primitive Types>\n1 2 3 4\n</Primitive Types>\n"
        "<Primitive Exponents>\n%.16e %.16e %.16e %.16e\n</Primitive Exponents>\n"
        "<Energy = T + Vne + Vee + Vnn>\n-2.65\n</Energy = T + Vne + Vee + Vnn>\n"
        "<State Ensemble Metadata>\n1\n1 1 1 1.0 -2.718281828 TEST_FINITE_Z\n</State Ensemble Metadata>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB 10.0\n</Relativistic Hamiltonian>\n"
        "<Nuclear Charge Distribution>\nGAUSSIAN\n</Nuclear Charge Distribution>\n"
        "<Nuclear Gaussian Exponents>\n50.0\n</Nuclear Gaussian Exponents>\n"
        "<Small Component Primitive Count>\n4\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 1 1 1\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n1 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n%.16e %.16e %.16e %.16e\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n"
        " 1 1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " %.16e 0.0 0.0 0.0  0.0 0.0 0.0 0.0  0.0 0.0 0.0 0.0  %.16e 0.0 0.0 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 0.0 0.0  0.0 0.0 0.0 %.16e  0.0 0.0 %.16e 0.0  0.0 %.16e 0.0 0.0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n2\n</Spinor Number>\n"
        " 1 -1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 %.16e 0.0  0.0 0.0 0.0 0.0  0.0 0.0 0.0 0.0  0.0 0.0 %.16e 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 0.0 0.0  0.0 %.16e 0.0 0.0  %.16e 0.0 0.0 0.0  0.0 0.0 0.0 %.16e\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n",
        alpha, alpha, alpha, alpha, alpha, alpha, alpha, alpha,
        norm, norm * kL, norm * kS2, -norm * kS2, norm * kS1,
        norm, norm * kL, norm * kS2, norm * kS2, -norm * kS1);

    const char *path = AIM_BINARY_DIR "/test_loader_4c_finite_nuc.wfx";
    CHECK(write_text_file(path, body) == AIM_OK, "write finite-nucleus 4c fixture");
    int32_t st = 0;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &st);
    CHECK(d != NULL && st == AIM_OK, "load finite-nucleus 4c fixture");
    if (d) {
        aim_basin_flow_options fopts = {1e-12, 2e-8, 1e-6, 1024, 1024};
        aim_4c_bie_options iopts = {0, 0, AIM_SYM_C1, NULL, NULL, &fopts};
        aim_4c_atom_bie atom;
        aim_4c_bie_report rep;
        CHECK(aim_wfx_4c_bie(ctx, d, &iopts, 1, &atom, NULL, &rep) == AIM_OK, "finite-nucleus 4c BIE");
        CHECK(rep.finite_nucleus == 1 && rep.closure_verified == 1,
              "finite-nucleus flags (%d, %d)", (int)rep.finite_nucleus, (int)rep.closure_verified);
        CHECK(fabs(rep.ref_energy_total - (-2.718281828)) < 1e-12, "state energy parsed %.12f", rep.ref_energy_total);
        /* The occupied Kramers pair has S = norm (i kS1 z, kS2 (i x - y)) exp(-alpha r²)
         * and its partner. Each squared Cartesian moment is the s overlap divided by 4 alpha. */
        double pair_norm = 2.0 * norm * norm * pow(3.14159265358979323846 / (2.0 * alpha), 1.5);
        double small_pop = pair_norm * (kS1 * kS1 + 2.0 * kS2 * kS2) / (4.0 * alpha);
        double t_exact = 10.0 * pair_norm * (kS1 + 2.0 * kS2) - 200.0 * small_pop;
        CHECK(fabs(rep.ref_T_dirac - t_exact) < 1e-10, "Dirac kinetic Gaussian integral %.12f vs %.12f",
              rep.ref_T_dirac, t_exact);
        CHECK(rep.ref_V_ne > -7.721771693127974 && rep.ref_V_ne < -7.0 &&
              fabs(rep.closure_residual_V_ne) < 1e-5,
              "finite-nucleus V_ne shifted & closed (sum=%.9f ref=%.9f dV=%.2e)",
              rep.sum_V_ne, rep.ref_V_ne, rep.closure_residual_V_ne);
        aim_wfx_4c_density_destroy(d);
    }

    /* Re-evaluate the same spinors with the standalone spelling emitted by HDF5.
     * At the origin S vanishes and both spinors give norm² c (2 kS2 + kS1). */
    static const struct {
        const char *tags;
        double expected_c;  /* zero expects a parse error */
    } speeds[] = {
        {"4C-DCB</Relativistic Hamiltonian>", AIM_C_AU},
        {"4C-DCB</Relativistic Hamiltonian>\n<Speed of Light au>1D+1</Speed of Light au>", 10.0},
        {"4C-DCB 10</Relativistic Hamiltonian>\n<Speed of Light au>10.0</Speed of Light au>", 10.0},
        {"4C-DCB</Relativistic Hamiltonian>\n<Speed of Light au>10</Speed of Light au>\n"
         "<Speed of Light au>10</Speed of Light au>", 10.0},
        {"4C-DCB 10</Relativistic Hamiltonian>\n<Speed of Light au>11</Speed of Light au>", 0.0},
        {"4C-DCB 10</Relativistic Hamiltonian>\n<Relativistic Hamiltonian>4C-DCB 11</Relativistic Hamiltonian>", 0.0},
        {"4C-DCB 0</Relativistic Hamiltonian>", 0.0},
        {"4C-DCB 10 extra</Relativistic Hamiltonian>", 0.0},
        {"4C-DCB</Relativistic Hamiltonian>\n<Speed of Light au>nan</Speed of Light au>", 0.0},
        {"4C-DCB</Relativistic Hamiltonian>\n<Speed of Light au>1e999</Speed of Light au>", 0.0},
        {"4C-DCB</Relativistic Hamiltonian>\n<Speed of Light au>-10</Speed of Light au>", 0.0},
        /* the c of the host that wrote the state, CODATA 2018 as DIRAC records it, differs from aim's default by 7e-10
         * in relative terms: the kinetic energy of the state must follow the declared value, not AIM_C_AU */
        {"4C-DCB 137.035999084</Relativistic Hamiltonian>", 137.035999084}, /* host-declared */
        {"4C-DCB</Relativistic Hamiltonian>\n<Speed of Light au>137.035999084</Speed of Light au>", 137.035999084} /* host-declared */
    };
    const char *speed_path = AIM_BINARY_DIR "/test_loader_4c_speed.wfx";
    size_t speed_wfx_ok = 0, speed_h5_ok = 0;
    for (size_t i = 0; i < sizeof(speeds) / sizeof(speeds[0]); ++i) {
        char *file = replace_text_once(body, "4C-DCB 10.0\n</Relativistic Hamiltonian>", speeds[i].tags);
        CHECK(file && write_text_file(speed_path, file) == AIM_OK, "write speed fixture %zu", i);
        if (!file) continue;
        free(file);
        d = aim_wfx_4c_density_load_state(speed_path, 1, "DHF", &st);
        if (speeds[i].expected_c > 0.0) {
            aim_kinetic_eval_fn eval = NULL;
            aim_int n_scratch = 0;
            const double origin[3] = {0.0};
            double G = NAN, K = NAN;
            double exact = 2.0 * norm * norm * speeds[i].expected_c * (2.0 * kS2 + kS1);
            CHECK(d && st == AIM_OK && aim_wfx_4c_density_as_kinetic_source(d, &eval, &n_scratch) == AIM_OK,
                  "load speed fixture %zu", i);
            double *scratch = n_scratch > 0 ? calloc((size_t)n_scratch, sizeof(*scratch)) : NULL;
            CHECK(scratch && eval && eval(d, origin, scratch, &G, &K) == AIM_OK &&
                  fabs(G - exact) < 1e-11 && fabs(K - exact) < 1e-11,
                  "pointwise Dirac kinetic for speed fixture %zu, %.12f vs %.12f", i, G, exact);
            if (scratch && fabs(G - exact) < 1e-11) ++speed_wfx_ok;
            free(scratch);
            /* the same state through the aimh5 conversion carries the same speed of light */
            if (aim_has_hdf5()) {
                const char *speed_h5 = AIM_BINARY_DIR "/test_loader_4c_speed.aimh5";
                remove(speed_h5);
                int32_t h5rc = aim_wfx_to_h5(speed_path, speed_h5);
                CHECK(h5rc == AIM_OK, "convert speed fixture %zu to aimh5, status %d", i, (int)h5rc);
                aim_wfx_4c_density *dh = h5rc == AIM_OK ? aim_wfx_4c_density_load_state(speed_h5, 1, "DHF", &st) : NULL;
                CHECK(dh != NULL, "load speed fixture %zu from aimh5, status %d", i, (int)st);
                if (dh) {
                    aim_kinetic_eval_fn eval_h = NULL;
                    aim_int n_scratch_h = 0;
                    double Gh = NAN, Kh = NAN;
                    double *scratch_h = NULL;
                    if (aim_wfx_4c_density_as_kinetic_source(dh, &eval_h, &n_scratch_h) == AIM_OK)
                        scratch_h = n_scratch_h > 0 ? calloc((size_t)n_scratch_h, sizeof(*scratch_h)) : NULL;
                    CHECK(scratch_h && eval_h && eval_h(dh, origin, scratch_h, &Gh, &Kh) == AIM_OK &&
                          fabs(Gh - exact) < 1e-11 && fabs(Kh - exact) < 1e-11,
                          "aimh5 route: pointwise Dirac kinetic for speed fixture %zu, %.12f vs %.12f", i, Gh, exact);
                    if (scratch_h && fabs(Gh - exact) < 1e-11) ++speed_h5_ok;
                    free(scratch_h);
                    aim_wfx_4c_density_destroy(dh);
                }
                remove(speed_h5);
            }
        } else {
            CHECK(!d && st == AIM_ERR_PARSE, "refuse invalid speed fixture %zu, status %d", i, (int)st);
        }
        aim_wfx_4c_density_destroy(d);
    }
    remove(speed_path);
    printf("4c speed fixtures: %zu through the WFX reader, %zu through the aimh5 conversion, each with the kinetic "
           "energy of the declared c\n", speed_wfx_ok, speed_h5_ok);
    CHECK(speed_wfx_ok >= 6 && (!aim_has_hdf5() || speed_h5_ok == speed_wfx_ok),
          "speed fixtures: %zu via WFX, %zu via aimh5", speed_wfx_ok, speed_h5_ok);

    char *bad_angular = replace_text_once(body, "</Primitive Types>", "</Primitive Types>\n"
        "<Primitive Exponents Lx Ly Lz>\n1000000000 1000000000 1000000000 1 0 0 0 1 0 0 0 1\n"
        "</Primitive Exponents Lx Ly Lz>");
    const char *angular_path = AIM_BINARY_DIR "/test_loader_4c_bad_angular.wfx";
    CHECK(bad_angular && write_text_file(angular_path, bad_angular) == AIM_OK, "write oversized angular exponents");
    if (bad_angular) {
        d = aim_wfx_4c_density_load_state(angular_path, 1, "DHF", &st);
        CHECK(!d && st == AIM_ERR_PARSE, "refuse overflowing angular momentum, status %d", (int)st);
        aim_wfx_4c_density_destroy(d);
        free(bad_angular);
        remove(angular_path);
    }

    /* Negative validation checks: contradictory POINT+exponent and GAUSSIAN without exponents */
    char bad1[4096];
    memcpy(bad1, body, strlen(body) + 1);
    char *gpos = strstr(bad1, "GAUSSIAN\n");
    if (gpos) {
        memcpy(gpos, "POINT   \n", 9);
        const char *pbad1 = AIM_BINARY_DIR "/test_loader_4c_bad_point.wfx";
        CHECK(write_text_file(pbad1, bad1) == AIM_OK, "write conflicting POINT nuclear wfx");
        CHECK(aim_wfx_4c_density_load_state(pbad1, 1, "DHF", &st) == NULL && st == AIM_ERR_PARSE,
              "reject POINT distribution with non-zero nuclear Gaussian exponent");
    }
    char bad2[4096];
    memcpy(bad2, body, strlen(body) + 1);
    char *eopen = strstr(bad2, "<Nuclear Gaussian Exponents>");
    char *eclose = strstr(bad2, "</Nuclear Gaussian Exponents>");
    if (eopen && eclose) {
        const char *after = eclose + strlen("</Nuclear Gaussian Exponents>");
        memmove(eopen, after, strlen(after) + 1);
        const char *pbad2 = AIM_BINARY_DIR "/test_loader_4c_bad_gauss.wfx";
        CHECK(write_text_file(pbad2, bad2) == AIM_OK, "write GAUSSIAN missing exponents wfx");
        CHECK(aim_wfx_4c_density_load_state(pbad2, 1, "DHF", &st) == NULL && st == AIM_ERR_PARSE,
              "reject GAUSSIAN distribution missing <Nuclear Gaussian Exponents>");
    }
}

static void test_4c_em_and_multiframe(void)
{
    const char *path = AIM_BINARY_DIR "/test_4c_em_traj.wfx";
    const char *trunc_path = AIM_BINARY_DIR "/test_4c_em_traj_trunc.wfx";
    const char *scalar_path = AIM_SOURCE_DIR "/tests/data/tetrahedrane_rhf_def2tzvp.wfx";
    double c = 137.035999084; /* host-declared */
    double alpha = 0.5;
    double c0 = pow(2.0 * alpha / 3.14159265358979323846, 0.75) / sqrt(1.0 + 3.0 / (4.0 * c * c));
    double sc = c0 / (2.0 * c);
    double c1 = pow(2.0 * 0.8 / 3.14159265358979323846, 0.75);

    FILE *fp = fopen(path, "wb");
    CHECK(fp != NULL, "create 4c multi-frame EM test wfx");
    if (!fp) return;
    fprintf(fp,
        "<Title>\n 4c EM Multi-Frame Test\n</Title>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 1\n</Number of Primitives>\n"
        "<Number of Electrons>\n 1\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1\n</Primitive Centers>\n"
        "<Primitive Types>\n 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n %.15e\n</Primitive Exponents>\n"
        "<Small Component Primitive Count>\n 3\n</Small Component Primitive Count>\n"
        "<Small Component Primitive Centers>\n 1 1 1\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n %.15e %.15e %.15e\n</Small Component Primitive Exponents>\n"
        "<Relativistic Hamiltonian>\n Dirac-Coulomb %.15e\n</Relativistic Hamiltonian>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n 1\n</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Kramers Spinor Count>\n 1\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.15e 0.0 0.0 0.0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0.0 0.0 %.15e 0.0  0.0 0.0 0.0 %.15e  0.0 %.15e 0.0 0.0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n"
        "<Kramers State Specific Spinor 1-RDMs>\n"
        " <KRDM Block>\n 1 DHF 1\n  <Real Part>\n 1.0\n </Real Part>\n  <Imag Part>\n 0.0\n </Imag Part>\n </KRDM Block>\n"
        "</Kramers State Specific Spinor 1-RDMs>\n"
        "<Field Gauge Origin>\n 0.0 0.0 1.0\n</Field Gauge Origin>\n"
        "<London GIAO Flag>\n 1\n</London GIAO Flag>\n"
        "<Frequency Dependent Electromagnetic Fields>\n 1\n"
        " <EM Mode>\n CW 0.05 0.0 0.0 0.0 0.0  0.01 0.0 0.0  0.0 0.0 0.0  0.0 0.0 0.02  0.0 0.0 0.0  0.0 0.0 0.0  0.0 0.0 0.0\n </EM Mode>\n"
        "</Frequency Dependent Electromagnetic Fields>\n"
        "<Frequency Response 1-RDMs>\n <FRDM1 Block>\n MAGZ 0.05 0.0 1 1\n"
        "  <Real Part>\n 0.25\n </Real Part>\n  <Imag Part>\n -0.5\n </Imag Part>\n </FRDM1 Block>\n</Frequency Response 1-RDMs>\n"
        "<AIM Extended WFX Version>\n AIM-WFX-3.0\n</AIM Extended WFX Version>\n"
        "<Time-Dependent Wavefunction Frames>\n<Number of Frames>\n 2\n</Number of Frames>\n"
        "<Frame>\n<Time Step Index>\n 0\n</Time Step Index>\n<Time Units>\n AU\n</Time Units>\n<Time>\n 0.0\n</Time>\n"
        "<External Field>\n 0.0 0.0 0.0  0.0 0.0 0.01\n</External Field>\n</Frame>\n"
        "<Frame>\n<Time Step Index>\n 4\n</Time Step Index>\n<Time Units>\n FS\n</Time Units>\n<Time>\n 0.048377686531714\n</Time>\n"
        "<Nuclear Velocities>\n 0.01 0.02 -0.03\n</Nuclear Velocities>\n"
        "<External Field>\n 0.002 0.0 0.0  0.0 0.0 0.03\n</External Field>\n"
        "<Primitive Exponents>\n 0.8\n</Primitive Exponents>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n %.15e 0.0 0.0 0.0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n 0.0 0.0 0.0 0.0  0.0 0.0 0.0 0.0  0.0 0.0 0.0 0.0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n</Frame>\n"
        "</Time-Dependent Wavefunction Frames>\n<End of WFX File>\n",
        alpha, alpha, alpha, alpha, c, c0, sc, sc, sc, c1);
    fclose(fp);

    int32_t st = AIM_ERR_PARSE;
    CHECK(aim_wfx_4c_frame_count(scalar_path, &st) == -1 && st == AIM_ERR_UNSUPPORTED,
          "4c frame_count rejects non-4c scalar wfx");
    int32_t fc = aim_wfx_4c_frame_count(path, &st);
    CHECK(fc == 2 && st == AIM_OK, "4c frame_count reports 2 frames");

    aim_wfx_frame_meta m0 = {0}, m1 = {0};
    aim_wfx_4c_density *d0 = aim_wfx_4c_load_frame(path, 0, 1, "DHF", &m0, &st);
    aim_wfx_4c_density *d1 = aim_wfx_4c_load_frame(path, 1, 1, "DHF", &m1, &st);
    CHECK(d0 != NULL && d1 != NULL && st == AIM_OK, "4c loads frames 0 and 1");
    if (d0 && d1) {
        aim_em_field_spec spec0 = {0}, spec1 = {0};
        aim_em_pulse_mode pm0[1];
        int32_t np0 = 0;
        CHECK(aim_wfx_4c_density_get_em_field(d0, &spec0) == AIM_OK &&
              aim_wfx_4c_density_get_em_field(d1, &spec1) == AIM_OK &&
              aim_wfx_4c_density_get_em_pulse_modes(d0, &np0, 1, pm0) == AIM_OK,
              "4c EM field and pulse getters succeed");
        CHECK(np0 == 1 && spec0.has_gauge_origin == 1 && spec0.london_giao == 1 &&
              fabs(spec0.bfield[2] - 0.01) < 1e-13 && fabs(spec0.time_au) < 1e-13,
              "4c frame 0 EM metadata matches");
        CHECK(m1.frame_index == 1 && m1.time_step_index == 4 && m1.has_nuclear_velocities == 1 &&
              fabs(spec1.time_au - 2.0) < 1e-12 && fabs(spec1.efield[0] - 0.002) < 1e-13 &&
              fabs(spec1.bfield[2] - 0.03) < 1e-13,
              "4c frame 1 FS time conversion and field override match");
        CHECK(aim_wfx_4c_density_freq_response_1rdm_count(d1) == 1 &&
              aim_wfx_4c_density_freq_response_2rdm_count(d1) == 0,
              "4c freq response counts match");
        aim_freq_response_meta fmeta = {0};
        double fre[1] = {0.0}, fim[1] = {0.0};
        CHECK(aim_wfx_4c_density_get_freq_response_1rdm(d1, 0, &fmeta, 1, fre, fim) == AIM_OK &&
              strcmp(fmeta.label, "MAGZ") == 0 && fmeta.is_4c == 1 &&
              fabs(fre[0] - 0.25) < 1e-13 && fabs(fim[0] + 0.5) < 1e-13,
              "4c freq response 1-RDM values match");

        const double origin[3] = {0.0, 0.0, 0.0};
        double rho0 = 0.0, rho1 = 0.0;
        CHECK(aim_wfx_4c_density_eval_point(d0, origin, 0, &rho0, NULL, NULL) == AIM_OK &&
              aim_wfx_4c_density_eval_point(d1, origin, 0, &rho1, NULL, NULL) == AIM_OK &&
              rho1 > rho0 * 1.5,
              "4c frame 1 tightened exponent increases nuclear density");
    }
    CHECK(aim_wfx_4c_load_frame(path, 2, 1, "DHF", NULL, &st) == NULL && st == AIM_ERR_RANGE,
          "4c load_frame rejects out-of-range frame index");
    {
        FILE *fr = fopen(path, "rb");
        CHECK(fr != NULL, "reopen 4c traj for truncation check");
        if (fr) {
            fseek(fr, 0, SEEK_END);
            long sz = ftell(fr);
            fseek(fr, 0, SEEK_SET);
            char *fbuf = (char *)malloc((size_t)sz + 1);
            if (fbuf && fread(fbuf, 1, (size_t)sz, fr) == (size_t)sz) {
                FILE *fw = fopen(trunc_path, "wb");
                if (fw) {
                    fwrite(fbuf, 1, (size_t)(sz > 100 ? sz - 100 : sz / 2), fw);
                    fclose(fw);
                }
            }
            free(fbuf);
            fclose(fr);
            CHECK(aim_wfx_4c_frame_count(trunc_path, &st) == -1 && st == AIM_ERR_PARSE,
                  "4c frame_count rejects truncated multi-frame wfx");
        }
    }
    aim_wfx_4c_density_destroy(d0);
    aim_wfx_4c_density_destroy(d1);
}

/* c_loader runs every check but the one on the real DIRAC export of Li2, which the case c_loader_4c_li2 (argument
 * 4c_li2_external) runs: without the file that case is Skipped and says so, and c_loader is not made to pass or skip by it. */
int main(int argc, char **argv)
{
    if (argc > 1 && strcmp(argv[1], "4c_li2_external") == 0) {
        test_4c_selected_density();
        printf("test_loader 4c_li2_external: %d failure(s)\n", n_fail);
        return n_fail ? 1 : aim_test_status(0);
    }
    if (argc > 1) {
        fprintf(stderr, "usage: test_loader [4c_li2_external]\n");
        return 2;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    test_open_shells(ctx);
    test_raw_channels(ctx);
    test_incomplete(ctx);
    test_open_shell_molecule(ctx);
    test_4c_imaginary_density_oracle();
    test_large_only_spinor_operators(ctx);
    test_4c_nuclear_repulsion(ctx);
    test_4c_dhf_and_ghost();
    test_4c_dhf_flow_and_guide(ctx);
    test_4c_bie_1e_self_interaction_and_complex(ctx);
    test_4c_fixed_number_ensemble(ctx);
    test_4c_bie_closed_shell_2e_analytical_breit(ctx);
    test_4c_bie_correlated_k2rdm_and_unavailable(ctx);
    test_4c_bie_finite_nucleus_and_closure(ctx);
    test_4c_em_and_multiframe();
    aim_ctx_destroy(ctx);
    printf("test_loader: %d failure(s)\n", n_fail);
    return n_fail ? 1 : 0;
}
