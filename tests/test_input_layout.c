/*
 * test_input_layout.c -- an input whose lines or extents disagree with its own counts is refused, never loaded as
 * another system.
 *
 *   wfn_lines  A .wfn is read by position: the header gives the counts, then the atom lines, the CENTRE ASSIGNMENTS,
 *              the TYPE ASSIGNMENTS and the EXPONENTS follow in that order. A line repeated or dropped in those
 *              sections used to shift what came after it (two atoms at the origin, the centres of the wrong
 *              primitives) and the file loaded with AIM_OK. Every such file is refused with AIM_ERR_PARSE; the intact
 *              file, its CRLF form, its form without a final newline and the Wide-WFN that aim writes from it still
 *              load, with the same density.
 *   wfn_charge A classic .wfn atom line without its "CHARGE = q" was given the charge 1.0, and one with no number after
 *              the "=" the charge 0.0; both are refused with AIM_ERR_PARSE now.
 *   rdm_axis   <AIM RDM Axis Dimension> sized a buffer before anything compared it with the file: a few lines that
 *              declare a tensor of 2^31 values made the loader ask for 16 GiB, or for 2^62 bytes. An extent that the
 *              block cannot hold (two bytes of text per value at least) is refused with AIM_ERR_RANGE before any
 *              allocation, the same status the extents that cannot be represented at all already had.
 *   basis_map  The parent and function counts of an <AIM RDM Basis Map> sized its coefficient buffer the same way,
 *              and are bounded by the block in the same way.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_SOURCE_DIR
#  error "AIM_SOURCE_DIR names the source tree (tests/data)"
#endif
#ifndef AIM_BINARY_DIR
#  error "AIM_BINARY_DIR names the scratch directory"
#endif

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static char *read_file(const char *path, size_t *len_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    size_t cap = 1u << 16, len = 0;
    char *buf = (char *)malloc(cap);
    while (buf) {
        size_t nr = fread(buf + len, 1u, cap - len - 1u, fp);
        len += nr;
        if (nr == 0 || ferror(fp)) break;
        if (len + 1u >= cap) {
            char *grown = (char *)realloc(buf, cap * 2u);
            if (!grown) { free(buf); buf = NULL; break; }
            buf = grown;
            cap *= 2u;
        }
    }
    fclose(fp);
    if (buf) { buf[len] = '\0'; if (len_out) *len_out = len; }
    return buf;
}

static int write_file(const char *path, const char *data, size_t len)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = fwrite(data, 1u, len, fp) == len;
    return fclose(fp) == 0 && ok;
}

/* ------------------------------------------------------------------------------------------------------------- */
/* wfn_lines                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------- */

static size_t count_lines(const char *text, size_t len)
{
    size_t n = 0;
    for (size_t i = 0; i < len; ++i) if (text[i] == '\n') ++n;
    return n;
}

/* [begin, end) of line `line` (0-based), the newline included; 0 when there is no such line */
static int line_span(const char *text, size_t len, size_t line, size_t *begin, size_t *end)
{
    size_t start = 0, k = 0;
    for (size_t i = 0; i < len; ++i) {
        if (text[i] != '\n') continue;
        if (k == line) { *begin = start; *end = i + 1u; return 1; }
        ++k;
        start = i + 1u;
    }
    return 0;
}

/* The text with line `line` repeated (dup != 0) or removed (dup == 0) */
static char *edit_line(const char *text, size_t len, size_t line, int dup, size_t *out_len)
{
    size_t b, e;
    if (!line_span(text, len, line, &b, &e)) return NULL;
    char *out = (char *)malloc(len + (e - b) + 1u);
    if (!out) return NULL;
    size_t n = 0;
    memcpy(out, text, e);
    n = dup ? e : b;
    if (dup) { memcpy(out + n, text + b, e - b); n += e - b; }
    memcpy(out + n, text + e, len - e);
    n += len - e;
    out[n] = '\0';
    *out_len = n;
    return out;
}

static char *to_crlf(const char *text, size_t len, size_t *out_len)
{
    char *out = (char *)malloc(2u * len + 1u);
    if (!out) return NULL;
    size_t n = 0;
    for (size_t i = 0; i < len; ++i) {
        if (text[i] == '\n') out[n++] = '\r';
        out[n++] = text[i];
    }
    out[n] = '\0';
    *out_len = n;
    return out;
}

static double density_at(const aim_wfn *wfn, const double xyz[3])
{
    double rho = NAN;
    if (aim_eval_density_jet(wfn, xyz, 0, &rho, NULL, NULL, NULL) != AIM_OK) return NAN;
    return rho;
}

static int same_system(const aim_wfn *a, const aim_wfn *b)
{
    static const double points[][3] = {{0.0, 0.0, 0.3}, {0.4, -0.3, 1.1}, {0.0, 0.2, 2.6}, {1.0, 0.8, -0.7},
                                       {-0.9, 0.5, 1.9}};
    if (aim_wfn_natoms(a) != aim_wfn_natoms(b) || fabs(aim_wfn_nelec(a) - aim_wfn_nelec(b)) > 1e-12) return 0;
    for (size_t i = 0; i < sizeof(points) / sizeof(points[0]); ++i) {
        double ra = density_at(a, points[i]), rb = density_at(b, points[i]);
        if (!(fabs(ra - rb) <= 1e-11 * fmax(fabs(ra), 1e-6))) return 0;
    }
    return 1;
}

/* Loads a variant of the file text: *status gets the load status; the handle is NULL for a refusal */
static aim_wfn *load_variant(const char *path, const char *text, size_t len, int32_t *status)
{
    *status = AIM_OK;
    if (!write_file(path, text, len)) { *status = AIM_ERR_IO; return NULL; }
    return aim_wfn_load_file(path, NULL, NULL, NULL, status);
}

static int check_accepted(const char *label, const char *path, const char *text, size_t len, const aim_wfn *ref)
{
    char msg[256];
    int32_t status = AIM_OK;
    aim_wfn *w = load_variant(path, text, len, &status);
    (void)snprintf(msg, sizeof(msg), "%s loads (status %d)", label, (int)status);
    int ok = expect(w != NULL && status == AIM_OK, msg);
    (void)snprintf(msg, sizeof(msg), "%s loads as the same system", label);
    ok = ok && expect(same_system(ref, w), msg);
    aim_wfn_destroy(w);
    return ok;
}

static int case_wfn_lines(void)
{
    static const char *const fixtures[] = {"lih_rhf_631gs.wfn", "h2o_rhf_631gs.wfn"};
    const char *path = AIM_BINARY_DIR "/input_layout_variant.wfn";
    const char *wide = AIM_BINARY_DIR "/input_layout_wide.wfn";
    int all_ok = 1;
    for (size_t f = 0; f < sizeof(fixtures) / sizeof(fixtures[0]); ++f) {
        char src[1024], label[256];
        (void)snprintf(src, sizeof(src), "%s/tests/data/%s", AIM_SOURCE_DIR, fixtures[f]);
        size_t len = 0;
        char *text = read_file(src, &len);
        int32_t status = AIM_OK;
        aim_wfn *ref = text ? aim_wfn_load_file(src, NULL, NULL, NULL, &status) : NULL;
        (void)snprintf(label, sizeof(label), "%s loads", fixtures[f]);
        int ok = expect(text != NULL && ref != NULL && status == AIM_OK, label);

        /* forms that are correct to accept: CRLF, no final newline, the Wide-WFN written by aim */
        if (ok) {
            size_t n2 = 0;
            char *crlf = to_crlf(text, len, &n2);
            (void)snprintf(label, sizeof(label), "%s with CRLF line ends", fixtures[f]);
            ok = expect(crlf != NULL, label) && check_accepted(label, path, crlf, n2, ref);
            free(crlf);
            size_t m = len;
            while (m > 0 && text[m - 1u] == '\n') --m;
            (void)snprintf(label, sizeof(label), "%s without a final newline", fixtures[f]);
            ok = ok && check_accepted(label, path, text, m, ref);
            (void)snprintf(label, sizeof(label), "%s as the Wide-WFN aim writes", fixtures[f]);
            char *wide_text = NULL;
            size_t wide_len = 0;
            ok = ok && expect(aim_wfn_write_wide_wfn(ref, wide) == AIM_OK && (wide_text = read_file(wide, &wide_len)) != NULL,
                              label);
            ok = ok && check_accepted(label, path, wide_text, wide_len, ref);
            free(wide_text);
            (void)remove(wide);
        }

        /* the file with a line repeated, or a line missing, anywhere before END DATA: inconsistent with its counts */
        size_t n_lines = ok ? count_lines(text, len) : 0, end_line = 0, mo_line = 0;
        for (size_t i = 0; ok && i < n_lines; ++i) {
            size_t b, e;
            if (!line_span(text, len, i, &b, &e)) continue;
            if (mo_line == 0 && strncmp(text + b, "MO", 2) == 0) mo_line = i;
            if (strncmp(text + b, "END DATA", 8) == 0) { end_line = i; break; }
        }
        ok = ok && expect(end_line > 4 && mo_line > 4, "find the first MO block and END DATA");
        int refused_all = 1;
        for (size_t i = 0; ok && i < end_line; ++i) {
            for (int dup = 1; dup >= 0; --dup) {
                size_t n2 = 0;
                char *edited = edit_line(text, len, i, dup, &n2);
                int32_t st = AIM_OK;
                aim_wfn *w = edited ? load_variant(path, edited, n2, &st) : NULL;
                int refused = edited != NULL && w == NULL && st == AIM_ERR_PARSE;
                if (!refused) {
                    (void)snprintf(label, sizeof(label), "%s with line %zu %s is not refused (status %d, %s)",
                                   fixtures[f], i + 1u, dup ? "repeated" : "removed", (int)st,
                                   w ? "loaded" : "no handle");
                    (void)expect(0, label);
                    refused_all = 0;
                } else {
                    /* The layout check names the first line that breaks the layout, "wfn line N: ...", and no line before
                     * the edited one can break it (they are the original's). The atom lines, the assignments and all but
                     * the last of the exponent lines are checked that way; the last exponent line and the MO blocks are
                     * read by count, and a refusal there names no line. */
                    const char *detail = aim_last_error_detail();
                    const long named = strncmp(detail, "wfn line ", 9) == 0 ? strtol(detail + 9, NULL, 10) : 0;
                    const int must_name = i >= 2u && i + 1u < mo_line;
                    if ((must_name || named != 0) && !(named >= (long)i + 1 && named <= (long)count_lines(edited, n2) + 1)) {
                        (void)snprintf(label, sizeof(label),
                                       "%s with line %zu %s: the refusal names line %ld, not one from %zu on (\"%.100s\")",
                                       fixtures[f], i + 1u, dup ? "repeated" : "removed", named, i + 1u, detail);
                        (void)expect(0, label);
                        refused_all = 0;
                    }
                }
                aim_wfn_destroy(w);
                free(edited);
            }
        }
        ok = ok && refused_all;
        aim_wfn_destroy(ref);
        free(text);
        (void)remove(path);
        if (!ok) all_ok = 0;
    }
    return all_ok;
}

/* ------------------------------------------------------------------------------------------------------------- */
/* wfn_charge                                                                                                    */
/* ------------------------------------------------------------------------------------------------------------- */

static int span_has(const char *text, size_t b, size_t e, const char *needle)
{
    size_t n = strlen(needle);
    for (size_t i = b; i + n <= e; ++i)
        if (memcmp(text + i, needle, n) == 0) return 1;
    return 0;
}

/* The text with line `line` (0-based) changed: its first `from` is replaced by `to`, and when `to_eol` is set everything
 * from `from` to the end of the line goes with it. NULL when the line has no `from`. */
static char *edit_in_line(const char *text, size_t len, size_t line, const char *from, const char *to, int to_eol,
                          size_t *out_len)
{
    size_t b, e;
    if (!line_span(text, len, line, &b, &e)) return NULL;
    size_t nf = strlen(from), at = b;
    while (at + nf <= e && memcmp(text + at, from, nf) != 0) ++at;
    if (at + nf > e) return NULL;
    size_t cut_end = to_eol ? (e > b && text[e - 1u] == '\n' ? e - 1u : e) : at + nf;
    char *out = (char *)malloc(len + strlen(to) + 1u);
    if (!out) return NULL;
    memcpy(out, text, at);
    memcpy(out + at, to, strlen(to));
    memcpy(out + at + strlen(to), text + cut_end, len - cut_end);
    *out_len = at + strlen(to) + (len - cut_end);
    out[*out_len] = '\0';
    return out;
}

/* Every classic atom line carries "CHARGE = q". A line without it used to get the charge 1.0 (a lithium atom became a
 * proton), and one with no number after the "=" got 0.0 (a ghost centre). Both are refused now; the compact spelling
 * "CHARGE=q", and a charge of 0.0 that is written, are still read. */
static int case_wfn_charge(void)
{
    static const char *const fixtures[] = {"lih_rhf_631gs.wfn", "h2o_rhf_631gs.wfn"};
    const char *path = AIM_BINARY_DIR "/input_layout_charge.wfn";
    int all_ok = 1;
    for (size_t f = 0; f < sizeof(fixtures) / sizeof(fixtures[0]); ++f) {
        char src[1024], label[256];
        (void)snprintf(src, sizeof(src), "%s/tests/data/%s", AIM_SOURCE_DIR, fixtures[f]);
        size_t len = 0;
        char *text = read_file(src, &len);
        int32_t status = AIM_OK;
        aim_wfn *ref = text ? aim_wfn_load_file(src, NULL, NULL, NULL, &status) : NULL;
        (void)snprintf(label, sizeof(label), "%s loads", fixtures[f]);
        int ok = expect(text != NULL && ref != NULL && status == AIM_OK, label);

        const int loaded = ok; /* every atom line is checked, whether or not an earlier one failed */
        size_t n_lines = loaded ? count_lines(text, len) : 0, last_atom = 0, n_atoms = 0;
        for (size_t i = 0; loaded && i < n_lines; ++i) {
            size_t b, e;
            if (!line_span(text, len, i, &b, &e) || !span_has(text, b, e, "(CENTRE") || !span_has(text, b, e, "CHARGE"))
                continue;
            ++n_atoms;
            last_atom = i;
            static const struct { const char *to; const char *what; } broken[] = {
                {"", "no CHARGE field"}, {"CHARGE =", "no number after the ="}, {"CHARGE = abc", "a charge that is not a number"}};
            for (size_t v = 0; v < sizeof(broken) / sizeof(broken[0]); ++v) {
                size_t n2 = 0;
                char *edited = edit_in_line(text, len, i, "CHARGE", broken[v].to, 1, &n2);
                int32_t st = AIM_OK;
                aim_wfn *w = edited ? load_variant(path, edited, n2, &st) : NULL;
                if (!(edited != NULL && w == NULL && st == AIM_ERR_PARSE)) {
                    (void)snprintf(label, sizeof(label), "%s, atom line %zu with %s is not refused (status %d, %s)",
                                   fixtures[f], i + 1u, broken[v].what, (int)st, w ? "loaded" : "no handle");
                    ok = expect(0, label) && ok;
                } else {
                    /* the refusal names the atom line and what is missing on it */
                    char want[128];
                    (void)snprintf(want, sizeof(want), "wfn line %zu: the atom line has no CHARGE = q", i + 1u);
                    (void)snprintf(label, sizeof(label), "%s, atom line %zu with %s: the refusal says \"%.100s\", not \"%.60s\"",
                                   fixtures[f], i + 1u, broken[v].what, aim_last_error_detail(), want);
                    ok = expect(strcmp(aim_last_error_detail(), want) == 0, label) && ok;
                }
                aim_wfn_destroy(w);
                free(edited);
            }
            /* the compact spelling is the same file */
            size_t n3 = 0;
            char *compact = edit_in_line(text, len, i, "CHARGE = ", "CHARGE=", 0, &n3);
            (void)snprintf(label, sizeof(label), "%s, atom line %zu written CHARGE=q", fixtures[f], i + 1u);
            ok = expect(compact != NULL, label) && check_accepted(label, path, compact, n3, ref) && ok;
            free(compact);
        }
        ok = expect(n_atoms >= 2u, "the fixture has atom lines") && ok;
        if (loaded && n_atoms >= 2u) {
            /* a charge of zero that is written is a ghost centre, not a missing charge */
            size_t n4 = 0;
            char *ghost = edit_in_line(text, len, last_atom, "CHARGE", "CHARGE = 0.0", 1, &n4);
            aim_wfn *w = ghost ? load_variant(path, ghost, n4, &status) : NULL;
            (void)snprintf(label, sizeof(label), "%s with a written charge of 0.0 loads (status %d)", fixtures[f], (int)status);
            ok = expect(w != NULL && status == AIM_OK, label) && ok;
            aim_wfn_destroy(w);
            free(ghost);
        }
        aim_wfn_destroy(ref);
        free(text);
        (void)remove(path);
        if (!ok) all_ok = 0;
    }
    return all_ok;
}

/* ------------------------------------------------------------------------------------------------------------- */
/* rdm_axis                                                                                                      */
/* ------------------------------------------------------------------------------------------------------------- */

/* A one-primitive helium state with its RDM archive; the counts of its basis map (parent functions, functions) and the
 * two extents of the rank-1 tensor are given as text */
static int build_rdm_wfx(char *out, size_t cap, const char *parent_count, const char *function_count,
                         const char *dim_a, const char *dim_b)
{
    const double c = 4.23777208123757632e-01; /* (1/pi)^(3/4) */
    /* two pieces: a string literal over 4095 characters is not portable ISO C */
    int n = snprintf(out, cap,
        "<Title>\n Exact State H5 Test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 0.5\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<AIM Extended WFX Version>\n AIM-WFX-3.0 test\n</AIM Extended WFX Version>\n"
        "<Extended MO Count>\n 1\n</Extended MO Count>\n"
        "<Extended MO Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Extended MO Primitive Coefficients>\n"
        "<AIM RDM WFX Orbital Basis ID>\n mo_basis\n</AIM RDM WFX Orbital Basis ID>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
        "<AIM State ID>\n 42\n</AIM State ID>\n<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n"
        "<AIM Native Root>\n 1\n</AIM Native Root>\n<AIM Native Root Index Base>\n 1\n</AIM Native Root Index Base>\n"
        "<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n"
        "<AIM State Symmetry>\n A1\n</AIM State Symmetry>\n"
        "<AIM Has State Multiplicity>\n 0\n</AIM Has State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 0\n</AIM Has State Spin Projection>\n"
        "<AIM Has State Energy>\n 0\n</AIM Has State Energy>\n<AIM Has Ensemble ID>\n 0\n</AIM Has Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n 0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n 0\n</AIM Has Ensemble Weight>\n"
        "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
        "<AIM State Selected>\n 1\n</AIM State Selected>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n 7\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n<AIM Density Kind>\n CI_UNRELAXED\n</AIM Density Kind>\n"
        "<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n<AIM RDM Storage>\n RDM_BLOCK\n</AIM RDM Storage>\n"
        "</AIM RDM Block Link>\n</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
        "<AIM RDM Basis Maps>\n<AIM RDM Basis Root>\n<AIM RDM Basis ID>\n primitive_basis\n</AIM RDM Basis ID>\n"
        "<AIM RDM Basis Function Count>\n 1\n</AIM RDM Basis Function Count>\n</AIM RDM Basis Root>\n"
        "<AIM RDM Basis Map>\n<AIM RDM Basis ID>\n mo_basis\n</AIM RDM Basis ID>\n"
        "<AIM RDM Parent Basis ID>\n primitive_basis\n</AIM RDM Parent Basis ID>\n"
        "<AIM State ID>\n 42\n</AIM State ID>\n"
        "<AIM RDM Parent Function Count>\n %s\n</AIM RDM Parent Function Count>\n"
        "<AIM RDM Function Count>\n %s\n</AIM RDM Function Count>\n"
        "<AIM RDM Coefficients Real>\n %.17e\n</AIM RDM Coefficients Real>\n"
        "</AIM RDM Basis Map>\n</AIM RDM Basis Maps>\n", c, c, parent_count, function_count, c);
    if (n < 0 || (size_t)n >= cap) return 0;
    int m = snprintf(out + n, cap - (size_t)n,
        "<AIM RDM Tensor Blocks>\n<AIM RDM Tensor Block>\n<AIM RDM Record ID>\n 7\n</AIM RDM Record ID>\n"
        "<AIM Bra State ID>\n 42\n</AIM Bra State ID>\n<AIM Ket State ID>\n 42\n</AIM Ket State ID>\n"
        "<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n<AIM RDM Species Axis>\n electron\n</AIM RDM Species Axis>\n"
        "<AIM RDM Species Axis>\n electron\n</AIM RDM Species Axis>\n"
        "<AIM RDM Basis Axis>\n mo_basis\n</AIM RDM Basis Axis>\n"
        "<AIM RDM Basis Axis>\n mo_basis\n</AIM RDM Basis Axis>\n"
        "<AIM RDM Axis Dimension>\n %s\n</AIM RDM Axis Dimension>\n"
        "<AIM RDM Axis Dimension>\n %s\n</AIM RDM Axis Dimension>\n"
        "<AIM RDM Density Kind>\n CI_UNRELAXED\n</AIM RDM Density Kind>\n"
        "<AIM RDM Normalization>\n particle_counting\n</AIM RDM Normalization>\n"
        "<AIM RDM Basis Scope>\n full\n</AIM RDM Basis Scope>\n"
        "<AIM RDM Representation>\n real\n</AIM RDM Representation>\n"
        "<AIM RDM Index Convention>\n aim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
        "<AIM RDM Metric Convention>\n orthonormal_delta\n</AIM RDM Metric Convention>\n"
        "<AIM RDM Has Trace>\n 1\n</AIM RDM Has Trace>\n"
        "<AIM RDM Trace>\n 2.0 0.0\n</AIM RDM Trace>\n<AIM RDM Has Expected Trace>\n 1\n</AIM RDM Has Expected Trace>\n"
        "<AIM RDM Expected Trace>\n 2.0 0.0\n</AIM RDM Expected Trace>\n"
        "<AIM RDM Trace Tolerance>\n 1.0e-12\n</AIM RDM Trace Tolerance>\n"
        "<AIM RDM Trace Verified>\n 1\n</AIM RDM Trace Verified>\n<AIM RDM Real Values>\n 2.0\n</AIM RDM Real Values>\n"
        "</AIM RDM Tensor Block>\n</AIM RDM Tensor Blocks>\n<End of WFX File>\n", dim_a, dim_b);
    return m > 0 && (size_t)(n + m) < cap;
}

static int case_rdm_axis(void)
{
    const char *path = AIM_BINARY_DIR "/input_layout_rdm.wfx";
    static char text[16384];
    aim_wfx_state_selector root = {AIM_WFX_SELECT_NATIVE_ROOT, AIM_WFX_CI_UNRELAXED, -1, 1, 1, "A1"};
    char msg[256];

    /* the tensor of the fixture, 1 x 1, holds its one value: the control that the archive itself is sound */
    int32_t status = AIM_OK;
    int ok = expect(build_rdm_wfx(text, sizeof(text), "1", "1", "1", "1") && write_file(path, text, strlen(text)),
                    "write the RDM fixture");
    aim_wfn *control = ok ? aim_wfn_load_wfx_state_identity(path, &root, &status) : NULL;
    ok = ok && expect(control != NULL && status == AIM_OK, "the 1 x 1 tensor loads");
    aim_wfn_destroy(control);

    /* extents that the block cannot hold. The first two are the cases from the bug report (a 16 GiB request); the
     * third multiplies to 2^59 values, a request the allocator can never satisfy; 1000 x 1000 is small enough to be
     * allocated and only fails when the values run out; the last two do not fit in 64 bits */
    static const char *const bad[][2] = {
        {"2147483647", "1"}, {"2147483648", "1"}, {"1073741824", "536870912"}, {"1000", "1000"},
        {"18446744073709551615", "1"}, {"4294967296", "4294967296"}, {"1", "2147483647"}};
    for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
        int written = build_rdm_wfx(text, sizeof(text), "1", "1", bad[i][0], bad[i][1]) &&
                      write_file(path, text, strlen(text));
        status = AIM_OK;
        aim_wfn *w = written ? aim_wfn_load_wfx_state_identity(path, &root, &status) : NULL;
        (void)snprintf(msg, sizeof(msg),
                       "extents %s x %s are refused as out of range before any allocation (status %d)",
                       bad[i][0], bad[i][1], (int)status);
        ok = expect(written && w == NULL && status == AIM_ERR_RANGE, msg) && ok;
        (void)snprintf(msg, sizeof(msg), "extents %s x %s: the refusal says \"%.100s\"", bad[i][0], bad[i][1],
                       aim_last_error_detail());
        ok = expect(strstr(aim_last_error_detail(), "AIM RDM Axis Dimension exceeds the values the tensor block can hold") != NULL,
                    msg) && ok;
        aim_wfn_destroy(w);
    }
    (void)remove(path);
    return ok;
}

/* ------------------------------------------------------------------------------------------------------------- */
/* basis_map                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------- */

static int case_basis_map(void)
{
    const char *path = AIM_BINARY_DIR "/input_layout_map.wfx";
    static char text[16384];
    aim_wfx_state_selector root = {AIM_WFX_SELECT_NATIVE_ROOT, AIM_WFX_CI_UNRELAXED, -1, 1, 1, "A1"};
    char msg[256];

    /* the 1 x 1 map of the fixture holds its one coefficient: the control that the archive itself is sound */
    int32_t status = AIM_OK;
    int ok = expect(build_rdm_wfx(text, sizeof(text), "1", "1", "1", "1") && write_file(path, text, strlen(text)),
                    "write the RDM fixture");
    aim_wfn *control = ok ? aim_wfn_load_wfx_state_identity(path, &root, &status) : NULL;
    ok = ok && expect(control != NULL && status == AIM_OK, "the 1 x 1 basis map loads");
    aim_wfn_destroy(control);

    /* counts that the block cannot hold: a coefficient block of 2^31 values (16 GiB), the same on the other side,
     * 2^59 values (a request the allocator can never satisfy), and 10^6 values, small enough to allocate */
    static const char *const bad[][2] = {
        {"2147483647", "1"}, {"2147483648", "1"}, {"1", "2147483647"}, {"1073741824", "536870912"}, {"1000", "1000"}};
    for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
        int written = build_rdm_wfx(text, sizeof(text), bad[i][0], bad[i][1], "1", "1") &&
                      write_file(path, text, strlen(text));
        status = AIM_OK;
        aim_wfn *w = written ? aim_wfn_load_wfx_state_identity(path, &root, &status) : NULL;
        (void)snprintf(msg, sizeof(msg),
                       "basis map counts %s x %s are refused as out of range before any allocation (status %d)",
                       bad[i][0], bad[i][1], (int)status);
        ok = expect(written && w == NULL && status == AIM_ERR_RANGE, msg) && ok;
        (void)snprintf(msg, sizeof(msg), "basis map counts %s x %s: the refusal says \"%.100s\"", bad[i][0], bad[i][1],
                       aim_last_error_detail());
        ok = expect(strstr(aim_last_error_detail(), "AIM RDM Basis Map counts exceed the values the block can hold") != NULL,
                    msg) && ok;
        aim_wfn_destroy(w);
    }
    /* counts that do not fit in 64 bits were refused before and still are */
    static const char *const huge[][2] = {{"18446744073709551615", "1"}, {"4294967296", "4294967296"}};
    for (size_t i = 0; i < sizeof(huge) / sizeof(huge[0]); ++i) {
        int written = build_rdm_wfx(text, sizeof(text), huge[i][0], huge[i][1], "1", "1") &&
                      write_file(path, text, strlen(text));
        status = AIM_OK;
        aim_wfn *w = written ? aim_wfn_load_wfx_state_identity(path, &root, &status) : NULL;
        (void)snprintf(msg, sizeof(msg), "basis map counts %s x %s are refused (status %d)", huge[i][0], huge[i][1],
                       (int)status);
        ok = expect(written && w == NULL && status != AIM_OK, msg) && ok;
        aim_wfn_destroy(w);
    }
    (void)remove(path);
    return ok;
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "";
    int ok;
    if (strcmp(which, "wfn_lines") == 0) ok = case_wfn_lines();
    else if (strcmp(which, "rdm_axis") == 0) ok = case_rdm_axis();
    else if (strcmp(which, "basis_map") == 0) ok = case_basis_map();
    else if (strcmp(which, "wfn_charge") == 0) ok = case_wfn_charge();
    else {
        fprintf(stderr, "usage: test_input_layout wfn_lines|rdm_axis|basis_map|wfn_charge\n");
        return 2;
    }
    if (!ok) return 1;
    printf("PASS: test_input_layout %s.\n", which);
    return 0;
}
