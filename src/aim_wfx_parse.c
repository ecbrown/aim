/*
 * aim_wfx.c — Keith 1..84 Primitive Mapping, .wfn, Free-Form Wide-WFN,
 *               AIM-WFX-3.0 / PGA-WFX-2.0 Reader & Writer, <EDF>, and
 *               Automatic Analytic Overlap Orthonormality / Permutation Guard
 *
 * Implements CONVENTIONS.md Section 4 in pure ISO C17 (zero VLAs, zero globals).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"

#include <errno.h>

#define AIM_WFX_RDM_TEXT_CAP 1024u

int32_t aim_keith_type_to_lxyz(int32_t ptype, int32_t *lxyz_out3)
{
    static const int32_t tab35[35][3] = {
        /* 1: s */
        {0, 0, 0},
        /* 2..4: p */
        {1, 0, 0}, {0, 1, 0}, {0, 0, 1},
        /* 5..10: d (axis-first) */
        {2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1},
        /* 11..20: f (axis-first) */
        {3, 0, 0}, {0, 3, 0}, {0, 0, 3},
        {2, 1, 0}, {2, 0, 1}, {0, 2, 1},
        {1, 2, 0}, {1, 0, 2}, {0, 1, 2},
        {1, 1, 1},
        /* 21..35: g (axis-first) */
        {4, 0, 0}, {0, 4, 0}, {0, 0, 4},
        {3, 1, 0}, {3, 0, 1}, {1, 3, 0}, {0, 3, 1}, {1, 0, 3}, {0, 1, 3},
        {2, 2, 0}, {2, 0, 2}, {0, 2, 2},
        {2, 1, 1}, {1, 2, 1}, {1, 1, 2}
    };

    if (!lxyz_out3 || ptype < 1) {
        return AIM_ERR_RANGE;
    }
    if (ptype <= 35) {
        lxyz_out3[0] = tab35[ptype - 1][0];
        lxyz_out3[1] = tab35[ptype - 1][1];
        lxyz_out3[2] = tab35[ptype - 1][2];
        return AIM_OK;
    }
    /* Keith reverse-lexicographic h (36..56, L=5) and i (57..84, L=6) */
    if (ptype <= 56) {
        int32_t rem = ptype - 36;
        for (int32_t lx = 0; lx <= 5; ++lx) {
            int32_t row_len = 6 - lx;
            if (rem < row_len) {
                lxyz_out3[0] = lx;
                lxyz_out3[1] = rem;
                lxyz_out3[2] = 5 - lx - rem;
                return AIM_OK;
            }
            rem -= row_len;
        }
    }
    if (ptype <= 84) {
        int32_t rem = ptype - 57;
        for (int32_t lx = 0; lx <= 6; ++lx) {
            int32_t row_len = 7 - lx;
            if (rem < row_len) {
                lxyz_out3[0] = lx;
                lxyz_out3[1] = rem;
                lxyz_out3[2] = 6 - lx - rem;
                return AIM_OK;
            }
            rem -= row_len;
        }
    }
    return AIM_ERR_RANGE;
}

int32_t aim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz)
{
    if (lx < 0 || ly < 0 || lz < 0) {
        return AIM_ERR_RANGE;
    }
    int64_t ltot = (int64_t)lx + ly + lz;
    if (ltot <= 4) {
        for (int32_t t = 1; t <= 35; ++t) {
            int32_t e[3];
            aim_keith_type_to_lxyz(t, e);
            if (e[0] == lx && e[1] == ly && e[2] == lz) {
                return t;
            }
        }
        return AIM_ERR_RANGE;
    }
    if (ltot == 5) {
        return 36 + (lx * (13 - lx)) / 2 + ly;
    }
    if (ltot == 6) {
        return 57 + (lx * (15 - lx)) / 2 + ly;
    }
    /* The first index for ltot >= 3000 already exceeds INT32_MAX. */
    if (ltot >= 3000) return AIM_ERR_RANGE;
    int64_t index = 1 + ltot * (ltot + 1) * (ltot + 2) / 6 + lx * (2 * ltot + 3 - lx) / 2 + ly;
    return index <= INT32_MAX ? (int32_t)index : AIM_ERR_RANGE;
}

int32_t aim_wfn_set_edf_primitives(
    aim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff)
{
    if (!wfn || n_edf < 0 || (n_edf > 0 && (!edf_atom || !edf_type || !edf_exp || !edf_coeff))) {
        return AIM_ERR_ARG;
    }
    if (n_edf > 0 && (!aim_alphas_ok(edf_exp, (size_t)n_edf) || !aim_all_finite(edf_coeff, (size_t)n_edf))) {
        return AIM_ERR_ARG; /* the primitives already attached stay */
    }
    if (n_edf == 0) {
        free(wfn->edf_terms);
        wfn->edf_terms = NULL;
        wfn->n_edf = 0;
        aim_wfn_detect_mirror_planes(wfn);
        return aim_wfn_assign_center_roles(wfn);
    }
    aim_edf_term *et = (aim_edf_term *)calloc((size_t)n_edf, sizeof(aim_edf_term));
    if (!et) return AIM_ERR_NOMEM;
    for (int32_t k = 0; k < n_edf; ++k) {
        int32_t a = edf_atom[k];
        if (a < 0 || a >= wfn->n_atoms) {
            free(et);
            return AIM_ERR_RANGE;
        }
        if (aim_keith_type_to_lxyz(edf_type[k], et[k].exp_xyz) != AIM_OK) {
            free(et);
            return AIM_ERR_PARSE;
        }
        et[k].center[0] = wfn->atom_xyz[3 * a + 0];
        et[k].center[1] = wfn->atom_xyz[3 * a + 1];
        et[k].center[2] = wfn->atom_xyz[3 * a + 2];
        et[k].alpha = edf_exp[k];
        et[k].coeff = edf_coeff[k];
    }
    free(wfn->edf_terms);
    wfn->edf_terms = et;
    wfn->n_edf = n_edf;
    aim_wfn_detect_mirror_planes(wfn);
    return aim_wfn_assign_center_roles(wfn);
}

int32_t aim_wfn_set_nuclear_gaussian_exponents(aim_wfn *wfn, const double *zeta)
{
    if (!wfn || wfn->n_atoms < 1) return AIM_ERR_ARG;
    int any = 0;
    for (int32_t a = 0; zeta && a < wfn->n_atoms; ++a) {
        if (!isfinite(zeta[a]) || zeta[a] < 0.0) return AIM_ERR_ARG;
        if (zeta[a] > 0.0) any = 1;
    }
    double *copy = NULL;
    if (any) {
        copy = (double *)malloc((size_t)wfn->n_atoms * sizeof(double));
        if (!copy) return AIM_ERR_NOMEM;
        memcpy(copy, zeta, (size_t)wfn->n_atoms * sizeof(double));
    }
    free(wfn->nuclear_zeta);
    wfn->nuclear_zeta = copy;
    return AIM_OK;
}

int32_t aim_wfn_get_nuclear_gaussian_exponents(
    const aim_wfn *wfn, int32_t capacity, double *zeta_out, int32_t *n_out)
{
    if (!wfn || capacity < 0 || (capacity > 0 && !zeta_out)) return AIM_ERR_ARG;
    for (int32_t a = 0; a < wfn->n_atoms && a < capacity; ++a) zeta_out[a] = aim_wfn_nuclear_zeta(wfn, a);
    if (n_out) *n_out = wfn->n_atoms;
    return AIM_OK;
}

/* Length of the decimal real that starts s: [+-] digits [. digits] [(E|e|D|d) [+-] digits], with a digit in the mantissa;
 * 0 when s does not start with one. A Fortran writer's D exponent is decimal; a C99 hexadecimal float (0x10), infinity
 * and nan are not, and strtod reads them (0x10 is 16) where a number is expected (B35). */
AIM_INTERNAL size_t aim_decimal_real_len(const char *s)
{
    const char *p = s;
    if (*p == '+' || *p == '-') ++p;
    size_t digits = 0;
    while (*p >= '0' && *p <= '9') { ++p; ++digits; }
    if (*p == '.') {
        ++p;
        while (*p >= '0' && *p <= '9') { ++p; ++digits; }
    }
    if (digits == 0) return 0;
    if (*p == 'e' || *p == 'E' || *p == 'd' || *p == 'D') {
        const char *q = p + 1;
        if (*q == '+' || *q == '-') ++q;
        if (*q >= '0' && *q <= '9') {
            while (*q >= '0' && *q <= '9') ++q;
            p = q;
        }
    }
    return (size_t)(p - s);
}

/* A decimal real, Fortran D exponents included; *endptr is the end of the number, or s itself when none starts there.
 * Never a hexadecimal float, infinity or nan. */
AIM_INTERNAL double aim_strtod_fortran(const char *s, char **endptr)
{
    while (*s && isspace((unsigned char)*s)) ++s;
    const size_t n = aim_decimal_real_len(s);
    char tmp[64];
    if (n == 0 || n >= sizeof(tmp)) {
        if (endptr) *endptr = (char *)s;
        return 0.0;
    }
    for (size_t k = 0; k < n; ++k) tmp[k] = (s[k] == 'D' || s[k] == 'd') ? 'E' : s[k];
    tmp[n] = '\0';
    char *loc_end = NULL;
    const double val = strtod(tmp, &loc_end);
    if (endptr) *endptr = (char *)(s + (loc_end - tmp));
    return val;
}

AIM_INTERNAL const char *aim_find_xml_tag(const char *buf, const char *tag)
{
    const char *p = strstr(buf, tag);
    if (!p) return NULL;
    const char *gt = strchr(p, '>');
    return gt ? (gt + 1) : NULL;
}

#define AIM_DET_ORTHO_TOL 1e-3 /* beyond this the orbitals do not form the determinant their occupations claim */

/* Exactly n finite reals from *pp; fixed-column files may write a sign against the previous number */
AIM_INTERNAL int aim_read_reals(const char **pp, size_t n, double *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        if (!*p || *p == '<') return 0;
        char *e = NULL;
        double v = aim_strtod_fortran(p, &e);
        if (e == p || !isfinite(v) || (*e && !isspace((unsigned char)*e) && *e != '<' && *e != '+' && *e != '-')) {
            return 0;
        }
        out[i] = v;
        p = e;
    }
    *pp = p;
    return 1;
}

AIM_INTERNAL int aim_read_ints(const char **pp, size_t n, int32_t *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        char *e = NULL;
        long v = strtol(p, &e, 10);
        if (e == p || (*e && !isspace((unsigned char)*e) && *e != '<') || v < -2000000000L || v > 2000000000L) return 0;
        out[i] = (int32_t)v;
        p = e;
    }
    *pp = p;
    return 1;
}

/* Skip white space and consume the literal text; 0 if something else comes next */
AIM_INTERNAL int aim_expect(const char **pp, const char *text)
{
    const char *p = *pp;
    size_t n = strlen(text);
    while (*p && isspace((unsigned char)*p)) ++p;
    if (strncmp(p, text, n) != 0) return 0;
    *pp = p + n;
    return 1;
}

/* The text of a line for a message: trimmed, at most 80 characters */
static void aim_wfx_line_excerpt(const char *a, const char *b, char *out, size_t cap)
{
    while (a < b && isspace((unsigned char)*a)) ++a;
    while (b > a && isspace((unsigned char)b[-1])) --b;
    size_t n = (size_t)(b - a);
    if (n > 80u) n = 80u;
    if (n >= cap) n = cap - 1u;
    memcpy(out, a, n);
    out[n] = '\0';
}

/* The text of the first token at or after p (not past end, or the string's end when end is NULL), for a message; "" at the
 * end of a block */
static void aim_wfx_token_excerpt(const char *p, const char *end, char *out, size_t cap)
{
    if (!end) end = p + strlen(p);
    while (p < end && isspace((unsigned char)*p)) ++p;
    const char *q = p;
    while (q < end && !isspace((unsigned char)*q) && *q != '<' && (size_t)(q - p) < 40u) ++q;
    aim_wfx_line_excerpt(p, q, out, cap);
}

/* How many of the first n values of a block read as numbers (reals, or integers), and the text of the first one that does
 * not, or "" when the block ends: p starts the values and end ends the block's text (NULL for a string) */
static size_t aim_wfx_values_read(const char *p, const char *end, size_t n, int is_real, char *tok, size_t cap)
{
    size_t i = 0;
    for (; i < n; ++i) {
        const char *q = p;
        double d = 0.0;
        int32_t k = 0;
        if (!(is_real ? aim_read_reals(&q, 1u, &d) : aim_read_ints(&q, 1u, &k)) || (end && q > end)) break;
        p = q;
    }
    aim_wfx_token_excerpt(p, end, tok, cap);
    return i;
}

/* Why the block open ("<name>") could not be read as n values, for aim_last_error_detail: the value that is not a decimal
 * number (hexadecimal floats, nan and inf are not), too few values, or text where the block should end. p starts the
 * values, end ends the block's text (NULL: the string's end). */
AIM_INTERNAL void aim_wfx_block_fail_detail(const char *open, const char *p, const char *end, size_t n, int is_real)
{
    char tok[48];
    const size_t got = aim_wfx_values_read(p, end, n, is_real, tok, sizeof(tok));
    if (got < n && tok[0]) {
        aim_error_detail_set("%s: value %zu of %zu is \"%s\", which is not %s", open, got + 1u, n, tok,
                             is_real ? "a decimal real number" : "an integer");
    } else if (got < n) {
        aim_error_detail_set("%s: %zu values are expected, and the block holds %zu", open, n, got);
    } else {
        const char *q = p;
        for (size_t i = 0; i < n; ++i) { /* the end of the n values */
            double d = 0.0;
            int32_t k = 0;
            if (!(is_real ? aim_read_reals(&q, 1u, &d) : aim_read_ints(&q, 1u, &k))) break;
        }
        aim_wfx_token_excerpt(q, end, tok, sizeof(tok));
        if (tok[0]) aim_error_detail_set("%s: %zu values are expected, and \"%s\" follows them", open, n, tok);
        else aim_error_detail_set("%s: %zu values are expected, and the closing tag does not follow them", open, n);
    }
}

/* <name> followed by exactly n values and </name>; a block that is there and cannot be read says why */
AIM_INTERNAL int aim_block_reals(const char *buf, const char *open, const char *close, size_t n, double *out)
{
    const char *p = aim_find_xml_tag(buf, open);
    if (!p) return 0;
    const char *values = p;
    if (aim_read_reals(&p, n, out) && aim_expect(&p, close)) return 1;
    aim_wfx_block_fail_detail(open, values, NULL, n, 1);
    return 0;
}

AIM_INTERNAL int aim_block_ints(const char *buf, const char *open, const char *close, size_t n, int32_t *out)
{
    const char *p = aim_find_xml_tag(buf, open);
    if (!p) return 0;
    const char *values = p;
    if (aim_read_ints(&p, n, out) && aim_expect(&p, close)) return 1;
    aim_wfx_block_fail_detail(open, values, NULL, n, 0);
    return 0;
}


AIM_INTERNAL void aim_freq_rdm_blocks_free(void *blocks_vp, int32_t count)
{
    if (!blocks_vp) return;
    aim_freq_rdm_block *blocks = (aim_freq_rdm_block *)blocks_vp;
    for (int32_t i = 0; i < count; ++i) {
        free(blocks[i].re);
        free(blocks[i].im);
    }
    free(blocks);
}

static int aim_wfx_repeated_blocks_closed(const char *buf, const char *name)
{
    char open[96], close[96];
    if (snprintf(open, sizeof(open), "<%s>", name) >= (int)sizeof(open) ||
        snprintf(close, sizeof(close), "</%s>", name) >= (int)sizeof(close)) return 0;
    size_t open_len = strlen(open), close_len = strlen(close);
    const char *p = buf;
    while ((p = strstr(p, open)) != NULL) {
        const char *after_open = p + open_len;
        const char *c = strstr(after_open, close);
        if (!c) return 0;
        const char *next_o = strstr(after_open, open);
        if (next_o && next_o < c) return 0;
        p = c + close_len;
    }
    return 1;
}

/* Every block the loader looks at must be closed where it is opened; the extended formats also end with a marker */
AIM_INTERNAL int aim_wfx_is_complete(const char *buf)
{
    static const char *const names[] = {
        "Number of Nuclei", "Number of Primitives", "Number of Occupied Molecular Orbitals", "Number of Electrons",
        "Nuclear Charges", "Nuclear Cartesian Coordinates", "Primitive Centers", "Primitive Types",
        "Primitive Exponents", "Molecular Orbital Occupation Numbers", "Molecular Orbital Spin Types",
        "Molecular Orbital Primitive Coefficients", "Molecular Orbital Primitive Coefficients Imag",
        "Primitive Exponents Lx Ly Lz", "Extended MO Count",
        "Extended MO Primitive Coefficients", "State Specific 1-RDMs", "Active 2-RDMs",
        "External Electromagnetic Fields", "External Field", "Field Gauge Origin",
        "External Vector Potential", "London GIAO Flag",
        "Frequency Dependent Electromagnetic Fields", "Frequency Response 1-RDMs", "Frequency Response 2-RDMs",
        "Time-Dependent Wavefunction Frames", "Number of Frames", "Time", "Time Step Index", "Time Units",
        "Nuclear Velocities", "Nuclear Velocities AU", "AIM Active 2-RDM Provenance", "AIM Species Active Spaces",
        "AIM Basis Shell Record Count", "AIM Basis Shell Records", "AIM Basis Shell Primitive Offsets",
        "AIM Basis Shell Primitive Exponents", "AIM Basis Shell Contraction Coefficients",
        "AIM RDM State Catalog", "AIM State Identity Record", "AIM RDM Block Link", "AIM WFX State Ordinal",
        "AIM SCF Density Convergence", "AIM GASSCF Constraint", "AIM Density Kind", "AIM State ID", "AIM Producer", "AIM Method",
        "AIM Has Native Root",
        "AIM Native Root", "AIM Native Root Index Base", "AIM Native Root Resolved",
        "AIM Has State Multiplicity", "AIM State Multiplicity", "AIM Has State Spin Projection",
        "AIM State Spin Projection", "AIM Has State Energy", "AIM State Symmetry", "AIM State Spin Sector",
        "AIM State Label", "AIM State Energy Hartree", "AIM Has Ensemble ID", "AIM Ensemble ID",
        "AIM Ensemble Label", "AIM Has Ensemble Member", "AIM Ensemble Member", "AIM Has Ensemble Weight",
        "AIM Ensemble Weight", "AIM State Solved", "AIM State Converged", "AIM State Selected",
        "AIM State Data Status", "AIM RDM Basis Maps", "AIM RDM Basis Root", "AIM RDM Basis ID",
        "AIM RDM Basis Function Count", "AIM RDM Basis Map", "AIM RDM Parent Basis ID",
        "AIM RDM Parent Function Count", "AIM RDM Function Count", "AIM RDM Coefficients Real",
        "AIM RDM Coefficients Imag", "AIM Active-to-Parent Map", "AIM RDM Tensor Blocks",
        "AIM RDM Tensor Block", "AIM RDM Record ID", "AIM Bra State ID", "AIM Ket State ID",
        "AIM RDM Rank", "AIM RDM Species Axis", "AIM RDM Basis Axis", "AIM RDM Spin Component Axis",
        "AIM RDM Axis Dimension", "AIM RDM Normalization", "AIM RDM Basis Scope", "AIM RDM Representation",
        "AIM RDM Index Convention", "AIM RDM Source Index Convention", "AIM RDM Source Axis Permutation",
        "AIM RDM Metric Convention", "AIM RDM Label", "AIM RDM Has Trace", "AIM RDM Trace",
        "AIM RDM Has Expected Trace", "AIM RDM Expected Trace", "AIM RDM Trace Tolerance",
        "AIM RDM Trace Verified", "AIM RDM Real Values", "AIM RDM Imag Values", "AIM RDM Storage",
        "AIM RDM Coverage", "AIM RDM Coverage Record", "AIM RDM Species Leg", "AIM RDM Coverage Status",
        "AIM RDM Coverage Reason", "AIM RDM WFX Orbital Basis ID",
        "AIM Import Record",
        "AIM Large Basis Shell Record Count", "AIM Large Basis Shell Records",
        "AIM Large Basis Shell Primitive Offsets", "AIM Large Basis Shell Primitive Exponents",
        "AIM Large Basis Shell Contraction Coefficients",
        "AIM Small Basis Shell Record Count", "AIM Small Basis Shell Records",
        "AIM Small Basis Shell Primitive Offsets", "AIM Small Basis Shell Primitive Exponents",
        "AIM Small Basis Shell Contraction Coefficients",
        "Number of EDF Primitives", "EDF Primitive Centers",
        "EDF Primitive Types", "EDF Primitive Exponents", "EDF Primitive Coefficients",
        "EDF Primitive Exponents Lx Ly Lz", "Small Component Primitive Exponents Lx Ly Lz",
        "Relativistic 4c and X2C Spinor Blocks", "Relativistic Hamiltonian", "Quaternion Kramers Spinor Basis",
        "Kramers State Specific Spinor 1-RDMs", "Kramers State Specific Active 2-RDMs",
        "Active Spinor Map", "AIM Pair Density Unavailable", "AIM Spin-Free Image", "AIM Exchange-Correlation Functional",
        "AIM Exchange-Correlation Functional Definition", "AIM Results Summary", "AIM Critical Points", "AIM Atomic Basins",
        "AIM BIE", "AIM BIE e_intra", "AIM BIE e_inter_matrix", "AIM BIE v_coul_matrix",
        "AIM BIE v_xc_matrix", "AIM BIE v_gaunt_matrix", "AIM BIE v_breit_retard_matrix",
        "AIM BIE v_nuc_rep_matrix", "AIM BIE 4c Delta AB", "AIM BIE 4c Atoms", "AIM BIE 4c Report",
        /* pre-0.0.2 spelling of the same blocks (one-way legacy read) */
        "AIM IQA", "AIM IQA e_intra", "AIM IQA e_inter_matrix", "AIM IQA v_coul_matrix",
        "AIM IQA v_xc_matrix", "AIM IQA v_gaunt_matrix", "AIM IQA v_breit_retard_matrix",
        "AIM IQA v_nuc_rep_matrix", "AIM IQA 4c Delta AB", "AIM IQA 4c Atoms", "AIM IQA 4c Report",
        "AIM Approximate Density Summary", "AIM Persistence Peaks",
        "AIM Traced Paths", "AIM Traced Path Meta", "AIM Traced Path Points"};
    static const char *const rep_names[] = {
        "Frame", "EM Mode", "FRDM1 Block", "FRDM2 Block", "KRDM Block", "K2RDM Block",
        "RDM Block", "2RDM Block", "AIM State Identity Record", "AIM RDM Block Link", "AIM RDM Basis Root",
        "AIM Species Active Space Record",
        "AIM RDM Basis Map", "AIM RDM Tensor Block", "AIM RDM Coverage Record", "Real Part", "Imag Part"};
    char open[96], close[96];
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
        if (snprintf(open, sizeof(open), "<%s>", names[i]) >= (int)sizeof(open) ||
            snprintf(close, sizeof(close), "</%s>", names[i]) >= (int)sizeof(close)) return 0;
        const char *p = strstr(buf, open);
        if (p && !strstr(p, close)) return 0;
    }
    for (size_t i = 0; i < sizeof(rep_names) / sizeof(rep_names[0]); ++i) {
        if (!aim_wfx_repeated_blocks_closed(buf, rep_names[i])) return 0;
    }
    if ((strstr(buf, "<AIM Extended WFX Version>") || strstr(buf, "<PGA Extended WFX Version>")) &&
        !strstr(buf, "<End of WFX File>")) {
        return 0;
    }
    return 1;
}

/* Counts that the file could hold and that keep the matrix sizes in range */
static int aim_counts_ok(int32_t n_atoms, int32_t n_prims, int32_t n_mo, size_t len)
{
    return n_atoms > 0 && n_prims > 0 && n_mo > 0 && (size_t)n_atoms <= len && (size_t)n_prims <= len &&
           (size_t)n_mo <= len && n_atoms <= (INT32_MAX - 1) / 3 && (uint64_t)n_atoms * 3 <= SIZE_MAX / sizeof(double) &&
           n_prims <= AIM_MAX_SQUARE && n_mo <= AIM_MAX_SQUARE &&
           (uint64_t)n_prims * n_prims <= SIZE_MAX / sizeof(double) && (uint64_t)n_mo * n_mo <= SIZE_MAX / sizeof(double) && (uint64_t)n_mo * (uint64_t)n_prims <= (uint64_t)len;
}

/* Analytic MO overlap check max_{p,q} |(C S C^T)_{pq} - delta_{pq}| + third-party f/g permutation repair */
/* the largest deviation of the overlap of the orbitals from the unit matrix; n_out (nullable) receives the integral of the density
 * sum_p n_p <p|p> (the real and the imaginary part of a complex orbital together), NaN when it cannot be formed */
static double aim_check_mo_orthonormality(const aim_wfn *wfn, double *n_out)
{
    if (n_out) *n_out = NAN;
    int32_t nao = wfn->nao;
    int32_t nmo = wfn->n_no;
    size_t nao2 = (size_t)nao * (size_t)nao;
    size_t nmon = (size_t)nmo * (size_t)nao;
    size_t nmo2 = (size_t)nmo * (size_t)nmo;
    double *S = (double *)calloc(nao2, sizeof(double));
    double *SC_re = (double *)malloc(nmon * sizeof(double));
    double *SC_im = wfn->mo_C_im ? (double *)malloc(nmon * sizeof(double)) : NULL;
    double *ov_re = (double *)malloc(nmo2 * sizeof(double));
    double *ov_im = wfn->mo_C_im ? (double *)malloc(nmo2 * sizeof(double)) : NULL;
    if (!S || !SC_re || (wfn->mo_C_im && !SC_im) || !ov_re || (wfn->mo_C_im && !ov_im)) {
        free(S); free(SC_re); free(SC_im); free(ov_re); free(ov_im);
        return NAN;
    }
    if (aim_md_int1e(wfn, S, NULL, NULL) != AIM_OK) {
        free(S); free(SC_re); free(SC_im); free(ov_re); free(ov_im);
        return NAN;
    }
    int32_t rc = aim_dgemm(0, 1, nmo, nao, nao, 1.0, wfn->no_C, S, 0.0, SC_re);
    if (rc == AIM_OK && SC_im)
        rc = aim_dgemm(0, 1, nmo, nao, nao, 1.0, wfn->mo_C_im, S, 0.0, SC_im);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, nmo, nmo, nao, 1.0, wfn->no_C, SC_re, 0.0, ov_re);
    if (rc == AIM_OK && SC_im)
        rc = aim_dgemm(0, 1, nmo, nmo, nao, 1.0, wfn->mo_C_im, SC_im, 1.0, ov_re);
    if (rc == AIM_OK && SC_im) rc = aim_dgemm(0, 1, nmo, nmo, nao, 1.0, wfn->no_C, SC_im, 0.0, ov_im);
    if (rc == AIM_OK && SC_im)
        rc = aim_dgemm(0, 1, nmo, nmo, nao, -1.0, wfn->mo_C_im, SC_re, 1.0, ov_im);
    if (rc != AIM_OK) {
        free(S); free(SC_re); free(SC_im); free(ov_re); free(ov_im);
        return NAN;
    }
    double max_err = 0.0;
    if (n_out && wfn->no_occ) {
        double n_int = 0.0;
        for (int32_t p = 0; p < nmo; ++p) n_int += wfn->no_occ[p] * ov_re[(size_t)p * (size_t)nmo + (size_t)p];
        *n_out = n_int;
    }
    for (int32_t p = 0; p < nmo; ++p) {
        for (int32_t q = 0; q <= p; ++q) {
            /* Note: for fractional natural orbitals, <phi_p | phi_q> = delta_{pq} (unit-norm orbitals) */
            if (wfn->no_spin && wfn->no_spin[p] != AIM_SPIN_ANY && wfn->no_spin[q] != AIM_SPIN_ANY &&
                wfn->no_spin[p] != wfn->no_spin[q]) {
                continue; /* alpha and beta spatial orbitals need not be orthogonal */
            }
            double target = (p == q) ? 1.0 : 0.0;
            double ov = ov_re[(size_t)p * (size_t)nmo + (size_t)q];
            double ov_imag = ov_im ? ov_im[(size_t)p * (size_t)nmo + (size_t)q] : 0.0;
            double err = ov_im ? hypot(ov - target, ov_imag) : fabs(ov - target);
            if (!isfinite(err)) {
                free(S); free(SC_re); free(SC_im); free(ov_re); free(ov_im);
                return NAN;
            }
            if (err > max_err) max_err = err;
        }
    }
    free(S); free(SC_re); free(SC_im); free(ov_re); free(ov_im);
    return max_err;
}

/* Attempt lexicographic shell permutation repair across d, f, g, h, i (l = 2..6) if ortho_err > 1e-6 */
static int32_t aim_try_third_party_shell_repair(aim_wfn *wfn, double *ortho_err_inout)
{
    if (!isfinite(*ortho_err_inout) || *ortho_err_inout <= 1e-6) {
        return 0;
    }

    int32_t nao = wfn->nao;
    aim_prim_term *backup = (aim_prim_term *)malloc((size_t)nao * sizeof(aim_prim_term));
    if (!backup) return 0;
    memcpy(backup, wfn->terms, (size_t)nao * sizeof(aim_prim_term));

    int changed = 0;
    for (int32_t i = 0; i < nao; ) {
        int lsum = wfn->terms[i].exp_xyz[0] + wfn->terms[i].exp_xyz[1] + wfn->terms[i].exp_xyz[2];
        int n_cart = (lsum + 1) * (lsum + 2) / 2;
        if (lsum >= 2 && lsum <= AIM_MAX_ANGULAR_MOMENTUM && i + n_cart <= nao) {
            int same_sh = 1;
            for (int k = 1; k < n_cart; ++k) {
                int kl = wfn->terms[i + k].exp_xyz[0] + wfn->terms[i + k].exp_xyz[1] + wfn->terms[i + k].exp_xyz[2];
                if (kl != lsum || fabs(wfn->terms[i + k].alpha - wfn->terms[i].alpha) > 1e-12 ||
                    fabs(wfn->terms[i + k].center[0] - wfn->terms[i].center[0]) > 1e-12 ||
                    fabs(wfn->terms[i + k].center[1] - wfn->terms[i].center[1]) > 1e-12 ||
                    fabs(wfn->terms[i + k].center[2] - wfn->terms[i].center[2]) > 1e-12) {
                    same_sh = 0;
                    break;
                }
            }
            if (same_sh) {
                int k = 0;
                for (int lx = lsum; lx >= 0; --lx) {
                    for (int ly = lsum - lx; ly >= 0; --ly) {
                        int lz = lsum - lx - ly;
                        wfn->terms[i + k].exp_xyz[0] = lx;
                        wfn->terms[i + k].exp_xyz[1] = ly;
                        wfn->terms[i + k].exp_xyz[2] = lz;
                        ++k;
                    }
                }
                changed = 1;
                i += n_cart;
                continue;
            }
        }
        ++i;
    }

    if (changed) {
        double new_err = aim_check_mo_orthonormality(wfn, NULL);
        if (new_err < 0.1 * (*ortho_err_inout) && new_err < 1e-8) {
            *ortho_err_inout = new_err;
            aim_wfn_rebuild_hermite(wfn);
            free(backup);
            return 1;
        }
        memcpy(wfn->terms, backup, (size_t)nao * sizeof(aim_prim_term));
    }
    free(backup);
    return 0;
}

AIM_INTERNAL aim_wfn *aim_finalize_raw_prim_wfn(
    int32_t n_atoms,
    double *Z,
    double *xyz,
    int32_t n_prims,
    const int32_t *p_ctr,
    const int32_t *p_typ,
    const int32_t *p_lxyz_explicit, /* nullable [3 * n_prims] */
    const double *p_exp,
    int32_t n_mo,
    double *occ,
    double *mo_C,
    double *mo_C_im, /* nullable [n_mo * n_prims]; owned by the handle */
    const double *rdm1_mo_override, /* nullable [n_mo * n_mo] */
    int32_t check_unit_mos,
    uint8_t *mo_spin, /* nullable [n_mo], AIM_SPIN_*; owned by the handle */
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    if (n_atoms <= 0 || n_prims <= 0 || n_mo <= 0 || !Z || !xyz || !p_ctr || !p_exp ||
        (!p_lxyz_explicit && !p_typ) || !occ || !mo_C) {
        free(Z); free(xyz); free(occ); free(mo_C); free(mo_C_im); free(mo_spin);
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    aim_wfn *wfn = (aim_wfn *)calloc(1, sizeof(aim_wfn));
    if (!wfn) {
        free(Z); free(xyz); free(occ); free(mo_C);
        free(mo_C_im);
        free(mo_spin);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    wfn->no_spin = mo_spin;
    wfn->mo_C_im = mo_C_im;
    wfn->pair_unavailable = 1; /* until a setter delivers a pair density */
    wfn->n_atoms = n_atoms;
    wfn->cart = 1;
    wfn->nao = n_prims;
    wfn->n_no = n_mo;
    wfn->atomic_Z = Z;
    wfn->atom_xyz = xyz;
    wfn->no_occ = occ;
    wfn->no_C = mo_C;
    wfn->c_light = AIM_C_AU;
    wfn->ao_term_off = (int32_t *)malloc((size_t)(n_prims + 1) * sizeof(int32_t));
    wfn->terms = (aim_prim_term *)calloc((size_t)n_prims, sizeof(aim_prim_term));
    wfn->dm1_ao = (double *)calloc((size_t)(n_prims * n_prims), sizeof(double));
    if (!wfn->ao_term_off || !wfn->terms || !wfn->dm1_ao) {
        aim_wfn_destroy(wfn);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }

    for (int32_t ip = 0; ip < n_prims; ++ip) {
        wfn->ao_term_off[ip] = ip;
        int32_t a = p_ctr[ip];
        if (a < 0 || a >= n_atoms) {
            aim_wfn_destroy(wfn);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
        wfn->terms[ip].center[0] = xyz[3 * a + 0];
        wfn->terms[ip].center[1] = xyz[3 * a + 1];
        wfn->terms[ip].center[2] = xyz[3 * a + 2];
        wfn->terms[ip].alpha = p_exp[ip];
        wfn->terms[ip].weight = 1.0;
        if (p_lxyz_explicit) {
            const int32_t *l = p_lxyz_explicit + 3 * ip;
            int32_t bad = (l[0] < 0 || l[1] < 0 || l[2] < 0) ? AIM_ERR_ARG
                          : (l[0] > AIM_MAX_PRIM_L || l[1] > AIM_MAX_PRIM_L || l[2] > AIM_MAX_PRIM_L ||
                             l[0] + l[1] + l[2] > AIM_MAX_PRIM_L) ? AIM_ERR_UNSUPPORTED : AIM_OK;
            if (bad != AIM_OK) {
                aim_wfn_destroy(wfn);
                if (status_out) *status_out = bad;
                return NULL;
            }
            wfn->terms[ip].exp_xyz[0] = p_lxyz_explicit[3 * ip + 0];
            wfn->terms[ip].exp_xyz[1] = p_lxyz_explicit[3 * ip + 1];
            wfn->terms[ip].exp_xyz[2] = p_lxyz_explicit[3 * ip + 2];
        } else if (aim_keith_type_to_lxyz(p_typ[ip], wfn->terms[ip].exp_xyz) != AIM_OK) {
            aim_wfn_destroy(wfn);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
    }
    wfn->ao_term_off[n_prims] = n_prims;

    /* If an explicit non-diagonal 1-RDM (<State Specific 1-RDMs> ZVEC_RELAXED / CI_UNRELAXED / coupled cluster) was supplied,
     * diagonalize it via aim_dsyev to obtain exact natural orbitals & occupations! */
    if (rdm1_mo_override) {
        double *ev = (double *)calloc((size_t)n_mo, sizeof(double));
        double *U  = (double *)calloc((size_t)(n_mo * n_mo), sizeof(double));
        double *U_rev = (double *)malloc((size_t)(n_mo * n_mo) * sizeof(double));
        double *C_new = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
        double *C_im_new = mo_C_im ? (double *)calloc((size_t)(n_mo * n_prims), sizeof(double)) : NULL;
        int32_t rc = (!ev || !U || !U_rev || !C_new || (mo_C_im && !C_im_new)) ? AIM_ERR_NOMEM :
                     aim_dsyev(n_mo, rdm1_mo_override, ev, U);
        if (rc == AIM_OK) {
            double max_abs_ev = 0.0;
            for (int32_t j = 0; j < n_mo; ++j) {
                double a = fabs(ev[j]);
                if (a > max_abs_ev) max_abs_ev = a;
            }
            const double zero_thr = 1e-14 * fmax(1.0, max_abs_ev);
            for (int32_t j = 0; j < n_mo; ++j) {
                int32_t src = n_mo - 1 - j;
                occ[j] = (fabs(ev[src]) <= zero_thr) ? 0.0 : ev[src];
                for (int32_t p = 0; p < n_mo; ++p)
                    U_rev[(size_t)j * (size_t)n_mo + (size_t)p] = U[(size_t)p * (size_t)n_mo + (size_t)src];
            }
            rc = aim_dgemm(0, 0, n_mo, n_prims, n_mo, 1.0, U_rev, mo_C, 0.0, C_new);
            if (rc == AIM_OK && mo_C_im)
                rc = aim_dgemm(0, 0, n_mo, n_prims, n_mo, 1.0, U_rev, mo_C_im, 0.0, C_im_new);
        }
        if (rc == AIM_OK) {
            memcpy(mo_C, C_new, (size_t)(n_mo * n_prims) * sizeof(double));
            if (mo_C_im && C_im_new) memcpy(mo_C_im, C_im_new, (size_t)(n_mo * n_prims) * sizeof(double));
        } else {
            free(ev); free(U); free(U_rev); free(C_new); free(C_im_new);
            aim_wfn_destroy(wfn);
            if (status_out) *status_out = rc;
            return NULL;
        }
        free(ev); free(U); free(U_rev); free(C_new); free(C_im_new);
    }

    double nelec = 0.0;
    for (int32_t im = 0; im < n_mo; ++im) nelec += occ[im];
    wfn->nelec = nelec;

    /* no occupied orbital may use a primitive above the bound of the density code */
    for (int32_t im = 0; im < n_mo; ++im) {
        if (occ[im] != 0.0 &&
            (aim_vector_above_density_l(wfn, mo_C + (size_t)im * n_prims) ||
             (mo_C_im && aim_vector_above_density_l(wfn, mo_C_im + (size_t)im * n_prims)))) {
            aim_wfn_destroy(wfn);
            if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
            return NULL;
        }
    }

    double o_err = 0.0;
    int32_t repaired = 0;
    if (check_unit_mos) {
        double n_int = NAN;
        o_err = aim_check_mo_orthonormality(wfn, &n_int);
        if (!p_lxyz_explicit) repaired = aim_try_third_party_shell_repair(wfn, &o_err);
        if (repaired) (void)aim_check_mo_orthonormality(wfn, &n_int);
        if (isfinite(n_int)) {
            wfn->norm_n = n_int;
            wfn->norm_nelec = wfn->nelec;
            wfn->norm_known = 1;
        }
    }
    if (ortho_err_out) *ortho_err_out = o_err;
    if (perm_repaired_out) *perm_repaired_out = repaired;

    double *weighted = (double *)malloc((size_t)n_mo * (size_t)n_prims * sizeof(double));
    if (!weighted) {
        aim_wfn_destroy(wfn);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    int32_t dm_rc = AIM_OK;
    for (int32_t im = 0; im < n_mo && dm_rc == AIM_OK; ++im) {
        double *row = weighted + (size_t)im * (size_t)n_prims;
        memcpy(row, mo_C + (size_t)im * (size_t)n_prims, (size_t)n_prims * sizeof(double));
        for (int32_t ip = 0; ip < n_prims; ++ip) row[ip] *= occ[im];
    }
    if (dm_rc == AIM_OK)
        dm_rc = aim_dgemm(1, 0, n_prims, n_prims, n_mo, 1.0, mo_C, weighted, 0.0, wfn->dm1_ao);
    if (dm_rc == AIM_OK && mo_C_im) {
        for (int32_t im = 0; im < n_mo && dm_rc == AIM_OK; ++im) {
            double *row = weighted + (size_t)im * (size_t)n_prims;
            memcpy(row, mo_C_im + (size_t)im * (size_t)n_prims, (size_t)n_prims * sizeof(double));
            for (int32_t ip = 0; ip < n_prims; ++ip) row[ip] *= occ[im];
        }
        if (dm_rc == AIM_OK)
            dm_rc = aim_dgemm(1, 0, n_prims, n_prims, n_mo, 1.0, mo_C_im, weighted, 1.0, wfn->dm1_ao);
    }
    free(weighted);
    if (dm_rc != AIM_OK) {
        aim_wfn_destroy(wfn);
        if (status_out) *status_out = dm_rc;
        return NULL;
    }

    /* a setter that fails (no determinant, or no memory for the modes) leaves the handle unavailable */
    if (fabs(nelec - 1.0) < 1e-10) {
        (void)aim_wfn_set_1e_exact_cumulant(wfn);
    } else if (check_unit_mos && o_err <= AIM_DET_ORTHO_TOL) {
        (void)aim_wfn_set_rhf_exchange_cumulant(wfn);
    } else {
        /* spinor channel rows, or orbitals that cannot form a determinant */
        wfn->no_exchange = 1;
        aim_wfn_mark_pair_unavailable(wfn);
    }
    (void)aim_wfn_build_jet_plan(wfn);
    int32_t role_rc = aim_wfn_assign_center_roles(wfn);
    if (role_rc != AIM_OK) {
        aim_wfn_destroy(wfn);
        if (status_out) *status_out = role_rc;
        return NULL;
    }
    if (status_out) *status_out = AIM_OK;
    return wfn;
}

/* Small-component blocks of either spinor tag family (PGA-WFX-2.0 from DIRAC, or the unspaced older names) */
static int aim_wfx_has_small_component(const char *buf)
{
    const char *cnt = aim_find_xml_tag(buf, "<Small Component Primitive Count>");
    if (cnt && strtol(cnt, NULL, 10) > 0) return 1;
    return strstr(buf, "<Small Component Primitive Centers>") || strstr(buf, "<Small Spinor ") ||
           strstr(buf, "<Small Quaternion ") || strstr(buf, "<SmallQuaternion");
}

static int aim_wfx_is_spinor(const char *buf)
{
    return strstr(buf, "<Relativistic 4c and X2C Spinor Blocks>") || strstr(buf, "<Relativistic Hamiltonian>") ||
           strstr(buf, "<Kramers Spinor Quaternion Coefficients>") || strstr(buf, "<Quaternion Kramers Spinor Basis>");
}

/* First word of <Relativistic Hamiltonian>, in upper case; empty without the tag */
AIM_INTERNAL void aim_wfx_hamiltonian(const char *buf, char *word, size_t cap)
{
    const char *h = aim_find_xml_tag(buf, "<Relativistic Hamiltonian>");
    size_t k = 0;
    while (h && *h && isspace((unsigned char)*h)) ++h;
    while (h && *h && !isspace((unsigned char)*h) && *h != '<' && k + 1 < cap) word[k++] = (char)toupper((unsigned char)*h++);
    word[k] = '\0';
}

/* One finite decimal real from a token (a Fortran exponent letter D is read as E); false for anything else, NaN, Inf and
 * hexadecimal floats included */
static int aim_wfx_real_token(const char *s, size_t n, double *out)
{
    char tmp[64];
    if (n == 0 || n >= sizeof(tmp)) return 0;
    memcpy(tmp, s, n);
    tmp[n] = '\0';
    char *e = NULL;
    const double v = aim_strtod_fortran(tmp, &e);
    if (e == tmp || *e != '\0' || !isfinite(v)) return 0;
    *out = v;
    return 1;
}

AIM_INTERNAL void aim_native_terms_text_free(aim_native_terms_text *t)
{
    if (!t) return;
    free(t->state);
    free(t->identity);
    free(t->names);
    free(t->values);
    memset(t, 0, sizeof(*t));
}

AIM_INTERNAL int32_t aim_wfx_parse_native_terms(const char *begin, const char *end, aim_native_terms_text *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_error_detail_clear();
    if (!begin || !end || end < begin) return AIM_ERR_ARG;
    char **nm = NULL;
    double *val = NULL;
    size_t n = 0, cap = 0, max_name = 0, line_no = 0;
    int32_t rc = AIM_OK;
    out->state = (char *)calloc(1u, 1u);
    out->identity = (char *)calloc(1u, 1u);
    if (!out->state || !out->identity) rc = AIM_ERR_NOMEM;
    int have_state = 0, have_identity = 0;
    const char *p = begin;
    while (rc == AIM_OK && p < end) {
        const char *le = (const char *)memchr(p, '\n', (size_t)(end - p));
        const char *next = le ? le + 1 : end;
        if (!le) le = end;
        const char *line = p;
        p = next;
        const size_t this_line = line_no++; /* line 0 is the rest of the tag's own line, line 1 the first one after it */
        const char *k0 = line;
        while (k0 < le && isspace((unsigned char)*k0)) ++k0;
        if (k0 >= le) continue;
        const char *k1 = k0;
        while (k1 < le && !isspace((unsigned char)*k1)) ++k1;
        const char *v0 = k1;
        while (v0 < le && isspace((unsigned char)*v0)) ++v0;
        const char *v1 = le;
        while (v1 > v0 && isspace((unsigned char)v1[-1])) --v1;
        const size_t klen = (size_t)(k1 - k0), vlen = (size_t)(v1 - v0);
        char excerpt[96];
        aim_wfx_line_excerpt(k0, le, excerpt, sizeof(excerpt));
        if ((klen == 5 && memcmp(k0, "STATE", 5) == 0) || (klen == 8 && memcmp(k0, "IDENTITY", 8) == 0)) {
            const int is_state = klen == 5;
            if (is_state ? have_state++ : have_identity++) {
                aim_error_detail_set("native energy terms: line %zu \"%s\": %s is given twice", this_line, excerpt,
                                     is_state ? "STATE" : "IDENTITY");
                rc = AIM_ERR_PARSE;
                break;
            }
            char *copy = (char *)malloc(vlen + 1u);
            if (!copy) { rc = AIM_ERR_NOMEM; break; }
            memcpy(copy, v0, vlen);
            copy[vlen] = '\0';
            if (is_state) { free(out->state); out->state = copy; }
            else { free(out->identity); out->identity = copy; }
            continue;
        }
        double x = 0.0;
        if (vlen == 0) {
            aim_error_detail_set("native energy terms: line %zu \"%s\": the term \"%.*s\" has no value", this_line,
                                 excerpt, (int)(klen < 60u ? klen : 60u), k0);
            rc = AIM_ERR_PARSE;
            break;
        }
        const char *t1 = v0;
        while (t1 < v1 && !isspace((unsigned char)*t1)) ++t1;
        if (!aim_wfx_real_token(v0, (size_t)(t1 - v0), &x)) {
            aim_error_detail_set("native energy terms: line %zu \"%s\": the value of \"%.*s\" is not a finite number",
                                 this_line, excerpt, (int)(klen < 60u ? klen : 60u), k0);
            rc = AIM_ERR_PARSE;
            break;
        }
        if (t1 < v1) {
            aim_error_detail_set("native energy terms: line %zu \"%s\": text after the value of \"%.*s\"", this_line,
                                 excerpt, (int)(klen < 60u ? klen : 60u), k0);
            rc = AIM_ERR_PARSE;
            break;
        }
        for (size_t i = 0; i < n; ++i) {
            if (strlen(nm[i]) == klen && memcmp(nm[i], k0, klen) == 0) {
                aim_error_detail_set("native energy terms: line %zu \"%s\": the term \"%.*s\" is listed twice", this_line,
                                     excerpt, (int)(klen < 60u ? klen : 60u), k0);
                rc = AIM_ERR_PARSE;
                break;
            }
        }
        if (rc != AIM_OK) break;
        if (n == cap) {
            const size_t ncap = cap ? 2u * cap : 64u;
            char **nn = (char **)realloc(nm, ncap * sizeof(char *));
            if (!nn) { rc = AIM_ERR_NOMEM; break; }
            nm = nn;
            double *nv = (double *)realloc(val, ncap * sizeof(double));
            if (!nv) { rc = AIM_ERR_NOMEM; break; }
            val = nv;
            cap = ncap;
        }
        nm[n] = (char *)malloc(klen + 1u);
        if (!nm[n]) { rc = AIM_ERR_NOMEM; break; }
        memcpy(nm[n], k0, klen);
        nm[n][klen] = '\0';
        val[n] = x;
        if (klen > max_name) max_name = klen;
        ++n;
    }
    if (rc == AIM_OK && n == 0) {
        aim_error_detail_set("native energy terms: the block lists no term");
        rc = AIM_ERR_PARSE;
    }
    if (rc == AIM_OK) {
        out->stride = max_name + 1u > 32u ? max_name + 1u : 32u;
        out->names = (char *)calloc(n, out->stride);
        if (!out->names) rc = AIM_ERR_NOMEM;
        else {
            for (size_t i = 0; i < n; ++i) memcpy(out->names + i * out->stride, nm[i], strlen(nm[i]));
            out->values = val;
            val = NULL;
            out->n = n;
        }
    }
    for (size_t i = 0; i < n; ++i) free(nm[i]);
    free(nm);
    free(val);
    if (rc != AIM_OK) {
        if (rc == AIM_ERR_NOMEM) aim_error_detail_set("native energy terms: out of memory");
        aim_native_terms_text_free(out);
    }
    return rc;
}

static int aim_wfx_native_meta_copy(const char *v0, const char *v1, char *out, size_t cap, int allow_spaces)
{
    if (!v0 || !v1 || !out || cap == 0u || v1 < v0) return 0;
    const size_t n = (size_t)(v1 - v0);
    if (n == 0u || n >= cap) return 0;
    if (!allow_spaces) {
        for (const char *p = v0; p < v1; ++p) if (isspace((unsigned char)*p)) return 0;
    }
    memcpy(out, v0, n);
    out[n] = '\0';
    return 1;
}

static int aim_wfx_native_meta_i64(const char *v0, const char *v1, int64_t *out)
{
    char token[64];
    if (!out || !aim_wfx_native_meta_copy(v0, v1, token, sizeof(token), 0)) return 0;
    errno = 0;
    char *end = NULL;
    long long value = strtoll(token, &end, 10);
    if (errno != 0 || end == token || *end != '\0') return 0;
    *out = (int64_t)value;
    return 1;
}

static int aim_wfx_native_meta_i32(const char *v0, const char *v1, int32_t *out)
{
    int64_t value = 0;
    if (!out || !aim_wfx_native_meta_i64(v0, v1, &value) || value < INT32_MIN || value > INT32_MAX) return 0;
    *out = (int32_t)value;
    return 1;
}

static int aim_wfx_native_meta_real(const char *v0, const char *v1, double *out)
{
    if (!v0 || !v1 || !out || v1 < v0) return 0;
    return aim_wfx_real_token(v0, (size_t)(v1 - v0), out);
}

static int aim_wfx_native_meta_current_scope_known(const char *scope)
{
    return scope && (strcmp(scope, "FULL_4C") == 0 || strcmp(scope, "PARTIAL_4C") == 0 ||
                     strcmp(scope, "UNKNOWN") == 0 || strcmp(scope, "NOT_INCLUDED") == 0);
}

AIM_INTERNAL int32_t aim_wfx_parse_native_4c_operator_metadata(
    const char *begin, const char *end, aim_native_4c_operator_metadata *out)
{
    static const char *const fields[] = {
        "VERSION", "OPERATOR", "KERNEL", "FREQUENCY_MODEL", "SIGN_CONVENTION", "TREATMENT", "TERM_SOURCE",
        "WFX_STATE", "STATE_ID", "DENSITY_KIND", "MANIFEST_STATE", "NATIVE_ROOT", "ROOT_INDEX_BASE", "METHOD",
        "SYMMETRY", "SPIN_SECTOR", "STATE_ENERGY_HARTREE", "C_AU", "SCALE", "GAUNT_CURRENT_SCOPE",
        "RETARDATION_CURRENT_SCOPE", "GAUNT_INCLUDED", "RETARDATION_INCLUDED", "OPERATOR_MATCH", "COMPLETE"
    };
    enum { N_FIELDS = (int)(sizeof(fields) / sizeof(fields[0])) };
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->root_index_base = -1;
    aim_error_detail_clear();
    if (!begin || !end || end < begin) return AIM_ERR_ARG;

    uint32_t seen = 0u;
    size_t line_no = 0u;
    int32_t rc = AIM_OK;
    const char *p = begin;
    while (p < end && rc == AIM_OK) {
        const char *le = (const char *)memchr(p, '\n', (size_t)(end - p));
        const char *next = le ? le + 1 : end;
        if (!le) le = end;
        const size_t this_line = line_no++;
        const char *k0 = p;
        while (k0 < le && isspace((unsigned char)*k0)) ++k0;
        p = next;
        if (k0 >= le) continue;
        const char *k1 = k0;
        while (k1 < le && !isspace((unsigned char)*k1)) ++k1;
        const char *v0 = k1;
        while (v0 < le && isspace((unsigned char)*v0)) ++v0;
        const char *v1 = le;
        while (v1 > v0 && isspace((unsigned char)v1[-1])) --v1;
        const size_t klen = (size_t)(k1 - k0);
        int field = -1;
        for (int i = 0; i < N_FIELDS; ++i) {
            if (strlen(fields[i]) == klen && memcmp(k0, fields[i], klen) == 0) { field = i; break; }
        }
        char excerpt[96];
        aim_wfx_line_excerpt(k0, le, excerpt, sizeof(excerpt));
        if (field < 0) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: line %zu \"%s\": unknown key", this_line, excerpt);
            rc = AIM_ERR_PARSE;
            break;
        }
        const uint32_t bit = (uint32_t)1u << (uint32_t)field;
        if (seen & bit) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: line %zu \"%s\": %s is given twice",
                                 this_line, excerpt, fields[field]);
            rc = AIM_ERR_PARSE;
            break;
        }
        seen |= bit;
        int64_t i64 = 0;
        switch (field) {
            case 0:
                if (!aim_wfx_native_meta_i32(v0, v1, &out->version)) rc = AIM_ERR_PARSE;
                break;
            case 1:
                if (!aim_wfx_native_meta_copy(v0, v1, out->operator, sizeof(out->operator), 0)) rc = AIM_ERR_PARSE;
                break;
            case 2:
                if (!aim_wfx_native_meta_copy(v0, v1, out->kernel, sizeof(out->kernel), 0)) rc = AIM_ERR_PARSE;
                break;
            case 3:
                if (!aim_wfx_native_meta_copy(v0, v1, out->frequency_model, sizeof(out->frequency_model), 0)) rc = AIM_ERR_PARSE;
                break;
            case 4:
                if (!aim_wfx_native_meta_copy(v0, v1, out->sign_convention, sizeof(out->sign_convention), 0)) rc = AIM_ERR_PARSE;
                break;
            case 5:
                if (!aim_wfx_native_meta_copy(v0, v1, out->treatment, sizeof(out->treatment), 0)) rc = AIM_ERR_PARSE;
                break;
            case 6:
                if (!aim_wfx_native_meta_copy(v0, v1, out->term_source, sizeof(out->term_source), 0)) rc = AIM_ERR_PARSE;
                break;
            case 7:
                if (!aim_wfx_native_meta_i32(v0, v1, &out->wfx_state)) rc = AIM_ERR_PARSE;
                break;
            case 8:
                if (v1 - v0 == 2 && memcmp(v0, "NA", 2) == 0) {
                    out->has_state_id = 0;
                } else if (!aim_wfx_native_meta_i64(v0, v1, &i64) || i64 < 0) {
                    rc = AIM_ERR_PARSE;
                } else {
                    out->has_state_id = 1;
                    out->state_id = i64;
                }
                break;
            case 9:
                if (!aim_wfx_native_meta_copy(v0, v1, out->density_kind, sizeof(out->density_kind), 0)) rc = AIM_ERR_PARSE;
                break;
            case 10:
                if (!aim_wfx_native_meta_copy(v0, v1, out->manifest_state, sizeof(out->manifest_state), 1)) rc = AIM_ERR_PARSE;
                break;
            case 11:
                if (v1 - v0 == 2 && memcmp(v0, "NA", 2) == 0) {
                    out->has_native_root = 0;
                } else if (!aim_wfx_native_meta_i64(v0, v1, &i64) || i64 < 0) {
                    rc = AIM_ERR_PARSE;
                } else {
                    out->has_native_root = 1;
                    out->native_root = i64;
                }
                break;
            case 12:
                if (v1 - v0 == 2 && memcmp(v0, "NA", 2) == 0) out->root_index_base = -1;
                else if (!aim_wfx_native_meta_i32(v0, v1, &out->root_index_base) ||
                         (out->root_index_base != 0 && out->root_index_base != 1)) rc = AIM_ERR_PARSE;
                break;
            case 13:
                if (!aim_wfx_native_meta_copy(v0, v1, out->method, sizeof(out->method), 0)) rc = AIM_ERR_PARSE;
                break;
            case 14:
                if (!aim_wfx_native_meta_copy(v0, v1, out->symmetry, sizeof(out->symmetry), 0)) rc = AIM_ERR_PARSE;
                break;
            case 15:
                if (!aim_wfx_native_meta_copy(v0, v1, out->spin_sector, sizeof(out->spin_sector), 0)) rc = AIM_ERR_PARSE;
                break;
            case 16:
                if (!aim_wfx_native_meta_real(v0, v1, &out->state_energy_hartree)) rc = AIM_ERR_PARSE;
                break;
            case 17:
                if (!aim_wfx_native_meta_real(v0, v1, &out->c_au)) rc = AIM_ERR_PARSE;
                break;
            case 18:
                if (!aim_wfx_native_meta_real(v0, v1, &out->scale)) rc = AIM_ERR_PARSE;
                break;
            case 19:
                if (!aim_wfx_native_meta_copy(v0, v1, out->gaunt_current_scope,
                                              sizeof(out->gaunt_current_scope), 0)) rc = AIM_ERR_PARSE;
                break;
            case 20:
                if (!aim_wfx_native_meta_copy(v0, v1, out->retardation_current_scope,
                                              sizeof(out->retardation_current_scope), 0)) rc = AIM_ERR_PARSE;
                break;
            case 21:
                if (!aim_wfx_native_meta_i32(v0, v1, &out->gaunt_included)) rc = AIM_ERR_PARSE;
                break;
            case 22:
                if (!aim_wfx_native_meta_i32(v0, v1, &out->retardation_included)) rc = AIM_ERR_PARSE;
                break;
            case 23:
                if (!aim_wfx_native_meta_copy(v0, v1, out->operator_match, sizeof(out->operator_match), 0)) rc = AIM_ERR_PARSE;
                break;
            case 24:
                if (!aim_wfx_native_meta_i32(v0, v1, &out->complete)) rc = AIM_ERR_PARSE;
                break;
            default:
                rc = AIM_ERR_PARSE;
                break;
        }
        if (rc != AIM_OK) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: line %zu \"%s\": invalid %s value",
                                 this_line, excerpt, fields[field]);
        }
    }
    const uint32_t required = ((uint32_t)1u << (uint32_t)N_FIELDS) - 1u;
    if (rc == AIM_OK && seen != required) {
        for (int i = 0; i < N_FIELDS; ++i) {
            if (!(seen & ((uint32_t)1u << (uint32_t)i))) {
                aim_error_detail_set("<AIM Native 4C Operator Metadata>: required field %s is absent", fields[i]);
                break;
            }
        }
        rc = AIM_ERR_PARSE;
    }
    if (rc == AIM_OK && (out->version != 1 || out->wfx_state < 1 || out->gaunt_included < 0 ||
                         out->gaunt_included > 1 || out->retardation_included < 0 || out->retardation_included > 1 ||
                         (out->complete != 0 && out->complete != 1) || out->manifest_state[0] == '\0' ||
                         out->density_kind[0] == '\0' || out->method[0] == '\0' || out->symmetry[0] == '\0' ||
                         out->spin_sector[0] == '\0' ||
                         !aim_wfx_native_meta_current_scope_known(out->gaunt_current_scope) ||
                         !aim_wfx_native_meta_current_scope_known(out->retardation_current_scope) ||
                         (out->has_native_root && out->root_index_base < 0) ||
                         (!out->has_native_root && out->root_index_base != -1) ||
                         !isfinite(out->state_energy_hartree) ||
                         !isfinite(out->c_au) || !(out->c_au > 0.0) || !isfinite(out->scale) || !(out->scale > 0.0))) {
        aim_error_detail_set("<AIM Native 4C Operator Metadata>: required values are empty or outside their ranges");
        rc = AIM_ERR_PARSE;
    }
    if (rc == AIM_OK) out->present = 1;
    return rc;
}

/* <AIM One-Electron Operator> (CONVENTIONS.md 4.11.15): lines of KEY value, version 1. Every key and every value is of
 * a closed vocabulary of that version: a value it does not name is another operator, never this one. */
/* The one-electron operator record is read only on the AIM-H5 routes (conversion, project audit), so it is compiled
 * with HDF5 only; a build without HDF5 (the WebAssembly bundle) has no caller for it. */
#ifdef AIM_HAVE_HDF5
static int aim_wfx_one_electron_word(const char *v0, const char *v1, const char *const *words, size_t n_words, char *out,
                                     size_t cap)
{
    if (!aim_wfx_native_meta_copy(v0, v1, out, cap, 0)) return 0;
    for (size_t i = 0; i < n_words; ++i) if (strcmp(out, words[i]) == 0) return 1;
    return 0;
}

AIM_INTERNAL int32_t aim_wfx_parse_one_electron_operator(const char *begin, const char *end, aim_one_electron_operator *out)
{
    static const char *const fields[] = {
        "VERSION", "KIND", "DECOUPLING", "GLOBAL_PICTURE_CHANGE", "SPIN_ORBIT_SCREENING", "NUCLEAR_MODEL", "C_AU",
        "REST_MASS_SUBTRACTED", "TWO_ELECTRON_OPERATOR", "TWO_ELECTRON_PICTURE_CHANGE", "OPERATOR_MATCH", "COMPLETE",
        "MATRIX_BASIS_ID", "MATRIX_FORM"
    };
    enum { N_FIELDS = (int)(sizeof(fields) / sizeof(fields[0])), N_REQUIRED = 12 }; /* the last two name a matrix */
    static const char *const kinds[] = {"X2C_ONE_ELECTRON"};
    static const char *const decouplings[] = {"FULL", "ALH", "ALU", "DLH", "DLU", "FOCK"};
    static const char *const screenings[] = {"NONE", "SNSO_BOETTGER", "SNSO_DC", "SNSO_DCB", "SNSO_ROW_DEP_DCB"};
    static const char *const models[] = {"POINT", "GAUSSIAN"};
    static const char *const two_electron[] = {"NONRELATIVISTIC_COULOMB"};
    static const char *const picture_change[] = {"NONE"};
    static const char *const matches[] = {"HOST_DECLARED"};
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_error_detail_clear();
    if (!begin || !end || end < begin) return AIM_ERR_ARG;

    uint32_t seen = 0u;
    size_t line_no = 0u;
    int32_t rc = AIM_OK;
    const char *p = begin;
    while (p < end && rc == AIM_OK) {
        const char *le = (const char *)memchr(p, '\n', (size_t)(end - p));
        const char *next = le ? le + 1 : end;
        if (!le) le = end;
        const size_t this_line = line_no++;
        const char *k0 = p;
        while (k0 < le && isspace((unsigned char)*k0)) ++k0;
        p = next;
        if (k0 >= le) continue;
        const char *k1 = k0;
        while (k1 < le && !isspace((unsigned char)*k1)) ++k1;
        const char *v0 = k1;
        while (v0 < le && isspace((unsigned char)*v0)) ++v0;
        const char *v1 = le;
        while (v1 > v0 && isspace((unsigned char)v1[-1])) --v1;
        const size_t klen = (size_t)(k1 - k0);
        int field = -1;
        for (int i = 0; i < N_FIELDS; ++i) {
            if (strlen(fields[i]) == klen && memcmp(k0, fields[i], klen) == 0) { field = i; break; }
        }
        char excerpt[96];
        aim_wfx_line_excerpt(k0, le, excerpt, sizeof(excerpt));
        if (field < 0) {
            aim_error_detail_set("<AIM One-Electron Operator>: line %zu \"%s\": unknown key", this_line, excerpt);
            rc = AIM_ERR_PARSE;
            break;
        }
        const uint32_t bit = (uint32_t)1u << (uint32_t)field;
        if (seen & bit) {
            aim_error_detail_set("<AIM One-Electron Operator>: line %zu \"%s\": %s is given twice", this_line, excerpt,
                                 fields[field]);
            rc = AIM_ERR_PARSE;
            break;
        }
        seen |= bit;
        int ok = 0;
        switch (field) {
            case 0: ok = aim_wfx_native_meta_i32(v0, v1, &out->version) && out->version == 1; break;
            case 1: ok = aim_wfx_one_electron_word(v0, v1, kinds, 1u, out->kind, sizeof(out->kind)); break;
            case 2: ok = aim_wfx_one_electron_word(v0, v1, decouplings, 6u, out->decoupling, sizeof(out->decoupling)); break;
            case 3: ok = aim_wfx_native_meta_i32(v0, v1, &out->global_picture_change) &&
                         (out->global_picture_change == 0 || out->global_picture_change == 1); break;
            case 4: ok = aim_wfx_one_electron_word(v0, v1, screenings, 5u, out->spin_orbit_screening,
                                                   sizeof(out->spin_orbit_screening)); break;
            case 5: ok = aim_wfx_one_electron_word(v0, v1, models, 2u, out->nuclear_model, sizeof(out->nuclear_model)); break;
            case 6: ok = aim_wfx_native_meta_real(v0, v1, &out->c_au) && out->c_au > 0.0; break;
            case 7: ok = aim_wfx_native_meta_i32(v0, v1, &out->rest_mass_subtracted) &&
                         (out->rest_mass_subtracted == 0 || out->rest_mass_subtracted == 1); break;
            case 8: ok = aim_wfx_one_electron_word(v0, v1, two_electron, 1u, out->two_electron_operator,
                                                   sizeof(out->two_electron_operator)); break;
            case 9: ok = aim_wfx_one_electron_word(v0, v1, picture_change, 1u, out->two_electron_picture_change,
                                                   sizeof(out->two_electron_picture_change)); break;
            case 10: ok = aim_wfx_one_electron_word(v0, v1, matches, 1u, out->operator_match, sizeof(out->operator_match)); break;
            case 11: ok = aim_wfx_native_meta_i32(v0, v1, &out->complete) && (out->complete == 0 || out->complete == 1); break;
            case 12: ok = aim_wfx_native_meta_copy(v0, v1, out->matrix_basis_id, sizeof(out->matrix_basis_id), 0); break;
            case 13: ok = aim_wfx_native_meta_copy(v0, v1, out->matrix_form, sizeof(out->matrix_form), 0); break;
            default: ok = 0; break;
        }
        if (!ok) {
            aim_error_detail_set("<AIM One-Electron Operator>: line %zu \"%s\": invalid %s value", this_line, excerpt,
                                 fields[field]);
            rc = AIM_ERR_PARSE;
        }
    }
    const uint32_t required = ((uint32_t)1u << (uint32_t)N_REQUIRED) - 1u;
    if (rc == AIM_OK && (seen & required) != required) {
        for (int i = 0; i < N_REQUIRED; ++i) {
            if (!(seen & ((uint32_t)1u << (uint32_t)i))) {
                aim_error_detail_set("<AIM One-Electron Operator>: required field %s is absent", fields[i]);
                break;
            }
        }
        rc = AIM_ERR_PARSE;
    }
    if (rc == AIM_OK && ((seen >> 12) & 1u) != ((seen >> 13) & 1u)) {
        aim_error_detail_set("<AIM One-Electron Operator>: MATRIX_BASIS_ID and MATRIX_FORM name one operator matrix together");
        rc = AIM_ERR_PARSE;
    }
    /* one global pair of picture-change matrices cannot reproduce an operator made of atom-local corrections */
    if (rc == AIM_OK && out->global_picture_change == 1 && strcmp(out->decoupling, "FULL") != 0 &&
        strcmp(out->decoupling, "FOCK") != 0) {
        aim_error_detail_set("<AIM One-Electron Operator>: GLOBAL_PICTURE_CHANGE 1 with the atom-local decoupling %s",
                             out->decoupling);
        rc = AIM_ERR_PARSE;
    }
    if (rc != AIM_OK) memset(out, 0, sizeof(*out));
    return rc;
}
#endif /* AIM_HAVE_HDF5 */

/* ---------------------------------------------------------------------------------------------------------------------
 * Host operator records (CONVENTIONS 4.4): a block is given once, and a record is read whole or the file is refused.
 * A malformed record used to be skipped, and a skipped record reads as an operator the host never described (B34).
 * -------------------------------------------------------------------------------------------------------------------- */

/* First occurrence of the text needle in [p, end), or NULL */
static const char *aim_wfx_find_span(const char *p, const char *end, const char *needle)
{
    const size_t n = strlen(needle);
    while (n > 0 && p && end && (size_t)(end - p) >= n) {
        const char *q = (const char *)memchr(p, (unsigned char)needle[0], (size_t)(end - p) - n + 1u);
        if (!q) return NULL;
        if (memcmp(q, needle, n) == 0) return q;
        p = q + 1;
    }
    return NULL;
}

AIM_INTERNAL int aim_wfx_unique_block(
    const char *buf, const char *end, const char *name, const char **inner_out, const char **inner_end_out)
{
    if (inner_out) *inner_out = NULL;
    if (inner_end_out) *inner_end_out = NULL;
    if (!buf || !name) return 0;
    char open[128], close[128];
    if (snprintf(open, sizeof(open), "<%s>", name) >= (int)sizeof(open) ||
        snprintf(close, sizeof(close), "</%s>", name) >= (int)sizeof(close)) {
        aim_error_detail_set("<%.60s...>: the tag name is too long", name);
        return -1;
    }
    if (!end) end = buf + strlen(buf);
    const char *o = aim_wfx_find_span(buf, end, open);
    if (!o) return 0;
    const char *v = o + strlen(open);
    const char *c = aim_wfx_find_span(v, end, close);
    if (!c) {
        aim_error_detail_set("<%s> is opened and never closed", name);
        return -1;
    }
    if (aim_wfx_find_span(v, end, open)) {
        aim_error_detail_set("<%s> appears twice: a block is given once, and neither is used", name);
        return -1;
    }
    if (inner_out) *inner_out = v;
    if (inner_end_out) *inner_end_out = c;
    return 1;
}

/* The blocks a WFX loader reads once. A block given twice was read from its first copy and its second ignored, so a file
 * whose two copies differ loaded as one object while its text said another (B36); the second is refused, as the
 * four-component reader refuses a repeated count. buf is the document of one instant: a time-dependent file is
 * materialised first, so that each frame's own copy is the only one in view. */
AIM_INTERNAL int32_t aim_wfx_check_unique_blocks(const char *buf, const char *end)
{
    static const char *const names[] = {
        "Number of Nuclei", "Number of Primitives", "Number of Occupied Molecular Orbitals", "Number of Electrons",
        "Number of Alpha Electrons", "Number of Beta Electrons", "Nuclear Charges", "Nuclear Cartesian Coordinates",
        "Primitive Centers", "Primitive Types", "Primitive Exponents", "Primitive Exponents Lx Ly Lz",
        "Molecular Orbital Occupation Numbers", "Molecular Orbital Spin Types", "Molecular Orbital Primitive Coefficients",
        "Molecular Orbital Primitive Coefficients Imag", "Extended MO Count", "Extended MO Primitive Coefficients",
        "Number of EDF Primitives", "EDF Primitive Centers", "EDF Primitive Types", "EDF Primitive Exponents",
        "EDF Primitive Coefficients", "EDF Primitive Exponents Lx Ly Lz", "Nuclear Charge Distribution",
        "Nuclear Gaussian Exponents", "AIM WFX 1-RDM Provenance", "AIM Exchange-Correlation Functional Definition",
        "AIM One-Electron Operator", "AIM Active 2-RDM Provenance", "AIM Species Active Spaces", "AIM Import Record"};
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
        if (aim_wfx_unique_block(buf, end, names[i], NULL, NULL) < 0) return AIM_ERR_PARSE;
    }
    return AIM_OK;
}

/* The values of the block <name>: how many whitespace-separated tokens it holds; -1 when it is absent */
static long aim_wfx_block_token_count(const char *buf, const char *end, const char *name)
{
    const char *v = NULL, *e = NULL;
    if (aim_wfx_unique_block(buf, end, name, &v, &e) <= 0) return -1;
    long n = 0;
    for (const char *p = v; p < e; ) {
        while (p < e && isspace((unsigned char)*p)) ++p;
        if (p >= e) break;
        ++n;
        while (p < e && !isspace((unsigned char)*p)) ++p;
    }
    return n;
}

/* <Number of EDF Primitives> and the <EDF Primitive ...> arrays agree (the effective core potential's core density, which
 * the arrays carry and the count gates). An array without the count, or with another count, loaded as a molecule without
 * its core density, rc 0 (B37); refused here with the block named. *count_out is the declared count, 0 when there is
 * none, and every array is as long as it. */
AIM_INTERNAL int32_t aim_wfx_check_edf_count(const char *buf, const char *end, int32_t *count_out)
{
    static const struct { const char *name; long per; } arrays[] = {
        {"EDF Primitive Centers", 1}, {"EDF Primitive Types", 1}, {"EDF Primitive Exponents", 1},
        {"EDF Primitive Coefficients", 1}, {"EDF Primitive Exponents Lx Ly Lz", 3}};
    int32_t declared = 0;
    int have_count = 0;
    const char *v = NULL, *e = NULL;
    const int found = aim_wfx_unique_block(buf, end, "Number of EDF Primitives", &v, &e);
    if (found < 0) return AIM_ERR_PARSE;
    if (found) {
        have_count = 1;
        const char *p = v;
        if (!aim_read_ints(&p, 1u, &declared) || p > e || declared < 0) {
            char tok[48];
            aim_wfx_token_excerpt(v, e, tok, sizeof(tok));
            aim_error_detail_set("<Number of EDF Primitives>: a count of 0 or more is expected, found \"%s\"", tok);
            return AIM_ERR_PARSE;
        }
        while (p < e && isspace((unsigned char)*p)) ++p;
        if (p < e) {
            aim_error_detail_set("<Number of EDF Primitives>: one count is expected, and text follows it");
            return AIM_ERR_PARSE;
        }
    }
    for (size_t i = 0; i < sizeof(arrays) / sizeof(arrays[0]); ++i) {
        const long held = aim_wfx_block_token_count(buf, end, arrays[i].name);
        if (held < 0) {
            if (aim_wfx_unique_block(buf, end, arrays[i].name, NULL, NULL) < 0) return AIM_ERR_PARSE; /* twice, or unclosed */
            if (declared > 0 && arrays[i].per == 1) {
                aim_error_detail_set("<Number of EDF Primitives> is %d and the EDF array <%s> is missing: the core density "
                                     "of an effective core potential needs all its EDF arrays", (int)declared, arrays[i].name);
                return AIM_ERR_PARSE;
            }
            continue;
        }
        if (held != (long)declared * arrays[i].per) {
            aim_error_detail_set("<Number of EDF Primitives> is %s%d and the EDF array <%s> holds %ld values (%ld expected): "
                                 "the count and the arrays must agree, or the core density of an effective core potential "
                                 "is dropped", have_count ? "" : "absent, taken as ", (int)declared, arrays[i].name, held,
                                 (long)declared * arrays[i].per);
            return AIM_ERR_PARSE;
        }
    }
    if (count_out) *count_out = declared;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_parse_integral_classes(const char *v, const char *e, int32_t cls[4])
{
    static const char tag[] = "AIM Two-Electron Integral Classes";
    char tok[48];
    const char *p = v;
    for (int k = 0; k < 4; ++k) {
        const char *at = p;
        if (!aim_read_ints(&p, 1u, &cls[k]) || p > e) {
            aim_wfx_token_excerpt(at, e, tok, sizeof(tok));
            aim_error_detail_set("<%s>: four flags (0 or 1, for LL, SL, SS and Gaunt) are expected, flag %d is \"%s\"",
                                 tag, k + 1, tok);
            return AIM_ERR_PARSE;
        }
        if (cls[k] != 0 && cls[k] != 1) {
            aim_error_detail_set("<%s>: flag %d is %d, and a flag is 0 or 1", tag, k + 1, (int)cls[k]);
            return AIM_ERR_PARSE;
        }
    }
    while (p < e && isspace((unsigned char)*p)) ++p;
    if (p < e) {
        aim_wfx_token_excerpt(p, e, tok, sizeof(tok));
        aim_error_detail_set("<%s>: text after the four flags: \"%s\"", tag, tok);
        return AIM_ERR_PARSE;
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_parse_ss_model(const char *v, const char *e, char out[32])
{
    static const char tag[] = "AIM Small-Small Model";
    const char *p = v;
    while (p < e && isspace((unsigned char)*p)) ++p;
    const char *t = p;
    while (p < e && !isspace((unsigned char)*p)) ++p;
    const size_t n = (size_t)(p - t);
    if (n == 0) {
        aim_error_detail_set("<%s>: the model name is empty", tag);
        return AIM_ERR_PARSE;
    }
    while (p < e && isspace((unsigned char)*p)) ++p;
    if (p < e) {
        char tok[48];
        aim_wfx_token_excerpt(p, e, tok, sizeof(tok));
        aim_error_detail_set("<%s>: one name is expected, and \"%s\" follows it", tag, tok);
        return AIM_ERR_PARSE;
    }
    if (n > 31u) {
        aim_error_detail_set("<%s>: the name has %zu characters and a model name has at most 31", tag, n);
        return AIM_ERR_PARSE;
    }
    if (memchr(t, '<', n) || memchr(t, '>', n)) {
        aim_error_detail_set("<%s>: the name contains a tag character", tag);
        return AIM_ERR_PARSE;
    }
    memcpy(out, t, n);
    out[n] = '\0';
    return AIM_OK;
}

/* Exactly n finite reals and nothing after them; one is "a single finite number", the rest "n finite numbers" */
static int32_t aim_wfx_real_record(const char *tag, const char *v, const char *e, size_t n, double *out)
{
    const char *p = v;
    char what[48], tok[48];
    if (n == 1u) (void)snprintf(what, sizeof(what), "a single finite number is");
    else (void)snprintf(what, sizeof(what), "%zu finite numbers are", n);
    if (!aim_read_reals(&p, n, out) || p > e) {
        const size_t got = aim_wfx_values_read(v, e, n, 1, tok, sizeof(tok));
        if (tok[0]) aim_error_detail_set("<%s>: %s expected, and value %zu is \"%s\"", tag, what, got + 1u, tok);
        else aim_error_detail_set("<%s>: %s expected, and the block holds %zu", tag, what, got);
        return AIM_ERR_PARSE;
    }
    while (p < e && isspace((unsigned char)*p)) ++p;
    if (p < e) {
        aim_wfx_token_excerpt(p, e, tok, sizeof(tok));
        aim_error_detail_set("<%s>: %s expected, and \"%s\" follows", tag, what, tok);
        return AIM_ERR_PARSE;
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_parse_single_real(const char *tag, const char *v, const char *e, double *out)
{
    return aim_wfx_real_record(tag, v, e, 1u, out);
}

AIM_INTERNAL int32_t aim_wfx_parse_real_list(const char *tag, const char *v, const char *e, size_t n, double *out)
{
    return aim_wfx_real_record(tag, v, e, n, out);
}

/* Text of a tag, trimmed (the model name, the title); empty without the tag */
static void aim_wfx_tag_text(const char *buf, const char *open_tag, char *out, size_t cap)
{
    if (!out || cap == 0) return;
    out[0] = '\0';
    const char *p = buf ? aim_find_xml_tag(buf, open_tag) : NULL;
    while (p && *p && isspace((unsigned char)*p)) ++p;
    size_t k = 0;
    while (p && *p && *p != '<' && k + 1 < cap) out[k++] = *p++;
    while (k > 0 && isspace((unsigned char)out[k - 1])) --k;
    out[k] = '\0';
}

/* Declared one-electron Hamiltonian. The first word of the label or the model, upper case, with each run of other
 * characters one '-', is searched for the families whose one-electron operator AIM does not evaluate. */
static void aim_ham_normalize(const char *in, char *out, size_t cap)
{
    size_t k = 0;
    int pending_dash = 0;
    for (; in && *in && k + 1 < cap; ++in) {
        if (isalnum((unsigned char)*in)) {
            if (pending_dash && k > 0 && k + 1 < cap) out[k++] = '-';
            pending_dash = 0;
            if (k + 1 < cap) out[k++] = (char)toupper((unsigned char)*in);
        } else {
            pending_dash = 1;
        }
    }
    out[k] = '\0';
}

/* Distinctive names are found anywhere in the label; the short ones (BSS, ECP, 4C) only as a word of it */
static const char *aim_ham_family(const char *norm)
{
    if (strstr(norm, "X2C")) return "x2c";
    if (strstr(norm, "DKH")) return "dkh";
    if (strstr(norm, "ZORA")) return "zora";
    if (strstr(norm, "DYALL")) return "4c";
    for (const char *w = norm; *w; ) {
        const char *e = strchr(w, '-');
        size_t n = e ? (size_t)(e - w) : strlen(w);
        if (n == 3 && memcmp(w, "BSS", 3) == 0) return "bss";
        if (n == 3 && memcmp(w, "ECP", 3) == 0) return "ecp";
        if (n >= 2 && memcmp(w, "4C", 2) == 0) return "4c";
        w = e ? e + 1 : w + n;
    }
    return NULL;
}

int32_t aim_hamiltonian_one_electron_evaluated(
    const char *label, const char *model, char *reason_out, size_t reason_cap)
{
    if (reason_out && reason_cap > 0) reason_out[0] = '\0';
    if (reason_out && reason_cap == 0) return AIM_ERR_ARG;
    char l[96], m[96];
    aim_ham_normalize(label ? label : "", l, sizeof(l));
    aim_ham_normalize(model ? model : "", m, sizeof(m));
    const char *family = NULL;
    char lower[96];
    lower[0] = '\0';
    if (l[0]) {
        if (strcmp(l, "LEVY-LEBLOND") == 0) return 1;
        family = aim_ham_family(l);
        if (!family) {
            size_t k = 0;
            for (const char *c = l; *c && k + 1 < sizeof(lower); ++c) lower[k++] = (*c == '-') ? '_' : (char)tolower((unsigned char)*c);
            lower[k] = '\0';
            family = lower;
        }
    } else if (m[0]) {
        family = aim_ham_family(m);
    }
    if (!family) return 1;
    if (reason_out) (void)snprintf(reason_out, reason_cap, "host_one_electron_operator_%s_not_evaluated", family);
    return 0;
}

int32_t aim_wfn_get_hamiltonian(
    const aim_wfn *wfn, char *label_out, size_t label_cap, char *model_out, size_t model_cap)
{
    if (!wfn || (label_out && label_cap == 0) || (model_out && model_cap == 0)) return AIM_ERR_ARG;
    if (label_out) (void)snprintf(label_out, label_cap, "%s", wfn->hamiltonian);
    if (model_out) (void)snprintf(model_out, model_cap, "%s", wfn->model);
    return AIM_OK;
}

int32_t aim_wfn_one_electron_operator_evaluated(const aim_wfn *wfn, char *reason_out, size_t reason_cap)
{
    if (!wfn) return AIM_ERR_ARG;
    /* in a magnetic field of London orbitals the kinetic term is that of the mechanical momentum and the Zeeman terms
     * are added: not the nonrelativistic T + V_ne that the integral engine evaluates, which has no London phases */
    if (aim_wfn_london_active(wfn)) {
        if (reason_out && reason_cap > 0) {
            (void)snprintf(reason_out, reason_cap, "host_one_electron_operator_magnetic_field_not_evaluated");
        } else if (reason_out && reason_cap == 0) {
            return AIM_ERR_ARG;
        }
        return 0;
    }
    /* the host writes the declaration of a spin-free image only for a state whose one-electron operator is the kinetic
     * energy plus the nuclear attraction: the label of the two-component Hamiltonian does not name another operator */
    if (wfn->wfx_spin_free_image) {
        if (reason_out && reason_cap > 0) reason_out[0] = '\0';
        return 1;
    }
    return aim_hamiltonian_one_electron_evaluated(wfn->hamiltonian, wfn->model, reason_out, reason_cap);
}

/* A token equals a word, case ignored (word in upper case) */
static int aim_tok_is(const char *s, size_t n, const char *word)
{
    if (n != strlen(word)) return 0;
    for (size_t i = 0; i < n; ++i) {
        if (toupper((unsigned char)s[i]) != word[i]) return 0;
    }
    return 1;
}

/* The declared functional is plain Hartree-Fock: HF, HARTREE-FOCK, or HF(f) with all the exact exchange, f = 1 (CP2K
 * writes HF(1.000000) for its Hartree-Fock states); anything else is a functional, a hybrid such as HF(0.250000) included */
static int aim_xc_is_hartree_fock(const char *text)
{
    while (*text && isspace((unsigned char)*text)) ++text;
    size_t n = strlen(text);
    while (n > 0 && isspace((unsigned char)text[n - 1])) --n;
    if (aim_tok_is(text, n, "HF") || aim_tok_is(text, n, "HARTREE-FOCK") || aim_tok_is(text, n, "HARTREE_FOCK")) return 1;
    if (n > 3 && toupper((unsigned char)text[0]) == 'H' && toupper((unsigned char)text[1]) == 'F' && text[2] == '(' &&
        text[n - 1] == ')') {
        char *e = NULL;
        const double f = aim_strtod_fortran(text + 3, &e);
        return e != text + 3 && e == text + n - 1 && fabs(f - 1.0) <= 1e-6;
    }
    return 0;
}

/* The model names a Kohn-Sham method: one of its words is RKS, UKS, ROKS, GKS, DKS, KS or DFT */
static int aim_model_is_kohn_sham(const char *model)
{
    for (const char *p = model; *p; ) {
        while (*p && !isalnum((unsigned char)*p)) ++p;
        const char *q = p;
        while (*q && isalnum((unsigned char)*q)) ++q;
        const size_t n = (size_t)(q - p);
        if (aim_tok_is(p, n, "RKS") || aim_tok_is(p, n, "UKS") || aim_tok_is(p, n, "ROKS") || aim_tok_is(p, n, "GKS") ||
            aim_tok_is(p, n, "DKS") || aim_tok_is(p, n, "KS") || aim_tok_is(p, n, "DFT")) return 1;
        p = q;
    }
    return 0;
}

/* <AIM Potential Family>, lines "index kind family potential Z charge" (CP2K): a pseudopotential is declared when a
 * family is anything but ALL (all-electron) or GHOST (no charge) */
static int aim_wfx_declares_pseudopotential(const char *buf)
{
    const char *p = aim_find_xml_tag(buf, "<AIM Potential Family>");
    const char *end = p ? strstr(p, "</AIM Potential Family>") : NULL;
    if (!p || !end) return 0;
    while (p < end) {
        const char *le = (const char *)memchr(p, '\n', (size_t)(end - p));
        if (!le) le = end;
        const char *tok[3] = {NULL, NULL, NULL};
        size_t len[3] = {0, 0, 0};
        int k = 0;
        for (const char *q = p; q < le && k < 3; ) {
            while (q < le && isspace((unsigned char)*q)) ++q;
            const char *s = q;
            while (q < le && !isspace((unsigned char)*q)) ++q;
            if (q > s) { tok[k] = s; len[k] = (size_t)(q - s); ++k; }
        }
        if (k == 3 && !aim_tok_is(tok[2], len[2], "ALL") && !aim_tok_is(tok[2], len[2], "GHOST")) return 1;
        p = le < end ? le + 1 : end;
    }
    return 0;
}

/* The pair channel of a state with one electron. Its pair density is zero and the pair energies are exact for a
 * one-electron Hamiltonian with no exchange-correlation functional and an all-electron potential (Hartree-Fock). A
 * declared functional, pseudopotential or ECP (an <EDF> core density, an ECP label), or the host's own statement, makes
 * it unavailable, with the reason named: aim_wfn_pair_density_unavailable, CONVENTIONS 4.2 (B24; a
 * one-electron PBE+GTH H2+ got basin interaction energies and an audit pass, which only --qc-energy contradicted).
 * With more electrons the host's statement marks the pair density unavailable as it always did, and the same
 * declarations only name the reason. */
static void aim_wfx_apply_pair_rule(aim_wfn *wfn, const char *buf)
{
    const int one_electron = fabs(wfn->nelec - 1.0) <= 1e-10;
    const int declared = strstr(buf, "<AIM Pair Density Unavailable>") != NULL;
    if (!one_electron && !(declared && wfn->nelec > 1.0 + 1e-10)) return;
    char xc[128], model[96], label[32], norm[40];
    aim_wfx_tag_text(buf, "<AIM Exchange-Correlation Functional>", xc, sizeof(xc));
    aim_wfx_tag_text(buf, "<Model>", model, sizeof(model));
    aim_wfx_hamiltonian(buf, label, sizeof(label));
    aim_ham_normalize(label, norm, sizeof(norm));
    const char *family = aim_ham_family(norm);
    const char *reason = NULL;
    if ((xc[0] && !aim_xc_is_hartree_fock(xc)) || (!xc[0] && aim_model_is_kohn_sham(model))) {
        reason = "exchange_correlation_functional";
    } else if (wfn->n_edf > 0 || (family && strcmp(family, "ecp") == 0)) {
        reason = "effective_core_potential";
    } else if (aim_wfx_declares_pseudopotential(buf)) {
        reason = "pseudopotential";
    } else if (declared) {
        /* a Molden file names no method: its pair density is unavailable unless the import was told that the state is one
         * Hartree-Fock determinant (aim_molden_options), which leaves the tag out */
        reason = (wfn->import.present && strcmp(wfn->import.source_format, "molden") == 0) ? "molden_no_method_record"
                                                                                           : "declared_by_host";
    }
    if (!reason) return;
    /* a state with quantum species (NEO) is a multicomponent Kohn-Sham state: its energy holds the species' own terms and
     * their correlation with the electrons, which no definition of the electronic functional describes */
    if ((strcmp(reason, "exchange_correlation_functional") == 0 || strcmp(reason, "declared_by_host") == 0) &&
        strstr(buf, "<Non-BO Quantum Species>")) {
        reason = "ks_multicomponent_neo_unsupported";
    }
    if (!one_electron) wfn->no_exchange = 1;
    aim_wfn_mark_pair_unavailable_reason(wfn, reason);
}

/* A Kohn-Sham state that carries a functional definition (CONVENTIONS.md 4.11.14). When aim partitions the definition
 * it replaces the host's statement that the pair density is unavailable with the labelled Kohn-Sham model (the determinant
 * exchange scaled by the exact-exchange coefficient; the semilocal energy density is integrated where basin energies are).
 * When it does not, the pair density stays unavailable with the name of what blocks it. A file with no record keeps the
 * reason of the host's own declaration. A malformed record refuses the file. */
static int32_t aim_wfx_apply_ks_definition(aim_wfn *wfn, const char *buf)
{
    const char *v = NULL, *close = NULL;
    const int found = aim_wfx_unique_block(buf, NULL, "AIM Exchange-Correlation Functional Definition", &v, &close);
    if (found == 0) return AIM_OK;
    if (found < 0) {
        aim_error_detail_set("xc functional definition: the record is given twice or never closed");
        return AIM_ERR_PARSE;
    }
    aim_ks_xc_definition def;
    const int32_t prc = aim_ks_definition_parse(v, close, &def);
    if (prc != AIM_OK) return prc;
    char why[96];
    if (strstr(buf, "<Non-BO Quantum Species>")) {
        aim_wfn_mark_pair_unavailable(wfn);
        (void)snprintf(wfn->pair_unavailable_reason, sizeof(wfn->pair_unavailable_reason), "ks_multicomponent_neo_unsupported");
        return AIM_OK;
    }
    if (aim_ks_definition_support(&def, why, sizeof(why)) != AIM_OK) {
        aim_wfn_mark_pair_unavailable(wfn);
        (void)snprintf(wfn->pair_unavailable_reason, sizeof(wfn->pair_unavailable_reason), "%.47s", why);
        return AIM_OK;
    }
    /* The model is the all-electron nonrelativistic Hamiltonian of the orbitals. A state that the pair rule would refuse for a
     * core potential keeps that reason, and a state that declares another one-electron operator (X2C, DKH, ZORA, a
     * four-component Hamiltonian) solved a problem the model does not describe and could not close against its terms: it is
     * refused by name, not partitioned with an operator the state does not have. */
    {
        char label[32], norm[40], op_reason[96];
        aim_wfx_hamiltonian(buf, label, sizeof(label));
        aim_ham_normalize(label, norm, sizeof(norm));
        const char *family = aim_ham_family(norm);
        const char *refuse = NULL;
        if (wfn->n_edf > 0 || (family && strcmp(family, "ecp") == 0)) refuse = "effective_core_potential";
        else if (aim_wfx_declares_pseudopotential(buf)) refuse = "pseudopotential";
        else if (!aim_hamiltonian_one_electron_evaluated(wfn->hamiltonian, wfn->model, op_reason, sizeof(op_reason)))
            refuse = "ks_one_electron_operator_not_evaluated";
        if (refuse) {
            aim_wfn_mark_pair_unavailable(wfn);
            (void)snprintf(wfn->pair_unavailable_reason, sizeof(wfn->pair_unavailable_reason), "%s", refuse);
            return AIM_OK;
        }
    }
    if (wfn->xc_tier == AIM_XC_EXACT_2RDM && !wfn->pair_unavailable) {
        /* a state cannot be both: the definition would replace an exact pair density */
        aim_wfn_mark_pair_unavailable(wfn);
        (void)snprintf(wfn->pair_unavailable_reason, sizeof(wfn->pair_unavailable_reason), "ks_definition_with_exact_pair_density");
        return AIM_OK;
    }
    /* the file's own energy decides nothing here: the definition describes the state the orbitals give */
    if (aim_wfn_set_ks_definition(wfn, &def) != AIM_OK && !wfn->pair_unavailable) {
        aim_wfn_mark_pair_unavailable_reason(wfn, "ks_determinant_exchange_unavailable");
    }
    return AIM_OK;
}

/* DIRAC can put c in the Hamiltonian header; structured HDF5 exports put it in its own tag. declared_out (nullable)
 * tells whether the text states c at all; when it does not, c is AIM_C_AU. */
static int32_t aim_wfx_c_light_scan(const char *buf, double *c_out, int32_t *declared_out)
{
    if (!buf || !c_out) return AIM_ERR_ARG;
    double c = 0.0;
    const char *h = buf;
    while ((h = aim_find_xml_tag(h, "<Relativistic Hamiltonian>")) != NULL) {
        while (isspace((unsigned char)*h)) ++h;
        if (!*h || *h == '<') return AIM_ERR_PARSE;
        while (*h && !isspace((unsigned char)*h) && *h != '<') ++h;
        while (isspace((unsigned char)*h)) ++h;
        if (*h != '<') {
            double v;
            if (!aim_read_reals(&h, 1, &v) || v <= 0.0 || (c > 0.0 && c != v)) return AIM_ERR_PARSE;
            c = v;
        }
        if (!aim_expect(&h, "</Relativistic Hamiltonian>")) return AIM_ERR_PARSE;
    }
    /* Earlier structured writers emitted the standalone tag twice. */
    const char *p = buf;
    while ((p = aim_find_xml_tag(p, "<Speed of Light au>")) != NULL) {
        double v;
        if (!aim_read_reals(&p, 1, &v) || v <= 0.0 || !aim_expect(&p, "</Speed of Light au>") ||
            (c > 0.0 && c != v)) return AIM_ERR_PARSE;
        c = v;
    }
    if (declared_out) *declared_out = c > 0.0 ? 1 : 0;
    *c_out = c > 0.0 ? c : AIM_C_AU;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_hamiltonian_c_light(const char *buf, double *c_out)
{
    return aim_wfx_c_light_scan(buf, c_out, NULL);
}

double aim_wfn_speed_of_light(const aim_wfn *wfn)
{
    return wfn ? aim_wfn_c_au(wfn) : 0.0;
}

int32_t aim_wfx_speed_of_light(const char *path, int32_t *relativistic_out, int32_t *declared_out, double *c_au_out)
{
    if (!path) return AIM_ERR_ARG;
    size_t len = 0;
    int32_t st = AIM_OK;
    char *buf = aim_wfx_read_entire_file(path, &len, &st);
    if (!buf) return st != AIM_OK ? st : AIM_ERR_IO;
    double c = 0.0;
    int32_t declared = 0;
    int32_t rc = aim_wfx_c_light_scan(buf, &c, &declared);
    if (rc == AIM_OK) {
        if (relativistic_out) *relativistic_out = aim_wfx_is_spinor(buf) ? 1 : 0;
        if (declared_out) *declared_out = declared;
        if (c_au_out) *c_au_out = c;
    }
    free(buf);
    return rc;
}

/* Four-component data, labelled or present. A 4C label without small-component functions still holds the large
 * component only; the older <Relativistic4cSpinorBlocks> family is four-component throughout. */
AIM_INTERNAL int aim_wfx_is_four_component(const char *buf)
{
    char h[32];
    aim_wfx_hamiltonian(buf, h, sizeof(h));
    return aim_wfx_has_small_component(buf) || strstr(buf, "<Relativistic4cSpinorBlocks>") ||
           strncmp(h, "4C", 2) == 0 || strcmp(h, "SF-DYALL") == 0;
}

static int aim_wfx_is_spin_free(const char *buf)
{
    char h[32];
    aim_wfx_hamiltonian(buf, h, sizeof(h));
    return strcmp(h, "LEVY-LEBLOND") == 0 || strcmp(h, "LEVY_LEBLOND") == 0 || strcmp(h, "SF-X2C") == 0;
}

/* <AIM Spin-Free Image>: a two-component file whose host declares that its scalar blocks (primary orbitals, <Extended MO ...>,
 * <State Specific 1-RDMs>, <Active 2-RDMs>) are the exact spin-free image of its spinor state: the real natural orbitals of
 * the charge density with the spin summed. The Hamiltonian is spin free, so the file is partitioned through the scalar
 * route. Two tokens: the density kind of the image and the one-based ordinal of its 1-RDM block. 1 when declared and
 * well formed, 0 when absent, -1 when malformed or declared twice. */
AIM_INTERNAL int aim_wfx_declares_spin_free_image(const char *buf, int32_t *kind_out, int32_t *ordinal_out)
{
    const char open[] = "<AIM Spin-Free Image>", close[] = "</AIM Spin-Free Image>";
    const char *p = strstr(buf, open);
    if (!p) return 0;
    if (strstr(p + sizeof(open) - 1, open)) return -1;
    const char *end = strstr(p, close);
    if (!end) return -1;
    p += sizeof(open) - 1;
    char token[64];
    if (!aim_wfx_4c_read_token(&p, end, token, sizeof(token))) return -1;
    char count[32];
    if (!aim_wfx_4c_read_token(&p, end, count, sizeof(count))) return -1;
    while (p < end && isspace((unsigned char)*p)) ++p;
    char *tail = NULL;
    errno = 0;
    const long ordinal = strtol(count, &tail, 10);
    const int32_t kind = aim_wfx_density_kind_from_token(token);
    if (p != end || !tail || *tail || errno || ordinal < 1 || ordinal > INT32_MAX ||
        !aim_wfx_density_kind_is_state_rdm(kind)) return -1;
    if (kind_out) *kind_out = kind;
    if (ordinal_out) *ordinal_out = (int32_t)ordinal;
    return 1;
}

/* The preference of an ordinary load among the state-specific 1-RDM blocks of a file: the response density first, then
 * the CI expectation value, then a coupled-cluster density. A kind that is none of them has none. */
static int aim_wfx_kind_plain_priority(int32_t kind)
{
    switch (kind) {
    case AIM_WFX_ZVEC_RELAXED: return 3;
    case AIM_WFX_CI_UNRELAXED: return 2;
    case AIM_WFX_CC_LAMBDA_UNRELAXED:
    case AIM_WFX_EOM_CC_UNRELAXED: return 1;
    default: return 0;
    }
}

static int32_t aim_wfx_select_rdm(const char *section, int32_t want_state, int32_t want_kind,
                                    const char **data, int32_t *state, int32_t *kind)
{
    const char section_end[] = "</State Specific 1-RDMs>";
    const char block_open[] = "<RDM Block>";
    const char block_end[] = "</RDM Block>";
    const char *end = strstr(section, section_end);
    if (!end || (want_state && strstr(end + sizeof(section_end) - 1, "<State Specific 1-RDMs>"))) {
        return AIM_ERR_PARSE;
    }

    const char *open = strstr(section, block_open);
    while (open && open < end) {
        const char *header = open + sizeof(block_open) - 1;
        const char *close = strstr(header, block_end);
        const char *next = strstr(header, block_open);
        if (!close || close >= end || (next && next < close)) return AIM_ERR_PARSE;
        while (header < close && isspace((unsigned char)*header)) ++header;
        const char *line = strchr(header, '\n');
        if (!line || line >= close) return AIM_ERR_PARSE;

        char *number_end = NULL;
        errno = 0;
        long ordinal = strtol(header, &number_end, 10);
        if (number_end == header || number_end >= line || !isspace((unsigned char)*number_end) ||
            errno == ERANGE || ordinal < 1 || ordinal > INT32_MAX) return AIM_ERR_PARSE;
        const char *word = number_end;
        while (word < line && isspace((unsigned char)*word)) ++word;
        const char *word_end = word;
        while (word_end < line && !isspace((unsigned char)*word_end)) ++word_end;
        if (word == word_end) return AIM_ERR_PARSE;
        /* Explicit selection requires exactly "<ordinal> <kind>"; a plain load accepts further tokens, such as the
         * dimension, as version 1.10 did. */
        const char *rest = word_end;
        while (rest < line && isspace((unsigned char)*rest)) ++rest;
        if (want_state && rest != line) return AIM_ERR_PARSE;

        size_t len = (size_t)(word_end - word);
        int32_t found_kind = 0;
        if (len < 64u) {
            char token[64];
            memcpy(token, word, len);
            token[len] = '\0';
            found_kind = aim_wfx_density_kind_from_token(token);
            if (!aim_wfx_density_kind_is_state_rdm(found_kind)) found_kind = 0;
        }
        if (want_state && !found_kind) return AIM_ERR_PARSE;

        if (want_state ? ordinal == want_state && found_kind == want_kind
                       : aim_wfx_kind_plain_priority(found_kind) > aim_wfx_kind_plain_priority(*kind)) {
            if (want_state && *data) return AIM_ERR_PARSE;
            *data = line + 1;
            *state = (int32_t)ordinal;
            *kind = found_kind;
        }
        open = next;
    }
    return want_state && !*data ? AIM_ERR_UNSUPPORTED : AIM_OK;
}

/* Provenance of a selected state-specific 1-RDM whose numerical density may now be carried by the primary orbitals.
 * The ordinal names the source WFX block; it does not instruct this document's loader to select that block. */
static int32_t aim_wfx_parse_1rdm_provenance(const char *buf, int *present_out,
                                              int32_t *state_out, int32_t *kind_out)
{
    static const char open_tag[] = "<AIM WFX 1-RDM Provenance>";
    static const char close_tag[] = "</AIM WFX 1-RDM Provenance>";
    const char *body = NULL, *end = NULL;
    int found = aim_wfx_unique_block(buf, NULL, "AIM WFX 1-RDM Provenance", &body, &end);
    if (found < 0) return AIM_ERR_PARSE;
    *present_out = found;
    *state_out = 0;
    *kind_out = AIM_WFX_DEFAULT_ORBITALS;
    const char *document_end = buf + strlen(buf);
    if (!found) {
        if (aim_wfx_find_span(buf, document_end, close_tag)) {
            aim_error_detail_set("<AIM WFX 1-RDM Provenance>: closing tag has no opening tag");
            return AIM_ERR_PARSE;
        }
        return AIM_OK;
    }
    const char *open = body - (sizeof(open_tag) - 1u);
    const char *after_close = end + sizeof(close_tag) - 1u;
    if (aim_wfx_find_span(buf, open, close_tag) ||
        aim_wfx_find_span(after_close, document_end, open_tag) ||
        aim_wfx_find_span(after_close, document_end, close_tag)) {
        aim_error_detail_set("<AIM WFX 1-RDM Provenance>: repeated or unmatched tag");
        return AIM_ERR_PARSE;
    }

    const char *p = body;
    while (p < end && isspace((unsigned char)*p)) ++p;
    uint32_t ordinal = 0u;
    const char *digits = p;
    while (p < end && *p >= '0' && *p <= '9') {
        uint32_t digit = (uint32_t)(*p - '0');
        if (ordinal > ((uint32_t)INT32_MAX - digit) / 10u) {
            aim_error_detail_set("<AIM WFX 1-RDM Provenance>: source ordinal is outside the positive 32-bit range");
            return AIM_ERR_PARSE;
        }
        ordinal = ordinal * 10u + digit;
        ++p;
    }
    if (p == digits || ordinal == 0u || p == end || !isspace((unsigned char)*p)) {
        aim_error_detail_set("<AIM WFX 1-RDM Provenance>: expected a positive source ordinal and density kind");
        return AIM_ERR_PARSE;
    }
    while (p < end && isspace((unsigned char)*p)) ++p;
    const char *kind_begin = p;
    while (p < end && !isspace((unsigned char)*p)) ++p;
    size_t kind_len = (size_t)(p - kind_begin);
    int32_t kind = AIM_WFX_DEFAULT_ORBITALS;
    if (kind_len < 64u) {
        char token[64];
        memcpy(token, kind_begin, kind_len);
        token[kind_len] = '\0';
        kind = aim_wfx_density_kind_from_token(token);
    }
    if (!aim_wfx_density_kind_is_state_rdm(kind)) {
        aim_error_detail_set("<AIM WFX 1-RDM Provenance>: density kind must be CI_UNRELAXED, ZVEC_RELAXED, "
                             "CC_LAMBDA_UNRELAXED or EOM_CC_UNRELAXED");
        return AIM_ERR_PARSE;
    }
    while (p < end && isspace((unsigned char)*p)) ++p;
    if (p != end) {
        aim_error_detail_set("<AIM WFX 1-RDM Provenance>: expected exactly two values with no trailing text");
        return AIM_ERR_PARSE;
    }
    *state_out = (int32_t)ordinal;
    *kind_out = kind;
    return AIM_OK;
}

static int aim_wfx_identity_read_i64(const char *begin, const char *end, const char *tag,
                                     int required, int64_t *value, int *present)
{
    char open[96], close[100];
    int nopen = snprintf(open, sizeof(open), "<%s>", tag);
    int nclose = snprintf(close, sizeof(close), "</%s>", tag);
    if (nopen < 0 || nclose < 0 || (size_t)nopen >= sizeof(open) || (size_t)nclose >= sizeof(close)) return 0;
    const char *p = strstr(begin, open);
    if (!p || p >= end) {
        *present = 0;
        return !required;
    }
    const char *after_open = p + (size_t)nopen;
    const char *q = strstr(after_open, close);
    if (!q || q >= end || (strstr(q + (size_t)nclose, open) && strstr(q + (size_t)nclose, open) < end)) return 0;
    while (after_open < q && isspace((unsigned char)*after_open)) ++after_open;
    errno = 0;
    char *parsed_end = NULL;
    long long parsed = strtoll(after_open, &parsed_end, 10);
    if (parsed_end == after_open || errno == ERANGE || parsed_end > q) return 0;
    while (parsed_end < q && isspace((unsigned char)*parsed_end)) ++parsed_end;
    if (parsed_end != q) return 0;
    *value = (int64_t)parsed;
    *present = 1;
    return 1;
}

static int aim_wfx_identity_read_text(const char *begin, const char *end, const char *tag,
                                      char *value, size_t capacity, int *present)
{
    char open[96], close[100];
    int nopen = snprintf(open, sizeof(open), "<%s>", tag);
    int nclose = snprintf(close, sizeof(close), "</%s>", tag);
    if (nopen < 0 || nclose < 0 || (size_t)nopen >= sizeof(open) || (size_t)nclose >= sizeof(close) || capacity == 0) return 0;
    const char *p = strstr(begin, open);
    if (!p || p >= end) {
        value[0] = '\0';
        *present = 0;
        return 1;
    }
    const char *text = p + (size_t)nopen;
    const char *q = strstr(text, close);
    if (!q || q >= end || (strstr(q + (size_t)nclose, open) && strstr(q + (size_t)nclose, open) < end)) return 0;
    while (text < q && isspace((unsigned char)*text)) ++text;
    while (q > text && isspace((unsigned char)q[-1])) --q;
    size_t used = 0;
    while (text < q) {
        unsigned char ch = (unsigned char)*text++;
        if (ch == '&') {
            static const struct { const char *entity; char ch; } entities[] = {
                {"&amp;", '&'}, {"&lt;", '<'}, {"&gt;", '>'}, {"&quot;", '"'}, {"&apos;", '\''}
            };
            int found = 0;
            for (size_t i = 0; i < sizeof(entities) / sizeof(entities[0]); ++i) {
                size_t n = strlen(entities[i].entity);
                if ((size_t)(q - (text - 1)) >= n && memcmp(text - 1, entities[i].entity, n) == 0) {
                    ch = (unsigned char)entities[i].ch;
                    text = (text - 1) + n;
                    found = 1;
                    break;
                }
            }
            if (!found) return 0;
        } else if (ch == '<' || ch < 0x20U) {
            return 0;
        }
        if (used + 1 >= capacity) return 0;
        value[used++] = (char)ch;
    }
    value[used] = '\0';
    *present = 1;
    return 1;
}

static int aim_wfx_tag_bounds(const char *begin, const char *end, const char *tag, size_t ordinal,
                              const char **value_begin, const char **value_end, const char **after_close)
{
    char open[112], close[116];
    int no = snprintf(open, sizeof(open), "<%s>", tag);
    int nc = snprintf(close, sizeof(close), "</%s>", tag);
    if (no < 0 || nc < 0 || (size_t)no >= sizeof(open) || (size_t)nc >= sizeof(close)) return 0;
    const char *scan = begin;
    for (size_t i = 0u; i <= ordinal; ++i) {
        const char *found = strstr(scan, open);
        if (!found || found >= end) return 0;
        const char *body = found + (size_t)no;
        const char *finish = strstr(body, close);
        if (!finish || finish >= end) return 0;
        const char *nested = strstr(body, open);
        if (nested && nested < finish) return 0;
        if (i == ordinal) {
            if (value_begin) *value_begin = body;
            if (value_end) *value_end = finish;
            if (after_close) *after_close = finish + (size_t)nc;
            return 1;
        }
        scan = finish + (size_t)nc;
    }
    return 0;
}

static size_t aim_wfx_tag_count(const char *begin, const char *end, const char *tag, int *valid)
{
    size_t count = 0u;
    const char *scan = begin;
    const char *value_begin, *value_end, *after;
    *valid = 1;
    while (aim_wfx_tag_bounds(scan, end, tag, 0u, &value_begin, &value_end, &after)) {
        (void)value_begin;
        (void)value_end;
        if (count == SIZE_MAX) { *valid = 0; return 0u; }
        ++count;
        scan = after;
    }
    char open[112];
    int no = snprintf(open, sizeof(open), "<%s>", tag);
    if (no < 0 || (size_t)no >= sizeof(open)) { *valid = 0; return 0u; }
    const char *unclosed = strstr(scan, open);
    if (unclosed && unclosed < end) *valid = 0;
    return count;
}

static int aim_wfx_read_tag_i64(const char *begin, const char *end, const char *tag, size_t ordinal,
                                int64_t *value)
{
    const char *body, *finish, *after;
    if (!aim_wfx_tag_bounds(begin, end, tag, ordinal, &body, &finish, &after)) return 0;
    (void)finish;
    (void)after;
    return aim_wfx_identity_read_i64(body - (strlen(tag) + 2u), after, tag, 1, value, &(int){0});
}

static int aim_wfx_read_tag_u64(const char *begin, const char *end, const char *tag, size_t ordinal,
                                uint64_t *value)
{
    const char *body, *finish, *after;
    if (!aim_wfx_tag_bounds(begin, end, tag, ordinal, &body, &finish, &after)) return 0;
    while (body < finish && isspace((unsigned char)*body)) ++body;
    if (body == finish || *body == '-') return 0;
    errno = 0;
    char *parsed_end = NULL;
    unsigned long long parsed = strtoull(body, &parsed_end, 10);
    if (parsed_end == body || errno == ERANGE || parsed_end > finish) return 0;
    while (parsed_end < finish && isspace((unsigned char)*parsed_end)) ++parsed_end;
    if (parsed_end != finish || (unsigned long long)(uint64_t)parsed != parsed) return 0;
    *value = (uint64_t)parsed;
    return 1;
}

static int aim_wfx_read_tag_double(const char *begin, const char *end, const char *tag, size_t ordinal,
                                   double *value)
{
    const char *body, *finish, *after;
    if (!aim_wfx_tag_bounds(begin, end, tag, ordinal, &body, &finish, &after)) return 0;
    (void)after;
    while (body < finish && isspace((unsigned char)*body)) ++body;
    errno = 0;
    char *parsed_end = NULL;
    double parsed = aim_strtod_fortran(body, &parsed_end);
    if (parsed_end == body || errno == ERANGE || parsed_end > finish || !isfinite(parsed)) return 0;
    while (parsed_end < finish && isspace((unsigned char)*parsed_end)) ++parsed_end;
    if (parsed_end != finish) return 0;
    *value = parsed;
    return 1;
}

static int aim_wfx_read_tag_text(const char *begin, const char *end, const char *tag, size_t ordinal,
                                 char *value, size_t capacity)
{
    const char *body, *finish, *after;
    if (capacity == 0u || !aim_wfx_tag_bounds(begin, end, tag, ordinal, &body, &finish, &after)) return 0;
    (void)finish;
    /* Bound the legacy decoder to this one tag so repeated axis fields remain distinct. */
    const char *open = body - (strlen(tag) + 2u);
    int present = 0;
    if (!aim_wfx_identity_read_text(open, after, tag, value, capacity, &present)) return 0;
    return present;
}

static int aim_wfx_read_tag_reals(const char *begin, const char *end, const char *tag,
                                  size_t count, double *values, int required, int *present)
{
    const char *body, *finish, *after;
    int valid;
    size_t n = aim_wfx_tag_count(begin, end, tag, &valid);
    if (!valid || n > 1u || (required && n != 1u)) return 0;
    *present = n == 1u;
    if (n == 0u) return 1;
    if (!aim_wfx_tag_bounds(begin, end, tag, 0u, &body, &finish, &after)) return 0;
    (void)after;
    const char *cursor = body;
    if (count > 0u && !aim_read_reals(&cursor, count, values)) return 0;
    while (cursor < finish && isspace((unsigned char)*cursor)) ++cursor;
    return cursor == finish;
}

static int aim_wfx_read_tag_u64s(const char *begin, const char *end, const char *tag,
                                 size_t count, uint64_t *values)
{
    const char *body, *finish, *after;
    if (!aim_wfx_tag_bounds(begin, end, tag, 0u, &body, &finish, &after)) return 0;
    (void)after;
    const char *cursor = body;
    for (size_t i = 0u; i < count; ++i) {
        while (cursor < finish && isspace((unsigned char)*cursor)) ++cursor;
        if (cursor == finish || *cursor == '-') return 0;
        errno = 0;
        char *parsed_end = NULL;
        unsigned long long parsed = strtoull(cursor, &parsed_end, 10);
        if (parsed_end == cursor || errno == ERANGE || parsed_end > finish ||
            (unsigned long long)(uint64_t)parsed != parsed) return 0;
        values[i] = (uint64_t)parsed;
        cursor = parsed_end;
    }
    while (cursor < finish && isspace((unsigned char)*cursor)) ++cursor;
    return cursor == finish;
}

static int aim_wfx_single_i64(const char *begin, const char *end, const char *tag, int required,
                              int64_t *value, int *present)
{
    int valid;
    size_t count = aim_wfx_tag_count(begin, end, tag, &valid);
    if (!valid || count > 1u || (required && count != 1u)) return 0;
    *present = count == 1u;
    return !*present || aim_wfx_read_tag_i64(begin, end, tag, 0u, value);
}

static int aim_wfx_single_u64(const char *begin, const char *end, const char *tag, int required,
                              uint64_t *value, int *present)
{
    int valid;
    size_t count = aim_wfx_tag_count(begin, end, tag, &valid);
    if (!valid || count > 1u || (required && count != 1u)) return 0;
    *present = count == 1u;
    return !*present || aim_wfx_read_tag_u64(begin, end, tag, 0u, value);
}

static int aim_wfx_single_double(const char *begin, const char *end, const char *tag, int required,
                                 double *value, int *present)
{
    int valid;
    size_t count = aim_wfx_tag_count(begin, end, tag, &valid);
    if (!valid || count > 1u || (required && count != 1u)) return 0;
    *present = count == 1u;
    return !*present || aim_wfx_read_tag_double(begin, end, tag, 0u, value);
}

static int aim_wfx_single_text(const char *begin, const char *end, const char *tag, int required,
                               char *value, size_t capacity, int *present)
{
    int valid;
    size_t count = aim_wfx_tag_count(begin, end, tag, &valid);
    if (!valid || count > 1u || (required && count != 1u)) return 0;
    *present = count == 1u;
    if (!*present) {
        if (capacity) value[0] = '\0';
        return 1;
    }
    return aim_wfx_read_tag_text(begin, end, tag, 0u, value, capacity);
}

static int aim_wfx_single_bool(const char *begin, const char *end, const char *tag, int required,
                               int32_t *value, int *present)
{
    int64_t integer = 0;
    if (!aim_wfx_single_i64(begin, end, tag, required, &integer, present) ||
        (*present && integer != 0 && integer != 1)) return 0;
    *value = *present ? (int32_t)integer : 0;
    return 1;
}

static int aim_wfx_section(const char *buf, const char *section_name,
                           const char **body_out, const char **end_out)
{
    char open[112], close[116];
    int no = snprintf(open, sizeof(open), "<%s>", section_name);
    int nc = snprintf(close, sizeof(close), "</%s>", section_name);
    if (no < 0 || nc < 0 || (size_t)no >= sizeof(open) || (size_t)nc >= sizeof(close)) return -1;
    const char *open_at = strstr(buf, open);
    if (!open_at) return 0;
    const char *body = open_at + (size_t)no;
    const char *end = strstr(body, close);
    if (!end || strstr(end + (size_t)nc, open)) return -1;
    *body_out = body;
    *end_out = end;
    return 1;
}

static size_t aim_wfx_block_count(const char *begin, const char *end,
                                 const char *block_name, int *valid)
{
    char open[112], close[116];
    int no = snprintf(open, sizeof(open), "<%s>", block_name);
    int nc = snprintf(close, sizeof(close), "</%s>", block_name);
    if (no < 0 || nc < 0 || (size_t)no >= sizeof(open) || (size_t)nc >= sizeof(close)) {
        *valid = 0;
        return 0u;
    }
    size_t count = 0u;
    const char *scan = begin;
    *valid = 1;
    while (1) {
        const char *open_at = strstr(scan, open);
        if (!open_at || open_at >= end) break;
        const char *body = open_at + (size_t)no;
        const char *close_at = strstr(body, close);
        if (!close_at || close_at >= end || (strstr(body, open) && strstr(body, open) < close_at)) {
            *valid = 0;
            return 0u;
        }
        if (count == SIZE_MAX) { *valid = 0; return 0u; }
        ++count;
        scan = close_at + (size_t)nc;
    }
    return count;
}

static int32_t aim_wfx_parse_state_records(const char *body, const char *end, aim_rdm_archive *archive)
{
    int valid;
    size_t count = aim_wfx_block_count(body, end, "AIM State Identity Record", &valid);
    if (!valid) return AIM_ERR_PARSE;
    char record_open[] = "<AIM State Identity Record>";
    char record_close[] = "</AIM State Identity Record>";
    const char *scan = body;
    for (size_t i = 0u; i < count; ++i) {
        const char *open = strstr(scan, record_open);
        if (!open || open >= end) return AIM_ERR_PARSE;
        const char *begin = open + sizeof(record_open) - 1u;
        const char *close = strstr(begin, record_close);
        if (!close || close >= end) return AIM_ERR_PARSE;
        aim_rdm_state state;
        memset(&state, 0, sizeof(state));
        state.native_root = -1;
        state.root_index_base = 0;
        state.ensemble_id = -1;
        int present = 0, root_present = 0, root_base_present = 0;
        int64_t signed_value = 0;
        char producer[1024], method[1024], symmetry[1024], spin_sector[1024];
        char label[1024], ensemble_label[1024], data_status[1024];
        if (!aim_wfx_single_i64(begin, close, "AIM State ID", 1, &state.state_id, &present) ||
            !present || state.state_id < 0 ||
            !aim_wfx_single_bool(begin, close, "AIM State Solved", 1, &state.solved, &present) || !present ||
            !aim_wfx_single_bool(begin, close, "AIM State Converged", 1, &state.converged, &present) || !present ||
            !aim_wfx_single_bool(begin, close, "AIM State Selected", 1, &state.selected, &present) || !present ||
            !aim_wfx_single_bool(begin, close, "AIM Has Native Root", 1, &state.has_native_root, &present) || !present ||
            !aim_wfx_single_i64(begin, close, "AIM Native Root", state.has_native_root,
                                &state.native_root, &root_present) ||
            (state.has_native_root && !root_present) || (!state.has_native_root && root_present) ||
            !aim_wfx_single_i64(begin, close, "AIM Native Root Index Base", state.has_native_root,
                                &signed_value, &root_base_present) ||
            (state.has_native_root && !root_base_present) || (!state.has_native_root && root_base_present) ||
            (state.has_native_root && signed_value != 0 && signed_value != 1)) return AIM_ERR_PARSE;
        if (state.has_native_root) {
            state.root_index_base = (int32_t)signed_value;
            if (!aim_wfx_single_bool(begin, close, "AIM Native Root Resolved", 1,
                                     &state.root_resolved, &present) || !present) return AIM_ERR_PARSE;
        } else {
            if (!aim_wfx_single_bool(begin, close, "AIM Native Root Resolved", 0,
                                     &state.root_resolved, &present) || (present && state.root_resolved))
                return AIM_ERR_PARSE;
        }
        if (!aim_wfx_single_bool(begin, close, "AIM Has State Multiplicity", 1,
                                 &state.has_multiplicity, &present) || !present ||
            !aim_wfx_single_i64(begin, close, "AIM State Multiplicity", state.has_multiplicity,
                                &signed_value, &present) || (state.has_multiplicity && !present) ||
            (!state.has_multiplicity && present) ||
            (state.has_multiplicity && (signed_value < 1 || signed_value > INT32_MAX))) return AIM_ERR_PARSE;
        if (state.has_multiplicity) state.multiplicity = (int32_t)signed_value;
        if (!aim_wfx_single_bool(begin, close, "AIM Has State Spin Projection", 1,
                                 &state.has_spin_projection, &present) || !present ||
            !aim_wfx_single_double(begin, close, "AIM State Spin Projection", state.has_spin_projection,
                                   &state.spin_projection, &present) || (state.has_spin_projection && !present) ||
            (!state.has_spin_projection && present))
            return AIM_ERR_PARSE;
        if (!aim_wfx_single_bool(begin, close, "AIM Has State Energy", 1,
                                 &state.has_energy, &present) || !present ||
            !aim_wfx_single_double(begin, close, "AIM State Energy Hartree", state.has_energy,
                                   &state.energy, &present) || (state.has_energy && !present) ||
            (!state.has_energy && present)) return AIM_ERR_PARSE;
        if (!aim_wfx_single_bool(begin, close, "AIM Has Ensemble ID", 1,
                                 &state.has_ensemble_id, &present) || !present ||
            !aim_wfx_single_i64(begin, close, "AIM Ensemble ID", state.has_ensemble_id,
                                &state.ensemble_id, &present) || (state.has_ensemble_id && !present) ||
            (!state.has_ensemble_id && present) ||
            (state.has_ensemble_id && state.ensemble_id < 0)) return AIM_ERR_PARSE;
        if (!aim_wfx_single_bool(begin, close, "AIM Has Ensemble Member", 1,
                                 &state.has_ensemble_member, &present) || !present ||
            !aim_wfx_single_bool(begin, close, "AIM Ensemble Member", state.has_ensemble_member,
                                 &state.ensemble_member, &present) || (state.has_ensemble_member && !present) ||
            (!state.has_ensemble_member && present)) return AIM_ERR_PARSE;
        if (!aim_wfx_single_bool(begin, close, "AIM Has Ensemble Weight", 1,
                                 &state.has_ensemble_weight, &present) || !present ||
            !aim_wfx_single_double(begin, close, "AIM Ensemble Weight", state.has_ensemble_weight,
                                   &state.ensemble_weight, &present) || (state.has_ensemble_weight && !present) ||
            (!state.has_ensemble_weight && present))
            return AIM_ERR_PARSE;
        if (!aim_wfx_single_text(begin, close, "AIM Producer", 0, producer, sizeof(producer), &present)) return AIM_ERR_PARSE;
        state.producer = present ? producer : NULL;
        if (!aim_wfx_single_text(begin, close, "AIM Method", 0, method, sizeof(method), &present)) return AIM_ERR_PARSE;
        state.method = present ? method : NULL;
        if (!aim_wfx_single_text(begin, close, "AIM State Symmetry", 0, symmetry, sizeof(symmetry), &present)) return AIM_ERR_PARSE;
        state.symmetry = present ? symmetry : NULL;
        if (!aim_wfx_single_text(begin, close, "AIM State Spin Sector", 0, spin_sector, sizeof(spin_sector), &present)) return AIM_ERR_PARSE;
        state.spin_sector = present ? spin_sector : NULL;
        if (!aim_wfx_single_text(begin, close, "AIM State Label", 0, label, sizeof(label), &present)) return AIM_ERR_PARSE;
        state.label = present ? label : NULL;
        if (!aim_wfx_single_text(begin, close, "AIM Ensemble Label", 0, ensemble_label, sizeof(ensemble_label), &present)) return AIM_ERR_PARSE;
        state.ensemble_label = present ? ensemble_label : NULL;
        if (!aim_wfx_single_text(begin, close, "AIM State Data Status", 0, data_status, sizeof(data_status), &present)) return AIM_ERR_PARSE;
        state.data_status = present ? data_status : NULL;
        /* Native-root resolution records the source ordinal and its index base. A solver can resolve that identity
         * without assigning a spatial irrep; symmetry remains optional metadata and is required separately by the
         * native-root selector API when that selection mode is used. */
        int32_t status = aim_rdm_archive_add_state(archive, &state);
        if (status != AIM_OK) return status == AIM_ERR_NOMEM ? status : AIM_ERR_PARSE;
        scan = close + sizeof(record_close) - 1u;
    }
    return count == 0u ? AIM_ERR_PARSE : AIM_OK;
}

static int32_t aim_wfx_parse_basis_roots(const char *buf, aim_rdm_archive *archive)
{
    const char *body, *end;
    int section = aim_wfx_section(buf, "AIM RDM Basis Maps", &body, &end);
    if (section <= 0) return section == 0 && !strstr(buf, "<AIM RDM Basis Root>") ? AIM_OK : AIM_ERR_PARSE;
    int valid;
    size_t count = aim_wfx_block_count(body, end, "AIM RDM Basis Root", &valid);
    int all_valid = 1;
    size_t all_count = aim_wfx_block_count(buf, buf + strlen(buf), "AIM RDM Basis Root", &all_valid);
    if (!valid || !all_valid || all_count != count) return AIM_ERR_PARSE;
    const char *scan = body;
    for (size_t i = 0u; i < count; ++i) {
        const char *open = strstr(scan, "<AIM RDM Basis Root>");
        if (!open || open >= end) return AIM_ERR_PARSE;
        const char *begin = open + sizeof("<AIM RDM Basis Root>") - 1u;
        const char *close = strstr(begin, "</AIM RDM Basis Root>");
        if (!close || close >= end) return AIM_ERR_PARSE;
        char basis_id[1024];
        uint64_t n_functions = 0u;
        int present = 0;
        if (!aim_wfx_single_text(begin, close, "AIM RDM Basis ID", 1, basis_id, sizeof(basis_id), &present) ||
            !present || !aim_wfx_single_u64(begin, close, "AIM RDM Basis Function Count", 1,
                                            &n_functions, &present) || !present) return AIM_ERR_PARSE;
        aim_rdm_basis_root root = {basis_id, n_functions};
        int32_t status = aim_rdm_archive_add_basis_root(archive, &root);
        if (status != AIM_OK) return status == AIM_ERR_NOMEM ? status : AIM_ERR_PARSE;
        scan = close + sizeof("</AIM RDM Basis Root>") - 1u;
    }
    return AIM_OK;
}

static int32_t aim_wfx_parse_basis_maps(const char *buf, aim_rdm_archive *archive)
{
    const char *body, *end;
    int section = aim_wfx_section(buf, "AIM RDM Basis Maps", &body, &end);
    if (section <= 0) return section == 0 && !strstr(buf, "<AIM RDM Basis Map>") ? AIM_OK : AIM_ERR_PARSE;
    int valid;
    size_t count = aim_wfx_block_count(body, end, "AIM RDM Basis Map", &valid);
    int all_valid = 1;
    size_t all_count = aim_wfx_block_count(buf, buf + strlen(buf), "AIM RDM Basis Map", &all_valid);
    if (!valid || !all_valid || all_count != count) return AIM_ERR_PARSE;
    const char *scan = body;
    for (size_t item = 0u; item < count; ++item) {
        const char *open = strstr(scan, "<AIM RDM Basis Map>");
        if (!open || open >= end) return AIM_ERR_PARSE;
        const char *begin = open + sizeof("<AIM RDM Basis Map>") - 1u;
        const char *close = strstr(begin, "</AIM RDM Basis Map>");
        if (!close || close >= end) return AIM_ERR_PARSE;
        aim_rdm_basis_map map;
        memset(&map, 0, sizeof(map));
        char basis_id[1024], parent_id[1024];
        uint64_t n_parent = 0u, n_child = 0u;
        int present = 0;
        int64_t state_id = -2;
        if (!aim_wfx_single_text(begin, close, "AIM RDM Basis ID", 1, basis_id, sizeof(basis_id), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Parent Basis ID", 1, parent_id, sizeof(parent_id), &present) || !present ||
            !aim_wfx_single_i64(begin, close, "AIM State ID", 1, &state_id, &present) || !present || state_id < -1 ||
            !aim_wfx_single_u64(begin, close, "AIM RDM Parent Function Count", 1, &n_parent, &present) || !present ||
            !aim_wfx_single_u64(begin, close, "AIM RDM Function Count", 1, &n_child, &present) || !present ||
            n_parent == 0u || n_child == 0u || n_parent > (uint64_t)SIZE_MAX || n_child > (uint64_t)SIZE_MAX ||
            n_parent > (uint64_t)(SIZE_MAX / (size_t)n_child)) return AIM_ERR_PARSE;
        size_t n_values = (size_t)n_parent * (size_t)n_child;
        if (n_values > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
        /* A value takes two bytes of text at least, so the block cannot hold more than half its length in values; counts
         * beyond that are refused before a buffer is sized from them, as the extents of a tensor block are (and the
         * active-to-parent map, with one entry per function, is bounded by the same). */
        if (n_values > (size_t)(close - begin) / 2u) {
            aim_error_detail_set("AIM RDM Basis Map counts exceed the values the block can hold");
            return AIM_ERR_RANGE;
        }
        double *real_values = (double *)malloc(n_values * sizeof(double));
        double *imag_values = NULL;
        uint64_t *active_map = NULL;
        int real_present = 0, imag_present = 0;
        int valid_real = real_values && aim_wfx_read_tag_reals(begin, close, "AIM RDM Coefficients Real",
                                                               n_values, real_values, 1, &real_present);
        if (!valid_real) {
            int result = real_values ? AIM_ERR_PARSE : AIM_ERR_NOMEM;
            free(real_values);
            return result;
        }
        int valid_count = 1;
        size_t imag_count = aim_wfx_tag_count(begin, close, "AIM RDM Coefficients Imag", &valid_count);
        if (!valid_count || imag_count > 1u) { free(real_values); return AIM_ERR_PARSE; }
        if (imag_count) {
            imag_values = (double *)malloc(n_values * sizeof(double));
            if (!imag_values) { free(real_values); return AIM_ERR_NOMEM; }
            if (!aim_wfx_read_tag_reals(begin, close, "AIM RDM Coefficients Imag", n_values, imag_values, 1, &imag_present)) {
                free(real_values); free(imag_values); return AIM_ERR_PARSE;
            }
        }
        size_t active_count = aim_wfx_tag_count(begin, close, "AIM Active-to-Parent Map", &valid_count);
        if (!valid_count || active_count > 1u) { free(real_values); free(imag_values); return AIM_ERR_PARSE; }
        if (active_count) {
            if (n_child > (uint64_t)(SIZE_MAX / sizeof(uint64_t))) {
                free(real_values); free(imag_values); return AIM_ERR_RANGE;
            }
            active_map = (uint64_t *)malloc((size_t)n_child * sizeof(uint64_t));
            int map_ok = active_map && aim_wfx_read_tag_u64s(begin, close, "AIM Active-to-Parent Map",
                                                              (size_t)n_child, active_map);
            if (!map_ok) {
                int result = active_map ? AIM_ERR_PARSE : AIM_ERR_NOMEM;
                free(real_values); free(imag_values); free(active_map);
                return result;
            }
        }
        map.basis_id = basis_id;
        map.parent_basis_id = parent_id;
        map.state_id = state_id;
        map.n_parent_functions = n_parent;
        map.n_functions = n_child;
        map.coefficients_real = real_values;
        map.coefficients_imag = imag_values;
        map.active_to_parent = active_map;
        int32_t status = aim_rdm_archive_add_basis_map(archive, &map);
        free(real_values); free(imag_values); free(active_map);
        if (status != AIM_OK) return status == AIM_ERR_NOMEM ? status : AIM_ERR_PARSE;
        scan = close + sizeof("</AIM RDM Basis Map>") - 1u;
    }
    return AIM_OK;
}

static int32_t aim_wfx_parse_rdm_tensor_blocks(const char *buf, aim_rdm_archive *archive)
{
    const char *body, *end;
    int section = aim_wfx_section(buf, "AIM RDM Tensor Blocks", &body, &end);
    if (section <= 0) return section == 0 && !strstr(buf, "<AIM RDM Tensor Block>") ? AIM_OK : AIM_ERR_PARSE;
    int valid;
    size_t count = aim_wfx_block_count(body, end, "AIM RDM Tensor Block", &valid);
    int all_valid = 1;
    size_t all_count = aim_wfx_block_count(buf, buf + strlen(buf), "AIM RDM Tensor Block", &all_valid);
    if (!valid || !all_valid || all_count != count) return AIM_ERR_PARSE;
    const char *scan = body;
    for (size_t item = 0u; item < count; ++item) {
        const char *open = strstr(scan, "<AIM RDM Tensor Block>");
        if (!open || open >= end) return AIM_ERR_PARSE;
        const char *begin = open + sizeof("<AIM RDM Tensor Block>") - 1u;
        const char *close = strstr(begin, "</AIM RDM Tensor Block>");
        if (!close || close >= end) return AIM_ERR_PARSE;
        aim_rdm_record record;
        memset(&record, 0, sizeof(record));
        int present = 0, has_trace_tag = 0, has_expected_tag = 0, imaginary_present = 0;
        int32_t trace_verified = 0;
        uint64_t rank = 0u;
        char density_kind[AIM_WFX_RDM_TEXT_CAP], normalization[AIM_WFX_RDM_TEXT_CAP];
        char basis_scope[AIM_WFX_RDM_TEXT_CAP], representation[AIM_WFX_RDM_TEXT_CAP];
        char index_convention[AIM_WFX_RDM_TEXT_CAP], source_convention[AIM_WFX_RDM_TEXT_CAP];
        char metric_convention[AIM_WFX_RDM_TEXT_CAP], label[AIM_WFX_RDM_TEXT_CAP];
        int present_source_convention = 0, present_label = 0;
        if (!aim_wfx_single_i64(begin, close, "AIM RDM Record ID", 1, &record.record_id, &present) ||
            !present || record.record_id < 0 ||
            !aim_wfx_single_i64(begin, close, "AIM Bra State ID", 1, &record.bra_state_id, &present) ||
            !present || record.bra_state_id < 0 ||
            !aim_wfx_single_i64(begin, close, "AIM Ket State ID", 1, &record.ket_state_id, &present) ||
            !present || record.ket_state_id < 0 ||
            !aim_wfx_single_u64(begin, close, "AIM RDM Rank", 1, &rank, &present) || !present ||
            rank > (uint64_t)(SIZE_MAX / 2u) ||
            !aim_wfx_single_text(begin, close, "AIM RDM Density Kind", 1, density_kind,
                                 sizeof(density_kind), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Normalization", 1, normalization,
                                 sizeof(normalization), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Basis Scope", 1, basis_scope,
                                 sizeof(basis_scope), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Representation", 1, representation,
                                 sizeof(representation), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Index Convention", 1, index_convention,
                                 sizeof(index_convention), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Source Index Convention", 0, source_convention,
                                 sizeof(source_convention), &present_source_convention) ||
            !aim_wfx_single_text(begin, close, "AIM RDM Metric Convention", 1, metric_convention,
                                 sizeof(metric_convention), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Label", 0, label, sizeof(label), &present_label))
            return AIM_ERR_PARSE;

        size_t n_axes = (size_t)rank * 2u;
        int tag_valid = 1;
        size_t n_species = aim_wfx_tag_count(begin, close, "AIM RDM Species Axis", &tag_valid);
        size_t n_basis = aim_wfx_tag_count(begin, close, "AIM RDM Basis Axis", &tag_valid);
        size_t n_spin = aim_wfx_tag_count(begin, close, "AIM RDM Spin Component Axis", &tag_valid);
        size_t n_dimensions = aim_wfx_tag_count(begin, close, "AIM RDM Axis Dimension", &tag_valid);
        if (!tag_valid || n_species != n_axes || n_basis != n_axes || n_dimensions != n_axes ||
            (n_spin != 0u && n_spin != n_axes)) return AIM_ERR_PARSE;
        record.rank = rank;
        record.n_axes = n_axes;
        if (n_axes > 0u) {
            if (n_axes > SIZE_MAX / sizeof(const char *) || n_axes > SIZE_MAX / sizeof(uint64_t) ||
                n_axes > SIZE_MAX / AIM_WFX_RDM_TEXT_CAP) return AIM_ERR_RANGE;
            const char **species = (const char **)calloc(n_axes, sizeof(*species));
            const char **basis = (const char **)calloc(n_axes, sizeof(*basis));
            const char **spin = (const char **)calloc(n_axes, sizeof(*spin));
            char *species_text = (char *)calloc(n_axes, AIM_WFX_RDM_TEXT_CAP);
            char *basis_text = (char *)calloc(n_axes, AIM_WFX_RDM_TEXT_CAP);
            char *spin_text = n_spin ? (char *)calloc(n_axes, AIM_WFX_RDM_TEXT_CAP) : NULL;
            uint64_t *dimensions = (uint64_t *)calloc(n_axes, sizeof(*dimensions));
            if (!species || !basis || !spin || !species_text || !basis_text || (n_spin && !spin_text) || !dimensions) {
                free((void *)species); free((void *)basis); free((void *)spin);
                free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_NOMEM;
            }
            int axes_ok = 1;
            for (size_t axis = 0u; axis < n_axes && axes_ok; ++axis) {
                char *sp = species_text + axis * AIM_WFX_RDM_TEXT_CAP;
                char *ba = basis_text + axis * AIM_WFX_RDM_TEXT_CAP;
                char *sc = n_spin ? spin_text + axis * AIM_WFX_RDM_TEXT_CAP : NULL;
                axes_ok = aim_wfx_read_tag_text(begin, close, "AIM RDM Species Axis", axis, sp, AIM_WFX_RDM_TEXT_CAP) &&
                          aim_wfx_read_tag_text(begin, close, "AIM RDM Basis Axis", axis, ba, AIM_WFX_RDM_TEXT_CAP) &&
                          aim_wfx_read_tag_u64(begin, close, "AIM RDM Axis Dimension", axis, &dimensions[axis]) &&
                          sp[0] != '\0' && ba[0] != '\0';
                species[axis] = sp;
                basis[axis] = ba;
                if (axes_ok && n_spin) {
                    axes_ok = aim_wfx_read_tag_text(begin, close, "AIM RDM Spin Component Axis", axis,
                                                    sc, AIM_WFX_RDM_TEXT_CAP);
                    spin[axis] = sc[0] ? sc : NULL;
                }
            }
            if (!axes_ok) {
                free((void *)species); free((void *)basis); free((void *)spin);
                free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_PARSE;
            }
            record.species_by_axis = species;
            record.basis_by_axis = basis;
            record.spin_component_by_axis = spin;
            record.dimensions = dimensions;
            /* Strings stay allocated until after add_record performs its deep copy. A value takes two bytes of text at
             * least (a digit and a separator), so the block cannot hold more values than half its length: an extent
             * beyond that is refused before anything is sized from it. A few lines that declare 2^31 values must not
             * make the loader ask for 16 GiB. The same status as for extents that cannot be represented at all. */
            const size_t max_values = (size_t)(close - begin) / 2u;
            size_t value_count = 1u;
            for (size_t axis = 0u; axis < n_axes; ++axis) {
                if (dimensions[axis] == 0u || dimensions[axis] > (uint64_t)max_values ||
                    value_count > max_values / (size_t)dimensions[axis]) {
                    if (dimensions[axis] == 0u)
                        aim_error_detail_set("AIM RDM Axis Dimension is 0: an extent of a tensor is 1 or more");
                    else
                        aim_error_detail_set("AIM RDM Axis Dimension exceeds the values the tensor block can hold");
                    free((void *)species); free((void *)basis); free((void *)spin);
                    free(species_text); free(basis_text); free(spin_text); free(dimensions);
                    return AIM_ERR_RANGE;
                }
                value_count *= (size_t)dimensions[axis];
            }
            if (value_count > SIZE_MAX / sizeof(double)) {
                free((void *)species); free((void *)basis); free((void *)spin);
                free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_RANGE;
            }
            double *real_values = (double *)malloc(value_count * sizeof(double));
            double *imag_values = NULL;
            if (!real_values) {
                free((void *)species); free((void *)basis); free((void *)spin);
                free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_NOMEM;
            }
            if (!aim_wfx_read_tag_reals(begin, close, "AIM RDM Real Values", value_count,
                                        real_values, 1, &present)) {
                free(real_values); free((void *)species); free((void *)basis); free((void *)spin);
                free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_PARSE;
            }
            int imag_valid = 1;
            size_t n_imag_tags = aim_wfx_tag_count(begin, close, "AIM RDM Imag Values", &imag_valid);
            if (!imag_valid || n_imag_tags > 1u) {
                free(real_values); free((void *)species); free((void *)basis); free((void *)spin);
                free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_PARSE;
            }
            if (n_imag_tags) {
                imag_values = (double *)malloc(value_count * sizeof(double));
                if (!imag_values || !aim_wfx_read_tag_reals(begin, close, "AIM RDM Imag Values", value_count,
                                                             imag_values, 1, &imaginary_present)) {
                    free(real_values); free(imag_values); free((void *)species); free((void *)basis); free((void *)spin);
                    free(species_text); free(basis_text); free(spin_text); free(dimensions);
                    return imag_values ? AIM_ERR_PARSE : AIM_ERR_NOMEM;
                }
            }
            record.value_count = value_count;
            record.real_values = real_values;
            record.imag_values = imag_values;

            int source_tag_valid = 1;
            size_t n_perm = aim_wfx_tag_count(begin, close, "AIM RDM Source Axis Permutation", &source_tag_valid);
            int source_present = present_source_convention;
            if (!source_tag_valid || (source_present && n_perm != 1u) || (!source_present && n_perm != 0u)) {
                free(real_values); free(imag_values); free((void *)species); free((void *)basis); free((void *)spin);
                free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_PARSE;
            }
            uint64_t *permutation = NULL;
            if (source_present) {
                permutation = (uint64_t *)malloc(n_axes * sizeof(uint64_t));
                if (!permutation || !aim_wfx_read_tag_u64s(begin, close, "AIM RDM Source Axis Permutation",
                                                            n_axes, permutation)) {
                    free(permutation); free(real_values); free(imag_values); free((void *)species); free((void *)basis);
                    free((void *)spin); free(species_text); free(basis_text); free(spin_text); free(dimensions);
                    return permutation ? AIM_ERR_PARSE : AIM_ERR_NOMEM;
                }
            }
            record.source_index_convention = source_present ? source_convention : NULL;
            record.source_axis_permutation = permutation;
            record.density_kind = density_kind;
            record.normalization = normalization;
            record.basis_scope = basis_scope;
            record.representation = representation;
            record.index_convention = index_convention;
            record.metric_convention = metric_convention;
            record.label = present_label ? label : NULL;
            if (!aim_wfx_single_bool(begin, close, "AIM RDM Has Trace", 1, &record.has_trace, &present) || !present ||
                !aim_wfx_single_bool(begin, close, "AIM RDM Has Expected Trace", 1,
                                     &record.has_expected_trace, &present) || !present ||
                !aim_wfx_single_bool(begin, close, "AIM RDM Trace Verified", 1, &trace_verified, &present) || !present ||
                !aim_wfx_single_double(begin, close, "AIM RDM Trace Tolerance", 1,
                                       &record.trace_tolerance, &present) || !present) {
                free(permutation); free(real_values); free(imag_values); free((void *)species); free((void *)basis);
                free((void *)spin); free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_PARSE;
            }
            record.trace_verified = trace_verified;
            int trace_valid = 1, expected_valid = 1;
            size_t trace_tags = aim_wfx_tag_count(begin, close, "AIM RDM Trace", &trace_valid);
            size_t expected_tags = aim_wfx_tag_count(begin, close, "AIM RDM Expected Trace", &expected_valid);
            double trace[2] = {0.0, 0.0}, expected[2] = {0.0, 0.0};
            int trace_present = 0, expected_present = 0;
            int trace_ok = trace_valid && trace_tags <= 1u &&
                aim_wfx_read_tag_reals(begin, close, "AIM RDM Trace", 2u, trace,
                                       record.has_trace, &trace_present);
            int expected_ok = expected_valid && expected_tags <= 1u &&
                aim_wfx_read_tag_reals(begin, close, "AIM RDM Expected Trace", 2u, expected,
                                       record.has_expected_trace, &expected_present);
            if (!trace_ok || !expected_ok || trace_present != record.has_trace ||
                expected_present != record.has_expected_trace) {
                free(permutation); free(real_values); free(imag_values); free((void *)species); free((void *)basis);
                free((void *)spin); free(species_text); free(basis_text); free(spin_text); free(dimensions);
                return AIM_ERR_PARSE;
            }
            record.trace_real = trace[0]; record.trace_imag = trace[1];
            record.expected_trace_real = expected[0]; record.expected_trace_imag = expected[1];
            record.has_trace = record.has_trace ? 1 : 0;
            record.has_expected_trace = record.has_expected_trace ? 1 : 0;
            record.trace_verified = record.trace_verified ? 1 : 0;
            int32_t status = aim_rdm_archive_add_record(archive, &record);
            free(permutation); free(real_values); free(imag_values); free((void *)species); free((void *)basis);
            free((void *)spin); free(species_text); free(basis_text); free(spin_text); free(dimensions);
            if (status != AIM_OK) return status == AIM_ERR_NOMEM ? status : AIM_ERR_PARSE;
        } else {
            /* Rank-zero records have a one-element payload and no axis metadata. */
            size_t value_count = 1u;
            double value = 0.0, imag = 0.0;
            int axis_tags_valid = 1, permutation_valid = 1;
            size_t n_axis_species = aim_wfx_tag_count(begin, close, "AIM RDM Species Axis", &axis_tags_valid);
            size_t n_axis_basis = aim_wfx_tag_count(begin, close, "AIM RDM Basis Axis", &axis_tags_valid);
            size_t n_axis_spin = aim_wfx_tag_count(begin, close, "AIM RDM Spin Component Axis", &axis_tags_valid);
            size_t n_axis_dimension = aim_wfx_tag_count(begin, close, "AIM RDM Axis Dimension", &axis_tags_valid);
            size_t n_axis_permutation = aim_wfx_tag_count(begin, close, "AIM RDM Source Axis Permutation", &permutation_valid);
            if (!axis_tags_valid || !permutation_valid || n_axis_species || n_axis_basis || n_axis_spin ||
                n_axis_dimension || n_axis_permutation) return AIM_ERR_PARSE;
            if (!aim_wfx_read_tag_reals(begin, close, "AIM RDM Real Values", 1u, &value, 1, &present))
                return AIM_ERR_PARSE;
            int imag_valid = 1;
            size_t n_imag = aim_wfx_tag_count(begin, close, "AIM RDM Imag Values", &imag_valid);
            if (!imag_valid || n_imag > 1u ||
                (n_imag && !aim_wfx_read_tag_reals(begin, close, "AIM RDM Imag Values", 1u, &imag, 1, &imaginary_present)))
                return AIM_ERR_PARSE;
            record.rank = 0u;
            record.n_axes = 0u;
            record.value_count = value_count;
            record.real_values = &value;
            record.imag_values = n_imag ? &imag : NULL;
            record.density_kind = density_kind;
            record.normalization = normalization;
            record.basis_scope = basis_scope;
            record.representation = representation;
            record.index_convention = index_convention;
            record.source_index_convention = present_source_convention ? source_convention : NULL;
            record.metric_convention = metric_convention;
            record.label = present_label ? label : NULL;
            if (!aim_wfx_single_bool(begin, close, "AIM RDM Has Trace", 1, &record.has_trace, &present) || !present ||
                !aim_wfx_single_bool(begin, close, "AIM RDM Has Expected Trace", 1,
                                     &record.has_expected_trace, &present) || !present ||
                !aim_wfx_single_bool(begin, close, "AIM RDM Trace Verified", 1, &trace_verified, &present) || !present ||
                !aim_wfx_single_double(begin, close, "AIM RDM Trace Tolerance", 1,
                                       &record.trace_tolerance, &present) || !present) return AIM_ERR_PARSE;
            record.trace_verified = trace_verified;
            double trace[2] = {0.0, 0.0}, expected[2] = {0.0, 0.0};
            int trace_ok = aim_wfx_read_tag_reals(begin, close, "AIM RDM Trace", 2u, trace,
                                                  record.has_trace, &has_trace_tag);
            int expected_ok = aim_wfx_read_tag_reals(begin, close, "AIM RDM Expected Trace", 2u, expected,
                                                     record.has_expected_trace, &has_expected_tag);
            if (!trace_ok || !expected_ok || has_trace_tag != record.has_trace ||
                has_expected_tag != record.has_expected_trace) return AIM_ERR_PARSE;
            record.trace_real = trace[0]; record.trace_imag = trace[1];
            record.expected_trace_real = expected[0]; record.expected_trace_imag = expected[1];
            int32_t status = aim_rdm_archive_add_record(archive, &record);
            if (status != AIM_OK) return status == AIM_ERR_NOMEM ? status : AIM_ERR_PARSE;
        }
        scan = close + sizeof("</AIM RDM Tensor Block>") - 1u;
    }
    return AIM_OK;
}

static int32_t aim_wfx_parse_state_links(const char *buf, aim_rdm_archive *archive)
{
    const char *body, *end;
    int section = aim_wfx_section(buf, "AIM RDM State Catalog", &body, &end);
    if (section <= 0) return section == 0 ? AIM_OK : AIM_ERR_PARSE;
    const char *scan = body;
    size_t parsed_links = 0u;
    while ((scan = strstr(scan, "<AIM State Identity Record>")) != NULL && scan < end) {
        const char *begin = scan + sizeof("<AIM State Identity Record>") - 1u;
        const char *close = strstr(begin, "</AIM State Identity Record>");
        if (!close || close >= end) return AIM_ERR_PARSE;
        int present = 0;
        int64_t state_id = -1;
        if (!aim_wfx_single_i64(begin, close, "AIM State ID", 1, &state_id, &present) || !present || state_id < 0)
            return AIM_ERR_PARSE;
        int valid;
        size_t link_count = aim_wfx_block_count(begin, close, "AIM RDM Block Link", &valid);
        if (!valid) return AIM_ERR_PARSE;
        const char *link_scan = begin;
        for (size_t i = 0u; i < link_count; ++i) {
            const char *open = strstr(link_scan, "<AIM RDM Block Link>");
            if (!open || open >= close) return AIM_ERR_PARSE;
            const char *link_begin = open + sizeof("<AIM RDM Block Link>") - 1u;
            const char *link_end = strstr(link_begin, "</AIM RDM Block Link>");
            if (!link_end || link_end >= close) return AIM_ERR_PARSE;
            aim_rdm_wfx_link link;
            memset(&link, 0, sizeof(link));
            link.state_id = state_id;
            int64_t signed_value = 0;
            uint64_t rank = 0u;
            char density_kind[AIM_WFX_RDM_TEXT_CAP], storage[AIM_WFX_RDM_TEXT_CAP];
            if (!aim_wfx_single_i64(link_begin, link_end, "AIM RDM Record ID", 1,
                                    &link.record_id, &present) || !present || link.record_id < -1 ||
                !aim_wfx_single_u64(link_begin, link_end, "AIM RDM Rank", 1, &rank, &present) || !present ||
                !aim_wfx_single_i64(link_begin, link_end, "AIM WFX State Ordinal", 1,
                                    &signed_value, &present) || !present || signed_value < 1 || signed_value > INT32_MAX ||
                !aim_wfx_single_text(link_begin, link_end, "AIM Density Kind", 1,
                                     density_kind, sizeof(density_kind), &present) || !present ||
                !aim_wfx_single_text(link_begin, link_end, "AIM RDM Storage", 1,
                                     storage, sizeof(storage), &present) || !present) return AIM_ERR_PARSE;
            link.rank = rank;
            link.wfx_ordinal = (int32_t)signed_value;
            link.density_kind = density_kind;
            link.storage = storage;
            int32_t status = aim_rdm_archive_add_wfx_link(archive, &link);
            if (status != AIM_OK) return status == AIM_ERR_NOMEM ? status : AIM_ERR_PARSE;
            if (parsed_links == SIZE_MAX) return AIM_ERR_RANGE;
            ++parsed_links;
            link_scan = link_end + sizeof("</AIM RDM Block Link>") - 1u;
        }
        scan = close + sizeof("</AIM State Identity Record>") - 1u;
    }
    int all_valid = 1;
    size_t all_links = aim_wfx_block_count(buf, buf + strlen(buf), "AIM RDM Block Link", &all_valid);
    return all_valid && all_links == parsed_links ? AIM_OK : AIM_ERR_PARSE;
}

static int32_t aim_wfx_parse_rdm_coverage(const char *buf, aim_rdm_archive *archive)
{
    const char *body, *end;
    int section = aim_wfx_section(buf, "AIM RDM Coverage", &body, &end);
    if (section <= 0) return section == 0 && !strstr(buf, "<AIM RDM Coverage Record>") ? AIM_OK : AIM_ERR_PARSE;
    int valid;
    size_t count = aim_wfx_block_count(body, end, "AIM RDM Coverage Record", &valid);
    int all_valid = 1;
    size_t all_count = aim_wfx_block_count(buf, buf + strlen(buf), "AIM RDM Coverage Record", &all_valid);
    if (!valid || !all_valid || all_count != count) return AIM_ERR_PARSE;
    const char *scan = body;
    for (size_t item = 0u; item < count; ++item) {
        const char *open = strstr(scan, "<AIM RDM Coverage Record>");
        if (!open || open >= end) return AIM_ERR_PARSE;
        const char *begin = open + sizeof("<AIM RDM Coverage Record>") - 1u;
        const char *close = strstr(begin, "</AIM RDM Coverage Record>");
        if (!close || close >= end) return AIM_ERR_PARSE;
        aim_rdm_coverage coverage;
        memset(&coverage, 0, sizeof(coverage));
        char kind[AIM_WFX_RDM_TEXT_CAP], status_text[AIM_WFX_RDM_TEXT_CAP], reason[AIM_WFX_RDM_TEXT_CAP];
        uint64_t rank = 0u;
        int present = 0, reason_present = 0, tag_valid = 1;
        int64_t state_id = -1;
        if (!aim_wfx_single_i64(begin, close, "AIM State ID", 1, &state_id, &present) || !present || state_id < 0 ||
            !aim_wfx_single_u64(begin, close, "AIM RDM Rank", 1, &rank, &present) || !present ||
            rank == 0u || rank > (uint64_t)SIZE_MAX ||
            !aim_wfx_single_text(begin, close, "AIM Density Kind", 1, kind, sizeof(kind), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Coverage Status", 1,
                                 status_text, sizeof(status_text), &present) || !present ||
            !aim_wfx_single_text(begin, close, "AIM RDM Coverage Reason", 0,
                                 reason, sizeof(reason), &reason_present)) return AIM_ERR_PARSE;
        size_t n_species = aim_wfx_tag_count(begin, close, "AIM RDM Species Leg", &tag_valid);
        if (!tag_valid || n_species != (size_t)rank || n_species > SIZE_MAX / sizeof(const char *) ||
            n_species > SIZE_MAX / AIM_WFX_RDM_TEXT_CAP) return AIM_ERR_PARSE;
        const char **species = (const char **)calloc(n_species, sizeof(*species));
        char *species_text = (char *)calloc(n_species, AIM_WFX_RDM_TEXT_CAP);
        if (!species || !species_text) { free((void *)species); free(species_text); return AIM_ERR_NOMEM; }
        int ok = 1;
        for (size_t leg = 0u; leg < n_species; ++leg) {
            char *text = species_text + leg * AIM_WFX_RDM_TEXT_CAP;
            ok = aim_wfx_read_tag_text(begin, close, "AIM RDM Species Leg", leg, text, AIM_WFX_RDM_TEXT_CAP) &&
                 text[0] != '\0';
            if (!ok) break;
            species[leg] = text;
        }
        if (!ok) { free((void *)species); free(species_text); return AIM_ERR_PARSE; }
        coverage.state_id = state_id;
        coverage.rank = rank;
        coverage.species_count = n_species;
        coverage.species_by_leg = species;
        coverage.density_kind = kind;
        coverage.status = status_text;
        coverage.reason = reason_present ? reason : NULL;
        int32_t add_status = aim_rdm_archive_add_coverage(archive, &coverage);
        free((void *)species); free(species_text);
        if (add_status != AIM_OK) return add_status == AIM_ERR_NOMEM ? add_status : AIM_ERR_PARSE;
        scan = close + sizeof("</AIM RDM Coverage Record>") - 1u;
    }
    return AIM_OK;
}

static int32_t aim_wfx_parse_rdm_archive(const char *buf, aim_rdm_archive **archive_out)
{
    const char *catalog_body, *catalog_end;
    int catalog = aim_wfx_section(buf, "AIM RDM State Catalog", &catalog_body, &catalog_end);
    if (catalog == 0) {
        if (strstr(buf, "<AIM State Identity Record>") || strstr(buf, "<AIM RDM Block Link>") ||
            strstr(buf, "<AIM RDM Tensor Blocks>") || strstr(buf, "<AIM RDM Tensor Block>") ||
            strstr(buf, "<AIM RDM Basis Maps>") || strstr(buf, "<AIM RDM Basis Root>") ||
            strstr(buf, "<AIM RDM Basis Map>") || strstr(buf, "<AIM RDM WFX Orbital Basis ID>") ||
            strstr(buf, "<AIM RDM Coverage>") || strstr(buf, "<AIM RDM Coverage Record>")) return AIM_ERR_PARSE;
        *archive_out = NULL;
        return AIM_OK;
    }
    if (catalog < 0) return AIM_ERR_PARSE;
    int all_valid = 1, catalog_valid = 1;
    size_t all_states = aim_wfx_block_count(buf, buf + strlen(buf), "AIM State Identity Record", &all_valid);
    size_t catalog_states = aim_wfx_block_count(catalog_body, catalog_end,
                                                 "AIM State Identity Record", &catalog_valid);
    if (!all_valid || !catalog_valid || all_states != catalog_states) return AIM_ERR_PARSE;
    aim_rdm_archive *archive = NULL;
    int32_t status = aim_rdm_archive_create(&archive);
    if (status != AIM_OK) return status;
    status = aim_wfx_parse_basis_roots(buf, archive);
    if (status == AIM_OK) status = aim_wfx_parse_state_records(catalog_body, catalog_end, archive);
    if (status == AIM_OK) status = aim_wfx_parse_basis_maps(buf, archive);
    if (status == AIM_OK) {
        char orbital_basis_id[AIM_WFX_RDM_TEXT_CAP];
        int present = 0;
        if (!aim_wfx_single_text(buf, buf + strlen(buf), "AIM RDM WFX Orbital Basis ID", 0,
                                 orbital_basis_id, sizeof(orbital_basis_id), &present)) status = AIM_ERR_PARSE;
        else if (present) {
            status = aim_rdm_archive_set_wfx_orbital_basis_id(archive, orbital_basis_id);
            if (status != AIM_OK && status != AIM_ERR_NOMEM) status = AIM_ERR_PARSE;
        }
    }
    if (status == AIM_OK) status = aim_wfx_parse_rdm_tensor_blocks(buf, archive);
    if (status == AIM_OK) status = aim_wfx_parse_state_links(buf, archive);
    if (status == AIM_OK) status = aim_wfx_parse_rdm_coverage(buf, archive);
    if (status != AIM_OK) {
        aim_rdm_archive_destroy(archive);
        return status;
    }
    *archive_out = archive;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_parse_rdm_archive_buffer(const char *buf, aim_rdm_archive **archive_out)
{
    if (!buf || !archive_out) return AIM_ERR_ARG;
    *archive_out = NULL;
    return aim_wfx_parse_rdm_archive(buf, archive_out);
}

static int aim_wfx_identity_copy_text(char *destination, size_t capacity, const char *source)
{
    if (!destination || capacity == 0u) return 0;
    destination[0] = '\0';
    if (!source) return 1;
    size_t length = strlen(source);
    if (length >= capacity) return 0;
    memcpy(destination, source, length + 1u);
    return 1;
}

const char *aim_wfx_density_kind_token(int32_t density_kind)
{
    switch (density_kind) {
    case AIM_WFX_DEFAULT_ORBITALS: return "PRIMARY_ORBITALS";
    case AIM_WFX_CI_UNRELAXED: return "CI_UNRELAXED";
    case AIM_WFX_ZVEC_RELAXED: return "ZVEC_RELAXED";
    case AIM_WFX_CC_LAMBDA_UNRELAXED: return "CC_LAMBDA_UNRELAXED";
    case AIM_WFX_EOM_CC_UNRELAXED: return "EOM_CC_UNRELAXED";
    default: return NULL;
    }
}

int32_t aim_wfx_density_kind_from_token(const char *token)
{
    if (!token) return -1;
    if (strcmp(token, "PRIMARY_ORBITALS") == 0 ||
        strcmp(token, "DHF") == 0 || strcmp(token, "SCF") == 0) return AIM_WFX_DEFAULT_ORBITALS;
    if (strcmp(token, "CI_UNRELAXED") == 0) return AIM_WFX_CI_UNRELAXED;
    if (strcmp(token, "ZVEC_RELAXED") == 0) return AIM_WFX_ZVEC_RELAXED;
    if (strcmp(token, "CC_LAMBDA_UNRELAXED") == 0) return AIM_WFX_CC_LAMBDA_UNRELAXED;
    if (strcmp(token, "EOM_CC_UNRELAXED") == 0) return AIM_WFX_EOM_CC_UNRELAXED;
    return -1;
}

int32_t aim_wfx_density_kind_is_state_rdm(int32_t density_kind)
{
    return density_kind == AIM_WFX_CI_UNRELAXED || density_kind == AIM_WFX_ZVEC_RELAXED ||
           density_kind == AIM_WFX_CC_LAMBDA_UNRELAXED || density_kind == AIM_WFX_EOM_CC_UNRELAXED;
}

int32_t aim_wfx_density_kind_has_no_pair_density(int32_t density_kind)
{
    /* A coupled-cluster 1-RDM has a pair density when its host writes one of the same kind (CONVENTIONS.md 4.9); the loaders
     * check for it. Only a response density has none by its kind. */
    return density_kind == AIM_WFX_ZVEC_RELAXED;
}

int32_t aim_wfx_density_kind_is_coupled_cluster(int32_t density_kind)
{
    return density_kind == AIM_WFX_CC_LAMBDA_UNRELAXED || density_kind == AIM_WFX_EOM_CC_UNRELAXED;
}

/* The code that opens a host reason: the text up to its first ':' when that is lower-case words joined by '_' */
static void aim_cc_pair_reason_code(const char *reason, char *code, size_t capacity)
{
    code[0] = '\0';
    if (!reason) return;
    size_t n = 0u;
    while (reason[n] && reason[n] != ':' && (islower((unsigned char)reason[n]) || isdigit((unsigned char)reason[n]) ||
                                              reason[n] == '_')) ++n;
    if (reason[n] != ':' || n == 0u || n + 1u > capacity) return;
    memcpy(code, reason, n);
    code[n] = '\0';
}

int32_t aim_rdm_archive_cc_pair_report(const aim_rdm_archive *archive, aim_cc_pair_report *report)
{
    if (!archive || !report) return AIM_ERR_ARG;
    memset(report, 0, sizeof(*report));
    report->density_kind = -1;
    report->antihermitian_max = report->antihermitian_fro = report->hermitian_residual = -1.0;
    report->raw_trace_real = NAN;
    int64_t state_id = -1;
    size_t selected = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return AIM_ERR_PARSE;
        if (!state.selected) continue;
        state_id = state.state_id;
        ++selected;
    }
    if (selected != 1u) return AIM_ERR_UNSUPPORTED;
    /* the kind of the state: its rank-one coupled-cluster link */
    int32_t kind = -1;
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) return AIM_ERR_PARSE;
        if (link.state_id != state_id || link.rank != 1u || !link.density_kind) continue;
        const int32_t k = aim_wfx_density_kind_from_token(link.density_kind);
        if (k >= 0 && aim_wfx_density_kind_is_coupled_cluster(k)) {
            if (kind >= 0 && kind != k) return AIM_ERR_UNSUPPORTED;
            kind = k;
        }
    }
    if (kind < 0) return AIM_ERR_UNSUPPORTED;
    report->density_kind = kind;
    const char *kind_token = aim_wfx_density_kind_token(kind);
    char raw_token[64];
    if (!kind_token || snprintf(raw_token, sizeof(raw_token), "%s_RAW", kind_token) >= (int)sizeof(raw_token))
        return AIM_ERR_UNSUPPORTED;
    aim_rdm_record stored, raw;
    memset(&stored, 0, sizeof(stored));
    memset(&raw, 0, sizeof(raw));
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) return AIM_ERR_PARSE;
        if (record.rank != 2u || record.bra_state_id != state_id || record.ket_state_id != state_id ||
            record.n_axes != 4u || !record.density_kind || !record.real_values || !record.dimensions) continue;
        if (strcmp(record.density_kind, kind_token) == 0) {
            if (report->has_stored_record) return AIM_ERR_PARSE;
            stored = record;
            report->has_stored_record = 1;
        } else if (strcmp(record.density_kind, raw_token) == 0) {
            if (report->has_raw_record) return AIM_ERR_PARSE;
            raw = record;
            report->has_raw_record = 1;
        }
    }
    if (!report->has_stored_record) {
        for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
            aim_rdm_coverage coverage;
            if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK) return AIM_ERR_PARSE;
            if (coverage.state_id != state_id || coverage.rank != 2u || !coverage.density_kind ||
                strcmp(coverage.density_kind, kind_token) != 0) continue;
            if (coverage.status) snprintf(report->coverage_status, sizeof(report->coverage_status), "%s", coverage.status);
            aim_cc_pair_reason_code(coverage.reason, report->coverage_code, sizeof(report->coverage_code));
        }
        return AIM_OK;
    }
    report->n_orbitals = stored.dimensions[0];
    report->spin_summed = !(stored.spin_component_by_axis && stored.spin_component_by_axis[0] &&
                            strcmp(stored.spin_component_by_axis[0], "spinor") == 0);
    if (!report->has_raw_record) return AIM_OK;
    const size_t n = (size_t)raw.dimensions[0];
    if (raw.dimensions[0] != stored.dimensions[0] || n == 0u || n > SIZE_MAX / n || n * n > SIZE_MAX / (n * n) ||
        raw.value_count != n * n * n * n || stored.value_count != raw.value_count) return AIM_ERR_PARSE;
    /* canonical axes [a,b,c,d] = <a+ b+ d c>: the Hermitian conjugate swaps (a,b) with (c,d) */
    double max = 0.0, fro = 0.0, residual = 0.0, trace = 0.0;
    for (size_t a = 0u; a < n; ++a)
        for (size_t b = 0u; b < n; ++b)
            for (size_t c = 0u; c < n; ++c)
                for (size_t d = 0u; d < n; ++d) {
                    const size_t i = ((a * n + b) * n + c) * n + d, j = ((c * n + d) * n + a) * n + b;
                    const double ri = raw.real_values[i], ii = raw.imag_values ? raw.imag_values[i] : 0.0;
                    const double rj = raw.real_values[j], ij = raw.imag_values ? raw.imag_values[j] : 0.0;
                    const double ahr = 0.5 * (ri - rj), ahi = 0.5 * (ii + ij);       /* (P - P^+)/2 */
                    const double hr = 0.5 * (ri + rj), hi = 0.5 * (ii - ij);         /* (P + P^+)/2 */
                    const double am = hypot(ahr, ahi);
                    if (am > max) max = am;
                    fro += am * am;
                    const double sr = stored.real_values[i], si = stored.imag_values ? stored.imag_values[i] : 0.0;
                    const double rd = hypot(sr - hr, si - hi);
                    if (rd > residual) residual = rd;
                    if (a == c && b == d) trace += ri;
                }
    report->antihermitian_max = max;
    report->antihermitian_fro = sqrt(fro);
    report->hermitian_residual = residual;
    report->raw_trace_real = trace;
    return AIM_OK;
}

int32_t aim_cc_pair_report_load(const char *path, aim_cc_pair_report *report)
{
    if (!path || !report) return AIM_ERR_ARG;
    aim_rdm_archive *archive = NULL;
    int32_t status = aim_rdm_archive_load(path, &archive);
    if (status != AIM_OK || !archive) {
        memset(report, 0, sizeof(*report));
        report->density_kind = -1;
        return status != AIM_OK ? status : AIM_ERR_UNSUPPORTED;
    }
    status = aim_rdm_archive_cc_pair_report(archive, report);
    aim_rdm_archive_destroy(archive);
    return status;
}

int32_t aim_wfn_cc_pair_report(const aim_wfn *wfn, aim_cc_pair_report *report)
{
    if (!wfn || !report) return AIM_ERR_ARG;
    if (!wfn->rdm_archive) {
        memset(report, 0, sizeof(*report));
        report->density_kind = -1;
        return AIM_ERR_UNSUPPORTED;
    }
    return aim_rdm_archive_cc_pair_report(wfn->rdm_archive, report);
}

/* The kind of a token as the loaders have always read it: 0 (the primary orbitals) for text that is none. */
static int aim_wfx_kind_from_token(const char *token)
{
    const int32_t kind = aim_wfx_density_kind_from_token(token);
    return kind < 0 ? 0 : (int)kind;
}

static int aim_wfx_symmetric_rdm(const double *rdm, int32_t n_mo);

static int32_t aim_wfx_archive_mo_basis_count(const aim_rdm_archive *archive,
                                             const char *basis_id, size_t *count_out)
{
    size_t matches = 0u;
    uint64_t functions = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_basis_root_count(archive); ++i) {
        aim_rdm_basis_root root;
        if (aim_rdm_archive_basis_root_info(archive, i, &root) == AIM_OK &&
            strcmp(root.basis_id, basis_id) == 0) {
            functions = root.n_functions;
            ++matches;
        }
    }
    for (size_t i = 0u; i < aim_rdm_archive_basis_map_count(archive); ++i) {
        aim_rdm_basis_map map;
        if (aim_rdm_archive_basis_map_info(archive, i, &map) == AIM_OK &&
            strcmp(map.basis_id, basis_id) == 0) {
            functions = map.n_functions;
            ++matches;
        }
    }
    if (matches != 1u) return AIM_ERR_UNSUPPORTED;
    if (functions > (uint64_t)SIZE_MAX) return AIM_ERR_RANGE;
    *count_out = (size_t)functions;
    return AIM_OK;
}

static int aim_wfx_current_primitive_basis_matches(const char *buf, const aim_wfn *wfn, int32_t n_prim)
{
    if (!buf || !wfn || n_prim <= 0 || wfn->nao != n_prim || wfn->n_atoms <= 0 ||
        !wfn->terms || !wfn->ao_term_off) return 0;
    const size_t np = (size_t)n_prim, na = (size_t)wfn->n_atoms;
    if (na > SIZE_MAX / 3u || np > SIZE_MAX / 3u ||
        na * 3u > SIZE_MAX / sizeof(double) || np > SIZE_MAX / sizeof(int32_t) ||
        np * 3u > SIZE_MAX / sizeof(int32_t) || np > SIZE_MAX / sizeof(double)) return 0;
    int32_t *centers = (int32_t *)calloc(np, sizeof(*centers));
    int32_t *types = (int32_t *)calloc(np, sizeof(*types));
    int32_t *powers = (int32_t *)calloc(3u * np, sizeof(*powers));
    double *xyz = (double *)calloc(3u * na, sizeof(*xyz));
    double *exponents = (double *)calloc(np, sizeof(*exponents));
    if (!centers || !types || !powers || !xyz || !exponents) {
        free(centers); free(types); free(powers); free(xyz); free(exponents);
        return 0;
    }
    int ok = aim_block_ints(buf, "<Primitive Centers>", "</Primitive Centers>", np, centers) &&
             aim_block_ints(buf, "<Primitive Types>", "</Primitive Types>", np, types) &&
             aim_block_reals(buf, "<Primitive Exponents>", "</Primitive Exponents>", np, exponents) &&
             aim_block_reals(buf, "<Nuclear Cartesian Coordinates>", "</Nuclear Cartesian Coordinates>",
                             3u * na, xyz);
    if (ok && strstr(buf, "<Primitive Exponents Lx Ly Lz>")) {
        ok = aim_block_ints(buf, "<Primitive Exponents Lx Ly Lz>", "</Primitive Exponents Lx Ly Lz>",
                            3u * np, powers);
    } else if (ok) {
        for (size_t primitive = 0u; primitive < np; ++primitive) {
            if (aim_keith_type_to_lxyz(types[primitive], powers + 3u * primitive) != AIM_OK) {
                ok = 0;
                break;
            }
        }
    }
    for (size_t primitive = 0u; ok && primitive < np; ++primitive) {
        const int32_t atom = centers[primitive] - 1;
        const aim_prim_term *term = &wfn->terms[primitive];
        if (atom < 0 || (size_t)atom >= na || wfn->ao_term_off[primitive] != (int32_t)primitive ||
            wfn->ao_term_off[primitive + 1u] != (int32_t)(primitive + 1u) || term->weight != 1.0 ||
            term->alpha != exponents[primitive] || term->exp_xyz[0] != powers[3u * primitive] ||
            term->exp_xyz[1] != powers[3u * primitive + 1u] || term->exp_xyz[2] != powers[3u * primitive + 2u]) {
            ok = 0;
            break;
        }
        for (size_t axis = 0u; axis < 3u; ++axis) {
            double center = xyz[3u * (size_t)atom + axis];
            if (fabs(term->center[axis] - center) > 1e-14 * fmax(1.0, fabs(center))) {
                ok = 0;
                break;
            }
        }
    }
    free(centers); free(types); free(powers); free(xyz); free(exponents);
    return ok;
}

static int32_t aim_wfx_validate_orbital_basis_binding(const char *buf, const aim_rdm_archive *archive,
                                                       const char *basis_id, int64_t state_id,
                                                       int32_t n_mo, const aim_wfn *wfn)
{
    if (!buf || !archive || !basis_id || state_id < 0 || n_mo <= 0 ||
        (wfn && (wfn->n_no != n_mo || wfn->nao <= 0 || !wfn->no_C))) return AIM_ERR_ARG;
    int valid = 1;
    size_t n_count_tags = aim_wfx_tag_count(buf, buf + strlen(buf), "Extended MO Count", &valid);
    size_t n_coeff_tags = aim_wfx_tag_count(buf, buf + strlen(buf),
                                             "Extended MO Primitive Coefficients", &valid);
    if (!valid || n_count_tags != 1u || n_coeff_tags != 1u) return AIM_ERR_UNSUPPORTED;
    const char *p_nprim = aim_find_xml_tag(buf, "<Number of Primitives>");
    const char *p_nmo = aim_find_xml_tag(buf, "<Extended MO Count>");
    const char *p_coeff = aim_find_xml_tag(buf, "<Extended MO Primitive Coefficients>");
    int32_t n_prim = 0, n_ext = 0;
    if (!p_nprim || !aim_read_ints(&p_nprim, 1u, &n_prim) || n_prim <= 0 ||
        (wfn && wfn->nao != n_prim) ||
        !p_nmo || !aim_read_ints(&p_nmo, 1u, &n_ext) || n_ext != n_mo || !p_coeff)
        return AIM_ERR_UNSUPPORTED;
    if (wfn && !aim_wfx_current_primitive_basis_matches(buf, wfn, n_prim)) return AIM_ERR_UNSUPPORTED;
    const char *coeff_end = strstr(p_coeff, "</Extended MO Primitive Coefficients>");
    if (!coeff_end || (size_t)(coeff_end - p_coeff) > strlen(buf)) return AIM_ERR_PARSE;
    size_t n_coefficients = 0u;
    if ((size_t)n_mo > SIZE_MAX / (size_t)n_prim ||
        (size_t)n_mo * (size_t)n_prim > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    n_coefficients = (size_t)n_mo * (size_t)n_prim;
    double *coefficients = (double *)malloc(n_coefficients * sizeof(double));
    if (!coefficients) return AIM_ERR_NOMEM;
    const char *cursor = p_coeff;
    int32_t status = AIM_OK;
    for (int32_t mo = 0; status == AIM_OK && mo < n_mo; ++mo) {
        int32_t ordinal = 0;
        if (!aim_expect(&cursor, "<MO Number>") || !aim_read_ints(&cursor, 1u, &ordinal) ||
            !aim_expect(&cursor, "</MO Number>") || ordinal != mo + 1 ||
            !aim_read_reals(&cursor, (size_t)n_prim,
                            coefficients + (size_t)mo * (size_t)n_prim)) status = AIM_ERR_PARSE;
    }
    if (status == AIM_OK && !aim_expect(&cursor, "</Extended MO Primitive Coefficients>")) status = AIM_ERR_PARSE;
    size_t matches = 0u;
    for (size_t i = 0u; status == AIM_OK && i < aim_rdm_archive_basis_map_count(archive); ++i) {
        aim_rdm_basis_map map;
        if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK) { status = AIM_ERR_PARSE; break; }
        if (strcmp(map.basis_id, basis_id) != 0) continue;
        ++matches;
        if (map.n_parent_functions != (uint64_t)n_prim || map.n_functions != (uint64_t)n_mo ||
            (map.state_id >= 0 && map.state_id != state_id) ||
            map.n_parent_functions > (uint64_t)(SIZE_MAX / (size_t)map.n_functions)) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        for (int32_t mo = 0; status == AIM_OK && mo < n_mo; ++mo) {
            for (int32_t prim = 0; prim < n_prim; ++prim) {
                size_t map_i = (size_t)prim * (size_t)n_mo + (size_t)mo;
                size_t wfx_i = (size_t)mo * (size_t)n_prim + (size_t)prim;
                if (map.coefficients_real[map_i] != coefficients[wfx_i] ||
                    (map.coefficients_imag && map.coefficients_imag[map_i] != 0.0) ||
                    (wfn && fabs(wfn->no_C[(size_t)mo * (size_t)wfn->nao + (size_t)prim] - coefficients[wfx_i]) >
                        1e-12 * fmax(1.0, fabs(coefficients[wfx_i])))) {
                    status = AIM_ERR_UNSUPPORTED;
                    break;
                }
            }
        }
    }
    free(coefficients);
    if (status == AIM_OK && matches != 1u) status = AIM_ERR_UNSUPPORTED;
    return status;
}

static int32_t aim_wfx_archive_selected_1rdm(const char *buf, int32_t wfx_state, int32_t density_kind,
                                             int32_t n_mo, double **values_out)
{
    if (!buf || wfx_state <= 0 || n_mo <= 0 || !values_out ||
        !aim_wfx_density_kind_is_state_rdm(density_kind)) return AIM_ERR_ARG;
    *values_out = NULL;
    aim_rdm_archive *archive = NULL;
    int32_t status = aim_wfx_parse_rdm_archive(buf, &archive);
    if (status != AIM_OK) return status;
    if (!archive) return AIM_ERR_UNSUPPORTED;
    const char *orbital_basis_id = NULL;
    status = aim_rdm_archive_get_wfx_orbital_basis_id(archive, &orbital_basis_id);
    size_t basis_count = 0u;
    if (status == AIM_OK) status = aim_wfx_archive_mo_basis_count(archive, orbital_basis_id, &basis_count);
    if (status == AIM_OK && basis_count != (size_t)n_mo) status = AIM_ERR_UNSUPPORTED;
    const char *wanted_kind = aim_wfx_density_kind_token(density_kind);
    int64_t record_id = -1, state_id = -1;
    size_t matches = 0u;
    for (size_t i = 0u; status == AIM_OK && i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) { status = AIM_ERR_PARSE; break; }
        if (link.rank == 1u && link.wfx_ordinal == wfx_state &&
            strcmp(link.density_kind, wanted_kind) == 0 && strcmp(link.storage, "RDM_BLOCK") == 0) {
            record_id = link.record_id;
            state_id = link.state_id;
            ++matches;
        }
    }
    if (status == AIM_OK && matches != 1u) status = matches == 0u ? AIM_ERR_UNSUPPORTED : AIM_ERR_PARSE;
    if (status == AIM_OK)
        status = aim_wfx_validate_orbital_basis_binding(buf, archive, orbital_basis_id, state_id, n_mo, NULL);
    aim_rdm_record record;
    memset(&record, 0, sizeof(record));
    int found_record = 0;
    for (size_t i = 0u; status == AIM_OK && i < aim_rdm_archive_record_count(archive); ++i) {
        if (aim_rdm_archive_record_info(archive, i, &record) == AIM_OK && record.record_id == record_id) {
            found_record = 1;
            break;
        }
    }
    if (status == AIM_OK && !found_record) status = AIM_ERR_PARSE;
    if (status == AIM_OK && (record.rank != 1u || record.n_axes != 2u ||
        record.bra_state_id != state_id || record.ket_state_id != state_id ||
        record.dimensions[0] != (uint64_t)n_mo || record.dimensions[1] != (uint64_t)n_mo ||
        strcmp(record.species_by_axis[0], "electron") != 0 ||
        strcmp(record.species_by_axis[1], "electron") != 0 ||
        strcmp(record.basis_by_axis[0], orbital_basis_id) != 0 ||
        strcmp(record.basis_by_axis[1], orbital_basis_id) != 0 ||
        strcmp(record.density_kind, wanted_kind) != 0 || strcmp(record.basis_scope, "active_space") == 0))
        status = AIM_ERR_UNSUPPORTED;
    if (status == AIM_OK && record.value_count != (size_t)n_mo * (size_t)n_mo) status = AIM_ERR_PARSE;
    if (status == AIM_OK && record.imag_values) {
        for (size_t i = 0u; i < record.value_count; ++i) {
            if (record.imag_values[i] != 0.0) { status = AIM_ERR_UNSUPPORTED; break; }
        }
    }
    double *copy = NULL;
    if (status == AIM_OK) {
        if ((size_t)n_mo > SIZE_MAX / (size_t)n_mo ||
            (size_t)n_mo * (size_t)n_mo > SIZE_MAX / sizeof(double)) status = AIM_ERR_RANGE;
        else {
            size_t n2 = (size_t)n_mo * (size_t)n_mo;
            copy = (double *)malloc(n2 * sizeof(double));
            if (!copy) status = AIM_ERR_NOMEM;
            else memcpy(copy, record.real_values, n2 * sizeof(double));
        }
    }
    if (status == AIM_OK && !aim_wfx_symmetric_rdm(copy, n_mo)) status = AIM_ERR_PARSE;
    aim_rdm_archive_destroy(archive);
    if (status != AIM_OK) {
        free(copy);
        return status;
    }
    *values_out = copy;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_identity_from_archive(const aim_rdm_archive *archive,
                                             int32_t preferred_state, int32_t preferred_kind,
                                             aim_wfx_state_identity *identity_out)
{
    if (!archive || !identity_out) return AIM_ERR_ARG;
    memset(identity_out, 0, sizeof(*identity_out));
    identity_out->state_id = -1;
    identity_out->native_root = -1;
    identity_out->native_root_index_base = -1;
    size_t selected_count = 0u;
    aim_rdm_state selected;
    memset(&selected, 0, sizeof(selected));
    for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return AIM_ERR_PARSE;
        if (state.selected) { selected = state; ++selected_count; }
    }
    if (selected_count == 0u) return AIM_ERR_UNSUPPORTED;
    if (selected_count != 1u) return AIM_ERR_PARSE;
    aim_wfx_state_identity *identity = identity_out;
    identity->identity_record_present = 1;
    identity->state_id = selected.state_id;
    identity->solved = selected.solved;
    identity->converged = selected.converged;
    identity->selected = selected.selected;
    identity->has_native_root = selected.has_native_root;
    identity->native_root = selected.has_native_root ? selected.native_root : -1;
    identity->native_root_index_base = selected.has_native_root ? selected.root_index_base : -1;
    identity->native_root_resolved = selected.root_resolved;
    identity->has_energy = selected.has_energy;
    identity->energy_hartree = selected.energy;
    identity->has_multiplicity = selected.has_multiplicity;
    identity->multiplicity = selected.multiplicity;
    identity->has_spin_projection = selected.has_spin_projection;
    identity->spin_projection = selected.spin_projection;
    identity->has_ensemble_id = selected.has_ensemble_id;
    identity->ensemble_id = selected.has_ensemble_id ? selected.ensemble_id : -1;
    identity->has_ensemble_member = selected.has_ensemble_member;
    identity->ensemble_member = selected.ensemble_member;
    identity->has_ensemble_weight = selected.has_ensemble_weight;
    identity->ensemble_weight = selected.ensemble_weight;
    if (!aim_wfx_identity_copy_text(identity->producer, sizeof(identity->producer), selected.producer) ||
        !aim_wfx_identity_copy_text(identity->method, sizeof(identity->method), selected.method) ||
        !aim_wfx_identity_copy_text(identity->symmetry, sizeof(identity->symmetry), selected.symmetry) ||
        !aim_wfx_identity_copy_text(identity->spin_sector, sizeof(identity->spin_sector), selected.spin_sector) ||
        !aim_wfx_identity_copy_text(identity->state_label, sizeof(identity->state_label), selected.label) ||
        !aim_wfx_identity_copy_text(identity->ensemble_label, sizeof(identity->ensemble_label), selected.ensemble_label) ||
        !aim_wfx_identity_copy_text(identity->data_status, sizeof(identity->data_status), selected.data_status))
        return AIM_ERR_RANGE;

    identity->wfx_state = preferred_state;
    identity->density_kind = preferred_kind;
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK || link.state_id != selected.state_id) continue;
        int kind = aim_wfx_kind_from_token(link.density_kind);
        if (preferred_state > 0 && link.rank == 1u && link.wfx_ordinal == preferred_state &&
            (preferred_kind == 0 || kind == preferred_kind)) {
            identity->wfx_state = link.wfx_ordinal;
            identity->density_kind = kind;
            break;
        }
        if (preferred_state == 0 && strcmp(link.storage, "PRIMARY_ORBITALS") == 0) {
            identity->wfx_state = link.wfx_ordinal;
            identity->density_kind = AIM_WFX_DEFAULT_ORBITALS;
        } else if (preferred_state == 0 && identity->density_kind == 0 && link.rank == 1u && kind != 0) {
            identity->wfx_state = link.wfx_ordinal;
            identity->density_kind = kind;
        }
    }
    return AIM_OK;
}

static int aim_wfx_symmetric_rdm(const double *rdm, int32_t n_mo)
{
    for (int32_t row = 1; row < n_mo; ++row) {
        for (int32_t col = 0; col < row; ++col) {
            double a = rdm[(size_t)row * n_mo + col], b = rdm[(size_t)col * n_mo + row];
            if (fabs(a - b) > 1e-12 * fmax(1.0, fmax(fabs(a), fabs(b)))) return 0;
        }
    }
    return 1;
}

/* <Molecular Orbital Spin Types>, one line per listed orbital: "Alpha", "Beta" or "Alpha and Beta". Singly occupied
 * orbitals labelled with both spins take one spin only if the alpha and beta electron counts force it (all of them
 * parallel). Returns NULL when the file labels nothing; *bad is set if the block cannot be read. */
static uint8_t *aim_wfx_orbital_spins(const char *buf, int32_t n_mo, int32_t n_listed, const double *occ,
                                        int *bad)
{
    *bad = 0;
    uint8_t *spin = (uint8_t *)calloc((size_t)n_mo, sizeof(uint8_t));
    if (!spin) { *bad = 1; return NULL; }
    const char *s = aim_find_xml_tag(buf, "<Molecular Orbital Spin Types>");
    for (int32_t i = 0; s && i < n_listed && i < n_mo; ++i) {
        while (*s && isspace((unsigned char)*s)) ++s;
        if (*s == '<' || !*s) { *bad = 1; break; }
        const char *eol = strchr(s, '\n');
        size_t len = eol ? (size_t)(eol - s) : strlen(s);
        while (len > 0 && isspace((unsigned char)s[len - 1])) --len;
        if (len == 5 && strncmp(s, "Alpha", 5) == 0) spin[i] = AIM_SPIN_ALPHA;
        else if (len == 4 && strncmp(s, "Beta", 4) == 0) spin[i] = AIM_SPIN_BETA;
        else if (!(len == 14 && strncmp(s, "Alpha and Beta", 14) == 0)) { *bad = 1; break; }
        s = eol ? eol + 1 : s + len;
    }
    if (!*bad && s && n_listed <= n_mo && !aim_expect(&s, "</Molecular Orbital Spin Types>")) *bad = 1;

    const char *pa = aim_find_xml_tag(buf, "<Number of Alpha Electrons>");
    const char *pb = aim_find_xml_tag(buf, "<Number of Beta Electrons>");
    if (!*bad && pa && pb) {
        long left_a = strtol(pa, NULL, 10), left_b = strtol(pb, NULL, 10), n_open = 0;
        for (int32_t i = 0; i < n_mo; ++i) {
            int one = fabs(occ[i] - 1.0) <= AIM_OCC_TOL;
            int two = fabs(occ[i] - 2.0) <= AIM_OCC_TOL;
            if (two) { --left_a; --left_b; }
            else if (one && spin[i] == AIM_SPIN_ALPHA) --left_a;
            else if (one && spin[i] == AIM_SPIN_BETA) --left_b;
            else if (one) ++n_open;
        }
        int fill = 0;
        if (n_open > 0 && left_a == n_open && left_b == 0) fill = AIM_SPIN_ALPHA;
        if (n_open > 0 && left_b == n_open && left_a == 0) fill = AIM_SPIN_BETA;
        for (int32_t i = 0; fill && i < n_mo; ++i) {
            if (spin[i] == AIM_SPIN_ANY && fabs(occ[i] - 1.0) <= AIM_OCC_TOL) spin[i] = (uint8_t)fill;
        }
        /* orbitals of known spin and integer occupation must add up to the stated counts */
        long na = 0, nb = 0;
        int labelled = 0, decided = 1;
        for (int32_t i = 0; i < n_mo; ++i) {
            labelled |= spin[i] != AIM_SPIN_ANY;
            if (fabs(occ[i] - 2.0) <= AIM_OCC_TOL) { ++na; ++nb; }
            else if (fabs(occ[i] - 1.0) <= AIM_OCC_TOL && spin[i] == AIM_SPIN_ALPHA) ++na;
            else if (fabs(occ[i] - 1.0) <= AIM_OCC_TOL && spin[i] == AIM_SPIN_BETA) ++nb;
            else if (fabs(occ[i]) > AIM_OCC_TOL) decided = 0;
        }
        if (labelled && decided && (na != strtol(pa, NULL, 10) || nb != strtol(pb, NULL, 10))) *bad = 1;
    }
    for (int32_t i = 0; !*bad && i < n_mo; ++i) {
        if (spin[i] != AIM_SPIN_ANY) return spin;
    }
    free(spin);
    return NULL;
}

typedef struct {
    int64_t state_id;
    int32_t wfx_state;
    aim_rdm_record rank2;
} aim_wfx_primary_hf_pair_binding;

/* 1 when the record names a species other than the electrons on every axis: the pair data of a quantum species of a multicomponent
 * state (two positrons, say), which say nothing of the electrons and do not make their record ambiguous */
static int aim_wfx_record_is_of_other_species(const aim_rdm_archive *archive, int64_t record_id)
{
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK || record.record_id != record_id) continue;
        if (record.n_axes == 0u || !record.species_by_axis) return 0;
        for (size_t axis = 0u; axis < record.n_axes; ++axis)
            if (!record.species_by_axis[axis] || strcmp(record.species_by_axis[axis], "electron") == 0) return 0;
        return 1;
    }
    return 0;
}

/* A default primary-orbital load can use an attached HF_DETERMINANT pair only when the archive binds the selected,
 * converged state, primary MO basis, rank-2 record, and legacy active block to the same file-local ordinal. */
static int aim_wfx_primary_hf_pair_binding_read(const aim_wfn *wfn, const char *buf, int32_t n_act,
                                                aim_wfx_primary_hf_pair_binding *binding)
{
    if (!wfn || !buf || !binding || !wfn->rdm_archive || !wfn->no_occ || n_act <= 0 || n_act > wfn->n_no ||
        !wfn->wfx_identity.identity_record_present || !wfn->wfx_identity.selected ||
        !wfn->wfx_identity.solved || !wfn->wfx_identity.converged ||
        wfn->wfx_identity.state_id < 0 || wfn->wfx_identity.wfx_state <= 0 ||
        wfn->wfx_identity.density_kind != AIM_WFX_DEFAULT_ORBITALS ||
        wfn->wfx_state != 0 || wfn->wfx_density_kind != AIM_WFX_DEFAULT_ORBITALS ||
        strstr(buf, "<AIM Pair Density Unavailable>")) return 0;

    memset(binding, 0, sizeof(*binding));
    const aim_rdm_archive *archive = wfn->rdm_archive;
    size_t selected_count = 0u;
    int selected_match = 0;
    for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return 0;
        if (!state.selected) continue;
        ++selected_count;
        selected_match = state.state_id == wfn->wfx_identity.state_id && state.solved && state.converged;
    }
    if (selected_count != 1u || !selected_match) return 0;

    size_t primary_count = 0u, pair_link_count = 0u;
    int primary_match = 0;
    int64_t pair_record_id = -1;
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) return 0;
        if (link.state_id != wfn->wfx_identity.state_id) continue;
        if (strcmp(link.storage, "PRIMARY_ORBITALS") == 0 ||
            strcmp(link.density_kind, "PRIMARY_ORBITALS") == 0) {
            ++primary_count;
            primary_match = link.record_id == -1 && link.rank == 1u &&
                link.wfx_ordinal == wfn->wfx_identity.wfx_state &&
                strcmp(link.density_kind, "PRIMARY_ORBITALS") == 0 &&
                strcmp(link.storage, "PRIMARY_ORBITALS") == 0;
        }
        if (link.rank == 2u && strcmp(link.density_kind, "HF_DETERMINANT") == 0 &&
            !aim_wfx_record_is_of_other_species(archive, link.record_id)) {
            ++pair_link_count;
            if (strcmp(link.storage, "RDM_BLOCK") == 0 && link.record_id >= 0 &&
                link.wfx_ordinal == wfn->wfx_identity.wfx_state) pair_record_id = link.record_id;
        }
    }
    if (primary_count != 1u || !primary_match || pair_link_count != 1u || pair_record_id < 0) return 0;

    const char *basis_id = NULL;
    if (aim_rdm_archive_get_wfx_orbital_basis_id(archive, &basis_id) != AIM_OK || !basis_id ||
        aim_wfx_validate_orbital_basis_binding(buf, archive, basis_id, wfn->wfx_identity.state_id,
                                               wfn->n_no, wfn) != AIM_OK) return 0;

    size_t record_matches = 0u;
    aim_rdm_record pair_record;
    memset(&pair_record, 0, sizeof(pair_record));
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) return 0;
        if (record.record_id != pair_record_id) continue;
        pair_record = record;
        ++record_matches;
    }
    const size_t n = (size_t)wfn->n_no;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / (n * n) || n * n * n * n > SIZE_MAX / sizeof(double)) return 0;
    const size_t n4 = n * n * n * n;
    if (record_matches != 1u || pair_record.bra_state_id != wfn->wfx_identity.state_id ||
        pair_record.ket_state_id != wfn->wfx_identity.state_id || pair_record.rank != 2u ||
        pair_record.n_axes != 4u || pair_record.dimensions == NULL || pair_record.species_by_axis == NULL ||
        pair_record.basis_by_axis == NULL || pair_record.real_values == NULL ||
        !pair_record.density_kind || strcmp(pair_record.density_kind, "HF_DETERMINANT") != 0 ||
        !pair_record.basis_scope || strcmp(pair_record.basis_scope, "full_determinant") != 0 ||
        !pair_record.representation || strcmp(pair_record.representation, "dense_real_row_major") != 0 ||
        !pair_record.normalization || strcmp(pair_record.normalization, "PARTICLE_COUNTING") != 0 ||
        !pair_record.index_convention || strcmp(pair_record.index_convention, AIM_RDM_INDEX_CANONICAL_V1) != 0 ||
        !pair_record.metric_convention ||
        strcmp(pair_record.metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0 ||
        pair_record.value_count != n4 || !pair_record.has_trace || !pair_record.trace_verified ||
        !pair_record.has_expected_trace ||
        fabs(pair_record.trace_real - wfn->nelec * (wfn->nelec - 1.0)) > 1e-8 ||
        fabs(pair_record.expected_trace_real - wfn->nelec * (wfn->nelec - 1.0)) > 1e-8 ||
        fabs(pair_record.trace_imag) > 1e-12 || fabs(pair_record.expected_trace_imag) > 1e-12) return 0;
    for (size_t axis = 0u; axis < 4u; ++axis) {
        if (pair_record.dimensions[axis] != (uint64_t)n ||
            !pair_record.species_by_axis[axis] || strcmp(pair_record.species_by_axis[axis], "electron") != 0 ||
            !pair_record.basis_by_axis[axis] || strcmp(pair_record.basis_by_axis[axis], basis_id) != 0) return 0;
        if (pair_record.spin_component_by_axis && pair_record.spin_component_by_axis[axis]) return 0;
    }
    if (pair_record.imag_values) {
        for (size_t i = 0u; i < n4; ++i) if (pair_record.imag_values[i] != 0.0) return 0;
    }
    for (size_t p = 0u; p < n; ++p) {
        const double occupation = wfn->no_occ[p];
        if (!isfinite(occupation)) return 0;
        const double integer_occupation = round(occupation);
        if (integer_occupation < 0.0 || integer_occupation > 2.0 ||
            fabs(occupation - integer_occupation) > AIM_INACTIVE_TOL) return 0;
        for (size_t q = 0u; q < n; ++q) {
            double contraction = 0.0;
            for (size_t r = 0u; r < n; ++r)
                contraction += pair_record.real_values[((p * n + r) * n + q) * n + r];
            const double expected = p == q ? (wfn->nelec - 1.0) * occupation : 0.0;
            if (fabs(contraction - expected) > AIM_RDM2_TRACE_TOL * fmax(1.0, fabs(expected))) return 0;
        }
    }

    size_t coverage_matches = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
        aim_rdm_coverage coverage;
        if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK) return 0;
        if (coverage.state_id != wfn->wfx_identity.state_id || coverage.rank != 2u ||
            !coverage.density_kind || strcmp(coverage.density_kind, "HF_DETERMINANT") != 0) continue;
        if (coverage.species_count == 2u && coverage.species_by_leg && coverage.species_by_leg[0] && coverage.species_by_leg[1] &&
            strcmp(coverage.species_by_leg[0], "electron") != 0 && strcmp(coverage.species_by_leg[1], "electron") != 0) continue;
        if (!coverage.status || strcmp(coverage.status, AIM_RDM_COVERAGE_AVAILABLE) != 0 ||
            coverage.species_count != 2u || !coverage.species_by_leg ||
            !coverage.species_by_leg[0] || strcmp(coverage.species_by_leg[0], "electron") != 0 ||
            !coverage.species_by_leg[1] || strcmp(coverage.species_by_leg[1], "electron") != 0) return 0;
        ++coverage_matches;
    }
    if (coverage_matches != 1u) return 0;

    binding->state_id = wfn->wfx_identity.state_id;
    binding->wfx_state = wfn->wfx_identity.wfx_state;
    binding->rank2 = pair_record;
    return 1;
}

static int aim_wfx_primary_hf_pair_values_match(const aim_wfx_primary_hf_pair_binding *binding,
                                                 int32_t n_act, const int32_t *act_idx,
                                                 const double *p2_act)
{
    if (!binding || !act_idx || !p2_act || n_act <= 0 || binding->rank2.rank != 2u) return 0;
    if (!binding->rank2.dimensions || binding->rank2.dimensions[0] > (uint64_t)SIZE_MAX) return 0;
    const size_t n_basis = (size_t)binding->rank2.dimensions[0];
    const size_t active = (size_t)n_act;
    if (n_basis == 0u || active > n_basis || active > SIZE_MAX / active ||
        active * active > SIZE_MAX / (active * active)) return 0;
    for (size_t u = 0u; u < active; ++u) {
        for (size_t v = 0u; v < active; ++v) {
            for (size_t r = 0u; r < active; ++r) {
                for (size_t s = 0u; s < active; ++s) {
                    const size_t chemist = ((u * active + v) * active + r) * active + s;
                    if (act_idx[u] < 0 || act_idx[v] < 0 || act_idx[r] < 0 || act_idx[s] < 0 ||
                        (size_t)act_idx[u] >= n_basis || (size_t)act_idx[v] >= n_basis ||
                        (size_t)act_idx[r] >= n_basis || (size_t)act_idx[s] >= n_basis) return 0;
                    const size_t canonical = (((size_t)act_idx[u] * n_basis + (size_t)act_idx[r]) * n_basis +
                                              (size_t)act_idx[v]) * n_basis + (size_t)act_idx[s];
                    if (binding->rank2.real_values[canonical] != p2_act[chemist]) return 0;
                }
            }
        }
    }
    return 1;
}

/* The <Active 2-RDMs> section: 1 if its unique state-matched tensor is valid, or if an empty active space leaves
 * an already-validated determinant pair density intact; 0 if data are missing, unreadable, ambiguous or inconsistent. */
static int aim_wfx_apply_active_2rdm(aim_wfn *wfn, const char *buf, const double *mo_C_orig,
                                       const double *rdm_override, int32_t wfx_state)
{
    const char *p = aim_find_xml_tag(buf, "<Active 2-RDMs>");
    const char *section_end = p ? strstr(p, "</Active 2-RDMs>") : NULL;
    int32_t n_act = -1, n_mo = wfn->n_no;
    if (!p || !section_end || !aim_read_ints(&p, 1, &n_act) || p > section_end) return 0;
    if (n_act < 0 || n_act > n_mo || n_act > 200) return 0;
    aim_wfx_primary_hf_pair_binding primary_binding;
    memset(&primary_binding, 0, sizeof(primary_binding));
    int32_t selected_wfx_state = wfx_state;
    int primary_pair = n_act > 0 && !rdm_override && selected_wfx_state <= 0 &&
        aim_wfx_primary_hf_pair_binding_read(wfn, buf, n_act, &primary_binding);
    if (primary_pair) selected_wfx_state = primary_binding.wfx_state;
    if (n_act > 0 && (!mo_C_orig || (!rdm_override && !primary_pair) || selected_wfx_state <= 0)) return 0;
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    if (n4 > strlen(buf)) return 0;
    if (n_act == 0) {
        /* There is no active tensor to attach. The loader has already classified the primary or explicitly
         * selected 1-RDM from its occupations; preserve that pair only when it is independently known to be an
         * expectation-value determinant (or an exact pair already installed by another representation). */
        if (!aim_expect(&p, "</Active 2-RDMs>") || wfn->pair_unavailable) return 0;
        if (wfn->nelec > 1.0 + 1e-10)
            return wfn->xc_tier == AIM_XC_HF_EXCHANGE || wfn->xc_tier == AIM_XC_EXACT_2RDM;
        return wfn->xc_tier == AIM_XC_NONE || wfn->xc_tier == AIM_XC_HF_EXCHANGE ||
               wfn->xc_tier == AIM_XC_EXACT_2RDM;
    }
    int32_t *act_idx = (int32_t *)calloc(na, sizeof(int32_t));
    int32_t *is_act  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    int32_t *in_idx  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    double  *d1_act  = (double *)calloc(na * na, sizeof(double));
    double  *p2_act  = (double *)calloc(n4, sizeof(double));
    int ok = act_idx && is_act && in_idx && d1_act && p2_act &&
             aim_read_ints(&p, na, act_idx) && p <= section_end;
    for (int32_t u = 0; ok && u < n_act; ++u) {
        int32_t id = --act_idx[u];
        ok = id >= 0 && id < n_mo && !is_act[id];
        if (ok) is_act[id] = 1;
    }
    const char block_open[] = "<2RDM Block>";
    const char block_close[] = "</2RDM Block>";
    const char *selected_values = NULL, *selected_close = NULL;
    int duplicate_match = 0;
    const char *scan = p;
    while (ok) {
        const char *open = strstr(scan, block_open);
        if (!open || open >= section_end) break;
        const char *header = open + sizeof(block_open) - 1;
        const char *close = strstr(header, block_close);
        const char *next = strstr(header, block_open);
        if (!close || close >= section_end || (next && next < close)) {
            ok = 0;
            break;
        }
        const char *values = header;
        int32_t state = 0;
        if (!aim_read_ints(&values, 1, &state) || state <= 0 || values > close) {
            ok = 0;
            break;
        }
        const char *tensor_values = values;
        if (
            !aim_read_reals(&values, n4, p2_act) || values > close ||
            !aim_expect(&values, block_close) || values != close + sizeof(block_close) - 1) {
            ok = 0;
            break;
        }
        if (state == selected_wfx_state) {
            if (selected_values) duplicate_match = 1;
            else {
                selected_values = tensor_values;
                selected_close = close;
            }
        }
        scan = close + sizeof(block_close) - 1;
    }
    ok = ok && selected_values && !duplicate_match;
    if (ok) {
        /* Re-read the unique matching block after validating all records with the shared scratch tensor. */
        const char *values = selected_values;
        if (!aim_read_reals(&values, n4, p2_act) || values > selected_close ||
            !aim_expect(&values, block_close) || values != selected_close + sizeof(block_close) - 1) ok = 0;
    }
    if (ok && primary_pair)
        ok = aim_wfx_primary_hf_pair_values_match(&primary_binding, n_act, act_idx, p2_act);
    /* every other orbital is doubly occupied or empty */
    int32_t n_inact = 0;
    for (int32_t im = 0; ok && im < n_mo; ++im) {
        if (is_act[im]) continue;
        double occ = rdm_override ? rdm_override[(size_t)im * n_mo + im] : wfn->no_occ[im];
        if (fabs(occ - 2.0) <= AIM_INACTIVE_TOL) in_idx[n_inact++] = im;
        else ok = fabs(occ) <= AIM_INACTIVE_TOL;
    }
    if (ok) {
        for (int32_t u = 0; u < n_act; ++u) {
            for (int32_t v = 0; v < n_act; ++v) {
                d1_act[u * n_act + v] = rdm_override ? rdm_override[(size_t)act_idx[u] * n_mo + act_idx[v]]
                                                     : ((u == v) ? wfn->no_occ[act_idx[u]] : 0.0);
            }
        }
        ok = aim_wfn_set_active_2rdm(wfn, n_inact, in_idx, n_act, act_idx, mo_C_orig, d1_act, p2_act) == AIM_OK;
    }
    free(act_idx); free(is_act); free(in_idx); free(d1_act); free(p2_act);
    return ok;
}

/* Rehydrate an exact full real scalar pair only when its selected state, full 1-/2-RDMs, and primary orbital map
 * establish the same orthonormal spatial basis. A determinant failure alone is not a refusal: the supplied exact pair
 * may be what resolves it. Explicit host unavailability and relaxed response densities remain authoritative. */
static int aim_wfx_apply_exact_real_scalar_pair_archive(aim_wfn *wfn, const char *buf)
{
    static const char density_kind[] = "CI_UNRELAXED";
    static const char source_order[] = "chemist_spin_summed_spatial_pqrs.v1";
    static const uint64_t source_axis_permutation[4] = {0u, 2u, 1u, 3u};
    if (!wfn || !buf || !wfn->rdm_archive || wfn->wfx_is_spinor || wfn->n_no <= 0 || !wfn->no_C ||
        aim_wfx_density_kind_has_no_pair_density(wfn->wfx_density_kind) ||
        (wfn->wfx_identity.identity_record_present &&
         aim_wfx_density_kind_has_no_pair_density(wfn->wfx_identity.density_kind)) ||
        strstr(buf, "<AIM Pair Density Unavailable>")) return 0;
    if (wfn->mo_C_im) {
        if (wfn->nao <= 0 || (size_t)wfn->n_no > SIZE_MAX / (size_t)wfn->nao) return 0;
        size_t coefficient_count = (size_t)wfn->n_no * (size_t)wfn->nao;
        for (size_t i = 0u; i < coefficient_count; ++i)
            if (wfn->mo_C_im[i] != 0.0) return 0;
    }
    if (wfn->xc_tier == AIM_XC_EXACT_2RDM && !wfn->pair_unavailable) return 1;
    const aim_rdm_archive *archive = wfn->rdm_archive;
    const char *orbital_basis_id = NULL;
    if (aim_rdm_archive_get_wfx_orbital_basis_id(archive, &orbital_basis_id) != AIM_OK || !orbital_basis_id)
        return 0;
    aim_rdm_state selected = {0};
    size_t n_selected = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return 0;
        if (!state.selected) continue;
        selected = state;
        ++n_selected;
    }
    if (n_selected != 1u || !selected.solved || !selected.converged ||
        (wfn->wfx_identity.identity_record_present && wfn->wfx_identity.state_id != selected.state_id)) return 0;
    size_t primary_links = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) return 0;
        if (link.state_id == selected.state_id && link.record_id == -1 && link.rank == 1u &&
            link.wfx_ordinal == 1 && strcmp(link.density_kind, "PRIMARY_ORBITALS") == 0 &&
            strcmp(link.storage, "PRIMARY_ORBITALS") == 0) ++primary_links;
    }
    if (primary_links != 1u) return 0;
    size_t root_basis_maps = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_basis_map_count(archive); ++i) {
        aim_rdm_basis_map map;
        if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK) return 0;
        if (strcmp(map.basis_id, orbital_basis_id) != 0) continue;
        if (map.state_id >= 0 && map.state_id != selected.state_id) return 0;
        ++root_basis_maps;
    }
    if (root_basis_maps != 1u) return 0;
    if (aim_wfx_validate_orbital_basis_binding(buf, archive, orbital_basis_id,
                                               selected.state_id, wfn->n_no, wfn) != AIM_OK) return 0;
    aim_rdm_record record1, record2;
    memset(&record1, 0, sizeof(record1));
    memset(&record2, 0, sizeof(record2));
    int32_t found1 = 0, found2 = 0;
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) return 0;
        if (record.bra_state_id != selected.state_id || record.ket_state_id != selected.state_id ||
            strcmp(record.density_kind, density_kind) != 0 || strcmp(record.basis_scope, "full") != 0) continue;
        if (record.rank == 1u) {
            if (found1) return 0;
            record1 = record;
            found1 = 1;
        } else if (record.rank == 2u) {
            if (found2) return 0;
            record2 = record;
            found2 = 1;
        }
    }
    if (!found1 || !found2 || record1.n_axes != 2u || record2.n_axes != 4u ||
        strcmp(record1.representation, "real_spin_summed_spatial") != 0 ||
        strcmp(record2.representation, "real_spin_summed_spatial") != 0 ||
        strcmp(record1.normalization, "particle_number") != 0 ||
        strcmp(record2.normalization, "particle_number") != 0 ||
        strcmp(record1.index_convention, AIM_RDM_INDEX_CANONICAL_V1) != 0 ||
        strcmp(record2.index_convention, AIM_RDM_INDEX_CANONICAL_V1) != 0 ||
        strcmp(record1.metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0 ||
        strcmp(record2.metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0 ||
        !record1.has_trace || !record2.has_trace || !record1.trace_verified || !record2.trace_verified ||
        !record1.has_expected_trace || !record2.has_expected_trace ||
        !record2.source_index_convention || strcmp(record2.source_index_convention, source_order) != 0 ||
        !record2.source_axis_permutation ||
        memcmp(record2.source_axis_permutation, source_axis_permutation, sizeof(source_axis_permutation)) != 0)
        return 0;
    const size_t n = (size_t)wfn->n_no;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / (n * n) || n * n * n * n > SIZE_MAX / sizeof(double)) return 0;
    const size_t n2 = n * n, n4 = n2 * n2;
    if (record1.value_count != n2 || record2.value_count != n4) return 0;
    if (fabs(record1.trace_real - wfn->nelec) > 1e-8 ||
        fabs(record1.expected_trace_real - wfn->nelec) > 1e-8 ||
        fabs(record2.trace_real - wfn->nelec * (wfn->nelec - 1.0)) > 1e-8 ||
        fabs(record2.expected_trace_real - wfn->nelec * (wfn->nelec - 1.0)) > 1e-8) return 0;
    int coverage1 = 0, coverage2 = 0;
    for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
        aim_rdm_coverage coverage;
        if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK) return 0;
        if (coverage.state_id != selected.state_id || strcmp(coverage.density_kind, density_kind) != 0 ||
            strcmp(coverage.status, AIM_RDM_COVERAGE_AVAILABLE) != 0) continue;
        if (coverage.species_count == 1u && coverage.species_by_leg &&
            strcmp(coverage.species_by_leg[0], "electron") == 0 && coverage.rank == 1u) coverage1 = 1;
        if (coverage.species_count == 2u && coverage.species_by_leg &&
            strcmp(coverage.species_by_leg[0], "electron") == 0 &&
            strcmp(coverage.species_by_leg[1], "electron") == 0 && coverage.rank == 2u) coverage2 = 1;
    }
    if (!coverage1 || !coverage2) return 0;
    for (size_t axis = 0u; axis < 2u; ++axis) {
        if (record1.dimensions[axis] != (uint64_t)n ||
            strcmp(record1.species_by_axis[axis], "electron") != 0 ||
            strcmp(record1.basis_by_axis[axis], orbital_basis_id) != 0) return 0;
    }
    for (size_t axis = 0u; axis < 4u; ++axis) {
        if (record2.dimensions[axis] != (uint64_t)n ||
            strcmp(record2.species_by_axis[axis], "electron") != 0 ||
            strcmp(record2.basis_by_axis[axis], orbital_basis_id) != 0) return 0;
    }
    for (size_t p = 0u; p < n; ++p) {
        for (size_t q = 0u; q < n; ++q) {
            double expected = p == q ? wfn->no_occ[p] : 0.0;
            if (fabs(record1.real_values[p * n + q] - expected) > 1e-8 ||
                fabs(record1.real_values[p * n + q] - record1.real_values[q * n + p]) > 1e-8) return 0;
        }
    }
    if (record1.imag_values || record2.imag_values) {
        for (size_t i = 0u; record1.imag_values && i < n2; ++i)
            if (record1.imag_values[i] != 0.0) return 0;
        for (size_t i = 0u; record2.imag_values && i < n4; ++i)
            if (record2.imag_values[i] != 0.0) return 0;
    }
    double *g2_chemist = (double *)malloc(n4 * sizeof(*g2_chemist));
    if (!g2_chemist) return 0;
    for (size_t p = 0u; p < n; ++p)
        for (size_t q = 0u; q < n; ++q)
            for (size_t r = 0u; r < n; ++r)
                for (size_t s = 0u; s < n; ++s) {
                    size_t chemist = ((p * n + q) * n + r) * n + s;
                    size_t canonical = ((p * n + r) * n + q) * n + s;
                    g2_chemist[chemist] = record2.real_values[canonical];
                }
    int32_t status = aim_wfn_set_active_2rdm(wfn, 0, NULL, wfn->n_no, NULL,
                                             wfn->no_C, record1.real_values, g2_chemist);
    free(g2_chemist);
    if (status != AIM_OK) {
        aim_wfn_mark_pair_unavailable_reason(wfn, "exact_rdm_archive_not_rehydratable");
        return 0;
    }
    return 1;
}

/* The .wfn is read by position: the header gives the counts, then the atom lines, the CENTRE ASSIGNMENTS, the TYPE
 * ASSIGNMENTS and the EXPONENTS follow in that order. A line that is repeated, missing or out of place would shift
 * everything after it and the file would load as another molecule (two atoms at the origin, the centres of the wrong
 * primitives). The reader therefore checks that every section holds exactly the values the header counts, on lines that
 * belong to it, with nothing left over on the last one, and that the keyword of the next section follows. */

/* Whether the line at p opens with keyword (p may be NULL: no more lines) */
static int aim_wfn_line_opens(const char *p, const char *keyword)
{
    return p && strncmp(p, keyword, strlen(keyword)) == 0;
}

/* Whether only white space is left from p to the end of its line (eol, or the end of the buffer when eol is NULL) */
static int aim_wfn_rest_blank(const char *p, const char *eol)
{
    for (; eol ? p < eol : *p != '\0'; ++p)
        if (!isspace((unsigned char)*p)) return 0;
    return 1;
}

/* k of the "(CENTRE k)" label of a classic atom line, 0 when the label is not there before close */
static long aim_wfn_atom_label(const char *line, const char *close)
{
    const char *label = strstr(line, "(CENTRE");
    if (!label) label = strstr(line, "(CENTER");
    return (label && label < close) ? strtol(label + 7, NULL, 10) : 0;
}

/* The first line that breaks the layout is the one to report: an earlier mark stays, else `at` is marked, or the end of
 * the buffer when the line is missing altogether. The first mark sets aim_last_error_detail to "wfn line N: what", with
 * N the line of the mark counted from buf, and the file is refused with AIM_ERR_PARSE, as it is for every mark. */
static const char *aim_wfn_mark_bad(const char *bad, const char *at, const char *buf, const char *what)
{
    if (bad) return bad;
    const char *where = at ? at : buf + strlen(buf);
    long line = 1;
    for (const char *p = buf; p < where; ++p)
        if (*p == '\n') ++line;
    aim_error_detail_set("wfn line %ld: %s", line, what);
    return where;
}

/* Parse classic fixed-column .wfn and arbitrary-width free-form Wide-WFN */
static aim_wfn *aim_parse_wfn_or_wide(
    const char *buf,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    aim_error_detail_clear(); /* the detail of a refusal below is this file's, and a file that loads leaves none */
    int is_wide = (strncmp(buf, "WIDE WFN", 8) == 0 || strstr(buf, "WIDE_WFN") != NULL);
    const char *line2 = strchr(buf, '\n');
    if (!line2) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    ++line2;
    /* The historical AIMPAC HCO2 example carries a mail envelope before the
     * WFN title. Ignore that envelope only when it contains a Gaussian header. */
    if (strncmp(buf, "From ", 5) == 0 && strncmp(line2, "Received:", 9) == 0) {
        const char *start = line2;
        line2 = NULL;
        for (const char *next; start; start = next ? next + 1 : NULL) {
            next = strchr(start, '\n');
            const char *p = start;
            while (*p == ' ' || *p == '\t') ++p;
            if (!next || strncmp(p, "GAUSSIAN", 8) != 0 ||
                !isspace((unsigned char)p[8])) continue;
            const char *orbitals = strstr(p, "MOL ORBITALS");
            const char *primitives = orbitals ? strstr(orbitals, "PRIMITIVES") : NULL;
            const char *nuclei = primitives ? strstr(primitives, "NUCLEI") : NULL;
            if (nuclei && nuclei < next) {
                if (line2) {
                    if (status_out) *status_out = AIM_ERR_PARSE;
                    return NULL;
                }
                line2 = p;
            }
        }
        if (!line2) {
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
    }

    /* Extract the 3 header integers (n_mo, n_prims, n_atoms) cleanly from line 2 regardless of width! */
    int32_t hdr_ints[3] = {0, 0, 0};
    int n_hdr = 0;
    const char *p = line2;
    while (*p && *p != '\n' && n_hdr < 3) {
        if (isdigit((unsigned char)*p)) {
            if (!aim_read_ints(&p, 1, &hdr_ints[n_hdr])) break;
            ++n_hdr;
        } else {
            ++p;
        }
    }
    int32_t n_mo = hdr_ints[0], n_prims = hdr_ints[1], n_atoms = hdr_ints[2];
    if (!aim_counts_ok(n_atoms, n_prims, n_mo, strlen(buf))) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    if (n_prims > 999 || n_atoms > 999) is_wide = 1;
    if (format_out) *format_out = is_wide ? AIM_FMT_WIDE_WFN : AIM_FMT_WFN_CLASSIC;

    double  *Z     = (double *)calloc((size_t)n_atoms, sizeof(double));
    double  *xyz   = (double *)calloc((size_t)(n_atoms * 3), sizeof(double));
    int32_t *p_ctr = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *p_typ = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    double  *p_exp = (double *)calloc((size_t)n_prims, sizeof(double));
    double  *occ   = (double *)calloc((size_t)n_mo, sizeof(double));
    double  *mo_C  = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
    if (!Z || !xyz || !p_ctr || !p_typ || !p_exp || !occ || !mo_C) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }

    const char *cur = strchr(line2, '\n');
    if (cur) ++cur;
    const char *layout_bad = NULL; /* start of the first line that breaks the positional layout, NULL while it holds */

    /* Read n_atoms nuclear coordinate + CHARGE lines */
    for (int32_t a = 0; a < n_atoms && cur; ++a) {
        const char *eol = strchr(cur, '\n');
        size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
        char lbuf[512];
        if (len >= sizeof(lbuf)) len = sizeof(lbuf) - 1;
        memcpy(lbuf, cur, len);
        lbuf[len] = '\0';

        const char *lp = strchr(lbuf, ')');
        if (!lp) {
            /* Wide-WFN free-form atom line: Symbol Index X Y Z Charge */
            lp = lbuf;
            while (*lp && isspace((unsigned char)*lp)) ++lp;
            while (*lp && !isspace((unsigned char)*lp)) ++lp;
            char *ep = NULL;
            (void)strtol(lp, &ep, 10);
            xyz[3 * a + 0] = aim_strtod_fortran(ep, &ep);
            xyz[3 * a + 1] = aim_strtod_fortran(ep, &ep);
            xyz[3 * a + 2] = aim_strtod_fortran(ep, &ep);
            const char *chg = strstr(ep, "=");
            Z[a] = chg ? aim_strtod_fortran(chg + 1, &ep) : aim_strtod_fortran(ep, &ep);
        } else {
            /* "(CENTRE k)" is the position of the atom in the list: a repeated line repeats its k */
            if (aim_wfn_atom_label(lbuf, lp) != (long)a + 1)
                layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf,
                                              "the atom line is not labelled (CENTRE k) with k its position in the list");
            char *ep = (char *)(lp + 1);
            xyz[3 * a + 0] = aim_strtod_fortran(ep, &ep);
            xyz[3 * a + 1] = aim_strtod_fortran(ep, &ep);
            xyz[3 * a + 2] = aim_strtod_fortran(ep, &ep);
            const char *chg = strstr(ep, "=");
            const char *value = chg ? chg + 1 : NULL; /* the text after the "=", past its white space */
            while (value && isspace((unsigned char)*value)) ++value;
            Z[a] = chg ? aim_strtod_fortran(chg + 1, &ep) : 0.0;
            /* the charge is part of a classic atom line, "CHARGE = q": none is assumed when the "=" is missing or no
             * number follows it */
            if (!chg || ep == value) layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf, "the atom line has no CHARGE = q");
        }
        cur = eol ? (eol + 1) : NULL;
    }
    /* exactly n_atoms atom lines: the next line opens the centre assignments (this also covers a free-form atom line,
     * which has no label to compare) */
    if (!aim_wfn_line_opens(cur, "CENTRE ASSIGNMENTS") && !aim_wfn_line_opens(cur, "CENTER ASSIGNMENTS"))
        layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf,
                                      "CENTRE ASSIGNMENTS does not follow the atom lines (the header gives another number of atoms)");

    /* Read CENTRE ASSIGNMENTS (supports both 20I3 fixed-column and free-form Wide-WFN) */
    int32_t n_c_read = 0;
    while (cur && n_c_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "CENTRE ASSIGNMENTS", 18) == 0 || strncmp(cur, "CENTER ASSIGNMENTS", 18) == 0) {
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
            const char *rest = s; /* where the reading of this line stopped */
            if (!is_wide) {
                /* Classic 20I3 fixed-width columns (handles touching 3-digit ints like 100101) */
                while (s < (eol ? eol : s + strlen(s)) && n_c_read < n_prims) {
                    if ((eol ? (size_t)(eol - s) : strlen(s)) < 3) break;
                    char f3[4] = {s[0], s[1], s[2], '\0'};
                    if (f3[0] != ' ' || f3[1] != ' ' || f3[2] != ' ') {
                        p_ctr[n_c_read++] = (int32_t)strtol(f3, NULL, 10) - 1;
                    }
                    s += 3;
                }
                rest = s;
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_c_read < n_prims) {
                    while ((!eol || ep < eol) && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_ctr[n_c_read++] = (v > 0 && v <= n_atoms) ? (int32_t)v - 1 : -1;
                }
                rest = ep;
            }
            /* the n_prims-th value ends the section: nothing may follow it on its line */
            if (n_c_read == n_prims && !aim_wfn_rest_blank(rest, eol))
                layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf, "a value follows the last centre assignment");
        } else {
            /* a line of another kind inside the section */
            layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf,
                                          "a line of another kind inside CENTRE ASSIGNMENTS (fewer values than primitives)");
        }
        cur = eol ? (eol + 1) : NULL;
    }
    if (n_c_read == n_prims && !aim_wfn_line_opens(cur, "TYPE ASSIGNMENTS"))
        layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf, "TYPE ASSIGNMENTS does not follow the centre assignments");

    /* Read TYPE ASSIGNMENTS */
    int32_t n_t_read = 0;
    while (cur && n_t_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "TYPE ASSIGNMENTS", 16) == 0) {
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
            const char *rest = s;
            if (!is_wide) {
                while (s < (eol ? eol : s + strlen(s)) && n_t_read < n_prims) {
                    if ((eol ? (size_t)(eol - s) : strlen(s)) < 3) break;
                    char f3[4] = {s[0], s[1], s[2], '\0'};
                    if (f3[0] != ' ' || f3[1] != ' ' || f3[2] != ' ') {
                        p_typ[n_t_read++] = (int32_t)strtol(f3, NULL, 10);
                    }
                    s += 3;
                }
                rest = s;
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_t_read < n_prims) {
                    while ((!eol || ep < eol) && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_typ[n_t_read++] = (v > 0 && v <= AIM_KEITH_MAX_WFX_TYPE) ? (int32_t)v : 0;
                }
                rest = ep;
            }
            if (n_t_read == n_prims && !aim_wfn_rest_blank(rest, eol))
                layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf, "a value follows the last type assignment");
        } else {
            layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf,
                                          "a line of another kind inside TYPE ASSIGNMENTS (fewer values than primitives)");
        }
        cur = eol ? (eol + 1) : NULL;
    }
    if (n_t_read == n_prims && !aim_wfn_line_opens(cur, "EXPONENTS"))
        layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf, "EXPONENTS does not follow the type assignments");

    /* Read EXPONENTS */
    int32_t n_e_read = 0;
    while (cur && n_e_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        const char *s = (strncmp(cur, "EXPONENTS", 9) == 0) ? (cur + 9) : cur;
        char *ep = (char *)s;
        const int32_t n_before = n_e_read;
        while ((!eol || ep < eol) && n_e_read < n_prims) {
            while ((!eol || ep < eol) && isspace((unsigned char)*ep)) ++ep;
            if (eol && ep >= eol) break;
            char *next_ep = NULL;
            double val = aim_strtod_fortran(ep, &next_ep);
            if (next_ep == ep) break;
            p_exp[n_e_read++] = val;
            ep = next_ep;
        }
        /* a line that gives no value is not part of the section; the n_prims-th value ends it */
        if (n_e_read == n_before || (n_e_read == n_prims && !aim_wfn_rest_blank(ep, eol)))
            layout_bad = aim_wfn_mark_bad(layout_bad, cur, buf,
                                          "an EXPONENTS line that gives no value, or text after the last exponent");
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read n_mo MO blocks, each complete, then END DATA */
    int complete = n_c_read == n_prims && n_t_read == n_prims && n_e_read == n_prims && cur != NULL && !layout_bad;
    complete = complete && aim_coords_ok(xyz, 3 * (size_t)n_atoms);
    for (int32_t ip = 0; ip < n_prims; ++ip) complete = complete && aim_alpha_ok(p_exp[ip]);
    for (int32_t im = 0; complete && im < n_mo; ++im) {
        while (*cur && isspace((unsigned char)*cur)) ++cur;
        const char *eol = strchr(cur, '\n');
        const char *occ_kw = strstr(cur, "OCC NO =");
        if (!occ_kw || (eol && occ_kw > eol)) occ_kw = strstr(cur, "OCC=");
        complete = eol && strncmp(cur, "MO", 2) == 0 && occ_kw && occ_kw < eol;
        if (!complete) break;
        const char *v = strchr(occ_kw, '=') + 1;
        complete = aim_read_reals(&v, 1, &occ[im]) && v <= eol;
        cur = eol + 1;
        complete = complete && aim_read_reals(&cur, (size_t)n_prims, mo_C + (size_t)im * n_prims);
        while (complete && (*cur == ' ' || *cur == '\t' || *cur == '\r')) ++cur;
        complete = complete && (*cur == '\n' || !*cur); /* no coefficients beyond the count */
    }
    complete = complete && aim_expect(&cur, "END DATA");
    if (!complete) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    int withheld = strstr(cur, "AIM PAIR_DENSITY UNAVAILABLE") != NULL;

    aim_wfn *wfn = aim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, NULL, p_exp,
        n_mo, occ, mo_C, NULL, NULL, 1, NULL, ortho_err_out, perm_repaired_out, status_out);
    free(p_ctr); free(p_typ); free(p_exp);
    if (wfn && withheld && wfn->nelec > 1.0 + 1e-10) {
        wfn->no_exchange = 1;
        aim_wfn_mark_pair_unavailable(wfn);
    }
    return wfn;
}


AIM_INTERNAL aim_em_target aim_wfx_bind_wfn_em(aim_wfn *wfn)
{
    aim_em_target tgt = {0};
    tgt.efield = wfn->ext_efield;
    tgt.bfield = wfn->ext_bfield;
    tgt.gauge_origin = wfn->em_gauge_origin;
    tgt.has_gauge_origin = &wfn->em_has_gauge_origin;
    tgt.vec_potential = wfn->em_vec_potential;
    tgt.has_vec_potential = &wfn->em_has_vec_potential;
    tgt.london_giao = &wfn->em_london_giao;
    tgt.time_au = &wfn->em_time_au;
    tgt.time_step_index = &wfn->em_time_step_index;
    tgt.has_ext_field_frame = &wfn->has_ext_field_frame;
    tgt.n_pulse_modes = &wfn->em_n_pulse_modes;
    tgt.pulse_modes = &wfn->em_pulse_modes;
    tgt.n_freq1 = &wfn->n_freq1;
    tgt.freq1_blocks = &wfn->freq1_blocks;
    tgt.n_freq2 = &wfn->n_freq2;
    tgt.freq2_blocks = &wfn->freq2_blocks;
    tgt.nuclear_vel = &wfn->nuclear_vel;
    tgt.n_atoms = wfn->n_atoms;
    return tgt;
}

AIM_INTERNAL aim_em_target aim_wfx_bind_4c_em(aim_wfx_4c_density *density)
{
    aim_em_target tgt = {0};
    tgt.efield = density->em_efield;
    tgt.bfield = density->em_bfield;
    tgt.gauge_origin = density->em_gauge_origin;
    tgt.has_gauge_origin = &density->em_has_gauge_origin;
    tgt.vec_potential = density->em_vec_potential;
    tgt.has_vec_potential = &density->em_has_vec_potential;
    tgt.london_giao = &density->em_london_giao;
    tgt.time_au = &density->em_time_au;
    tgt.time_step_index = &density->em_time_step_index;
    tgt.has_ext_field_frame = &density->em_has_field_frame;
    tgt.n_pulse_modes = &density->em_n_pulse_modes;
    tgt.pulse_modes = &density->em_pulse_modes;
    tgt.n_freq1 = &density->n_freq1;
    tgt.freq1_blocks = &density->freq1_blocks;
    tgt.n_freq2 = &density->n_freq2;
    tgt.freq2_blocks = &density->freq2_blocks;
    tgt.nuclear_vel = &density->nuclear_vel;
    tgt.n_atoms = density->n_atoms;
    return tgt;
}

static int32_t aim_wfx_apply_basis_shell_archive(aim_wfn *wfn, const char *buf)
{
    static const char *const suffixes[5] = {
        "Record Count", "Records", "Primitive Offsets", "Primitive Exponents", "Contraction Coefficients"};
    static const char *const prefixes[2] = {"AIM Basis Shell", "AIM Large Basis Shell"};
    char tags[2][5][128];
    int selected = -1;
    for (int pfx = 0; pfx < 2; ++pfx) {
        int fields = 0;
        for (size_t i = 0; i < 5u; ++i) {
            int n = snprintf(tags[pfx][i], sizeof(tags[pfx][i]), "%s %s", prefixes[pfx], suffixes[i]);
            char open[144];
            if (n < 0 || (size_t)n >= sizeof(tags[pfx][i])) return AIM_ERR_RANGE;
            n = snprintf(open, sizeof(open), "<%s>", tags[pfx][i]);
            if (n < 0 || (size_t)n >= sizeof(open)) return AIM_ERR_RANGE;
            const char *cursor = buf;
            int occurrences = 0;
            while ((cursor = strstr(cursor, open)) != NULL) {
                ++occurrences;
                cursor += strlen(open);
            }
            if (occurrences > 1) return AIM_ERR_PARSE;
            if (occurrences == 1) ++fields;
        }
        if (fields != 0) {
            if (fields != 5 || selected >= 0) return AIM_ERR_PARSE;
            selected = pfx;
        }
    }
    if (selected < 0) {
        wfn->wfx_basis_archive_missing = 1;
        return AIM_OK;
    }
    if (!strstr(buf, "<AIM Extended WFX Version>") &&
        !strstr(buf, "<PGA Extended WFX Version>")) return AIM_ERR_PARSE;

    char open[5][144], close[5][144];
    for (size_t i = 0; i < 5u; ++i) {
        int no = snprintf(open[i], sizeof(open[i]), "<%s>", tags[selected][i]);
        int nc = snprintf(close[i], sizeof(close[i]), "</%s>", tags[selected][i]);
        if (no < 0 || (size_t)no >= sizeof(open[i]) || nc < 0 || (size_t)nc >= sizeof(close[i]))
            return AIM_ERR_RANGE;
    }
    int32_t n_shells = 0;
    if (!aim_block_ints(buf, open[0], close[0], 1, &n_shells) ||
        n_shells <= 0 || n_shells > AIM_MAX_SQUARE) return AIM_ERR_PARSE;
    size_t ns = (size_t)n_shells;
    if (ns > SIZE_MAX / (6u * sizeof(int32_t)) || ns + 1u > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    int32_t *records = (int32_t *)calloc(6u * ns, sizeof(*records));
    int32_t *offsets = (int32_t *)calloc(ns + 1u, sizeof(*offsets));
    if (!records || !offsets) { free(records); free(offsets); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    if (!aim_block_ints(buf, open[1], close[1], 6u * ns, records) ||
        !aim_block_ints(buf, open[2], close[2], ns + 1u, offsets)) {
        rc = AIM_ERR_PARSE;
    }
    int32_t n_primitives = (rc == AIM_OK) ? offsets[n_shells] : 0;
    if (rc == AIM_OK && (n_primitives <= 0 || offsets[0] != 0)) rc = AIM_ERR_PARSE;
    int32_t *center = NULL, *l = NULL, *cart = NULL, *group = NULL, *normalized = NULL;
    double *exponents = NULL, *coefficients = NULL;
    if (rc == AIM_OK) {
        size_t np = (size_t)n_primitives;
        if (np > SIZE_MAX / sizeof(double)) rc = AIM_ERR_RANGE;
    }
    if (rc == AIM_OK) {
        size_t np = (size_t)n_primitives;
        center = (int32_t *)calloc(ns, sizeof(*center));
        l = (int32_t *)calloc(ns, sizeof(*l));
        cart = (int32_t *)calloc(ns, sizeof(*cart));
        group = (int32_t *)calloc(ns, sizeof(*group));
        normalized = (int32_t *)calloc(ns, sizeof(*normalized));
        exponents = (double *)calloc(np, sizeof(*exponents));
        coefficients = (double *)calloc(np, sizeof(*coefficients));
        if (!center || !l || !cart || !group || !normalized || !exponents || !coefficients) rc = AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; rc == AIM_OK && i < n_shells; ++i) {
        int32_t *r = records + 6u * (size_t)i;
        if (offsets[i] < 0 || offsets[i + 1] <= offsets[i] || offsets[i + 1] > n_primitives ||
            r[0] <= 0 || r[0] > wfn->n_atoms || r[3] < 0 ||
            r[5] != offsets[i + 1] - offsets[i]) {
            rc = AIM_ERR_PARSE;
            break;
        }
        center[i] = r[0] - 1;
        l[i] = r[1];
        cart[i] = r[2];
        group[i] = r[3];
        normalized[i] = r[4];
    }
    if (rc == AIM_OK &&
        (!aim_block_reals(buf, open[3], close[3], (size_t)n_primitives, exponents) ||
         !aim_block_reals(buf, open[4], close[4], (size_t)n_primitives, coefficients))) {
        rc = AIM_ERR_PARSE;
    }
    if (rc == AIM_OK) {
        aim_wfn_basis_shells basis = {n_shells, n_primitives, center, l, cart, group, normalized,
                                      offsets, exponents, coefficients};
        rc = aim_wfn_set_basis_shells(wfn, &basis);
        if (rc == AIM_ERR_ARG) rc = AIM_ERR_PARSE;
    }
    free(records); free(offsets); free(center); free(l); free(cart); free(group); free(normalized);
    free(exponents); free(coefficients);
    return rc;
}

AIM_INTERNAL aim_wfn *aim_wfn_load_buffer_selected(
    const char *raw_buf,
    size_t raw_len,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t want_state,
    int32_t want_kind,
    int32_t frame_index,
    aim_wfx_frame_meta *meta_out,
    int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (format_out) *format_out = AIM_FMT_UNKNOWN;
    if (ortho_err_out) *ortho_err_out = 0.0;
    if (perm_repaired_out) *perm_repaired_out = 0;
    if (!raw_buf || raw_len == 0) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    /* Dispatch between XML-like .wfx / AIM-WFX-3.0 and .wfn / Wide-WFN */
    if (!strstr(raw_buf, "<Number of Nuclei>")) {
        if (want_state || frame_index != 0) {
            if (status_out) *status_out = want_state ? AIM_ERR_UNSUPPORTED : AIM_ERR_RANGE;
            return NULL;
        }
        aim_wfn *res = aim_parse_wfn_or_wide(raw_buf, format_out, ortho_err_out, perm_repaired_out, status_out);
        if (res && meta_out) {
            memset(meta_out, 0, sizeof(*meta_out));
        }
        return res;
    }

    if (format_out) {
        if (strstr(raw_buf, "<AIM Extended WFX Version>")) *format_out = AIM_FMT_WFX_3_0;
        else if (strstr(raw_buf, "<PGA Extended WFX Version>")) *format_out = AIM_FMT_PGA_WFX_2_0;
        else *format_out = AIM_FMT_WFX_1_0;
    }

    /* the scalar orbitals of a four-component file are its large component alone */
    if (aim_wfx_is_four_component(raw_buf)) {
        if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
        return NULL;
    }
    if (!aim_wfx_is_complete(raw_buf)) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    char *mat_buf = NULL;
    size_t mat_len = 0;
    const char *buf = raw_buf;
    size_t buf_len = raw_len;
    aim_wfx_frame_meta local_meta = {0};
    int has_frames = aim_wfx_has_frames(raw_buf);
    if (has_frames) {
        int32_t frc = aim_wfx_materialize_frame(raw_buf, raw_len, frame_index, &mat_buf, &mat_len,
                                                  &local_meta, status_out);
        if (frc != AIM_OK) return NULL;
        buf = mat_buf;
        buf_len = mat_len;
        if (!aim_wfx_is_complete(buf)) {
            free(mat_buf);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
    } else if (frame_index != 0) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }

    {
        const int32_t unique_rc = aim_wfx_check_unique_blocks(buf, NULL);
        if (unique_rc != AIM_OK) {
            free(mat_buf);
            if (status_out) *status_out = unique_rc;
            return NULL;
        }
    }

    int has_1rdm_provenance = 0;
    int32_t provenance_state = 0, provenance_kind = AIM_WFX_DEFAULT_ORBITALS;
    int32_t provenance_rc = aim_wfx_parse_1rdm_provenance(
        buf, &has_1rdm_provenance, &provenance_state, &provenance_kind);
    if (provenance_rc != AIM_OK) {
        free(mat_buf);
        if (status_out) *status_out = provenance_rc;
        return NULL;
    }

    int spinor = aim_wfx_is_spinor(buf);
    int32_t image_kind = 0, image_ordinal = 0;
    const int image_rc = spinor ? aim_wfx_declares_spin_free_image(buf, &image_kind, &image_ordinal) : 0;
    if (image_rc < 0) {
        aim_error_detail_set("<AIM Spin-Free Image> must hold one density kind and one positive ordinal, once");
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    int spin_free = spinor && (aim_wfx_is_spin_free(buf) || image_rc == 1);
    double c_light;
    if (aim_wfx_hamiltonian_c_light(buf, &c_light) != AIM_OK) {
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    const char *p_nat = aim_find_xml_tag(buf, "<Number of Nuclei>");
    const char *p_npr = aim_find_xml_tag(buf, "<Number of Primitives>");
    const char *p_nmo = aim_find_xml_tag(buf, "<Number of Occupied Molecular Orbitals>");
    if (!p_nat || !p_npr || !p_nmo) {
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    int32_t n_atoms, n_prims, n_mo_occ;
    if (!aim_read_ints(&p_nat, 1, &n_atoms) || !aim_read_ints(&p_npr, 1, &n_prims) ||
        !aim_read_ints(&p_nmo, 1, &n_mo_occ)) {
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }

    /* Extended MO columns also provide the basis ordering for generic AIM RDM tensor records. */
    const char *p_ext_mo = aim_find_xml_tag(buf, "<Extended MO Count>");
    const char *p_ext_cf = aim_find_xml_tag(buf, "<Extended MO Primitive Coefficients>");
    const char *p_ss_rdm = aim_find_xml_tag(buf, "<State Specific 1-RDMs>");
    int32_t effective_want_state = want_state;
    int32_t effective_want_kind = want_kind;
    /* Spinor RDM catalog links address Kramers spinor tensors (handled by aim_wfx_4c_*),
     * while primary scalar MOs already hold the selected state's scalar natural orbitals. */
    if (want_state == 0 && !spinor && strstr(buf, "<AIM RDM State Catalog>")) {
        aim_rdm_archive *selection_archive = NULL;
        int32_t selection_status = aim_wfx_parse_rdm_archive(buf, &selection_archive);
        if (selection_status != AIM_OK) {
            free(mat_buf);
            if (status_out) *status_out = selection_status;
            return NULL;
        }
        if (selection_archive) {
            size_t selected_count = 0u;
            int64_t selected_id = -1;
            for (size_t i = 0u; i < aim_rdm_archive_state_count(selection_archive); ++i) {
                aim_rdm_state selected;
                if (aim_rdm_archive_state_info(selection_archive, i, &selected) == AIM_OK && selected.selected) {
                    selected_id = selected.state_id;
                    ++selected_count;
                }
            }
            if (selected_count > 1u) selection_status = AIM_ERR_PARSE;
            else if (selected_count == 1u) {
                size_t primary_count = 0u, rdm1_count = 0u, scf_block_count = 0u;
                int32_t selected_ordinal = 0, selected_kind = 0;
                for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(selection_archive); ++i) {
                    aim_rdm_wfx_link link;
                    if (aim_rdm_archive_wfx_link_info(selection_archive, i, &link) != AIM_OK) {
                        selection_status = AIM_ERR_PARSE;
                        break;
                    }
                    if (link.state_id != selected_id || link.rank != 1u) continue;
                    if (strcmp(link.storage, "PRIMARY_ORBITALS") == 0) ++primary_count;
                    else if (strcmp(link.storage, "RDM_BLOCK") == 0) {
                        int kind = aim_wfx_kind_from_token(link.density_kind);
                        if (aim_wfx_density_kind_is_state_rdm(kind)) {
                            selected_ordinal = link.wfx_ordinal;
                            selected_kind = kind;
                            ++rdm1_count;
                        } else if (strcmp(link.density_kind, "SCF") == 0 || strcmp(link.density_kind, "DHF") == 0) {
                            ++scf_block_count;
                        }
                    }
                }
                if (selection_status == AIM_OK) {
                    if (primary_count == 1u && rdm1_count == 0u) effective_want_state = -1;
                    else if (primary_count == 0u && rdm1_count == 1u) {
                        effective_want_state = selected_ordinal;
                        effective_want_kind = selected_kind;
                    } else if (primary_count == 0u && rdm1_count == 0u && scf_block_count > 0u) {
                        /* The selected state's one-particle tensor is its SCF density in a basis of its own (the Kramers
                         * spinors of a DIRAC export): no scalar density comes from it and nothing is selected, the file
                         * is read as a plain load. That is how the same catalog is read in the file that still has its
                         * spinor blocks (the rule is skipped for it), and in that file rewritten without them. */
                    } else selection_status = AIM_ERR_PARSE;
                }
            }
        }
        aim_rdm_archive_destroy(selection_archive);
        if (selection_status != AIM_OK) {
            free(mat_buf);
            if (status_out) *status_out = selection_status;
            return NULL;
        }
    }
    if (effective_want_state > 0 && (!p_ext_mo || !p_ext_cf ||
        (!p_ss_rdm && !strstr(buf, "<AIM RDM Tensor Blocks>")))) {
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
        return NULL;
    }
    int32_t n_mo = n_mo_occ;

    if ((p_ext_mo && p_ext_cf && !aim_read_ints(&p_ext_mo, 1, &n_mo)) ||
        !aim_counts_ok(n_atoms, n_prims, n_mo, buf_len) || n_mo_occ <= 0 || n_mo_occ > n_mo) {
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    if (strstr(buf, "<AIM RDM WFX Orbital Basis ID>")) {
        aim_rdm_archive *binding_archive = NULL;
        const char *basis_id = NULL;
        size_t basis_count = 0u;
        int32_t binding_status = (p_ext_mo && p_ext_cf)
            ? aim_wfx_parse_rdm_archive(buf, &binding_archive) : AIM_ERR_PARSE;
        if (binding_status == AIM_OK && binding_archive)
            binding_status = aim_rdm_archive_get_wfx_orbital_basis_id(binding_archive, &basis_id);
        if (binding_status == AIM_OK)
            binding_status = aim_wfx_archive_mo_basis_count(binding_archive, basis_id, &basis_count);
        if (binding_status == AIM_OK && basis_count != (size_t)n_mo) binding_status = AIM_ERR_PARSE;
        aim_rdm_archive_destroy(binding_archive);
        if (binding_status != AIM_OK) {
            free(mat_buf);
            if (status_out) *status_out = binding_status == AIM_ERR_NOMEM ? binding_status : AIM_ERR_PARSE;
            return NULL;
        }
    }

    double  *Z     = (double *)calloc((size_t)n_atoms, sizeof(double));
    double  *xyz   = (double *)calloc((size_t)(n_atoms * 3), sizeof(double));
    int32_t *p_ctr = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *p_typ = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    double  *p_exp = (double *)calloc((size_t)n_prims, sizeof(double));
    double  *occ   = (double *)calloc((size_t)n_mo, sizeof(double));
    double  *mo_C  = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
    const char *s_moc_im = aim_find_xml_tag(buf, "<Molecular Orbital Primitive Coefficients Imag>");
    double  *mo_C_im = s_moc_im ? (double *)calloc((size_t)(n_mo * n_prims), sizeof(double)) : NULL;

    const char *s_moc = (p_ext_mo && p_ext_cf)
        ? p_ext_cf
        : aim_find_xml_tag(buf, "<Molecular Orbital Primitive Coefficients>");
    const char *moc_end = (p_ext_mo && p_ext_cf) ? "</Extended MO Primitive Coefficients>"
                                                             : "</Molecular Orbital Primitive Coefficients>";
    int32_t *p_lxyz = NULL;
    double *rdm_override = NULL;
    int32_t wfx_state = 0, density_kind = 0;
    int32_t fail = AIM_OK;

    if (!Z || !xyz || !p_ctr || !p_typ || !p_exp || !occ || !mo_C || (s_moc_im && !mo_C_im)) {
        fail = AIM_ERR_NOMEM;
    } else if (!s_moc ||
               !aim_block_reals(buf, "<Nuclear Charges>", "</Nuclear Charges>", (size_t)n_atoms, Z) ||
               !aim_block_reals(buf, "<Nuclear Cartesian Coordinates>", "</Nuclear Cartesian Coordinates>",
                                  3 * (size_t)n_atoms, xyz) ||
               !aim_block_ints(buf, "<Primitive Centers>", "</Primitive Centers>", (size_t)n_prims, p_ctr) ||
               !aim_block_ints(buf, "<Primitive Types>", "</Primitive Types>", (size_t)n_prims, p_typ) ||
               !aim_block_reals(buf, "<Primitive Exponents>", "</Primitive Exponents>", (size_t)n_prims, p_exp) ||
               !aim_block_reals(buf, "<Molecular Orbital Occupation Numbers>",
                                  "</Molecular Orbital Occupation Numbers>", (size_t)n_mo_occ, occ)) {
        fail = AIM_ERR_PARSE;
    }
    for (int32_t ip = 0; fail == AIM_OK && ip < n_prims; ++ip) {
        if (p_ctr[ip] < 1 || p_ctr[ip] > n_atoms || !aim_alpha_ok(p_exp[ip])) fail = AIM_ERR_PARSE;
        else --p_ctr[ip];
    }
    if (fail == AIM_OK && !aim_coords_ok(xyz, 3 * (size_t)n_atoms)) fail = AIM_ERR_PARSE;
    const char *cur = s_moc;
    for (int32_t im = 0; fail == AIM_OK && im < n_mo; ++im) {
        int32_t number = 0;
        if (!aim_expect(&cur, "<MO Number>") || !aim_read_ints(&cur, 1, &number) ||
            !aim_expect(&cur, "</MO Number>") ||
            !aim_read_reals(&cur, (size_t)n_prims, mo_C + (size_t)im * n_prims)) {
            fail = AIM_ERR_PARSE;
        }
    }
    if (fail == AIM_OK && !aim_expect(&cur, moc_end)) fail = AIM_ERR_PARSE;

    if (fail == AIM_OK && s_moc_im) {
        const char *cur_im = s_moc_im;
        for (int32_t im = 0; fail == AIM_OK && im < n_mo; ++im) {
            int32_t number = 0;
            if (!aim_expect(&cur_im, "<MO Number>") || !aim_read_ints(&cur_im, 1, &number) ||
                !aim_expect(&cur_im, "</MO Number>") ||
                !aim_read_reals(&cur_im, (size_t)n_prims, mo_C_im + (size_t)im * n_prims)) {
                fail = AIM_ERR_PARSE;
            }
        }
        if (fail == AIM_OK && !aim_expect(&cur_im, "</Molecular Orbital Primitive Coefficients Imag>")) {
            fail = AIM_ERR_PARSE;
        }
    }

    /* Optional <Primitive Exponents Lx Ly Lz> for l >= 5 */
    if (fail == AIM_OK && strstr(buf, "<Primitive Exponents Lx Ly Lz>")) {
        p_lxyz = (int32_t *)calloc((size_t)(3 * n_prims), sizeof(int32_t));
        if (!p_lxyz) {
            fail = AIM_ERR_NOMEM;
        } else if (!aim_block_ints(buf, "<Primitive Exponents Lx Ly Lz>", "</Primitive Exponents Lx Ly Lz>",
                                     3 * (size_t)n_prims, p_lxyz)) {
            fail = AIM_ERR_PARSE;
        }
        for (int32_t i = 0; fail == AIM_OK && i < n_prims; ++i) {
            const int32_t *l = p_lxyz + 3 * i;
            if (l[0] < 0 || l[1] < 0 || l[2] < 0 || l[0] > AIM_MAX_PRIM_L ||
                l[1] > AIM_MAX_PRIM_L || l[2] > AIM_MAX_PRIM_L ||
                l[0] + l[1] + l[2] > AIM_MAX_PRIM_L) {
                fail = AIM_ERR_PARSE;
            }
        }
    }

    if (fail == AIM_OK && effective_want_state >= 0 && p_ss_rdm && p_ext_mo && p_ext_cf) {
        const char *p = NULL;
        fail = aim_wfx_select_rdm(p_ss_rdm, effective_want_state, effective_want_kind,
                                  &p, &wfx_state, &density_kind);
        if (fail == AIM_OK && p) {
            size_t n2 = (size_t)n_mo * (size_t)n_mo;
            if (n2 > strlen(p)) {
                fail = AIM_ERR_PARSE;
            } else {
                rdm_override = (double *)calloc(n2, sizeof(double));
                if (!rdm_override) fail = AIM_ERR_NOMEM;
                else if (!aim_read_reals(&p, n2, rdm_override) || !aim_expect(&p, "</RDM Block>") ||
                         (effective_want_state && !aim_wfx_symmetric_rdm(rdm_override, n_mo))) {
                    fail = AIM_ERR_PARSE;
                }
            }
        }
    } else if (fail == AIM_OK && effective_want_state > 0 && p_ext_mo && p_ext_cf) {
        fail = aim_wfx_archive_selected_1rdm(buf, effective_want_state, effective_want_kind, n_mo,
                                             &rdm_override);
        if (fail == AIM_OK) {
            wfx_state = effective_want_state;
            density_kind = effective_want_kind;
        }
    }
    if (fail != AIM_OK) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C); free(mo_C_im);
        free(p_lxyz); free(rdm_override); free(mat_buf);
        if (status_out) *status_out = fail;
        return NULL;
    }

    /* Preserve pre-NO canonical MO coefficients in case <Active 2-RDMs> references them */
    double *mo_C_orig = (double *)malloc((size_t)(n_mo * n_prims) * sizeof(double));
    if (mo_C_orig) memcpy(mo_C_orig, mo_C, (size_t)(n_mo * n_prims) * sizeof(double));

    /* spin labels describe the listed orbitals; they do not survive rotation to the natural orbitals of a 1-RDM */
    int bad_spin = 0;
    uint8_t *mo_spin = aim_wfx_orbital_spins(buf, n_mo, n_mo_occ, occ, &bad_spin);
    if (rdm_override && mo_spin) {
        free(mo_spin);
        mo_spin = NULL;
        bad_spin = 1;
    }

    aim_wfn *wfn = aim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, p_lxyz, p_exp,
        n_mo, occ, mo_C, mo_C_im, rdm_override, 1, mo_spin, ortho_err_out, perm_repaired_out, status_out);
    /* The file format can describe integral-only high functions. The
     * occupied-orbital bound is checked after any state-specific rotation. */
    if (!wfn && status_out && *status_out == AIM_ERR_UNSUPPORTED && p_lxyz) *status_out = AIM_ERR_PARSE;
    free(p_ctr); free(p_typ); free(p_exp); free(p_lxyz);

    if (wfn) {
        fail = aim_wfx_apply_basis_shell_archive(wfn, buf);
        if (fail != AIM_OK) {
            aim_wfn_destroy(wfn);
            wfn = NULL;
            if (status_out) *status_out = fail;
        }
    }

    /* The nuclear charge model the host solved with: the molecular energy and the regional nuclear potential of
     * the handle follow it (a file without the tags declares point nuclei). */
    if (wfn) {
        double *zeta = (double *)calloc((size_t)n_atoms, sizeof(double));
        fail = zeta ? aim_wfx_parse_nuclear_model(buf, n_atoms, zeta) : AIM_ERR_NOMEM;
        if (fail == AIM_OK) fail = aim_wfn_set_nuclear_gaussian_exponents(wfn, zeta);
        free(zeta);
        if (fail != AIM_OK) {
            aim_wfn_destroy(wfn);
            wfn = NULL;
            if (status_out) *status_out = fail;
        }
    }

    if (wfn && image_rc == 1 && (wfx_state != image_ordinal || density_kind != image_kind)) {
        /* the declaration names the block the scalar sections hold: the kind and the ordinal of the loaded 1-RDM */
        aim_error_detail_set("<AIM Spin-Free Image> names %s block %d, but the 1-RDM read is block %d of kind %s",
                             aim_wfx_density_kind_token(image_kind) ? aim_wfx_density_kind_token(image_kind) : "?",
                             (int)image_ordinal, (int)wfx_state,
                             aim_wfx_density_kind_token(density_kind) ? aim_wfx_density_kind_token(density_kind) : "primary");
        aim_wfn_destroy(wfn);
        wfn = NULL;
        if (status_out) *status_out = AIM_ERR_PARSE;
    }

    if (wfn) {
        wfn->c_light = c_light;
        /* A declared spin-free image (<AIM Spin-Free Image>) replaces the spinor state by its exact charge density and
         * spin-summed pair, which is what the scalar blocks hold: the handle is a scalar one, and every scalar route
         * (the regional BIE among them) is open to it. */
        wfn->wfx_is_spinor = spinor && image_rc != 1;
        wfn->wfx_spin_free_image = image_rc == 1;
        aim_wfx_hamiltonian(buf, wfn->hamiltonian, sizeof(wfn->hamiltonian));
        aim_wfx_tag_text(buf, "<Model>", wfn->model, sizeof(wfn->model));
        wfn->wfx_state = wfx_state;
        wfn->wfx_density_kind = density_kind;
        if (has_1rdm_provenance && wfx_state == 0) {
            /* The tag belongs to the primary orbitals. A selected current-file RDM remains authoritative and coexists. */
            wfn->wfx_state = provenance_state;
            wfn->wfx_density_kind = provenance_kind;
        }
        wfn->em_frame_index = has_frames ? frame_index : 0;
        if (fail == AIM_OK) fail = aim_wfx_parse_import_record(buf, &wfn->import);
        aim_rdm_archive *rdm_archive = NULL;
        if (fail == AIM_OK) fail = aim_wfx_parse_rdm_archive(buf, &rdm_archive);
        if (fail == AIM_OK && rdm_archive) {
            wfn->rdm_archive = rdm_archive;
            int32_t identity_status = aim_wfx_identity_from_archive(
                rdm_archive, wfn->wfx_state, wfn->wfx_density_kind, &wfn->wfx_identity);
            if (identity_status != AIM_OK && identity_status != AIM_ERR_UNSUPPORTED) fail = identity_status;
        }
        if (fail != AIM_OK) {
            aim_wfn_destroy(wfn);
            wfn = NULL;
            if (status_out) *status_out = fail;
        }
    }

    if (wfn) {
        if (bad_spin && wfn->nelec > 1.0 + 1e-10) {
            wfn->no_exchange = 1;
            aim_wfn_mark_pair_unavailable(wfn);
        }
        /* a spinor determinant of occupied Kramers pairs is a scalar closed shell only without spin-orbit
         * coupling, and the multiplicity of a spinor open shell does not fix the spins of its orbitals */
        if (spinor && wfn->nelec > 1.0 + 1e-10) {
            int closed = spin_free;
            for (int32_t i = 0; i < wfn->n_no; ++i) {
                if (fabs(wfn->no_occ[i]) > AIM_OCC_TOL && fabs(wfn->no_occ[i] - 2.0) > AIM_OCC_TOL) closed = 0;
            }
            if (!closed) {
                wfn->no_exchange = 1;
                aim_wfn_mark_pair_unavailable(wfn);
            }
        }
        /* Active pair data belong to the expectation density and the same WFX state. */
        int pair_unavailable = aim_wfx_density_kind_has_no_pair_density(density_kind) ||
            (wfn->wfx_identity.identity_record_present &&
             aim_wfx_density_kind_has_no_pair_density(wfn->wfx_identity.density_kind));
        /* A coupled-cluster density has the pair its host wrote for it and none else (CONVENTIONS.md 4.9): the active
         * 2-RDM block of the ordinal of its 1-RDM, in a file that does not declare the pair unavailable. Never a
         * determinant exchange: the state is correlated, and its occupations say nothing of its pair density. */
        const int cc_state = aim_wfx_density_kind_is_coupled_cluster(density_kind) ||
            (wfn->wfx_identity.identity_record_present &&
             aim_wfx_density_kind_is_coupled_cluster(wfn->wfx_identity.density_kind));
        if (cc_state && !pair_unavailable &&
            (!strstr(buf, "<Active 2-RDMs>") || strstr(buf, "<AIM Pair Density Unavailable>") || !rdm_override ||
             (spinor && !spin_free)))
            pair_unavailable = 1;
        if (!pair_unavailable && strstr(buf, "<Active 2-RDMs>") && (!spinor || spin_free)) {
            pair_unavailable = !aim_wfx_apply_active_2rdm(
                wfn, buf, mo_C_orig, rdm_override, wfx_state);
        }
        if (pair_unavailable && wfn->nelec > 1.0 + 1e-10) {
            /* a correlated pair density that could not be used is not replaced by an exchange formula */
            wfn->no_exchange = 1;
            aim_wfn_mark_pair_unavailable(wfn);
        }
        /* Expanded EM fields, gauge, London GIAO, pulses, freq-response RDMs, time & velocities */
        {
            aim_em_target em = aim_wfx_bind_wfn_em(wfn);
            fail = aim_wfx_parse_em_extensions(buf, buf_len, &em);
        }
        /* Optional <AIM SCF Density Convergence>: the producer's declared density-convergence criterion or threshold
         * (a.u.); it is not an observed residual or guaranteed a posteriori error bound. The symmetry certificate is
         * held to ten times it (aim_sym_tolerances). */
        if (fail == AIM_OK) {
            const char *s_scf = aim_find_xml_tag(buf, "<AIM SCF Density Convergence>");
            if (s_scf) {
                double v = 0.0;
                if (!aim_read_reals(&s_scf, 1, &v) || !aim_expect(&s_scf, "</AIM SCF Density Convergence>") ||
                    !isfinite(v) || !(v > 0.0)) {
                    fail = AIM_ERR_PARSE;
                } else {
                    wfn->scf_conv = v;
                }
            }
        }
        /* Optional <AIM GASSCF Constraint>: what the point group did to the GASSCF that made the state (words) */
        if (fail == AIM_OK) {
            char constraint[sizeof(wfn->gasscf_constraint)];
            int present = 0;
            if (!aim_wfx_identity_read_text(buf, buf + buf_len, "AIM GASSCF Constraint", constraint, sizeof(constraint), &present)) {
                fail = AIM_ERR_PARSE;
            } else if (present) {
                snprintf(wfn->gasscf_constraint, sizeof(wfn->gasscf_constraint), "%s", constraint);
            }
        }
        if (fail == AIM_OK && has_frames && !strstr(buf, "<Time Step Index>")) {
            wfn->em_time_step_index = local_meta.time_step_index;
        }
        /* Optional <Number of EDF Primitives> (ECP / core electron density restoration): the arrays and their count agree */
        if (fail == AIM_OK) fail = aim_wfx_check_edf_count(buf, NULL, NULL);
        const char *s_nedf = (fail == AIM_OK) ? aim_find_xml_tag(buf, "<Number of EDF Primitives>") : NULL;
        if (s_nedf) {
            int32_t n_edf = 0;
            if (!aim_read_ints(&s_nedf, 1, &n_edf) || n_edf < 0 || (size_t)n_edf > buf_len ||
                (uintmax_t)n_edf * 3 * sizeof(int32_t) > SIZE_MAX) {
                fail = AIM_ERR_PARSE;
            } else if (n_edf > 0) {
                int32_t *ea = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                int32_t *ey = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                double  *ex = (double *)calloc((size_t)n_edf, sizeof(double));
                double  *ef = (double *)calloc((size_t)n_edf, sizeof(double));
                if (!ea || !ey || !ex || !ef) {
                    fail = AIM_ERR_NOMEM;
                } else if (!aim_block_ints(buf, "<EDF Primitive Centers>", "</EDF Primitive Centers>", (size_t)n_edf, ea) ||
                           !aim_block_ints(buf, "<EDF Primitive Types>", "</EDF Primitive Types>", (size_t)n_edf, ey) ||
                           !aim_block_reals(buf, "<EDF Primitive Exponents>", "</EDF Primitive Exponents>",
                                              (size_t)n_edf, ex) ||
                           !aim_block_reals(buf, "<EDF Primitive Coefficients>", "</EDF Primitive Coefficients>",
                                              (size_t)n_edf, ef)) {
                    fail = AIM_ERR_PARSE;
                } else {
                    for (int32_t i = 0; i < n_edf; ++i) {
                        if (ea[i] < 1 || ea[i] > n_atoms) { fail = AIM_ERR_PARSE; break; }
                        --ea[i];
                    }
                    if (fail == AIM_OK) fail = aim_wfn_set_edf_primitives(wfn, n_edf, ea, ey, ex, ef);
                    if (fail == AIM_OK && strstr(buf, "<EDF Primitive Exponents Lx Ly Lz>")) {
                        int32_t *elxyz = (int32_t *)calloc(3 * (size_t)n_edf, sizeof(int32_t));
                        if (!elxyz) {
                            fail = AIM_ERR_NOMEM;
                        } else if (!aim_block_ints(buf, "<EDF Primitive Exponents Lx Ly Lz>",
                                                     "</EDF Primitive Exponents Lx Ly Lz>",
                                                     3 * (size_t)n_edf, elxyz)) {
                            fail = AIM_ERR_PARSE;
                        } else {
                            for (int32_t i = 0; i < n_edf; ++i) {
                                int32_t lx = elxyz[3 * (size_t)i + 0], ly = elxyz[3 * (size_t)i + 1], lz = elxyz[3 * (size_t)i + 2];
                                if (lx < 0 || ly < 0 || lz < 0 ||
                                    (int64_t)lx + ly + lz > AIM_MAX_ANGULAR_MOMENTUM) {
                                    fail = AIM_ERR_PARSE;
                                    break;
                                }
                                wfn->edf_terms[i].exp_xyz[0] = lx;
                                wfn->edf_terms[i].exp_xyz[1] = ly;
                                wfn->edf_terms[i].exp_xyz[2] = lz;
                            }
                            if (fail == AIM_OK) aim_wfn_detect_mirror_planes(wfn);
                        }
                        free(elxyz);
                    }
                }
                free(ea); free(ey); free(ex); free(ef);
            }
        }
        /* the handle must hold the electrons the header states */
        const char *s_ne = (fail == AIM_OK) ? aim_find_xml_tag(buf, "<Number of Electrons>") : NULL;
        if (s_ne) {
            double ne = 0.0;
            if (!aim_read_reals(&s_ne, 1, &ne) || !(fabs(wfn->nelec - ne) <= AIM_NELEC_TOL)) fail = AIM_ERR_PARSE;
        }
        if (fail == AIM_OK) {
            aim_wfx_apply_pair_rule(wfn, buf);
            fail = aim_wfx_apply_ks_definition(wfn, buf);
        }
        if (fail == AIM_OK) {
            /* Exact full-state CI tensors are installed only after the file's operator declarations and pair rule
             * have been checked. Unsupported or mismatched archives remain available through the archive API and
             * do not replace an unavailable pair density with an orbital-exchange estimate. */
            if (!wfn->ks_defined) (void)aim_wfx_apply_exact_real_scalar_pair_archive(wfn, buf);
        }
        /* London orbitals (CONVENTIONS.md Section 4.12): the electron count and the orthonormality are those of the
         * phased functions, and the pair density is withheld, whatever the declarations above made of it. */
        if (fail == AIM_OK && aim_wfn_london_active(wfn)) {
            double london_err = NAN;
            fail = aim_wfn_london_refresh(wfn, &london_err);
            if (fail == AIM_OK && ortho_err_out && isfinite(london_err)) *ortho_err_out = london_err;
        }
        if (fail == AIM_OK && meta_out) {
            aim_wfn_get_frame_meta(wfn, meta_out, NULL);
        }
        if (fail != AIM_OK) {
            aim_wfn_destroy(wfn);
            wfn = NULL;
            if (status_out) *status_out = fail;
        }
    }

    free(mo_C_orig);
    free(rdm_override);
    free(mat_buf);
    return wfn;
}

static aim_wfn *aim_wfn_load_file_selected(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t want_state,
    int32_t want_kind,
    int32_t *status_out)
{
    int is_h5 = aim_h5_file_has_magic(path);
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(path, &len, status_out);
    if (!buf) {
        if (format_out) *format_out = AIM_FMT_UNKNOWN;
        if (ortho_err_out) *ortho_err_out = 0.0;
        if (perm_repaired_out) *perm_repaired_out = 0;
        return NULL;
    }
    aim_wfn *wfn = aim_wfn_load_buffer_selected(
        buf, len, format_out, ortho_err_out, perm_repaired_out, want_state, want_kind, 0, NULL, status_out);
    if (wfn && format_out) {
        if (is_h5) *format_out = AIM_FMT_H5;
        else if (aim_json_is_path(path)) *format_out = AIM_FMT_JSON;
    }
    if (wfn && !is_h5 && !aim_json_is_path(path) && wfn->import.present && strcmp(wfn->import.source_format, "molden") == 0 &&
        aim_is_molden_file(path)) {
        /* the text that was loaded is the conversion of the Molden file (aim_wfx_read_raw_file_buf): the format is the file's, and the
         * repair flag says whether the convention of the format's own had to be left */
        if (format_out) *format_out = AIM_FMT_MOLDEN;
        if (perm_repaired_out) *perm_repaired_out = wfn->import.repaired;
    }
    free(buf);
    return wfn;
}

aim_wfn *aim_wfn_load_file(const char *path, int32_t *format_out, double *ortho_err_out,
                               int32_t *perm_repaired_out, int32_t *status_out)
{
    return aim_wfn_load_file_selected(path, format_out, ortho_err_out, perm_repaired_out, 0, 0, status_out);
}

aim_wfn *aim_wfn_load_wfx(const char *wfx_path, int32_t *status_out)
{
    return aim_wfn_load_file(wfx_path, NULL, NULL, NULL, status_out);
}

AIM_INTERNAL char *aim_wfx_read_file_buf(const char *path, size_t *len_out, int32_t *status_out)
{
    return aim_wfx_read_entire_file(path, len_out, status_out);
}

AIM_INTERNAL double aim_wfx_strtod_fortran(const char *s, char **endptr)
{
    return aim_strtod_fortran(s, endptr);
}

AIM_INTERNAL aim_wfn *aim_wfx_load_wfn_buffer_internal(
    const char *buf, size_t len, int32_t *status_out)
{
    if (!buf || len == 0) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    return aim_wfn_load_buffer_selected(buf, len, NULL, NULL, NULL, 0, 0, 0, NULL, status_out);
}

aim_wfn *aim_wfn_load_wfx_state(const char *path, int32_t wfx_state, int32_t density_kind,
                                   int32_t *status_out)
{
    if (wfx_state <= 0 || !aim_wfx_density_kind_is_state_rdm(density_kind)) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    return aim_wfn_load_file_selected(path, NULL, NULL, NULL, wfx_state, density_kind, status_out);
}

AIM_INTERNAL int aim_wfx_state_selector_valid(const aim_wfx_state_selector *selector)
{
    if (!selector ||
        (selector->density_kind != AIM_WFX_DEFAULT_ORBITALS &&
         !aim_wfx_density_kind_is_state_rdm(selector->density_kind))) return 0;
    if (selector->mode == AIM_WFX_SELECT_STATE_ID) return selector->state_id >= 0;
    return selector->mode == AIM_WFX_SELECT_NATIVE_ROOT && selector->native_root >= 0 &&
           (selector->native_root_index_base == 0 || selector->native_root_index_base == 1) &&
           selector->symmetry && selector->symmetry[0];
}

int32_t aim_rdm_archive_load(const char *path, aim_rdm_archive **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!path || !*path) return AIM_ERR_ARG;
    if (aim_h5_file_has_magic(path)) {
        int32_t rc = aim_h5_validate_exact_state_path(path);
        if (rc != AIM_OK) return rc;
    }
    int32_t rc = AIM_OK;
    char *buf = aim_wfx_read_entire_file(path, NULL, &rc);
    if (!buf) return rc;
    rc = aim_wfx_is_complete(buf) ? aim_wfx_parse_rdm_archive(buf, out) : AIM_ERR_PARSE;
    free(buf);
    if (rc == AIM_OK && !*out) return AIM_ERR_UNSUPPORTED;
    return rc;
}

AIM_INTERNAL int aim_wfx_state_matches(const aim_wfx_state_selector *selector, const aim_rdm_state *state)
{
    if (!selector) return state->selected;
    if (selector->mode == AIM_WFX_SELECT_STATE_ID) return state->state_id == selector->state_id;
    return state->has_native_root && state->root_resolved && state->native_root == selector->native_root &&
           state->root_index_base == selector->native_root_index_base && state->symmetry &&
           strcmp(state->symmetry, selector->symmetry) == 0;
}

aim_wfn *aim_wfn_load_wfx_state_identity(
    const char *path, const aim_wfx_state_selector *selector, int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (!path || !aim_wfx_state_selector_valid(selector)) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (aim_h5_file_has_magic(path)) {
        int32_t path_status = aim_h5_validate_exact_state_path(path);
        if (path_status != AIM_OK) {
            if (status_out) *status_out = path_status;
            return NULL;
        }
    }
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(path, &len, status_out);
    if (!buf) return NULL;
    if (!strstr(buf, "<Number of Nuclei>")) {
        free(buf);
        if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
        return NULL;
    }
    aim_rdm_archive *catalog = NULL;
    int32_t status = aim_wfx_parse_rdm_archive(buf, &catalog);
    size_t matches = 0u;
    int64_t selected_state_id = -1;
    int32_t selected_ordinal = 0;
    const char *wanted_kind = aim_wfx_density_kind_token(selector->density_kind);
    if (status == AIM_OK && catalog == NULL) status = AIM_ERR_UNSUPPORTED;
    for (size_t i = 0u; status == AIM_OK && i < aim_rdm_archive_state_count(catalog); ++i) {
        aim_rdm_state candidate;
        if (aim_rdm_archive_state_info(catalog, i, &candidate) != AIM_OK) { status = AIM_ERR_PARSE; break; }
        if (!aim_wfx_state_matches(selector, &candidate)) continue;
        size_t link_matches = 0u;
        int32_t link_ordinal = 0;
        for (size_t j = 0u; j < aim_rdm_archive_wfx_link_count(catalog); ++j) {
            aim_rdm_wfx_link link;
            if (aim_rdm_archive_wfx_link_info(catalog, j, &link) != AIM_OK) { status = AIM_ERR_PARSE; break; }
            if (link.state_id != candidate.state_id || link.rank != 1u || strcmp(link.density_kind, wanted_kind) != 0) continue;
            if (selector->density_kind == AIM_WFX_DEFAULT_ORBITALS) {
                if (strcmp(link.storage, "PRIMARY_ORBITALS") != 0) continue;
            } else if (strcmp(link.storage, "RDM_BLOCK") != 0) continue;
            link_ordinal = link.wfx_ordinal;
            ++link_matches;
        }
        if (status != AIM_OK) break;
        if (link_matches == 1u) {
            selected_state_id = candidate.state_id;
            selected_ordinal = link_ordinal;
            ++matches;
        } else if (link_matches > 1u) {
            status = AIM_ERR_PARSE;
            break;
        }
    }
    if (status == AIM_OK) {
        if (matches == 0u) status = AIM_ERR_UNSUPPORTED;
        else if (matches != 1u) status = AIM_ERR_PARSE;
    }
    if (status == AIM_OK && selector->density_kind != AIM_WFX_DEFAULT_ORBITALS) {
        const char *mo_count = aim_find_xml_tag(buf, "<Extended MO Count>");
        int32_t n_mo = 0;
        double *bound_rdm = NULL;
        if (!mo_count || !aim_read_ints(&mo_count, 1u, &n_mo) || n_mo <= 0 || n_mo > AIM_MAX_SQUARE)
            status = AIM_ERR_UNSUPPORTED;
        if (status == AIM_OK)
            status = aim_wfx_archive_selected_1rdm(buf, selected_ordinal, selector->density_kind,
                                                   n_mo, &bound_rdm);
        const char *legacy_section = aim_find_xml_tag(buf, "<State Specific 1-RDMs>");
        if (status == AIM_OK && legacy_section) {
            const char *legacy_values = NULL;
            int32_t legacy_state = 0, legacy_kind = 0;
            status = aim_wfx_select_rdm(legacy_section, selected_ordinal, selector->density_kind,
                                        &legacy_values, &legacy_state, &legacy_kind);
            if (status == AIM_OK && legacy_values) {
                size_t n2 = (size_t)n_mo * (size_t)n_mo;
                if (n2 > SIZE_MAX / sizeof(double)) status = AIM_ERR_RANGE;
                double *legacy_rdm = (double *)malloc(n2 * sizeof(double));
                if (status != AIM_OK) { free(bound_rdm); bound_rdm = NULL; }
                if (status == AIM_OK && !legacy_rdm) status = AIM_ERR_NOMEM;
                else {
                    if (status == AIM_OK) {
                        const char *cursor = legacy_values;
                        if (!aim_read_reals(&cursor, n2, legacy_rdm) || !aim_expect(&cursor, "</RDM Block>"))
                            status = AIM_ERR_PARSE;
                        for (size_t i = 0u; status == AIM_OK && i < n2; ++i) {
                            double scale = fmax(1.0, fmax(fabs(legacy_rdm[i]), fabs(bound_rdm[i])));
                            if (fabs(legacy_rdm[i] - bound_rdm[i]) > 5e-14 * scale) status = AIM_ERR_PARSE;
                        }
                    }
                    free(legacy_rdm);
                }
            }
        }
        free(bound_rdm);
    }
    aim_rdm_archive_destroy(catalog);
    if (status != AIM_OK) {
        free(buf);
        if (status_out) *status_out = status;
        return NULL;
    }
    int32_t parse_state = selector->density_kind == AIM_WFX_DEFAULT_ORBITALS ? -1 : selected_ordinal;
    int32_t parse_kind = selector->density_kind;
    aim_wfn *wfn = aim_wfn_load_buffer_selected(buf, len, NULL, NULL, NULL, parse_state, parse_kind, 0, NULL, &status);
    free(buf);
    if (!wfn) {
        if (status_out) *status_out = status;
        return NULL;
    }
    if (selector->density_kind != AIM_WFX_DEFAULT_ORBITALS &&
        (wfn->wfx_state != selected_ordinal || wfn->wfx_density_kind != selector->density_kind)) {
        aim_wfn_destroy(wfn);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    if (!wfn->rdm_archive || aim_rdm_archive_select_state(wfn->rdm_archive, selected_state_id) != AIM_OK) {
        aim_wfn_destroy(wfn);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    int has_primary = 0;
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(wfn->rdm_archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(wfn->rdm_archive, i, &link) == AIM_OK &&
            link.state_id == selected_state_id && strcmp(link.storage, "PRIMARY_ORBITALS") == 0) has_primary = 1;
    }
    if (!has_primary) {
        aim_rdm_wfx_link primary = {selected_state_id, -1, 1u, 1, "PRIMARY_ORBITALS", "PRIMARY_ORBITALS"};
        if (aim_rdm_archive_add_wfx_link(wfn->rdm_archive, &primary) != AIM_OK) {
            aim_wfn_destroy(wfn);
            if (status_out) *status_out = AIM_ERR_NOMEM;
            return NULL;
        }
    }
    if (aim_wfx_identity_from_archive(wfn->rdm_archive, wfn->wfx_state, wfn->wfx_density_kind,
                                      &wfn->wfx_identity) != AIM_OK) {
        aim_wfn_destroy(wfn);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    return wfn;
}

int32_t aim_wfn_get_wfx_state(const aim_wfn *wfn, int32_t *wfx_state_out, int32_t *density_kind_out)
{
    if (!wfn || !wfx_state_out || !density_kind_out) return AIM_ERR_ARG;
    *wfx_state_out = wfn->wfx_state;
    *density_kind_out = wfn->wfx_density_kind;
    return wfn->wfx_state ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

int32_t aim_wfn_get_wfx_state_identity(const aim_wfn *wfn, aim_wfx_state_identity *identity_out)
{
    if (!wfn || !identity_out) return AIM_ERR_ARG;
    memset(identity_out, 0, sizeof(*identity_out));
    identity_out->state_id = -1;
    identity_out->native_root = -1;
    identity_out->native_root_index_base = -1;
    identity_out->wfx_state = wfn->wfx_state;
    identity_out->density_kind = wfn->wfx_density_kind;
    if (wfn->rdm_archive) {
        int32_t status = aim_wfx_identity_from_archive(wfn->rdm_archive, wfn->wfx_state,
                                                       wfn->wfx_density_kind, identity_out);
        if (status == AIM_OK) return AIM_OK;
        if (status != AIM_ERR_UNSUPPORTED) return status;
    }
    if (wfn->wfx_identity.identity_record_present) *identity_out = wfn->wfx_identity;
    return AIM_OK;
}

