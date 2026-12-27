/*
 * aim_molden.c — Molden-format import: the reader, its convention guard, and the AIM-WFX-3.0 text of the result
 *
 * A Molden file lists the basis shells of each atom ([GTO]) and the orbitals as coefficients of the basis functions ([MO]).
 * It names no method, no charge and no multiplicity, and the programs that write it differ in how the functions are normalized
 * and in the order of Cartesian f and g (and, for a few, in the sign of high spherical functions). The reader therefore
 *
 *   1. parses the sections it supports and refuses by name the ones it cannot represent (CONVENTIONS.md, "Molden Import and
 *      Its Convention Guard"): a pseudopotential or core section, a basis that cannot describe a 1s core, a charge that is not
 *      an integer within bounds, a shell that the format gives no order for;
 *   2. computes the overlap matrix of the basis functions and tests the orbitals of the file, all of them (virtual ones
 *      included), for orthonormality under the format's own convention, then, only if that fails, under the listed variants
 *      of the normalization, of the Cartesian order and of the spherical signs; and
 *   3. unrolls the orbitals of the convention that it chose into Cartesian primitives and writes the AIM-WFX-3.0 text that
 *      every consumer reads (the loader, the AIM-H5 import, the JSON container): the primitives, the occupations, the spin
 *      labels of an unrestricted file, the contracted-shell archive, the pair-density status and the import record.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"

#include <ctype.h>
#include <stdarg.h>

/* ---------------------------------------------------------------------------------------------------------------------------
 * Text helpers
 * ------------------------------------------------------------------------------------------------------------------------- */

#define AIM_MOLDEN_MAX_L 5            /* h */
#define AIM_MOLDEN_MAX_CART 21        /* (5 + 1)(5 + 2) / 2 */
#define AIM_MOLDEN_EPS_PASS 1e-6      /* the guard's orthonormality bound: the one that triggers the third-party repair of the WFX loader */
#define AIM_MOLDEN_EPS_LIMIT 1e-3     /* beyond this the orbitals of the file are not orthonormal in any convention: the loader's AIM_DET_ORTHO_TOL */
#define AIM_MOLDEN_MAX_AO 12000       /* basis functions: the overlap matrix is n^2 doubles; beyond this the primitives of the handle exceed what aim holds */
#define AIM_MOLDEN_MAX_ABS_CHARGE 4.0 /* |sum Z - sum occupations| beyond this is taken as missing core electrons */
#define AIM_MOLDEN_CORE_EXPONENT_RATIO 1.0 /* the tightest s exponent of an atom of Z >= 3 must be at least this times Z^2 (CONVENTIONS.md) */

typedef struct aim_molden_sb {
    char  *s;
    size_t n, cap;
    int    fail;
} aim_molden_sb;

static void aim_molden_sb_printf(aim_molden_sb *b, const char *fmt, ...)
{
    if (b->fail) return;
    va_list ap;
    va_start(ap, fmt);
    va_list measure;
    va_copy(measure, ap);
    const int n = vsnprintf(NULL, 0, fmt, measure);
    va_end(measure);
    if (n < 0 || (size_t)n >= SIZE_MAX / 4u - b->n) {
        b->fail = 1;
        va_end(ap);
        return;
    }
    const size_t need = b->n + (size_t)n + 1u;
    if (need > b->cap) {
        size_t cap = b->cap ? b->cap : 4096u;
        while (cap < need) cap *= 2u;
        char *t = (char *)realloc(b->s, cap);
        if (!t) {
            b->fail = 1;
            va_end(ap);
            return;
        }
        b->s = t;
        b->cap = cap;
    }
    if (vsnprintf(b->s + b->n, b->cap - b->n, fmt, ap) != n) b->fail = 1;
    else b->n += (size_t)n;
    va_end(ap);
}

static int32_t aim_molden_refuse(int32_t status, const char *code, const char *fmt, ...)
{
    char msg[360];
    va_list ap;
    va_start(ap, fmt);
    (void)vsnprintf(msg, sizeof(msg), fmt, ap);
    va_end(ap);
    aim_error_detail_set("molden refused [%s]: %s", code, msg);
    return status;
}

/* the span s[0..n) equals the literal, ignoring case */
static int aim_molden_ieq(const char *s, size_t n, const char *lit)
{
    size_t k = 0;
    for (; k < n && lit[k]; ++k) {
        if (tolower((unsigned char)s[k]) != tolower((unsigned char)lit[k])) return 0;
    }
    return k == n && lit[k] == '\0';
}

/* the span starts with the literal, ignoring case */
static int aim_molden_ibegins(const char *s, size_t n, const char *lit)
{
    size_t k = 0;
    for (; lit[k]; ++k) {
        if (k >= n || tolower((unsigned char)s[k]) != tolower((unsigned char)lit[k])) return 0;
    }
    return 1;
}

typedef struct aim_molden_text {
    const char *p, *end;
} aim_molden_text;

/* The next line, with leading and trailing blanks and the carriage return removed; 0 at the end of the text. */
static int aim_molden_next_line(aim_molden_text *t, const char **ls, const char **le)
{
    if (t->p >= t->end) return 0;
    const char *s = t->p;
    const char *e = (const char *)memchr(s, '\n', (size_t)(t->end - s));
    t->p = e ? e + 1 : t->end;
    if (!e) e = t->end;
    while (e > s && (e[-1] == '\r' || e[-1] == ' ' || e[-1] == '\t')) --e;
    while (s < e && (*s == ' ' || *s == '\t')) ++s;
    *ls = s;
    *le = e;
    return 1;
}

static int aim_molden_tok(const char **p, const char *e, const char **ts, size_t *tn)
{
    while (*p < e && (**p == ' ' || **p == '\t')) ++*p;
    if (*p >= e) return 0;
    *ts = *p;
    while (*p < e && **p != ' ' && **p != '\t') ++*p;
    *tn = (size_t)(*p - *ts);
    return 1;
}

/* A finite decimal real (a Fortran D exponent included) that is the whole token; no inf, nan or hexadecimal float. */
static int aim_molden_real(const char *s, size_t n, double *out)
{
    if (n == 0 || n >= 63) return 0;
    char *end = NULL;
    const double v = aim_strtod_fortran(s, &end);
    if (end != s + n || !isfinite(v)) return 0;
    *out = v;
    return 1;
}

static int aim_molden_int(const char *s, size_t n, int32_t *out)
{
    size_t k = 0;
    int neg = 0;
    if (k < n && (s[k] == '+' || s[k] == '-')) neg = s[k++] == '-';
    if (k >= n) return 0;
    int64_t v = 0;
    for (; k < n; ++k) {
        if (s[k] < '0' || s[k] > '9') return 0;
        v = v * 10 + (s[k] - '0');
        if (v > INT32_MAX) return 0;
    }
    *out = (int32_t)(neg ? -v : v);
    return 1;
}

static void aim_molden_copy_span(char *dst, size_t cap, const char *s, size_t n)
{
    size_t k = 0;
    for (; k < n && k + 1 < cap; ++k) {
        const unsigned char c = (unsigned char)s[k];
        dst[k] = (c >= 32u && c < 127u && c != '<' && c != '>') ? (char)c : ' ';
    }
    dst[k] = '\0';
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * The file model
 * ------------------------------------------------------------------------------------------------------------------------- */

typedef struct aim_molden_atom {
    char    label[32];
    int32_t number;     /* the sequence number that [GTO] refers to */
    double  z_col;      /* the charge column */
    int32_t z_elem;     /* the Z of the element named by the label that agrees with the column (0: ghost, -1: none recognised) */
    double  xyz[3];     /* bohr */
} aim_molden_atom;

typedef struct aim_molden_shell {
    int32_t atom;       /* index into the atoms (the atom's number in the file until aim_molden_validate resolves it) */
    int32_t l;
    int32_t nprim;
    int32_t poff;       /* offset of its primitives in the exponent and coefficient arrays */
    int32_t cart;       /* 1 Cartesian, 0 spherical */
    int32_t ao0;        /* first function of the shell, in file order */
    int32_t nao;
    int32_t group;      /* shells of one center, l and exponent list share a group */
} aim_molden_shell;

typedef struct aim_molden_mo {
    double  ene;
    double  occ;
    int32_t spin;       /* AIM_SPIN_ALPHA or AIM_SPIN_BETA (the file's Spin=; Alpha when it has none) */
    int32_t has_ene;
    int32_t has_occ;
    size_t  e0, e1;     /* the entries of its coefficient lines */
} aim_molden_mo;

typedef struct aim_molden_model {
    int32_t n_atoms, n_shells, n_prim, n_ao, n_mo;
    aim_molden_atom  *atoms;
    aim_molden_shell *shells;
    double *exps, *coef;     /* [n_prim]: the file's contraction coefficients (an sp shell is two shells) */
    int32_t cart_l[AIM_MOLDEN_MAX_L + 1]; /* from the shell-type keywords: 1 Cartesian, 0 spherical, -1 not stated */
    int32_t n_atom_header;   /* [N_Atoms], -1 if absent */
    aim_molden_mo *mos;
    size_t  n_ent;
    int32_t *ent_idx;        /* the coefficient lines of every orbital: AO number (1-based) and value */
    double  *ent_val;
    double  *C;              /* [n_mo * n_ao], file order */
    int     have_atoms, have_gto, have_mo, have_sto, have_ecp;
    char    ecp_section[32];
    char    unit_text[24];
    int     bohr;            /* [Atoms] states (AU) */
    char    title[256];
    char    program[64];
    char    preamble[256];
} aim_molden_model;

static void aim_molden_model_free(aim_molden_model *m)
{
    free(m->atoms); free(m->shells); free(m->exps); free(m->coef); free(m->mos);
    free(m->ent_idx); free(m->ent_val); free(m->C);
    memset(m, 0, sizeof(*m));
}

/* the shell letters, in order of l */
static int aim_molden_shell_l(const char *s, size_t n, int *is_sp)
{
    *is_sp = 0;
    if (n == 2 && tolower((unsigned char)s[0]) == 's' && tolower((unsigned char)s[1]) == 'p') {
        *is_sp = 1;
        return 0;
    }
    if (n != 1) return -1;
    static const char letters[] = "spdfghiklm";
    for (int l = 0; letters[l]; ++l) {
        if (tolower((unsigned char)s[0]) == letters[l]) return l;
    }
    return -1;
}

static void aim_molden_program_from_text(const char *text, char *program, size_t cap)
{
    if (program[0]) return;
    static const char *const names[][2] = {
        {"pyscf", "pyscf"}, {"orca", "orca"}, {"psi4", "psi4"}, {"molpro", "molpro"}, {"openmolcas", "openmolcas"},
        {"molcas", "molcas"}, {"turbomole", "turbomole"}, {"tm2molden", "turbomole"}, {"multiwfn", "multiwfn"},
        {"gaussian", "gaussian"}, {"cfour", "cfour"}, {"dalton", "dalton"}, {"bagel", "bagel"}, {"gamess", "gamess"},
        {"nwchem", "nwchem"}, {"q-chem", "qchem"}, {"qchem", "qchem"}, {"cp2k", "cp2k"}, {"bdf", "bdf"},
        {"lowdin", "openlowdin"}, {"xtb", "xtb"}};
    char low[256];
    size_t n = 0;
    for (; text[n] && n + 1 < sizeof(low); ++n) low[n] = (char)tolower((unsigned char)text[n]);
    low[n] = '\0';
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
        if (strstr(low, names[i][0])) {
            (void)snprintf(program, cap, "%s", names[i][1]);
            return;
        }
    }
}

/* the Z of an element symbol (case-insensitive, 1 or 2 letters), D and T taken as hydrogen; 0 if it is none */
static int32_t aim_molden_symbol_z(const char *s, size_t n)
{
    if (n == 1 && (tolower((unsigned char)s[0]) == 'd' || tolower((unsigned char)s[0]) == 't')) return 1;
    for (int32_t z = 1; z <= 118; ++z) {
        const char *sym = aim_element_symbol(z);
        if (sym && aim_molden_ieq(s, n, sym)) return z;
    }
    return 0;
}

/* The element of an atom label (its leading letters: C, C1, Cl3, Fe_2) against the charge column. Returns the Z of the element when the
 * column agrees with it, 0 for a ghost centre (column 0) or a label that names no element (the column is trusted), and -1 when the label
 * names an element and the column is another number: an effective core charge. */
static int32_t aim_molden_label_z(const char *label, double z_col)
{
    size_t nl = 0;
    while (label[nl] && isalpha((unsigned char)label[nl])) ++nl;
    /* the leading letters name an element either as two letters or as one: a protein atom name such as CA, HG, NE or OS is a carbon, a
     * hydrogen, a nitrogen or an oxygen to the program that wrote it, and calcium, mercury, neon or osmium to the symbol table, so the
     * charge column decides between the two readings */
    const int32_t z2 = nl >= 2 ? aim_molden_symbol_z(label, 2) : 0;
    const int32_t z1 = nl >= 1 ? aim_molden_symbol_z(label, 1) : 0;
    if (z2 > 0 && (double)z2 == z_col) return z2;
    if (z1 > 0 && (double)z1 == z_col) return z1;
    if (z_col == 0.0) return 0;
    if (z2 == 0 && z1 == 0) return 0;
    return -1;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * Parser
 * ------------------------------------------------------------------------------------------------------------------------- */

/* Grow the array that *(void **)pp points to so that it holds need elements of elem bytes (the pointer is read and written through memcpy). */
static int aim_molden_reserve(void *pp, size_t *cap, size_t need, size_t elem)
{
    if (need <= *cap) return 1;
    size_t c = *cap ? *cap : 64u;
    while (c < need) {
        if (c > SIZE_MAX / 2u) return 0;
        c *= 2u;
    }
    if (c > SIZE_MAX / elem) return 0;
    void *cur = NULL;
    memcpy(&cur, pp, sizeof(cur));
    void *t = realloc(cur, c * elem);
    if (!t) return 0;
    memcpy(pp, &t, sizeof(t));
    *cap = c;
    return 1;
}

typedef struct aim_molden_parse_state {
    size_t cap_atoms, cap_shells, cap_prim, cap_mos, cap_ent;
    int    sec;
    int    gto_atom;       /* number (the [Atoms] column) of the atom whose block is being read, -1 before the first block */
    int    prim_left;      /* primitives of the current shell still to read */
    int    cur_sp;         /* the current shell is the s part of an sp shell: the p part follows */
    int32_t cur_shell;     /* index of the current shell (the s shell of an sp pair) */
    int32_t cur_nprim;
    int    mo_started;     /* an orbital header was seen */
    int    mo_have_coef;
    int    mo_seen_sym, mo_seen_ene, mo_seen_spin, mo_seen_occ;
    int    title_lines;
    int    core_data;      /* [Core] or [Nval]: a data line with a nonzero count was seen */
} aim_molden_parse_state;

enum {
    AIM_MOLDEN_SEC_NONE = 0, AIM_MOLDEN_SEC_TITLE, AIM_MOLDEN_SEC_PROGRAM, AIM_MOLDEN_SEC_NATOMS, AIM_MOLDEN_SEC_ATOMS,
    AIM_MOLDEN_SEC_GTO, AIM_MOLDEN_SEC_MO, AIM_MOLDEN_SEC_ECP, AIM_MOLDEN_SEC_CORE, AIM_MOLDEN_SEC_SKIP
};

static int32_t aim_molden_flush_mo(aim_molden_model *m, aim_molden_parse_state *ps)
{
    if (!ps->mo_started) return AIM_OK;
    aim_molden_mo *mo = &m->mos[m->n_mo - 1];
    if (!mo->has_occ) {
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "orbital %d of [MO] has no Occup= line", (int)m->n_mo);
    }
    mo->e1 = m->n_ent;
    ps->mo_started = 0;
    ps->mo_have_coef = 0;
    ps->mo_seen_sym = ps->mo_seen_ene = ps->mo_seen_spin = ps->mo_seen_occ = 0;
    return AIM_OK;
}

static int32_t aim_molden_section_header(aim_molden_model *m, aim_molden_parse_state *ps, const char *ls, const char *le)
{
    int32_t rc = aim_molden_flush_mo(m, ps);
    if (rc != AIM_OK) return rc;
    if (ps->sec == AIM_MOLDEN_SEC_GTO && ps->prim_left > 0) {
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "[GTO] is cut inside a shell: %d of its primitives are missing", (int)ps->prim_left);
    }
    const char *close = (const char *)memchr(ls, ']', (size_t)(le - ls));
    if (!close) return aim_molden_refuse(AIM_ERR_PARSE, "parse", "a section header without ']': \"%.40s\"", ls);
    const char *name = ls + 1;
    size_t nn = (size_t)(close - name);
    while (nn > 0 && (name[nn - 1] == ' ')) --nn;
    while (nn > 0 && name[0] == ' ') { ++name; --nn; }
    const char *rest = close + 1;
    const size_t nrest = (size_t)(le - rest);
    ps->sec = AIM_MOLDEN_SEC_SKIP;
    if (aim_molden_ieq(name, nn, "molden format")) {
        ps->sec = AIM_MOLDEN_SEC_NONE;
    } else if (aim_molden_ieq(name, nn, "title")) {
        ps->sec = AIM_MOLDEN_SEC_TITLE;
    } else if (aim_molden_ieq(name, nn, "program")) {
        ps->sec = AIM_MOLDEN_SEC_PROGRAM;
        const char *q = rest, *ts = NULL;
        size_t tn = 0;
        if (aim_molden_tok(&q, le, &ts, &tn)) {
            char low[64];
            size_t k = 0;
            for (; k < tn && k + 1 < sizeof(low); ++k) low[k] = (char)tolower((unsigned char)ts[k]);
            low[k] = '\0';
            if (!m->program[0]) (void)snprintf(m->program, sizeof(m->program), "%s", low);
        }
    } else if (aim_molden_ieq(name, nn, "n_atoms")) {
        ps->sec = AIM_MOLDEN_SEC_NATOMS;
        const char *q = rest, *ts = NULL;
        size_t tn = 0;
        int32_t v = 0;
        if (aim_molden_tok(&q, le, &ts, &tn) && aim_molden_int(ts, tn, &v)) m->n_atom_header = v;
    } else if (aim_molden_ieq(name, nn, "atoms")) {
        ps->sec = AIM_MOLDEN_SEC_ATOMS;
        m->have_atoms = 1;
        const char *q = rest, *ts = NULL;
        size_t tn = 0;
        int unit = 0;
        while (aim_molden_tok(&q, rest + nrest, &ts, &tn)) {
            while (tn > 0 && (*ts == '(' || *ts == '{')) { ++ts; --tn; }
            while (tn > 0 && (ts[tn - 1] == ')' || ts[tn - 1] == '}')) --tn;
            if (aim_molden_ieq(ts, tn, "au") || aim_molden_ieq(ts, tn, "bohr") || aim_molden_ieq(ts, tn, "a.u.")) unit = 1;
            else if (aim_molden_ieq(ts, tn, "angs") || aim_molden_ieq(ts, tn, "angstrom") || aim_molden_ieq(ts, tn, "angstroms")) unit = 2;
        }
        if (unit == 0) {
            return aim_molden_refuse(AIM_ERR_PARSE, "atoms_unit", "[Atoms] must state its unit, (AU) or (Angs), and has \"%.*s\"",
                                     (int)(nrest > 30 ? 30 : nrest), rest);
        }
        m->bohr = unit == 1;
    } else if (aim_molden_ieq(name, nn, "gto")) {
        ps->sec = AIM_MOLDEN_SEC_GTO;
        m->have_gto = 1;
        ps->gto_atom = -1;
        ps->prim_left = 0;
    } else if (aim_molden_ieq(name, nn, "mo")) {
        ps->sec = AIM_MOLDEN_SEC_MO;
        m->have_mo = 1;
    } else if (aim_molden_ieq(name, nn, "sto")) {
        m->have_sto = 1;
    } else if (aim_molden_ieq(name, nn, "pseudo") || aim_molden_ieq(name, nn, "ecp") || aim_molden_ieq(name, nn, "pseudopotential") ||
               aim_molden_ieq(name, nn, "pseudopotentials")) {
        ps->sec = AIM_MOLDEN_SEC_ECP;
        aim_molden_copy_span(m->ecp_section, sizeof(m->ecp_section), name, nn);
    } else if (aim_molden_ieq(name, nn, "core") || aim_molden_ieq(name, nn, "nval")) {
        ps->sec = AIM_MOLDEN_SEC_CORE;
        aim_molden_copy_span(m->ecp_section, sizeof(m->ecp_section), name, nn);
        ps->core_data = 0;
    } else if (aim_molden_ieq(name, nn, "5d") || aim_molden_ieq(name, nn, "5d7f")) {
        m->cart_l[2] = 0;
        m->cart_l[3] = 0;
    } else if (aim_molden_ieq(name, nn, "5d10f")) {
        m->cart_l[2] = 0;
        m->cart_l[3] = 1;
    } else if (aim_molden_ieq(name, nn, "7f")) {
        /* spherical f; the d shells keep what the other keywords say (Cartesian when there is none), and OpenMolcas writes [5D] and [7F]
         * together for a basis that is spherical in both */
        m->cart_l[3] = 0;
    } else if (aim_molden_ieq(name, nn, "9g")) {
        m->cart_l[4] = 0;
        m->cart_l[5] = 0;
    } else if (aim_molden_ieq(name, nn, "6d")) {
        m->cart_l[2] = 1;
    } else if (aim_molden_ieq(name, nn, "10f")) {
        m->cart_l[3] = 1;
    } else if (aim_molden_ieq(name, nn, "15g")) {
        m->cart_l[4] = 1;
    } else if (aim_molden_ieq(name, nn, "11h")) {
        m->cart_l[5] = 0;
    } else if (aim_molden_ieq(name, nn, "21h")) {
        m->cart_l[5] = 1;
    }
    return AIM_OK;
}

static int32_t aim_molden_parse_atom_line(aim_molden_model *m, aim_molden_parse_state *ps, const char *ls, const char *le)
{
    const char *q = ls, *t[6];
    size_t n[6];
    for (int k = 0; k < 6; ++k) {
        if (!aim_molden_tok(&q, le, &t[k], &n[k])) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "an [Atoms] line needs a label, a number, a charge and three coordinates: \"%.*s\"",
                                     (int)(le - ls > 60 ? 60 : le - ls), ls);
        }
    }
    if (!aim_molden_reserve(&m->atoms, &ps->cap_atoms, (size_t)m->n_atoms + 1u, sizeof(*m->atoms))) return AIM_ERR_NOMEM;
    aim_molden_atom *a = &m->atoms[m->n_atoms];
    memset(a, 0, sizeof(*a));
    aim_molden_copy_span(a->label, sizeof(a->label), t[0], n[0]);
    double xyz[3], zc;
    if (!aim_molden_int(t[1], n[1], &a->number) || !aim_molden_real(t[2], n[2], &zc) ||
        !aim_molden_real(t[3], n[3], &xyz[0]) || !aim_molden_real(t[4], n[4], &xyz[1]) || !aim_molden_real(t[5], n[5], &xyz[2])) {
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "an [Atoms] line has a field that is not a number: \"%.*s\"",
                                 (int)(le - ls > 60 ? 60 : le - ls), ls);
    }
    if (zc < 0.0 || zc > 118.0 || zc != floor(zc)) {
        return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "ecp_charge_column",
                                 "the charge column of atom %d (%s) is %g, which is no atomic number (0 to 118)", a->number, a->label, zc);
    }
    a->z_col = zc;
    const double f = m->bohr ? 1.0 : AIM_ANGSTROM_TO_BOHR;
    for (int k = 0; k < 3; ++k) a->xyz[k] = xyz[k] * f;
    for (int32_t i = 0; i < m->n_atoms; ++i) {
        if (m->atoms[i].number == a->number) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "atom number %d is listed twice in [Atoms]", a->number);
        }
    }
    ++m->n_atoms;
    return AIM_OK;
}

static int32_t aim_molden_parse_gto_line(aim_molden_model *m, aim_molden_parse_state *ps, const char *ls, const char *le)
{
    const char *q = ls, *t0 = NULL, *t1 = NULL, *t2 = NULL;
    size_t n0 = 0, n1 = 0, n2 = 0;
    if (!aim_molden_tok(&q, le, &t0, &n0)) return AIM_OK;
    if (ps->prim_left > 0) {
        /* a primitive: exponent, coefficient (and the p coefficient of an sp shell) */
        double e, c1, c2 = 0.0;
        const int want_sp = ps->cur_sp;
        if (!aim_molden_tok(&q, le, &t1, &n1) || !aim_molden_real(t0, n0, &e) || !aim_molden_real(t1, n1, &c1) ||
            (want_sp && (!aim_molden_tok(&q, le, &t2, &n2) || !aim_molden_real(t2, n2, &c2)))) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "a [GTO] primitive of atom %d needs an exponent and %s: \"%.*s\"",
                                     ps->gto_atom > 0 ? ps->gto_atom : 0,
                                     want_sp ? "two coefficients (an sp shell)" : "a coefficient", (int)(le - ls > 60 ? 60 : le - ls), ls);
        }
        if (!aim_alpha_ok(e)) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "a [GTO] exponent of atom %d is %g, outside 1e-30..1e30",
                                     ps->gto_atom > 0 ? ps->gto_atom : 0, e);
        }
        const aim_molden_shell *sh = &m->shells[ps->cur_shell];
        const int32_t k = sh->nprim - ps->prim_left;
        if (want_sp) {
            const aim_molden_shell *shp = &m->shells[ps->cur_shell + 1];
            m->exps[sh->poff + k] = e;
            m->coef[sh->poff + k] = c1;
            m->exps[shp->poff + k] = e;
            m->coef[shp->poff + k] = c2;
        } else {
            m->exps[sh->poff + k] = e;
            m->coef[sh->poff + k] = c1;
        }
        --ps->prim_left;
        return AIM_OK;
    }
    /* an atom line (number, 0) or a shell line (letter, nprim, scale) */
    if (isdigit((unsigned char)t0[0])) {
        int32_t number = 0;
        if (!aim_molden_int(t0, n0, &number)) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "a [GTO] atom line \"%.*s\" is not an atom number", (int)(le - ls > 40 ? 40 : le - ls), ls);
        }
        /* the atom is named by its number only: the order of the sections is not fixed (Dalton writes [GTO] before [Atoms]), so the
         * number is resolved against [Atoms] once the file is read (aim_molden_validate) */
        if (number < 1) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "a [GTO] atom line gives the atom number %d: the numbers start at 1", (int)number);
        }
        for (int32_t s = 0; s < m->n_shells; ++s) {
            if (m->shells[s].atom == number && ps->gto_atom != number) {
                return aim_molden_refuse(AIM_ERR_PARSE, "parse", "[GTO] gives atom %d a second basis block", number);
            }
        }
        ps->gto_atom = number;
        return AIM_OK;
    }
    int is_sp = 0;
    const int l = aim_molden_shell_l(t0, n0, &is_sp);
    int32_t nprim = 0;
    if (l < 0 || !aim_molden_tok(&q, le, &t1, &n1) || !aim_molden_int(t1, n1, &nprim) || nprim < 1) {
        if (l < 0 && n0 == 1 && isalpha((unsigned char)t0[0])) {
            return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "unsupported_shell",
                                     "shell label '%c' in [GTO]: the format defines s, p, d, f, g and h shells (and sp)", t0[0]);
        }
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "a [GTO] line that is neither an atom line nor a shell line: \"%.*s\"",
                                 (int)(le - ls > 60 ? 60 : le - ls), ls);
    }
    if (l > AIM_MOLDEN_MAX_L) {
        return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "unsupported_shell", "a shell of angular momentum %d: the format gives functions only up to h (l = 5)", l);
    }
    if (ps->gto_atom < 1) {
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "a [GTO] shell line before the first atom line");
    }
    if (nprim > 4096) {
        return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "unsupported_shell", "a shell of %d primitives", (int)nprim);
    }
    const int nsh = is_sp ? 2 : 1;
    if (nprim <= 0 || m->n_shells > INT32_MAX - nsh || nprim > (INT32_MAX - m->n_prim) / nsh) {
        return aim_molden_refuse(AIM_ERR_RANGE, "unsupported_shell", "shell or primitive count exceeds INT32_MAX");
    }
    if (!aim_molden_reserve(&m->shells, &ps->cap_shells, (size_t)m->n_shells + (size_t)nsh, sizeof(*m->shells))) return AIM_ERR_NOMEM;
    {
        const size_t need = (size_t)m->n_prim + (size_t)nsh * (size_t)nprim;
        size_t cap_a = ps->cap_prim, cap_b = ps->cap_prim;
        if (!aim_molden_reserve(&m->exps, &cap_a, need, sizeof(double)) || !aim_molden_reserve(&m->coef, &cap_b, need, sizeof(double))) {
            return AIM_ERR_NOMEM;
        }
        ps->cap_prim = cap_a;
    }
    ps->cur_shell = m->n_shells;
    ps->cur_nprim = nprim;
    ps->cur_sp = is_sp;
    for (int s = 0; s < nsh; ++s) {
        aim_molden_shell *sh = &m->shells[m->n_shells++];
        memset(sh, 0, sizeof(*sh));
        sh->atom = ps->gto_atom;
        sh->l = is_sp ? s : l;
        sh->nprim = nprim;
        sh->poff = m->n_prim;
        m->n_prim += nprim;
    }
    ps->prim_left = nprim;
    return AIM_OK;
}

static int32_t aim_molden_parse_mo_line(aim_molden_model *m, aim_molden_parse_state *ps, const char *ls, const char *le)
{
    /* a key line: Sym=, Ene=, Spin=, Occup= */
    const char *eq = (const char *)memchr(ls, '=', (size_t)(le - ls));
    if (eq && isalpha((unsigned char)ls[0])) {
        const char *kend = eq;
        while (kend > ls && kend[-1] == ' ') --kend;
        const size_t kn = (size_t)(kend - ls);
        const char *vs = eq + 1;
        while (vs < le && (*vs == ' ' || *vs == '\t')) ++vs;
        const size_t vn = (size_t)(le - vs);
        int key = 0;
        if (aim_molden_ieq(ls, kn, "sym")) key = 1;
        else if (aim_molden_ieq(ls, kn, "ene")) key = 2;
        else if (aim_molden_ieq(ls, kn, "spin")) key = 3;
        else if (aim_molden_ieq(ls, kn, "occup")) key = 4;
        else {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "an [MO] line with the key \"%.*s=\" (Sym, Ene, Spin and Occup are the keys)",
                                     (int)(kn > 20 ? 20 : kn), ls);
        }
        const int seen = key == 1 ? ps->mo_seen_sym : key == 2 ? ps->mo_seen_ene : key == 3 ? ps->mo_seen_spin : ps->mo_seen_occ;
        if (ps->mo_started && (ps->mo_have_coef || seen)) {
            int32_t rc = aim_molden_flush_mo(m, ps);
            if (rc != AIM_OK) return rc;
        }
        if (!ps->mo_started) {
            if (!aim_molden_reserve(&m->mos, &ps->cap_mos, (size_t)m->n_mo + 1u, sizeof(*m->mos))) return AIM_ERR_NOMEM;
            aim_molden_mo *mo = &m->mos[m->n_mo++];
            memset(mo, 0, sizeof(*mo));
            mo->spin = AIM_SPIN_ALPHA;
            mo->e0 = m->n_ent;
            ps->mo_started = 1;
        }
        aim_molden_mo *mo = &m->mos[m->n_mo - 1];
        if (key == 1) {
            ps->mo_seen_sym = 1;
        } else if (key == 2) {
            ps->mo_seen_ene = 1;
            if (!aim_molden_real(vs, vn, &mo->ene)) {
                return aim_molden_refuse(AIM_ERR_PARSE, "parse", "orbital %d: Ene= is not a number: \"%.*s\"", (int)m->n_mo, (int)(vn > 30 ? 30 : vn), vs);
            }
            mo->has_ene = 1;
        } else if (key == 3) {
            ps->mo_seen_spin = 1;
            if (aim_molden_ieq(vs, vn, "alpha")) mo->spin = AIM_SPIN_ALPHA;
            else if (aim_molden_ieq(vs, vn, "beta")) mo->spin = AIM_SPIN_BETA;
            else {
                return aim_molden_refuse(AIM_ERR_PARSE, "parse", "orbital %d: Spin= is \"%.*s\", not Alpha or Beta", (int)m->n_mo, (int)(vn > 20 ? 20 : vn), vs);
            }
        } else {
            ps->mo_seen_occ = 1;
            if (!aim_molden_real(vs, vn, &mo->occ)) {
                return aim_molden_refuse(AIM_ERR_PARSE, "parse", "orbital %d: Occup= is not a number: \"%.*s\"", (int)m->n_mo, (int)(vn > 30 ? 30 : vn), vs);
            }
            mo->has_occ = 1;
        }
        return AIM_OK;
    }
    /* a coefficient line: AO number, coefficient */
    if (!ps->mo_started) {
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "[MO] has a coefficient line before the first orbital header: \"%.*s\"", (int)(le - ls > 40 ? 40 : le - ls), ls);
    }
    const char *q = ls, *t0 = NULL, *t1 = NULL;
    size_t n0 = 0, n1 = 0;
    int32_t idx = 0;
    double v = 0.0;
    if (!aim_molden_tok(&q, le, &t0, &n0) || !aim_molden_tok(&q, le, &t1, &n1) || !aim_molden_int(t0, n0, &idx) || idx < 1 ||
        !aim_molden_real(t1, n1, &v)) {
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "orbital %d: a coefficient line must be an AO number and a number: \"%.*s\"",
                                 (int)m->n_mo, (int)(le - ls > 40 ? 40 : le - ls), ls);
    }
    {
        size_t cap_i = ps->cap_ent, cap_v = ps->cap_ent;
        if (!aim_molden_reserve(&m->ent_idx, &cap_i, m->n_ent + 1u, sizeof(int32_t)) ||
            !aim_molden_reserve(&m->ent_val, &cap_v, m->n_ent + 1u, sizeof(double))) {
            return AIM_ERR_NOMEM;
        }
        ps->cap_ent = cap_i;
    }
    m->ent_idx[m->n_ent] = idx;
    m->ent_val[m->n_ent] = v;
    ++m->n_ent;
    ps->mo_have_coef = 1;
    return AIM_OK;
}

static int32_t aim_molden_parse(const char *buf, size_t len, aim_molden_model *m)
{
    memset(m, 0, sizeof(*m));
    for (int l = 0; l <= AIM_MOLDEN_MAX_L; ++l) m->cart_l[l] = -1;
    m->n_atom_header = -1;
    aim_molden_parse_state ps;
    memset(&ps, 0, sizeof(ps));
    ps.gto_atom = -1;
    aim_molden_text t = {buf, buf + len};
    if (len >= 3 && (unsigned char)buf[0] == 0xEF && (unsigned char)buf[1] == 0xBB && (unsigned char)buf[2] == 0xBF) t.p += 3;
    const char *ls, *le;
    int32_t rc = AIM_OK;
    int first_content = 1;
    while (rc == AIM_OK && aim_molden_next_line(&t, &ls, &le)) {
        if (ls == le) continue;
        if (*ls == '[') {
            first_content = 0;
            rc = aim_molden_section_header(m, &ps, ls, le);
            continue;
        }
        if (*ls == '#') continue;
        switch (ps.sec) {
        case AIM_MOLDEN_SEC_NONE:
            if (first_content || !m->preamble[0]) {
                aim_molden_copy_span(m->preamble, sizeof(m->preamble), ls, (size_t)(le - ls));
                aim_molden_program_from_text(m->preamble, m->program, sizeof(m->program));
            }
            first_content = 0;
            break;
        case AIM_MOLDEN_SEC_TITLE:
            if (ps.title_lines++ == 0) aim_molden_copy_span(m->title, sizeof(m->title), ls, (size_t)(le - ls));
            aim_molden_program_from_text(m->title, m->program, sizeof(m->program));
            break;
        case AIM_MOLDEN_SEC_NATOMS: {
            const char *q = ls, *ts = NULL;
            size_t tn = 0;
            int32_t v = 0;
            if (aim_molden_tok(&q, le, &ts, &tn) && aim_molden_int(ts, tn, &v)) m->n_atom_header = v;
            break;
        }
        case AIM_MOLDEN_SEC_ATOMS:
            rc = aim_molden_parse_atom_line(m, &ps, ls, le);
            break;
        case AIM_MOLDEN_SEC_GTO:
            rc = aim_molden_parse_gto_line(m, &ps, ls, le);
            break;
        case AIM_MOLDEN_SEC_MO:
            rc = aim_molden_parse_mo_line(m, &ps, ls, le);
            break;
        case AIM_MOLDEN_SEC_ECP:
            m->have_ecp = 1;
            break;
        case AIM_MOLDEN_SEC_CORE: {
            /* "atom : ncore" or "atom ncore": a nonzero count is a core that the file does not carry */
            const char *q = ls, *ts = NULL, *last = NULL;
            size_t tn = 0, lastn = 0;
            while (aim_molden_tok(&q, le, &ts, &tn)) {
                last = ts;
                lastn = tn;
            }
            double v = 0.0;
            if (!last || !aim_molden_real(last, lastn, &v) || v != 0.0) m->have_ecp = 1;
            break;
        }
        default:
            break;
        }
    }
    if (rc == AIM_OK && ps.sec == AIM_MOLDEN_SEC_GTO && ps.prim_left > 0) {
        rc = aim_molden_refuse(AIM_ERR_PARSE, "parse", "[GTO] ends inside a shell: %d of its primitives are missing", (int)ps.prim_left);
    }
    if (rc == AIM_OK) rc = aim_molden_flush_mo(m, &ps);
    return rc;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * Checks of the file and the basis model
 * ------------------------------------------------------------------------------------------------------------------------- */

static int32_t aim_molden_ao_count(int32_t l, int32_t cart)
{
    return cart ? (l + 1) * (l + 2) / 2 : 2 * l + 1;
}

static int32_t aim_molden_validate(aim_molden_model *m)
{
    if (m->have_sto) {
        return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "sto_basis", "the file has a [STO] section: Slater-type functions are not Gaussian primitives and are not imported");
    }
    if (m->have_ecp) {
        return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "ecp_section",
                                 "the file has a [%s] section: an effective core potential removes core electrons and their density, and the "
                                 "format carries neither", m->ecp_section[0] ? m->ecp_section : "Pseudo");
    }
    if (!m->have_atoms || m->n_atoms < 1) return aim_molden_refuse(AIM_ERR_PARSE, "missing_section", "no [Atoms] section, or it lists no atom");
    if (!m->have_gto || m->n_shells < 1) return aim_molden_refuse(AIM_ERR_PARSE, "missing_section", "no [GTO] section, or it lists no shell");
    if (!m->have_mo || m->n_mo < 1) return aim_molden_refuse(AIM_ERR_PARSE, "missing_section", "no [MO] section, or it lists no orbital");
    if (m->n_atom_header >= 0 && m->n_atom_header != m->n_atoms) {
        return aim_molden_refuse(AIM_ERR_PARSE, "parse", "[N_Atoms] says %d atoms and [Atoms] lists %d", (int)m->n_atom_header, (int)m->n_atoms);
    }
    if (m->n_atoms > AIM_MAX_SQUARE || m->n_mo > AIM_MAX_SQUARE) return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "unsupported_shell", "more than %d atoms or orbitals", AIM_MAX_SQUARE);
    /* a shell holds the number of its atom (the [Atoms] column), whichever section came first: it becomes the index of the atom */
    for (int32_t s = 0; s < m->n_shells; ++s) {
        int32_t idx = -1;
        for (int32_t a = 0; a < m->n_atoms && idx < 0; ++a) {
            if (m->atoms[a].number == m->shells[s].atom) idx = a;
        }
        if (idx < 0) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "[GTO] describes atom %d, which [Atoms] does not list", (int)m->shells[s].atom);
        }
        m->shells[s].atom = idx;
    }
    /* the charge column against the element of the label */
    for (int32_t a = 0; a < m->n_atoms; ++a) {
        aim_molden_atom *at = &m->atoms[a];
        at->z_elem = aim_molden_label_z(at->label, at->z_col);
        if (at->z_elem < 0) {
            return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "ecp_charge_column",
                                     "atom %d (%s) has charge column %g, which is not the atomic number of its element: an effective core charge "
                                     "stands for a pseudopotential, and the file does not carry its core", at->number, at->label, at->z_col);
        }
    }
    /* the basis of each charged atom: the shell flags, the function count, and a core that the basis can describe */
    int32_t ao = 0;
    for (int32_t s = 0; s < m->n_shells; ++s) {
        aim_molden_shell *sh = &m->shells[s];
        if (sh->l <= 1) {
            sh->cart = 0;
        } else {
            int c = m->cart_l[sh->l];
            if (c < 0) c = (sh->l <= 4) ? 1 : -1;
            if (c < 0) {
                return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "cartesian_h",
                                         "an h shell without [9G] or [11H]: the format gives no order for Cartesian h functions, and the file does not say they are spherical");
            }
            if (c == 1 && sh->l == 5) {
                return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "cartesian_h", "Cartesian h functions: the format gives no order for them");
            }
            sh->cart = c;
        }
        sh->ao0 = ao;
        sh->nao = aim_molden_ao_count(sh->l, sh->cart);
        ao += sh->nao;
        if (ao > AIM_MOLDEN_MAX_AO) {
            return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "unsupported_shell", "more than %d basis functions", AIM_MOLDEN_MAX_AO);
        }
    }
    m->n_ao = ao;
    /* functions of the l <= 1 shells are Cartesian-ordered (x, y, z) in either form: mark them with the form of the file so that the
     * archive is uniform */
    int any_sph = 0;
    for (int32_t s = 0; s < m->n_shells; ++s) {
        if (m->shells[s].l >= 2 && !m->shells[s].cart) any_sph = 1;
    }
    for (int32_t s = 0; s < m->n_shells; ++s) {
        if (m->shells[s].l <= 1) m->shells[s].cart = any_sph ? 0 : 1;
    }
    for (int32_t a = 0; a < m->n_atoms; ++a) {
        const double z = m->atoms[a].z_col;
        int has_basis = 0;
        for (int32_t s = 0; s < m->n_shells; ++s) {
            if (m->shells[s].atom == a) has_basis = 1;
        }
        if (z > 0.0 && !has_basis) {
            return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "atom_without_basis",
                                     "atom %d (%s, Z = %g) has no [GTO] block: a charge without basis functions is a point charge, which the import does not represent",
                                     m->atoms[a].number, m->atoms[a].label, z);
        }
    }
    /* the groups: shells of one atom, angular momentum and exponent list are separate contractions of one native shell */
    for (int32_t s = 0; s < m->n_shells; ++s) {
        m->shells[s].group = s;
        for (int32_t r = 0; r < s; ++r) {
            const aim_molden_shell *a = &m->shells[r], *b = &m->shells[s];
            if (a->group != r || a->atom != b->atom || a->l != b->l || a->cart != b->cart || a->nprim != b->nprim) continue;
            if (memcmp(m->exps + a->poff, m->exps + b->poff, (size_t)a->nprim * sizeof(double)) == 0) {
                m->shells[s].group = r;
                break;
            }
        }
    }
    /* the orbitals: the lists of coefficients against the basis */
    int32_t max_idx = 0, first_count = -1, dense = 1;
    for (int32_t i = 0; i < m->n_mo; ++i) {
        const aim_molden_mo *mo = &m->mos[i];
        const int32_t cnt = (int32_t)(mo->e1 - mo->e0);
        if (first_count < 0) first_count = cnt;
        if (cnt != first_count) dense = 0;
        for (size_t e = mo->e0; e < mo->e1; ++e) {
            if (m->ent_idx[e] > max_idx) max_idx = m->ent_idx[e];
        }
    }
    if (max_idx > m->n_ao || (dense && first_count > 0 && first_count != m->n_ao)) {
        char flags[96] = "";
        (void)snprintf(flags, sizeof(flags), "d %s, f %s, g %s", m->cart_l[2] == 0 ? "spherical" : "Cartesian",
                       m->cart_l[3] == 0 ? "spherical" : "Cartesian", m->cart_l[4] == 0 ? "spherical" : "Cartesian");
        return aim_molden_refuse(AIM_ERR_PARSE, "ao_count",
                                 "the orbitals list %d basis functions, and [GTO] with the shell-type keywords of the file (%s) has %d",
                                 (int)(max_idx > m->n_ao ? max_idx : first_count), flags, (int)m->n_ao);
    }
    /* dense coefficient matrix in file order */
    const size_t nn = (size_t)m->n_mo * (size_t)m->n_ao;
    m->C = (double *)calloc(nn ? nn : 1u, sizeof(double));
    if (!m->C) return AIM_ERR_NOMEM;
    uint8_t *seen = (uint8_t *)calloc((size_t)m->n_ao, 1u);
    if (!seen) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < m->n_mo; ++i) {
        const aim_molden_mo *mo = &m->mos[i];
        memset(seen, 0, (size_t)m->n_ao);
        for (size_t e = mo->e0; e < mo->e1; ++e) {
            const int32_t k = m->ent_idx[e] - 1;
            if (seen[k]) {
                free(seen);
                return aim_molden_refuse(AIM_ERR_PARSE, "parse", "orbital %d lists basis function %d twice", (int)i + 1, (int)k + 1);
            }
            seen[k] = 1;
            m->C[(size_t)i * (size_t)m->n_ao + (size_t)k] = m->ent_val[e];
        }
    }
    free(seen);
    return AIM_OK;
}

/* An atom of Z >= 3 whose basis has no s function tight enough for its 1s core has the basis of a pseudopotential or of a valence-only
 * method (CONVENTIONS.md: the tightest s exponent of an all-electron basis set is at least 1.79 Z^2, that of a valence basis at most
 * about 0.5 Z^2). */
static int32_t aim_molden_check_cores(const aim_molden_model *m)
{
    for (int32_t a = 0; a < m->n_atoms; ++a) {
        const double z = m->atoms[a].z_col;
        if (!(z >= 3.0)) continue;
        double emax_s = 0.0;
        for (int32_t s = 0; s < m->n_shells; ++s) {
            if (m->shells[s].atom != a || m->shells[s].l != 0) continue;
            for (int32_t k = 0; k < m->shells[s].nprim; ++k) {
                if (m->exps[m->shells[s].poff + k] > emax_s) emax_s = m->exps[m->shells[s].poff + k];
            }
        }
        if (emax_s < AIM_MOLDEN_CORE_EXPONENT_RATIO * z * z) {
            return aim_molden_refuse(AIM_ERR_UNSUPPORTED, "ecp_core_basis",
                                     "atom %d (%s, Z = %g): the tightest s exponent is %.4g, below %.1f x Z^2 = %.4g; a basis that cannot describe the 1s core "
                                     "belongs to a pseudopotential, which the file does not carry",
                                     m->atoms[a].number, m->atoms[a].label, z, emax_s, AIM_MOLDEN_CORE_EXPONENT_RATIO,
                                     AIM_MOLDEN_CORE_EXPONENT_RATIO * z * z);
        }
    }
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * Overlap matrix of the basis functions under one reading of the contraction
 * ------------------------------------------------------------------------------------------------------------------------- */

typedef struct aim_molden_tables {
    double T[AIM_MOLDEN_MAX_L + 1][2][AIM_MOLDEN_MAX_CART * AIM_MOLDEN_MAX_CART];
    int8_t mono[AIM_MOLDEN_MAX_L + 1][AIM_MOLDEN_MAX_CART][3]; /* the lexicographic monomials of each l */
} aim_molden_tables;

static int32_t aim_molden_tables_build(aim_molden_tables *tb, const aim_molden_model *m)
{
    memset(tb, 0, sizeof(*tb));
    for (int l = 0; l <= AIM_MOLDEN_MAX_L; ++l) {
        int idx = 0;
        for (int lx = l; lx >= 0; --lx) {
            for (int ly = l - lx; ly >= 0; --ly) {
                tb->mono[l][idx][0] = (int8_t)lx;
                tb->mono[l][idx][1] = (int8_t)ly;
                tb->mono[l][idx][2] = (int8_t)(l - lx - ly);
                ++idx;
            }
        }
    }
    int need[AIM_MOLDEN_MAX_L + 1][2];
    memset(need, 0, sizeof(need));
    for (int32_t s = 0; s < m->n_shells; ++s) need[m->shells[s].l][m->shells[s].cart ? 1 : 0] = 1;
    for (int l = 0; l <= AIM_MOLDEN_MAX_L; ++l) {
        for (int c = 0; c < 2; ++c) {
            if (!need[l][c]) continue;
            const int32_t rc = aim_wfn_shell_expansion(l, c, tb->T[l][c], AIM_MOLDEN_MAX_CART * AIM_MOLDEN_MAX_CART);
            if (rc < 0) return rc;
        }
    }
    return AIM_OK;
}

/* N(alpha, l): the normalization of the primitive x^l exp(-alpha r^2), the one aim_wfn_create_gto gives a normalized primitive */
static double aim_molden_prim_norm(double alpha, int l)
{
    return pow(2.0 * alpha / AIM_PI, 0.75) * sqrt(pow(4.0 * alpha, (double)l) / aim_dfact_odd(2 * l - 1));
}

/* Overlap of x^i exp(-a (x - A)^2) with x^j exp(-b (x - B)^2) for i <= la, j <= lb (Obara-Saika), row-major (la + 1) x (lb + 1) */
static void aim_molden_s1d(int la, int lb, double a, double b, double A, double B, double *s)
{
    const double p = a + b, P = (a * A + b * B) / p, d = A - B, mu = a * b / p, half = 0.5 / p;
    const double xpa = P - A, xpb = P - B;
    const int w = lb + 1;
    s[0] = sqrt(AIM_PI / p) * exp(-mu * d * d);
    for (int i = 0; i < la; ++i) {
        s[(i + 1) * w] = xpa * s[i * w] + (i > 0 ? (double)i * half * s[(i - 1) * w] : 0.0);
    }
    for (int j = 0; j < lb; ++j) {
        for (int i = 0; i <= la; ++i) {
            s[i * w + j + 1] = xpb * s[i * w + j] +
                               half * ((i > 0 ? (double)i * s[(i - 1) * w + j] : 0.0) + (j > 0 ? (double)j * s[i * w + j - 1] : 0.0));
        }
    }
}

/* The contraction coefficients on normalized primitives of every shell under the reading: as given, or the file's numbers read as
 * coefficients of unnormalized primitives (c = d / N). */
static int32_t aim_molden_shape(const aim_molden_model *m, int radial_u, double **c_out)
{
    double *c = (double *)malloc((size_t)(m->n_prim ? m->n_prim : 1) * sizeof(double));
    if (!c) return AIM_ERR_NOMEM;
    for (int32_t s = 0; s < m->n_shells; ++s) {
        const aim_molden_shell *sh = &m->shells[s];
        for (int32_t k = 0; k < sh->nprim; ++k) {
            const double d = m->coef[sh->poff + k];
            c[sh->poff + k] = radial_u ? d / aim_molden_prim_norm(m->exps[sh->poff + k], sh->l) : d;
        }
    }
    *c_out = c;
    return AIM_OK;
}

/* S0[ao0(s) + j][ao0(t) + j'] of the functions sum_k c_k N_k sum_m T[j][m] x^m exp(-alpha_k r^2) (components in the basis order of aim_wfn_shell_expansion) */
static int32_t aim_molden_overlap(const aim_molden_model *m, const aim_molden_tables *tb, const double *c, double *S)
{
    const int32_t n = m->n_ao;
    double cart[AIM_MOLDEN_MAX_CART * AIM_MOLDEN_MAX_CART];
    double blk[AIM_MOLDEN_MAX_CART * AIM_MOLDEN_MAX_CART];
    double mid[AIM_MOLDEN_MAX_CART * AIM_MOLDEN_MAX_CART];
    double sx[(AIM_MOLDEN_MAX_L + 1) * (AIM_MOLDEN_MAX_L + 1)], sy[(AIM_MOLDEN_MAX_L + 1) * (AIM_MOLDEN_MAX_L + 1)],
           sz[(AIM_MOLDEN_MAX_L + 1) * (AIM_MOLDEN_MAX_L + 1)];
    memset(S, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int32_t sa = 0; sa < m->n_shells; ++sa) {
        const aim_molden_shell *A = &m->shells[sa];
        const double *RA = m->atoms[A->atom].xyz;
        const int ncA = (A->l + 1) * (A->l + 2) / 2;
        const double *TA = tb->T[A->l][A->cart ? 1 : 0];
        for (int32_t sb = sa; sb < m->n_shells; ++sb) {
            const aim_molden_shell *B = &m->shells[sb];
            const double *RB = m->atoms[B->atom].xyz;
            const int ncB = (B->l + 1) * (B->l + 2) / 2;
            const double *TB = tb->T[B->l][B->cart ? 1 : 0];
            const double dx = RA[0] - RB[0], dy = RA[1] - RB[1], dz = RA[2] - RB[2];
            const double r2 = dx * dx + dy * dy + dz * dz;
            memset(cart, 0, sizeof(double) * (size_t)ncA * (size_t)ncB);
            for (int32_t ka = 0; ka < A->nprim; ++ka) {
                const double a = m->exps[A->poff + ka];
                const double wa = c[A->poff + ka] * aim_molden_prim_norm(a, A->l);
                for (int32_t kb = 0; kb < B->nprim; ++kb) {
                    const double b = m->exps[B->poff + kb];
                    if (a * b / (a + b) * r2 > 60.0) continue;
                    const double w = wa * c[B->poff + kb] * aim_molden_prim_norm(b, B->l);
                    aim_molden_s1d(A->l, B->l, a, b, RA[0], RB[0], sx);
                    aim_molden_s1d(A->l, B->l, a, b, RA[1], RB[1], sy);
                    aim_molden_s1d(A->l, B->l, a, b, RA[2], RB[2], sz);
                    const int wd = B->l + 1;
                    for (int ia = 0; ia < ncA; ++ia) {
                        const int8_t *pa = tb->mono[A->l][ia];
                        for (int ib = 0; ib < ncB; ++ib) {
                            const int8_t *pb = tb->mono[B->l][ib];
                            cart[ia * ncB + ib] += w * sx[pa[0] * wd + pb[0]] * sy[pa[1] * wd + pb[1]] * sz[pa[2] * wd + pb[2]];
                        }
                    }
                }
            }
            /* blk = TA cart TB^T */
            for (int ja = 0; ja < A->nao; ++ja) {
                for (int ib = 0; ib < ncB; ++ib) {
                    double v = 0.0;
                    for (int ia = 0; ia < ncA; ++ia) v += TA[ja * ncA + ia] * cart[ia * ncB + ib];
                    mid[ja * ncB + ib] = v;
                }
            }
            for (int ja = 0; ja < A->nao; ++ja) {
                for (int jb = 0; jb < B->nao; ++jb) {
                    double v = 0.0;
                    for (int ib = 0; ib < ncB; ++ib) v += mid[ja * ncB + ib] * TB[jb * ncB + ib];
                    blk[ja * B->nao + jb] = v;
                }
            }
            for (int ja = 0; ja < A->nao; ++ja) {
                for (int jb = 0; jb < B->nao; ++jb) {
                    const double v = blk[ja * B->nao + jb];
                    S[(size_t)(A->ao0 + ja) * (size_t)n + (size_t)(B->ao0 + jb)] = v;
                    S[(size_t)(B->ao0 + jb) * (size_t)n + (size_t)(A->ao0 + ja)] = v;
                }
            }
        }
    }
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * Conventions: what a variant of the format changes in the reading of an orbital coefficient
 * ------------------------------------------------------------------------------------------------------------------------- */

typedef struct aim_molden_conv {
    int32_t radial_u;     /* 0: coefficients of normalized primitives (the format); 1: of unnormalized primitives */
    int32_t renorm;       /* 1: each contracted function normalized to 1 (the format); 0: as given */
    int32_t cart_ratio;   /* 0: Cartesian components normalized individually (the format); 1: all with the axial one; 2: all with kappa = 1 */
    int32_t sph_order;    /* 0: m = 0, +1, -1, +2, -2, ... (the format); 1: m = -l, ..., +l */
    int32_t sph_signs;    /* 0: none (the format); 1: the functions of |m| = 3 and 4 change sign */
    int32_t cart_order[AIM_MOLDEN_MAX_L + 1]; /* l = 2, 3, 4: 0 the format's order, 1 lexicographic, 2 reverse lexicographic, 3 (f) GAMESS */
} aim_molden_conv;

static const char *const aim_molden_cart_order_text[3][4] = {
    {"xx yy zz xy xz yz", NULL, NULL, NULL},
    {"xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz", NULL, NULL, "xxx yyy zzz xxy xxz xyy yyz xzz yzz xyz"},
    {"xxxx yyyy zzzz xxxy xxxz yyyx yyyz zzzx zzzy xxyy xxzz yyzz xxyz yyxz zzxy", NULL, NULL, NULL}};

/* the monomial index (lexicographic) of the q-th function of a Cartesian shell in the order of the convention */
static int aim_molden_cart_index(int l, int variant, int q)
{
    const int ncart = (l + 1) * (l + 2) / 2;
    if (variant == 1) return q;              /* lexicographic is the index order itself */
    if (variant == 2) return ncart - 1 - q;
    const char *text = aim_molden_cart_order_text[l - 2][variant == 3 ? 3 : 0];
    if (!text) text = aim_molden_cart_order_text[l - 2][0];
    int k = 0;
    const char *p = text;
    while (*p) {
        while (*p == ' ') ++p;
        int a = 0, b = 0;
        while (*p && *p != ' ') {
            if (*p == 'x') ++a;
            else if (*p == 'y') ++b;
            ++p;
        }
        if (k == q) return (l - a) * (l - a + 1) / 2 + (l - a - b);
        ++k;
    }
    return q;
}

static double aim_molden_kappa(int a, int b, int c)
{
    return aim_dfact_odd(2 * a - 1) * aim_dfact_odd(2 * b - 1) * aim_dfact_odd(2 * c - 1);
}

/* The component j of the base functions and the factor that the q-th coefficient of a shell of the file is multiplied by under the
 * convention (the sign and the relative Cartesian normalization; the contraction normalization is a property of the shell). */
static void aim_molden_ao_map(const aim_molden_conv *cv, const aim_molden_tables *tb, int l, int cart, int q, int *j, double *f)
{
    *f = 1.0;
    if (l <= 1) {
        *j = q;
        return;
    }
    if (cart) {
        const int idx = aim_molden_cart_index(l, cv->cart_order[l], q);
        *j = idx;
        if (cv->cart_ratio) {
            const int8_t *p = tb->mono[l][idx];
            const double kap = aim_molden_kappa(p[0], p[1], p[2]);
            *f = cv->cart_ratio == 1 ? sqrt(kap / aim_dfact_odd(2 * l - 1)) : sqrt(kap);
        }
        return;
    }
    int m;
    if (cv->sph_order == 0) m = (q == 0) ? 0 : ((q & 1) ? (q + 1) / 2 : -(q / 2));
    else m = q - l;
    *j = l + m;
    if (cv->sph_signs && l >= 3) {
        const int am = m < 0 ? -m : m;
        if (am == 3 || am == 4) *f = -1.0;
    }
}

typedef struct aim_molden_prep {
    aim_molden_tables tb;
    double *shape[2];   /* contraction coefficients on normalized primitives for radial_u = 0, 1 */
    double *S0[2];      /* overlap of the functions as given (no contraction renormalization) */
    double *lam[2];     /* [n_shells]: 1 / norm of each contracted function */
} aim_molden_prep;

static void aim_molden_prep_free(aim_molden_prep *pr)
{
    for (int u = 0; u < 2; ++u) {
        free(pr->shape[u]);
        free(pr->S0[u]);
        free(pr->lam[u]);
    }
    memset(pr, 0, sizeof(*pr));
}

static int32_t aim_molden_prep_radial(const aim_molden_model *m, aim_molden_prep *pr, int u)
{
    if (pr->S0[u]) return AIM_OK;
    int32_t rc = aim_molden_shape(m, u, &pr->shape[u]);
    if (rc != AIM_OK) return rc;
    pr->S0[u] = (double *)malloc((size_t)m->n_ao * (size_t)m->n_ao * sizeof(double));
    pr->lam[u] = (double *)malloc((size_t)m->n_shells * sizeof(double));
    if (!pr->S0[u] || !pr->lam[u]) return AIM_ERR_NOMEM;
    rc = aim_molden_overlap(m, &pr->tb, pr->shape[u], pr->S0[u]);
    if (rc != AIM_OK) return rc;
    for (int32_t s = 0; s < m->n_shells; ++s) {
        const size_t a0 = (size_t)m->shells[s].ao0;
        const double d = pr->S0[u][a0 * (size_t)m->n_ao + a0];
        if (!(d > 0.0) || !isfinite(d)) {
            return aim_molden_refuse(AIM_ERR_PARSE, "parse", "the contracted function of shell %d (l = %d, atom %d) has norm^2 %g", (int)s + 1,
                                     (int)m->shells[s].l, (int)m->atoms[m->shells[s].atom].number, d);
        }
        pr->lam[u][s] = 1.0 / sqrt(d);
    }
    return AIM_OK;
}

/* The orbitals sel[0..n_sel) of the file as coefficients of the base functions of shell order and component order of the basis
 * (B[i][ao0 + j]); with_lam: the contraction normalization of the convention is included. */
static void aim_molden_build_B(const aim_molden_model *m, const aim_molden_prep *pr, const aim_molden_conv *cv, const int32_t *sel,
                               int32_t n_sel, int with_lam, double *B)
{
    const size_t n = (size_t)m->n_ao;
    memset(B, 0, (size_t)n_sel * n * sizeof(double));
    for (int32_t s = 0; s < m->n_shells; ++s) {
        const aim_molden_shell *sh = &m->shells[s];
        const double lam = (with_lam && cv->renorm) ? pr->lam[cv->radial_u][s] : 1.0;
        int jj[AIM_MOLDEN_MAX_CART];
        double ff[AIM_MOLDEN_MAX_CART];
        for (int q = 0; q < sh->nao; ++q) aim_molden_ao_map(cv, &pr->tb, sh->l, sh->cart, q, &jj[q], &ff[q]);
        for (int32_t i = 0; i < n_sel; ++i) {
            const double *Ci = m->C + (size_t)sel[i] * n;
            double *Bi = B + (size_t)i * n;
            for (int q = 0; q < sh->nao; ++q) {
                Bi[sh->ao0 + jj[q]] = Ci[sh->ao0 + q] * ff[q] * lam;
            }
        }
    }
}

/* max |<i|j> - delta_ij| over the pairs of orbitals of one spin class; NaN when it cannot be formed */
static double aim_molden_eps(const aim_molden_model *m, const aim_molden_prep *pr, const aim_molden_conv *cv, const int32_t *sel,
                             int32_t n_sel, double *work)
{
    const size_t n = (size_t)m->n_ao, ns = (size_t)n_sel;
    double *B = work, *T1 = work + ns * n, *G = work + 2u * ns * n;
    aim_molden_build_B(m, pr, cv, sel, n_sel, 1, B);
    if (aim_dgemm(0, 1, n_sel, m->n_ao, m->n_ao, 1.0, B, pr->S0[cv->radial_u], 0.0, T1) != AIM_OK ||
        aim_dgemm(0, 1, n_sel, n_sel, m->n_ao, 1.0, B, T1, 0.0, G) != AIM_OK) {
        return NAN;
    }
    double worst = 0.0;
    for (int32_t p = 0; p < n_sel; ++p) {
        for (int32_t q = 0; q <= p; ++q) {
            if (m->mos[sel[p]].spin != m->mos[sel[q]].spin) continue;
            const double e = fabs(G[(size_t)p * ns + (size_t)q] - (p == q ? 1.0 : 0.0));
            if (!isfinite(e)) return NAN;
            if (e > worst) worst = e;
        }
    }
    return worst;
}

static void aim_molden_conv_standard(aim_molden_conv *cv)
{
    memset(cv, 0, sizeof(*cv));
    cv->renorm = 1;
}

static int aim_molden_conv_is_standard(const aim_molden_conv *cv)
{
    aim_molden_conv s;
    aim_molden_conv_standard(&s);
    return memcmp(cv, &s, sizeof(s)) == 0;
}

static const char *const aim_molden_order_word[4] = {"molden", "lexicographic", "reverse-lexicographic", "gamess"};

static void aim_molden_conv_describe(const aim_molden_conv *cv, char *norm, size_t ncap, char *order, size_t ocap)
{
    static const char *const ratio_word[3] = {"unit", "axial", "unity"};
    (void)snprintf(norm, ncap, "primitives=%s contraction=%s cartesian=%s", cv->radial_u ? "unnormalized" : "normalized",
                   cv->renorm ? "unit" : "as-given", ratio_word[cv->cart_ratio]);
    (void)snprintf(order, ocap, "cartesian d,f,g=%s,%s,%s spherical=%s signs=%s", aim_molden_order_word[cv->cart_order[2]],
                   aim_molden_order_word[cv->cart_order[3]], aim_molden_order_word[cv->cart_order[4]],
                   cv->sph_order ? "ascending-m" : "molden", cv->sph_signs ? "flip-m3-m4" : "molden");
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * The unrolled primitives of the orbitals under a convention
 * ------------------------------------------------------------------------------------------------------------------------- */

typedef struct aim_molden_unrolled {
    int32_t  n_slots;
    int32_t *atom;     /* [n_slots] */
    int8_t  *lxyz;     /* [3 * n_slots] */
    double  *alpha;    /* [n_slots] */
    double  *coef;     /* [n_sel * n_slots] */
    int32_t *shell0;   /* [n_shells + 1] first slot of each shell */
} aim_molden_unrolled;

static void aim_molden_unrolled_free(aim_molden_unrolled *u)
{
    free(u->atom); free(u->lxyz); free(u->alpha); free(u->coef); free(u->shell0);
    memset(u, 0, sizeof(*u));
}

static int32_t aim_molden_unroll(const aim_molden_model *m, const aim_molden_prep *pr, const aim_molden_conv *cv, const int32_t *sel,
                                 int32_t n_sel, aim_molden_unrolled *u)
{
    memset(u, 0, sizeof(*u));
    size_t slots = 0;
    for (int32_t s = 0; s < m->n_shells; ++s) {
        slots += (size_t)m->shells[s].nprim * (size_t)((m->shells[s].l + 1) * (m->shells[s].l + 2) / 2);
    }
    if (slots > (size_t)INT32_MAX / 4u) return AIM_ERR_RANGE;
    u->n_slots = (int32_t)slots;
    u->atom = (int32_t *)malloc(slots * sizeof(int32_t));
    u->lxyz = (int8_t *)malloc(3u * slots);
    u->alpha = (double *)malloc(slots * sizeof(double));
    u->shell0 = (int32_t *)malloc(((size_t)m->n_shells + 1u) * sizeof(int32_t));
    if (n_sel > 0 && slots > SIZE_MAX / sizeof(double) / (size_t)n_sel) {
        aim_molden_unrolled_free(u);
        return AIM_ERR_RANGE;
    }
    u->coef = (double *)calloc(slots * (size_t)(n_sel ? n_sel : 1), sizeof(double));
    double *B = (double *)malloc((size_t)(n_sel ? n_sel : 1) * (size_t)m->n_ao * sizeof(double));
    if (!u->atom || !u->lxyz || !u->alpha || !u->shell0 || !u->coef || !B) {
        free(B);
        aim_molden_unrolled_free(u);
        return AIM_ERR_NOMEM;
    }
    aim_molden_build_B(m, pr, cv, sel, n_sel, 0, B);
    const size_t n = (size_t)m->n_ao;
    size_t slot = 0;
    for (int32_t s = 0; s < m->n_shells; ++s) {
        const aim_molden_shell *sh = &m->shells[s];
        const int ncart = (sh->l + 1) * (sh->l + 2) / 2;
        const double *T = pr->tb.T[sh->l][sh->cart ? 1 : 0];
        const double lam = cv->renorm ? pr->lam[cv->radial_u][s] : 1.0;
        u->shell0[s] = (int32_t)slot;
        for (int32_t k = 0; k < sh->nprim; ++k) {
            const double a = m->exps[sh->poff + k];
            const double w = lam * pr->shape[cv->radial_u][sh->poff + k] * aim_molden_prim_norm(a, sh->l);
            for (int mi = 0; mi < ncart; ++mi) {
                const size_t sl = slot + (size_t)k * (size_t)ncart + (size_t)mi;
                u->atom[sl] = sh->atom;
                u->alpha[sl] = a;
                u->lxyz[3u * sl + 0] = pr->tb.mono[sh->l][mi][0];
                u->lxyz[3u * sl + 1] = pr->tb.mono[sh->l][mi][1];
                u->lxyz[3u * sl + 2] = pr->tb.mono[sh->l][mi][2];
            }
            for (int32_t i = 0; i < n_sel; ++i) {
                const double *Bi = B + (size_t)i * n + (size_t)sh->ao0;
                double *Ci = u->coef + (size_t)i * slots + slot + (size_t)k * (size_t)ncart;
                for (int mi = 0; mi < ncart; ++mi) {
                    double v = 0.0;
                    for (int j = 0; j < sh->nao; ++j) v += Bi[j] * T[j * ncart + mi];
                    Ci[mi] = v * w;
                }
            }
        }
        slot += (size_t)sh->nprim * (size_t)ncart;
    }
    u->shell0[m->n_shells] = (int32_t)slot;
    free(B);
    return AIM_OK;
}

/* The density sum_i n_i |phi_i(r)|^2 at the points, for the orbitals of an unrolled set */
static int32_t aim_molden_density_points(const aim_molden_model *m, const aim_molden_unrolled *u, const double *occ, int32_t n_sel,
                                         const double *pts, int32_t n_pts, double *rho)
{
    for (int32_t ip = 0; ip < n_pts; ++ip) {
        const double *r = pts + 3 * ip;
        double *phi = (double *)calloc((size_t)(n_sel ? n_sel : 1), sizeof(double));
        if (!phi) return AIM_ERR_NOMEM;
        for (int32_t sl = 0; sl < u->n_slots; ++sl) {
            const double *R = m->atoms[u->atom[sl]].xyz;
            const double x = r[0] - R[0], y = r[1] - R[1], z = r[2] - R[2];
            const double e = exp(-u->alpha[sl] * (x * x + y * y + z * z));
            if (e < 1e-300) continue;
            const double g = pow(x, u->lxyz[3 * sl]) * pow(y, u->lxyz[3 * sl + 1]) * pow(z, u->lxyz[3 * sl + 2]) * e;
            for (int32_t i = 0; i < n_sel; ++i) phi[i] += u->coef[(size_t)i * (size_t)u->n_slots + (size_t)sl] * g;
        }
        double v = 0.0;
        for (int32_t i = 0; i < n_sel; ++i) v += occ[i] * phi[i] * phi[i];
        rho[ip] = v;
        free(phi);
    }
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * The convention guard
 * ------------------------------------------------------------------------------------------------------------------------- */

typedef struct aim_molden_cand {
    aim_molden_conv cv;
    double eps;
} aim_molden_cand;

static int aim_molden_cand_less(const void *a, const void *b)
{
    const double x = ((const aim_molden_cand *)a)->eps, y = ((const aim_molden_cand *)b)->eps;
    if (isnan(x)) return isnan(y) ? 0 : 1;
    if (isnan(y)) return -1;
    return (x > y) - (x < y);
}

static int aim_molden_nonstandard_count(const aim_molden_conv *cv)
{
    return cv->radial_u + (cv->renorm ? 0 : 1) + (cv->cart_ratio ? 1 : 0) + cv->sph_order + cv->sph_signs +
           (cv->cart_order[2] ? 1 : 0) + (cv->cart_order[3] ? 1 : 0) + (cv->cart_order[4] ? 1 : 0);
}

/* The orbitals of the screening set: every orbital when there are few, else evenly spread ones of each spin */
static int32_t aim_molden_screen_set(const aim_molden_model *m, int32_t *sel, int32_t cap)
{
    int32_t n = 0;
    if (m->n_mo <= cap) {
        for (int32_t i = 0; i < m->n_mo; ++i) sel[n++] = i;
        return n;
    }
    for (int spin = AIM_SPIN_ALPHA; spin <= AIM_SPIN_BETA; ++spin) {
        int32_t cnt = 0;
        for (int32_t i = 0; i < m->n_mo; ++i) cnt += m->mos[i].spin == spin;
        if (cnt == 0) continue;
        const int32_t take = cnt <= cap / 2 ? cnt : cap / 2;
        int32_t seen = 0, next = 0;
        for (int32_t i = 0; i < m->n_mo && n < cap; ++i) {
            if (m->mos[i].spin != spin) continue;
            const int32_t want = (int32_t)(((int64_t)next * (cnt - 1)) / (take > 1 ? take - 1 : 1));
            if (seen == want && next < take) {
                sel[n++] = i;
                ++next;
            }
            ++seen;
        }
    }
    return n;
}

/* Fill the options of the parameters that the shells make relevant and enumerate the candidates */
static int32_t aim_molden_enumerate(const aim_molden_model *m, aim_molden_cand **out, int32_t *n_out)
{
    int use_cart_ratio = 0, use_sph_order = 0, use_sph_signs = 0, use_order[AIM_MOLDEN_MAX_L + 1] = {0, 0, 0, 0, 0, 0};
    for (int32_t s = 0; s < m->n_shells; ++s) {
        const aim_molden_shell *sh = &m->shells[s];
        if (sh->l < 2) continue;
        if (sh->cart) {
            use_cart_ratio = 1;
            if (sh->l <= 4) use_order[sh->l] = 1;
        } else {
            use_sph_order = 1;
            if (sh->l >= 3) use_sph_signs = 1;
        }
    }
    const int n_ratio = use_cart_ratio ? 3 : 1, n_sord = use_sph_order ? 2 : 1, n_sign = use_sph_signs ? 2 : 1;
    const int n_ord2 = use_order[2] ? 3 : 1, n_ord3 = use_order[3] ? 4 : 1, n_ord4 = use_order[4] ? 3 : 1;
    const size_t total = 2u * 2u * (size_t)n_ratio * n_sord * n_sign * n_ord2 * n_ord3 * n_ord4;
    aim_molden_cand *c = (aim_molden_cand *)calloc(total, sizeof(*c));
    if (!c) return AIM_ERR_NOMEM;
    size_t k = 0;
    for (int u = 0; u < 2; ++u)
    for (int rn = 1; rn >= 0; --rn)
    for (int ra = 0; ra < n_ratio; ++ra)
    for (int so = 0; so < n_sord; ++so)
    for (int sg = 0; sg < n_sign; ++sg)
    for (int o2 = 0; o2 < n_ord2; ++o2)
    for (int o3 = 0; o3 < n_ord3; ++o3)
    for (int o4 = 0; o4 < n_ord4; ++o4) {
        aim_molden_conv *cv = &c[k++].cv;
        cv->radial_u = u;
        cv->renorm = rn;
        cv->cart_ratio = ra;
        cv->sph_order = so;
        cv->sph_signs = sg;
        cv->cart_order[2] = o2;
        cv->cart_order[3] = o3;
        cv->cart_order[4] = o4;
    }
    *out = c;
    *n_out = (int32_t)k;
    return AIM_OK;
}

/* Probe points: three around every atom, deterministic */
static int32_t aim_molden_probe_points(const aim_molden_model *m, double **pts)
{
    static const double off[3][3] = {{0.31, 0.17, 0.11}, {-0.52, 0.43, 0.23}, {0.93, -0.71, 0.62}};
    const int32_t per = 3;
    int32_t n_atoms = m->n_atoms > 16 ? 16 : m->n_atoms;
    double *p = (double *)malloc((size_t)(per * n_atoms) * 3u * sizeof(double));
    if (!p) return -1;
    for (int32_t a = 0; a < n_atoms; ++a) {
        for (int32_t k = 0; k < per; ++k) {
            for (int d = 0; d < 3; ++d) p[(size_t)(a * per + k) * 3u + (size_t)d] = m->atoms[a].xyz[d] + off[k][d];
        }
    }
    *pts = p;
    return per * n_atoms;
}

typedef struct aim_molden_decision {
    aim_molden_conv cv;
    double eps_before, eps_after;
} aim_molden_decision;

static int32_t aim_molden_decide(const aim_molden_model *m, aim_molden_prep *pr, const int32_t *occ_sel, int32_t n_occ_sel,
                                 const double *occ, aim_molden_decision *dec)
{
    /* validate every orbital of the file; refuse files exceeding the bounded Gram-matrix cap */
    const int32_t n_all_cap = 2500;
    if (m->n_mo > n_all_cap) {
        return aim_molden_refuse(AIM_ERR_RANGE, "unsupported_shell",
                                 "file has %d orbitals (exceeds full orthonormality check limit of %d)", (int)m->n_mo, (int)n_all_cap);
    }
    int32_t *all = (int32_t *)malloc((size_t)m->n_mo * sizeof(int32_t));
    if (!all) return AIM_ERR_NOMEM;
    const int32_t n_mo = m->n_mo;
    for (int32_t i = 0; i < n_mo; ++i) all[i] = i;
    /* the work array of aim_molden_eps: B (n n_ao), T1 (n n_ao) and G (n n) for n orbitals */
    double *work = (double *)malloc((2u * (size_t)n_mo * (size_t)m->n_ao + (size_t)n_mo * (size_t)n_mo) * sizeof(double));
    if (!work) {
        free(all);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_molden_prep_radial(m, pr, 0);
    aim_molden_conv std;
    aim_molden_conv_standard(&std);
    double eps0 = NAN;
    if (rc == AIM_OK) eps0 = aim_molden_eps(m, pr, &std, all, n_mo, work);
    if (rc == AIM_OK && !isfinite(eps0)) rc = aim_molden_refuse(AIM_ERR_PARSE, "orthonormality", "the overlap of the orbitals cannot be formed (non-finite values)");
    dec->cv = std;
    dec->eps_before = eps0;
    dec->eps_after = eps0;
    if (rc != AIM_OK || eps0 <= AIM_MOLDEN_EPS_PASS) {
        free(work);
        free(all);
        return rc;
    }
    /* the format's own convention fails: screen every candidate on a set of orbitals, confirm the best on all */
    aim_molden_cand *cand = NULL;
    int32_t n_cand = 0;
    rc = aim_molden_enumerate(m, &cand, &n_cand);
    int32_t screen[48];
    const int32_t n_screen = aim_molden_screen_set(m, screen, 48);
    if (rc == AIM_OK) rc = aim_molden_prep_radial(m, pr, 1);
    for (int32_t i = 0; rc == AIM_OK && i < n_cand; ++i) cand[i].eps = aim_molden_eps(m, pr, &cand[i].cv, screen, n_screen, work);
    if (rc != AIM_OK) {
        free(cand);
        free(work);
        free(all);
        return rc;
    }
    qsort(cand, (size_t)n_cand, sizeof(*cand), aim_molden_cand_less);
    const int32_t n_conf = n_cand < 16 ? n_cand : 16;
    for (int32_t i = 0; i < n_conf; ++i) cand[i].eps = aim_molden_eps(m, pr, &cand[i].cv, all, n_mo, work);
    qsort(cand, (size_t)n_conf, sizeof(*cand), aim_molden_cand_less);
    const double e_min = isfinite(cand[0].eps) ? cand[0].eps : INFINITY;
    if (!(e_min <= AIM_MOLDEN_EPS_LIMIT)) {
        char norm[AIM_IMPORT_TEXT_CAP], ord[AIM_IMPORT_TEXT_CAP];
        aim_molden_conv_describe(&cand[0].cv, norm, sizeof(norm), ord, sizeof(ord));
        rc = aim_molden_refuse(AIM_ERR_UNSUPPORTED, "orthonormality",
                               "the orbitals are not orthonormal in the format's convention (largest deviation %.3g) nor in any of the %d conventions "
                               "of the guard (best %.3g: %s; %s): the file is not imported", eps0, (int)n_cand, e_min, norm, ord);
        free(cand);
        free(work);
        free(all);
        return rc;
    }
    /* the set that is as good as the best */
    const double bar = e_min > AIM_MOLDEN_EPS_PASS / 4.0 ? 4.0 * e_min : AIM_MOLDEN_EPS_PASS;
    int32_t n_good = 0;
    while (n_good < n_conf && isfinite(cand[n_good].eps) && cand[n_good].eps <= bar) ++n_good;
    int32_t pick = 0;
    for (int32_t i = 1; i < n_good; ++i) {
        const int a = aim_molden_nonstandard_count(&cand[i].cv), b = aim_molden_nonstandard_count(&cand[pick].cv);
        if (a < b || (a == b && cand[i].eps < cand[pick].eps)) pick = i;
    }
    if (n_good > 1) {
        /* several conventions restore orthonormality: they must give one density */
        double *pts = NULL;
        const int32_t n_pts = aim_molden_probe_points(m, &pts);
        double *occ_sel_v = (double *)malloc((size_t)(n_occ_sel ? n_occ_sel : 1) * sizeof(double));
        double *rho_ref = n_pts > 0 ? (double *)malloc((size_t)n_pts * sizeof(double)) : NULL;
        double *rho_cur = n_pts > 0 ? (double *)malloc((size_t)n_pts * sizeof(double)) : NULL;
        if (!pts || !occ_sel_v || !rho_ref || !rho_cur) rc = AIM_ERR_NOMEM;
        for (int32_t i = 0; rc == AIM_OK && i < n_occ_sel; ++i) occ_sel_v[i] = occ[occ_sel[i]];
        aim_molden_unrolled uref;
        memset(&uref, 0, sizeof(uref));
        if (rc == AIM_OK) rc = aim_molden_unroll(m, pr, &cand[pick].cv, occ_sel, n_occ_sel, &uref);
        if (rc == AIM_OK) rc = aim_molden_density_points(m, &uref, occ_sel_v, n_occ_sel, pts, n_pts, rho_ref);
        for (int32_t i = 0; rc == AIM_OK && i < n_good; ++i) {
            if (i == pick) continue;
            aim_molden_unrolled uc;
            rc = aim_molden_unroll(m, pr, &cand[i].cv, occ_sel, n_occ_sel, &uc);
            if (rc != AIM_OK) break;
            rc = aim_molden_density_points(m, &uc, occ_sel_v, n_occ_sel, pts, n_pts, rho_cur);
            aim_molden_unrolled_free(&uc);
            if (rc != AIM_OK) break;
            double scale = 1e-12;
            for (int32_t ip = 0; ip < n_pts; ++ip) scale = fmax(scale, fabs(rho_ref[ip]));
            for (int32_t ip = 0; ip < n_pts; ++ip) {
                if (!(fabs(rho_cur[ip] - rho_ref[ip]) <= 1e-6 * scale)) {
                    char na[AIM_IMPORT_TEXT_CAP], oa[AIM_IMPORT_TEXT_CAP], nb[AIM_IMPORT_TEXT_CAP], ob[AIM_IMPORT_TEXT_CAP];
                    aim_molden_conv_describe(&cand[pick].cv, na, sizeof(na), oa, sizeof(oa));
                    aim_molden_conv_describe(&cand[i].cv, nb, sizeof(nb), ob, sizeof(ob));
                    rc = aim_molden_refuse(AIM_ERR_UNSUPPORTED, "ambiguous_convention",
                                           "%d conventions make the orbitals orthonormal and give different densities (%s; %s) and (%s; %s): the "
                                           "orbitals alone do not say which the exporter used", (int)n_good, na, oa, nb, ob);
                    break;
                }
            }
        }
        aim_molden_unrolled_free(&uref);
        free(pts); free(occ_sel_v); free(rho_ref); free(rho_cur);
    }
    if (rc == AIM_OK) {
        dec->cv = cand[pick].cv;
        dec->eps_after = cand[pick].eps;
    }
    free(cand);
    free(work);
    free(all);
    return rc;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * Import record
 * ------------------------------------------------------------------------------------------------------------------------- */

int aim_import_record_format(const aim_import_record *rec, char *out, size_t cap)
{
    if (!rec || !out || cap == 0) return -1;
    const int n = snprintf(out, cap,
        "<AIM Import Record>\n"
        " SOURCE_FORMAT %s\n"
        " PROGRAM %s\n"
        " DIALECT %s\n"
        " NORMALIZATION %s\n"
        " ORDERING %s\n"
        " ORTHO_ERROR_BEFORE %.16e\n"
        " ORTHO_ERROR_AFTER %.16e\n"
        " REPAIRED %d\n"
        " IMPLIED_CHARGE %.16e\n"
        " N_ORBITALS_FILE %d\n"
        " DECLARED_DETERMINANT %d\n"
        "</AIM Import Record>\n",
        rec->source_format[0] ? rec->source_format : "unknown", rec->program[0] ? rec->program : "-",
        rec->dialect[0] ? rec->dialect : "standard", rec->normalization[0] ? rec->normalization : "-",
        rec->ordering[0] ? rec->ordering : "-", rec->ortho_error_before, rec->ortho_error_after, rec->repaired ? 1 : 0,
        rec->implied_charge, (int)rec->n_orbitals_file, rec->declared_determinant ? 1 : 0);
    return (n < 0 || (size_t)n >= cap) ? -1 : n;
}

static int32_t aim_import_record_fail(const char *what)
{
    aim_error_detail_set("<AIM Import Record>: %s", what);
    return AIM_ERR_PARSE;
}

int32_t aim_wfx_parse_import_record(const char *buf, aim_import_record *out)
{
    memset(out, 0, sizeof(*out));
    const char *open = strstr(buf, "<AIM Import Record>");
    if (!open) return AIM_OK;
    if (strstr(open + 1, "<AIM Import Record>")) return aim_import_record_fail("the record is given twice");
    const char *body = open + strlen("<AIM Import Record>");
    const char *close = strstr(body, "</AIM Import Record>");
    if (!close) return aim_import_record_fail("the record is not closed");
    int seen[11] = {0};
    static const char *const keys[11] = {"SOURCE_FORMAT", "PROGRAM", "DIALECT", "NORMALIZATION", "ORDERING", "ORTHO_ERROR_BEFORE",
                                         "ORTHO_ERROR_AFTER", "REPAIRED", "IMPLIED_CHARGE", "N_ORBITALS_FILE", "DECLARED_DETERMINANT"};
    aim_molden_text t = {body, close};
    const char *ls, *le;
    while (aim_molden_next_line(&t, &ls, &le)) {
        if (ls == le) continue;
        const char *q = ls, *ks = NULL, *vs = NULL;
        size_t kn = 0, vn = 0;
        if (!aim_molden_tok(&q, le, &ks, &kn)) continue;
        while (q < le && (*q == ' ' || *q == '\t')) ++q;
        vs = q;
        vn = (size_t)(le - vs);
        int key = -1;
        for (int k = 0; k < 11; ++k) {
            if (kn == strlen(keys[k]) && memcmp(ks, keys[k], kn) == 0) key = k;
        }
        if (key < 0) return aim_import_record_fail("an unknown key");
        if (seen[key]++) return aim_import_record_fail("a key is given twice");
        if (vn == 0) return aim_import_record_fail("a key without a value");
        double v = 0.0;
        int32_t iv = 0;
        const int dash = vn == 1 && vs[0] == '-';
        switch (key) {
        case 0:
            if (memchr(vs, ' ', vn) || vn >= sizeof(out->source_format)) return aim_import_record_fail("SOURCE_FORMAT must be one token");
            memcpy(out->source_format, vs, vn);
            break;
        case 1:
            if (!dash) aim_molden_copy_span(out->program, sizeof(out->program), vs, vn);
            break;
        case 2:
            if (memchr(vs, ' ', vn) || vn >= sizeof(out->dialect)) return aim_import_record_fail("DIALECT must be one token");
            memcpy(out->dialect, vs, vn);
            break;
        case 3:
            if (!dash) aim_molden_copy_span(out->normalization, sizeof(out->normalization), vs, vn);
            break;
        case 4:
            if (!dash) aim_molden_copy_span(out->ordering, sizeof(out->ordering), vs, vn);
            break;
        case 5: case 6: case 8:
            if (!aim_molden_real(vs, vn, &v) || (key != 8 && v < 0.0)) return aim_import_record_fail("a number that is not finite (or a negative error)");
            if (key == 5) out->ortho_error_before = v;
            else if (key == 6) out->ortho_error_after = v;
            else out->implied_charge = v;
            break;
        case 7: case 10:
            if (!aim_molden_int(vs, vn, &iv) || (iv != 0 && iv != 1)) return aim_import_record_fail("a flag that is not 0 or 1");
            if (key == 7) out->repaired = iv;
            else out->declared_determinant = iv;
            break;
        default:
            if (!aim_molden_int(vs, vn, &iv) || iv < 0) return aim_import_record_fail("a count that is not a nonnegative integer");
            out->n_orbitals_file = iv;
            break;
        }
    }
    for (int k = 0; k < 11; ++k) {
        if (!seen[k]) return aim_import_record_fail("a key is missing");
    }
    out->present = 1;
    return AIM_OK;
}

int32_t aim_wfn_get_import_record(const aim_wfn *wfn, aim_import_record *record_out)
{
    if (!wfn || !record_out) return AIM_ERR_ARG;
    *record_out = wfn->import;
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * Conversion: the AIM-WFX-3.0 text of a Molden file
 * ------------------------------------------------------------------------------------------------------------------------- */

typedef struct aim_molden_prim_key {
    int32_t atom, l;
    int32_t mono;
    double  alpha;
    int32_t slot;
} aim_molden_prim_key;

static int aim_molden_prim_key_cmp(const void *pa, const void *pb)
{
    const aim_molden_prim_key *a = (const aim_molden_prim_key *)pa, *b = (const aim_molden_prim_key *)pb;
    if (a->atom != b->atom) return a->atom < b->atom ? -1 : 1;
    if (a->l != b->l) return a->l < b->l ? -1 : 1;
    if (a->mono != b->mono) return a->mono < b->mono ? -1 : 1;
    if (a->alpha != b->alpha) return a->alpha < b->alpha ? -1 : 1;
    return (a->slot > b->slot) - (a->slot < b->slot);
}

/* the occupations are integers within the loader's tolerance: closed shell 0 and 2 with at most one 1, or 0 and 1 in an unrestricted file */
static int aim_molden_determinant_occupations(const aim_molden_model *m, int unrestricted, char *why, size_t cap)
{
    int n_one = 0;
    for (int32_t i = 0; i < m->n_mo; ++i) {
        const double o = m->mos[i].occ;
        const int is0 = fabs(o) <= AIM_OCC_TOL, is1 = fabs(o - 1.0) <= AIM_OCC_TOL, is2 = fabs(o - 2.0) <= AIM_OCC_TOL;
        if (!is0 && !is1 && !is2) {
            (void)snprintf(why, cap, "orbital %d has occupation %.8g: a single determinant has integer occupations", (int)i + 1, o);
            return 0;
        }
        if (is2 && unrestricted) {
            (void)snprintf(why, cap, "orbital %d has occupation 2 in an unrestricted file (Alpha and Beta orbitals)", (int)i + 1);
            return 0;
        }
        if (is1 && !unrestricted) ++n_one;
    }
    if (n_one > 1) {
        (void)snprintf(why, cap, "%d orbitals have occupation 1 and no spin label: the spins of the singly occupied orbitals are not given", n_one);
        return 0;
    }
    return 1;
}

char *aim_molden_buffer_to_wfx(const char *buf, size_t len, const aim_molden_options *options, size_t *len_out,
                               aim_import_record *rec_out, int32_t *status_out)
{
    if (len_out) *len_out = 0;
    if (rec_out) memset(rec_out, 0, sizeof(*rec_out));
    aim_error_detail_clear();
    int32_t rc = AIM_OK;
    char *result = NULL;
    aim_molden_model m;
    aim_molden_prep pr;
    aim_molden_unrolled un;
    aim_molden_prim_key *keys = NULL;
    int32_t *prim_of_slot = NULL, *sel = NULL;
    double *mc = NULL;
    aim_molden_sb sb = {NULL, 0, 0, 0};
    memset(&pr, 0, sizeof(pr));
    memset(&un, 0, sizeof(un));
    memset(&m, 0, sizeof(m));
    if (!buf || len == 0) {
        rc = AIM_ERR_ARG;
        goto done;
    }
    rc = aim_molden_parse(buf, len, &m);
    if (rc == AIM_OK) rc = aim_molden_validate(&m);
    if (rc != AIM_OK) goto done;

    /* the electrons, the charge, the spins */
    double n_elec = 0.0, z_tot = 0.0;
    int n_beta_sets = 0, n_alpha_sets = 0;
    for (int32_t i = 0; i < m.n_mo; ++i) {
        n_elec += m.mos[i].occ;
        if (m.mos[i].spin == AIM_SPIN_BETA) ++n_beta_sets;
        else ++n_alpha_sets;
        if (!(m.mos[i].occ >= -1e-6 && m.mos[i].occ <= 2.0 + 1e-6)) {
            rc = aim_molden_refuse(AIM_ERR_PARSE, "occupations", "orbital %d has occupation %g, outside 0 to 2", (int)i + 1, m.mos[i].occ);
            goto done;
        }
    }
    for (int32_t a = 0; a < m.n_atoms; ++a) z_tot += m.atoms[a].z_col;
    const double n_round = floor(n_elec + 0.5);
    if (fabs(n_elec - n_round) > AIM_NELEC_TOL || n_round < 1.0) {
        rc = aim_molden_refuse(AIM_ERR_UNSUPPORTED, "non_integer_electrons",
                               "the occupations add up to %.6f electrons, not an integer number (within %.0e): a state of the file's density would not be "
                               "a state of whole electrons", n_elec, AIM_NELEC_TOL);
        goto done;
    }
    const double q_implied = z_tot - n_round;
    if (fabs(q_implied) > AIM_MOLDEN_MAX_ABS_CHARGE) {
        rc = aim_molden_refuse(AIM_ERR_UNSUPPORTED, "charge_out_of_range",
                               "the nuclear charges add up to %g and the occupations to %g: a charge of %+g, beyond %g in either direction, is taken as "
                               "missing core electrons (an effective core potential, or a frozen core that the file does not carry)",
                               z_tot, n_round, q_implied, AIM_MOLDEN_MAX_ABS_CHARGE);
        goto done;
    }
    rc = aim_molden_check_cores(&m);
    if (rc != AIM_OK) goto done;
    const int unrestricted = n_beta_sets > 0;
    if (unrestricted) {
        for (int32_t i = 0; i < m.n_mo; ++i) {
            if (m.mos[i].occ > 1.0 + AIM_OCC_TOL) {
                rc = aim_molden_refuse(AIM_ERR_PARSE, "occupations", "orbital %d of an unrestricted file (Alpha and Beta orbitals) has occupation %g above 1",
                                       (int)i + 1, m.mos[i].occ);
                goto done;
            }
        }
    }
    (void)n_alpha_sets;
    int declared = 0;
    if (options && options->declare_determinant == AIM_MOLDEN_DECLARE_HF) {
        char why[200];
        if (!aim_molden_determinant_occupations(&m, unrestricted, why, sizeof(why))) {
            rc = aim_molden_refuse(AIM_ERR_UNSUPPORTED, "declaration_refused",
                                   "the state cannot be declared a Hartree-Fock determinant: %s", why);
            goto done;
        }
        declared = 1;
    } else if (options && options->declare_determinant != AIM_MOLDEN_DECLARE_NONE) {
        rc = AIM_ERR_ARG;
        goto done;
    }

    /* the occupied orbitals that the text carries */
    sel = (int32_t *)malloc((size_t)m.n_mo * sizeof(int32_t));
    if (!sel) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    int32_t n_sel = 0;
    for (int32_t i = 0; i < m.n_mo; ++i) {
        if (m.mos[i].occ != 0.0) sel[n_sel++] = i;
    }
    if (n_sel == 0) {
        rc = aim_molden_refuse(AIM_ERR_UNSUPPORTED, "non_integer_electrons", "no orbital has a nonzero occupation");
        goto done;
    }
    {
        double *occ_all = (double *)malloc((size_t)m.n_mo * sizeof(double));
        if (!occ_all) {
            rc = AIM_ERR_NOMEM;
            goto done;
        }
        for (int32_t i = 0; i < m.n_mo; ++i) occ_all[i] = m.mos[i].occ;
        rc = aim_molden_tables_build(&pr.tb, &m);
        aim_molden_decision dec;
        memset(&dec, 0, sizeof(dec));
        if (rc == AIM_OK) rc = aim_molden_decide(&m, &pr, sel, n_sel, occ_all, &dec);
        free(occ_all);
        if (rc != AIM_OK) goto done;
        rc = aim_molden_prep_radial(&m, &pr, dec.cv.radial_u);
        if (rc == AIM_OK) rc = aim_molden_unroll(&m, &pr, &dec.cv, sel, n_sel, &un);
        if (rc != AIM_OK) goto done;

        /* merge the slots that are one primitive: the same atom, angular momentum, monomial and exponent */
        const int32_t n_slots = un.n_slots;
        keys = (aim_molden_prim_key *)malloc((size_t)n_slots * sizeof(*keys));
        prim_of_slot = (int32_t *)malloc((size_t)n_slots * sizeof(int32_t));
        if (!keys || !prim_of_slot) {
            rc = AIM_ERR_NOMEM;
            goto done;
        }
        for (int32_t s = 0, sl = 0; s < m.n_shells; ++s) {
            const aim_molden_shell *sh = &m.shells[s];
            const int ncart = (sh->l + 1) * (sh->l + 2) / 2;
            for (int32_t k = 0; k < sh->nprim; ++k) {
                for (int mi = 0; mi < ncart; ++mi, ++sl) {
                    keys[sl].atom = sh->atom;
                    keys[sl].l = sh->l;
                    keys[sl].mono = mi;
                    keys[sl].alpha = m.exps[sh->poff + k];
                    keys[sl].slot = sl;
                }
            }
        }
        qsort(keys, (size_t)n_slots, sizeof(*keys), aim_molden_prim_key_cmp);
        for (int32_t i = 0; i < n_slots;) {
            int32_t j = i;
            while (j < n_slots && keys[j].atom == keys[i].atom && keys[j].l == keys[i].l && keys[j].mono == keys[i].mono &&
                   keys[j].alpha == keys[i].alpha) ++j;
            for (int32_t k = i; k < j; ++k) prim_of_slot[keys[k].slot] = keys[i].slot; /* the first slot of the run stands for it */
            i = j;
        }
        int32_t n_prim = 0;
        int32_t *new_id = (int32_t *)malloc((size_t)n_slots * sizeof(int32_t));
        if (!new_id) {
            rc = AIM_ERR_NOMEM;
            goto done;
        }
        for (int32_t sl = 0; sl < n_slots; ++sl) new_id[sl] = prim_of_slot[sl] == sl ? n_prim++ : -1;
        if (n_prim > AIM_MAX_SQUARE) {
            free(new_id);
            rc = aim_molden_refuse(AIM_ERR_UNSUPPORTED, "unsupported_shell", "%d distinct primitives: more than %d", (int)n_prim, AIM_MAX_SQUARE);
            goto done;
        }
        mc = (double *)calloc((size_t)n_sel * (size_t)n_prim, sizeof(double));
        int32_t *p_atom = (int32_t *)malloc((size_t)n_prim * sizeof(int32_t));
        int8_t *p_lxyz = (int8_t *)malloc(3u * (size_t)n_prim);
        double *p_alpha = (double *)malloc((size_t)n_prim * sizeof(double));
        if (!mc || !p_atom || !p_lxyz || !p_alpha) {
            free(new_id); free(p_atom); free(p_lxyz); free(p_alpha);
            rc = AIM_ERR_NOMEM;
            goto done;
        }
        for (int32_t sl = 0; sl < n_slots; ++sl) {
            const int32_t id = new_id[prim_of_slot[sl]];
            if (new_id[sl] >= 0) {
                p_atom[id] = un.atom[sl];
                p_alpha[id] = un.alpha[sl];
                for (int d = 0; d < 3; ++d) p_lxyz[3 * id + d] = un.lxyz[3 * sl + d];
            }
            for (int32_t i = 0; i < n_sel; ++i) mc[(size_t)i * (size_t)n_prim + (size_t)id] += un.coef[(size_t)i * (size_t)n_slots + (size_t)sl];
        }
        free(new_id);

        /* the record */
        aim_import_record rec;
        memset(&rec, 0, sizeof(rec));
        rec.present = 1;
        (void)snprintf(rec.source_format, sizeof(rec.source_format), "molden");
        (void)snprintf(rec.program, sizeof(rec.program), "%s", m.program);
        const int standard = aim_molden_conv_is_standard(&dec.cv);
        (void)snprintf(rec.dialect, sizeof(rec.dialect), "%s", standard ? "standard" : "variant");
        aim_molden_conv_describe(&dec.cv, rec.normalization, sizeof(rec.normalization), rec.ordering, sizeof(rec.ordering));
        rec.ortho_error_before = dec.eps_before;
        rec.ortho_error_after = dec.eps_after;
        rec.repaired = standard ? 0 : 1;
        rec.implied_charge = q_implied;
        rec.n_orbitals_file = m.n_mo;
        rec.declared_determinant = declared;

        /* the text */
        char title[256];
        (void)snprintf(title, sizeof(title), "%s", m.title[0] ? m.title : (m.preamble[0] ? m.preamble : "Molden import"));
        aim_molden_sb_printf(&sb, "<Title>\n %s\n</Title>\n<Keywords>\n GTO\n</Keywords>\n", title);
        aim_molden_sb_printf(&sb, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", (int)m.n_atoms);
        aim_molden_sb_printf(&sb, "<Number of Primitives>\n %d\n</Number of Primitives>\n", (int)n_prim);
        aim_molden_sb_printf(&sb, "<Number of Occupied Molecular Orbitals>\n %d\n</Number of Occupied Molecular Orbitals>\n", (int)n_sel);
        aim_molden_sb_printf(&sb, "<Net Charge>\n %.16e\n</Net Charge>\n", q_implied);
        aim_molden_sb_printf(&sb, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)n_round);
        if (unrestricted) {
            int all_int = 1;
            long n_alpha = 0, n_beta = 0;
            for (int32_t i = 0; i < n_sel; ++i) {
                const double o = m.mos[sel[i]].occ;
                if (fabs(o - 1.0) > AIM_OCC_TOL) all_int = 0;
                else if (m.mos[sel[i]].spin == AIM_SPIN_BETA) ++n_beta;
                else ++n_alpha;
            }
            if (all_int) {
                aim_molden_sb_printf(&sb, "<Number of Alpha Electrons>\n %ld\n</Number of Alpha Electrons>\n", n_alpha);
                aim_molden_sb_printf(&sb, "<Number of Beta Electrons>\n %ld\n</Number of Beta Electrons>\n", n_beta);
            }
            aim_molden_sb_printf(&sb, "<Molecular Orbital Spin Types>\n");
            for (int32_t i = 0; i < n_sel; ++i) aim_molden_sb_printf(&sb, " %s\n", m.mos[sel[i]].spin == AIM_SPIN_BETA ? "Beta" : "Alpha");
            aim_molden_sb_printf(&sb, "</Molecular Orbital Spin Types>\n");
        }
        int closed_shell = !unrestricted && n_sel > 0;
        for (int32_t i = 0; i < n_sel; ++i) closed_shell = closed_shell && fabs(m.mos[sel[i]].occ - 2.0) <= AIM_OCC_TOL;
        if (closed_shell) { /* as aim_wfx_write.c does: Multiwfn requires these sections */
            aim_molden_sb_printf(&sb, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", (int)n_sel);
            aim_molden_sb_printf(&sb, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", (int)n_sel);
            aim_molden_sb_printf(&sb, "<Molecular Orbital Spin Types>\n");
            for (int32_t i = 0; i < n_sel; ++i) aim_molden_sb_printf(&sb, " Alpha and Beta\n");
            aim_molden_sb_printf(&sb, "</Molecular Orbital Spin Types>\n");
        }
        int elements = m.n_atoms > 0;
        for (int32_t a = 0; a < m.n_atoms; ++a) elements = elements && aim_charges_are_elements(&m.atoms[a].z_col, 1);
        if (elements) {
            aim_molden_sb_printf(&sb, "<Nuclear Names>\n");
            for (int32_t a = 0; a < m.n_atoms; ++a)
                aim_molden_sb_printf(&sb, " %s%d\n", aim_element_symbol((int32_t)m.atoms[a].z_col), (int)a + 1);
            aim_molden_sb_printf(&sb, "</Nuclear Names>\n<Atomic Numbers>\n");
            for (int32_t a = 0; a < m.n_atoms; ++a) aim_molden_sb_printf(&sb, " %d\n", (int)m.atoms[a].z_col);
            aim_molden_sb_printf(&sb, "</Atomic Numbers>\n");
        }
        aim_molden_sb_printf(&sb, "<Nuclear Charges>\n");
        for (int32_t a = 0; a < m.n_atoms; ++a) aim_molden_sb_printf(&sb, " %.16e\n", m.atoms[a].z_col);
        aim_molden_sb_printf(&sb, "</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n");
        for (int32_t a = 0; a < m.n_atoms; ++a) {
            aim_molden_sb_printf(&sb, " %.16e %.16e %.16e\n", m.atoms[a].xyz[0], m.atoms[a].xyz[1], m.atoms[a].xyz[2]);
        }
        aim_molden_sb_printf(&sb, "</Nuclear Cartesian Coordinates>\n<Primitive Centers>\n");
        for (int32_t i = 0; i < n_prim; ++i) aim_molden_sb_printf(&sb, " %d%s", (int)p_atom[i] + 1, (i % 5 == 4 || i == n_prim - 1) ? "\n" : "");
        aim_molden_sb_printf(&sb, "</Primitive Centers>\n<Primitive Types>\n");
        for (int32_t i = 0; i < n_prim; ++i) {
            aim_molden_sb_printf(&sb, " %d%s", (int)aim_lxyz_to_keith_type(p_lxyz[3 * i], p_lxyz[3 * i + 1], p_lxyz[3 * i + 2]),
                                 (i % 5 == 4 || i == n_prim - 1) ? "\n" : "");
        }
        aim_molden_sb_printf(&sb, "</Primitive Types>\n<Primitive Exponents>\n");
        for (int32_t i = 0; i < n_prim; ++i) aim_molden_sb_printf(&sb, " %.16e%s", p_alpha[i], (i % 5 == 4 || i == n_prim - 1) ? "\n" : "");
        aim_molden_sb_printf(&sb, "</Primitive Exponents>\n<Molecular Orbital Occupation Numbers>\n");
        for (int32_t i = 0; i < n_sel; ++i) aim_molden_sb_printf(&sb, " %.16e\n", m.mos[sel[i]].occ);
        aim_molden_sb_printf(&sb, "</Molecular Orbital Occupation Numbers>\n");
        {
            int all_ene = 1;
            for (int32_t i = 0; i < n_sel; ++i) all_ene = all_ene && m.mos[sel[i]].has_ene;
            if (all_ene) {
                aim_molden_sb_printf(&sb, "<Molecular Orbital Energies>\n");
                for (int32_t i = 0; i < n_sel; ++i) aim_molden_sb_printf(&sb, " %.16e\n", m.mos[sel[i]].ene);
                aim_molden_sb_printf(&sb, "</Molecular Orbital Energies>\n");
            }
        }
        aim_molden_sb_printf(&sb, "<Molecular Orbital Primitive Coefficients>\n");
        for (int32_t i = 0; i < n_sel; ++i) {
            aim_molden_sb_printf(&sb, "<MO Number>\n %d\n</MO Number>\n", (int)i + 1);
            for (int32_t ip = 0; ip < n_prim; ++ip) {
                aim_molden_sb_printf(&sb, " %.16e%s", mc[(size_t)i * (size_t)n_prim + (size_t)ip], (ip % 5 == 4 || ip == n_prim - 1) ? "\n" : "");
            }
        }
        aim_molden_sb_printf(&sb, "</Molecular Orbital Primitive Coefficients>\n");
        aim_molden_sb_printf(&sb, "<AIM Extended WFX Version>\n AIM-WFX-3.0  libaim\n</AIM Extended WFX Version>\n<Primitive Exponents Lx Ly Lz>\n");
        for (int32_t i = 0; i < n_prim; ++i) aim_molden_sb_printf(&sb, " %d %d %d\n", (int)p_lxyz[3 * i], (int)p_lxyz[3 * i + 1], (int)p_lxyz[3 * i + 2]);
        aim_molden_sb_printf(&sb, "</Primitive Exponents Lx Ly Lz>\n");
        /* the contracted-shell archive: the functions that the orbitals are expanded in, with the normalization of the convention */
        {
            int32_t n_arch = m.n_prim;
            aim_molden_sb_printf(&sb, "<AIM Basis Shell Record Count>\n %d\n</AIM Basis Shell Record Count>\n<AIM Basis Shell Records>\n", (int)m.n_shells);
            for (int32_t s = 0; s < m.n_shells; ++s) {
                const aim_molden_shell *sh = &m.shells[s];
                aim_molden_sb_printf(&sb, " %d %d %d %d 1 %d\n", (int)sh->atom + 1, (int)sh->l, (int)sh->cart, (int)sh->group, (int)sh->nprim);
            }
            aim_molden_sb_printf(&sb, "</AIM Basis Shell Records>\n<AIM Basis Shell Primitive Offsets>\n");
            for (int32_t s = 0; s <= m.n_shells; ++s) {
                aim_molden_sb_printf(&sb, " %d%s", (int)(s < m.n_shells ? m.shells[s].poff : n_arch), (s % 8 == 7 || s == m.n_shells) ? "\n" : "");
            }
            aim_molden_sb_printf(&sb, "</AIM Basis Shell Primitive Offsets>\n<AIM Basis Shell Primitive Exponents>\n");
            for (int32_t i = 0; i < n_arch; ++i) aim_molden_sb_printf(&sb, " %.16e%s", m.exps[i], (i % 5 == 4 || i == n_arch - 1) ? "\n" : "");
            aim_molden_sb_printf(&sb, "</AIM Basis Shell Primitive Exponents>\n<AIM Basis Shell Contraction Coefficients>\n");
            for (int32_t s = 0; s < m.n_shells; ++s) {
                const aim_molden_shell *sh = &m.shells[s];
                const double lam = dec.cv.renorm ? pr.lam[dec.cv.radial_u][s] : 1.0;
                for (int32_t k = 0; k < sh->nprim; ++k) {
                    const int32_t i = sh->poff + k;
                    aim_molden_sb_printf(&sb, " %.16e%s", lam * pr.shape[dec.cv.radial_u][i], (i % 5 == 4 || i == n_arch - 1) ? "\n" : "");
                }
            }
            aim_molden_sb_printf(&sb, "</AIM Basis Shell Contraction Coefficients>\n");
        }
        char rec_text[1024];
        if (aim_import_record_format(&rec, rec_text, sizeof(rec_text)) < 0) {
            free(p_atom); free(p_lxyz); free(p_alpha);
            rc = AIM_ERR_RANGE;
            goto done;
        }
        aim_molden_sb_printf(&sb, "%s", rec_text);
        if (!declared) aim_molden_sb_printf(&sb, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n");
        aim_molden_sb_printf(&sb, "<End of WFX File>\n");
        free(p_atom); free(p_lxyz); free(p_alpha);
        if (rec_out) *rec_out = rec;
    }
    if (sb.fail) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    result = sb.s;
    sb.s = NULL;
    if (len_out) *len_out = sb.n;
done:
    free(sb.s);
    free(keys);
    free(prim_of_slot);
    free(sel);
    free(mc);
    aim_molden_unrolled_free(&un);
    aim_molden_prep_free(&pr);
    aim_molden_model_free(&m);
    if (status_out) *status_out = result ? AIM_OK : (rc == AIM_OK ? AIM_ERR_NOMEM : rc);
    return result;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * Recognition and the public entry points
 * ------------------------------------------------------------------------------------------------------------------------- */

int aim_molden_buffer_looks_like(const char *buf, size_t len)
{
    size_t k = 0;
    if (len >= 3 && (unsigned char)buf[0] == 0xEF && (unsigned char)buf[1] == 0xBB && (unsigned char)buf[2] == 0xBF) k = 3;
    while (k < len && (buf[k] == ' ' || buf[k] == '\t' || buf[k] == '\r' || buf[k] == '\n')) ++k;
    static const char head[] = "[molden format]";
    return len - k >= sizeof(head) - 1 && aim_molden_ibegins(buf + k, len - k, head);
}

static int aim_molden_path_has_extension(const char *path)
{
    const size_t n = path ? strlen(path) : 0;
    return (n > 7 && aim_molden_ieq(path + n - 7, 7, ".molden")) || (n > 13 && aim_molden_ieq(path + n - 13, 13, ".molden.input"));
}

int32_t aim_is_molden_file(const char *path)
{
    if (!path || !*path) return 0;
    if (aim_molden_path_has_extension(path)) return 1;
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    char head[1024];
    const size_t n = fread(head, 1, sizeof(head), fp);
    (void)fclose(fp);
    return aim_molden_buffer_looks_like(head, n) ? 1 : 0;
}

/* the file at path is to be read as Molden: the name or the first line says so (aim_wfx_read_raw_file_buf) */
AIM_INTERNAL int aim_molden_wants_path(const char *path, const char *buf, size_t len)
{
    return aim_molden_path_has_extension(path) || aim_molden_buffer_looks_like(buf, len);
}

int32_t aim_molden_to_wfx(const char *molden_path, const char *wfx_path, const aim_molden_options *options,
                          aim_import_record *record_out)
{
    if (record_out) memset(record_out, 0, sizeof(*record_out));
    if (!molden_path || !*molden_path || !wfx_path || !*wfx_path) return AIM_ERR_ARG;
    int32_t rc = AIM_OK;
    size_t len = 0;
    char *raw = aim_wfx_read_plain_file_buf(molden_path, &len, &rc);
    if (!raw) return rc != AIM_OK ? rc : AIM_ERR_IO;
    size_t out_len = 0;
    char *text = aim_molden_buffer_to_wfx(raw, len, options, &out_len, record_out, &rc);
    free(raw);
    if (!text) return rc != AIM_OK ? rc : AIM_ERR_PARSE;
    FILE *fp = fopen(wfx_path, "wb");
    if (!fp) {
        free(text);
        return AIM_ERR_IO;
    }
    const int ok = fwrite(text, 1u, out_len, fp) == out_len;
    free(text);
    return (fclose(fp) == 0 && ok) ? AIM_OK : AIM_ERR_IO;
}
