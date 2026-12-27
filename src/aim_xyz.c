/*
 * aim_xyz.c — Flexible .xyz Geometry Parser (0, 1, 2, or Arbitrary Comment Lines) & SCF Seed
 *
 * Parses single- and multi-frame .xyz files reliably regardless of whether callers include
 * 0 header lines, 1 count line, standard 2-line count+comment headers, or multiple comment lines
 * before coordinate records. Defaults to Angstroms (converted to Bohr by AIM_ANGSTROM_TO_BOHR, aim/constants.h)
 * unless a header line states bohr with a whole token: bohr, bohrs, a.u., or the value of units= / unit= (au, a.u.,
 * atomic, bohr). Case is ignored, and brackets, quotes and closing punctuation around a token are not part of it. The
 * letters inside a word or a name ("bohrium", "Bohr-Sommerfeld") state nothing, and neither does a bare "Au" (gold).
 * angstrom, angstroms or units=angstrom states the default. A line that names both units, or two lines that name
 * different ones, are refused with the line named: no unit is guessed.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/wfn.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int aim_xyz_strcasecmp_ci(const char *a, const char *b)
{
    while (*a && *b) {
        int da = tolower((unsigned char)*a);
        int db = tolower((unsigned char)*b);
        if (da != db) return da - db;
        ++a;
        ++b;
    }
    return (unsigned char)*a - (unsigned char)*b;
}

static const char *const aim_xyz_sym[119] = {
    "X",
    "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
    "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca",
    "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"
};

/* Element symbol of atomic number z (1..118), or NULL. Its only caller names multi-nuclear basins in the HDF5 reader. */
AIM_INTERNAL AIM_MAYBE_UNUSED const char *aim_element_symbol(int32_t z)
{
    return (z >= 1 && z <= 118) ? aim_xyz_sym[z] : NULL;
}

/* Whether every nuclear charge is that of an element. critic2 and other readers of WFX files require the sections <Nuclear Names> and
 * <Atomic Numbers>; AIM writes them where this holds. A ghost centre, a fractional charge or an antinucleus has no element number, and
 * the file then has neither section. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_charges_are_elements(const double *Z, int32_t n)
{
    for (int32_t a = 0; a < n; ++a)
        if (!(Z[a] >= 1.0 && Z[a] <= 118.0 && Z[a] == trunc(Z[a]))) return 0;
    return n > 0;
}

static int aim_xyz_lookup_element(const char *tok, double *z_out, double *mass_out)
{
    const char *const *sym = aim_xyz_sym;
    if (!tok || !*tok) return 0;
    /* Strip trailing numeric isotope/atom index suffix e.g. "C1", "H2a" -> prefix letters */
    char clean[32];
    size_t j = 0;
    if (isalpha((unsigned char)tok[0])) {
        while (tok[j] && isalpha((unsigned char)tok[j]) && j + 1u < sizeof(clean)) {
            clean[j] = tok[j];
            ++j;
        }
        clean[j] = '\0';
        if (aim_xyz_strcasecmp_ci(clean, "Bq") == 0 || aim_xyz_strcasecmp_ci(clean, "Gh") == 0 ||
            aim_xyz_strcasecmp_ci(clean, "X") == 0) {
            *z_out = 0.0;
            *mass_out = 0.0;
            return 1;
        }
        if (aim_xyz_strcasecmp_ci(clean, "D") == 0) {
            *z_out = 1.0;
            *mass_out = AIM_M_DEUTERON_AU;
            return 1;
        }
        if (aim_xyz_strcasecmp_ci(clean, "T") == 0) {
            *z_out = 1.0;
            *mass_out = AIM_M_TRITON_AU;
            return 1;
        }
        if (aim_xyz_strcasecmp_ci(clean, "Mu") == 0) {
            *z_out = 1.0;
            *mass_out = AIM_M_MUON_AU;
            return 1;
        }
        for (int z = 1; z <= 118; ++z) {
            if (aim_xyz_strcasecmp_ci(clean, sym[z]) == 0) {
                *z_out = (double)z;
                *mass_out = (z == 1) ? AIM_M_PROTON_AU : NAN;
                return 1;
            }
        }
        return 0;
    }
    char *ep = NULL;
    long znum = strtol(tok, &ep, 10);
    if (ep != tok && *ep == '\0' && znum >= 0 && znum <= 118) {
        *z_out = (double)znum;
        *mass_out = (znum == 0) ? 0.0 : ((znum == 1) ? AIM_M_PROTON_AU : NAN);
        return 1;
    }
    return 0;
}

static int aim_xyz_parse_coord_line(const char *line, double *z_out, double *mass_out, double xyz[3])
{
    if (!line) return 0;
    const char *p = line;
    while (*p == ' ' || *p == '\t') ++p;
    if (*p == '\0' || *p == '#') return 0;

    char sym[32];
    size_t sl = 0;
    while (*p && !isspace((unsigned char)*p) && sl + 1u < sizeof(sym)) sym[sl++] = *p++;
    sym[sl] = '\0';
    if (!aim_xyz_lookup_element(sym, z_out, mass_out)) return 0;

    for (int k = 0; k < 3; ++k) {
        while (*p == ' ' || *p == '\t') ++p;
        if (!*p) return 0;
        char *ep = NULL;
        double val = aim_wfx_strtod_fortran(p, &ep);
        if (ep == p || !isfinite(val)) return 0;
        if (*ep != '\0' && !isspace((unsigned char)*ep)) return 0;
        xyz[k] = val;
        p = ep;
    }
    return 1;
}

static int aim_xyz_strncasecmp_ci(const char *a, const char *b, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        if (!a[i] || !b[i]) return (unsigned char)a[i] - (unsigned char)b[i];
        int da = tolower((unsigned char)a[i]);
        int db = tolower((unsigned char)b[i]);
        if (da != db) return da - db;
    }
    return 0;
}

/* The unit a header line states with a whole token: 1 bohr, 2 angstrom, 0 none, -1 both. The value of units= (or
 * unit=, also written "units = au" and "units: au") may be au or atomic besides bohr. */
static int aim_xyz_header_unit(const char *line)
{
    int bohr = 0, angstrom = 0;
    int key = 0; /* the previous token was the word units or unit */
    for (const char *p = line; *p; ) {
        while (*p && isspace((unsigned char)*p)) ++p;
        const char *s = p;
        while (*p && !isspace((unsigned char)*p)) ++p;
        size_t n = (size_t)(p - s);
        while (n > 0 && strchr("([{<\"'#", s[0])) { ++s; --n; }
        while (n > 0 && strchr(")]}>\"',;:", s[n - 1])) --n;
        /* a sentence's closing dot is not part of the token, the dots of a.u. are */
        if (n > 1 && s[n - 1] == '.' && !(n >= 4 && s[n - 2] == 'u' && s[n - 3] == '.')) --n;
        char w[48];
        if (n == 0 || n >= sizeof(w)) { key = 0; continue; }
        for (size_t i = 0; i < n; ++i) w[i] = (char)tolower((unsigned char)s[i]);
        w[n] = '\0';
        if (strcmp(w, "units") == 0 || strcmp(w, "unit") == 0) { key = 1; continue; }
        if (key && strcmp(w, "=") == 0) continue;
        const char *v = w;
        int keyed = key;
        key = 0;
        if (strncmp(w, "units=", 6) == 0) { v = w + 6; keyed = 1; }
        else if (strncmp(w, "unit=", 5) == 0) { v = w + 5; keyed = 1; }
        if (keyed && *v == '\0') { key = 1; continue; } /* "units=" and the value is the next token */
        while (*v == '\'' || *v == '"') ++v;
        if (strcmp(v, "bohr") == 0 || strcmp(v, "bohrs") == 0 || strcmp(v, "a.u.") == 0 || strcmp(v, "a.u") == 0 ||
            (keyed && (strcmp(v, "au") == 0 || strcmp(v, "atomic") == 0))) {
            bohr = 1;
        } else if (strcmp(v, "angstrom") == 0 || strcmp(v, "angstroms") == 0 || (keyed && strcmp(v, "ang") == 0)) {
            angstrom = 1;
        }
    }
    return bohr && angstrom ? -1 : (bohr ? 1 : (angstrom ? 2 : 0));
}

/* One header line: the unit it states (unit_stated is what the lines before it of this frame stated), the charge and
 * the multiplicity. 0 refuses the header, with aim_last_error_detail naming the line. */
static int aim_xyz_scan_comment_meta(const char *line, aim_xyz_geometry *g, int *unit_stated)
{
    if (!line || !*line) return 1;
    const int unit = aim_xyz_header_unit(line);
    if (unit < 0) {
        aim_error_detail_set("xyz header: one line names both bohr and angstrom units: \"%.80s\"", line);
        return 0;
    }
    if (unit > 0) {
        if (*unit_stated && *unit_stated != unit) {
            aim_error_detail_set("xyz header: the lines state both bohr and angstrom units (\"%.80s\")", line);
            return 0;
        }
        *unit_stated = unit;
        if (unit == 1) g->units_were_bohr = 1;
    }
    for (const char *p = line; *p; ++p) {
        if (p != line && !isspace((unsigned char)p[-1]) && p[-1] != '#') continue;
        int charge = aim_xyz_strncasecmp_ci(p, "charge=", 7) == 0;
        if (charge || aim_xyz_strncasecmp_ci(p, "mult=", 5) == 0 || aim_xyz_strncasecmp_ci(p, "spin=", 5) == 0) {
            const char *digits = p + (charge ? 7 : 5);
            char *end = NULL;
            errno = 0;
            long value = strtol(digits, &end, 10);
            if (errno || end == digits || (*end && !isspace((unsigned char)*end)) ||
                value < (charge ? INT32_MIN : 1) || value > INT32_MAX) return 0;
            if (charge) g->net_charge = (int32_t)value;
            else g->multiplicity = (int32_t)value;
            p = end - 1;
        }
    }
    if (g->title[0] == '\0') {
        const char *s = line;
        while (*s == ' ' || *s == '\t' || *s == '#') ++s;
        if (*s) (void)snprintf(g->title, sizeof(g->title), "%.250s", s);
    }
    return 1;
}

void aim_xyz_geometry_free(aim_xyz_geometry *g)
{
    if (!g) return;
    free(g->atomic_Z);
    free(g->nuclear_mass_au);
    free(g->atom_xyz_bohr);
    memset(g, 0, sizeof(*g));
}

int32_t aim_xyz_parse_buffer(
    const char *buf, size_t len, int32_t frame_index, aim_xyz_geometry *out)
{
    aim_error_detail_clear();
    if (!buf || len == 0 || frame_index < 0 || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));

    if (len == SIZE_MAX) return AIM_ERR_RANGE;
    if (memchr(buf, '\0', len)) return AIM_ERR_PARSE;
    char *lines = (char *)malloc(len + 1u);
    size_t lcap = 64, nlines = 0;
    const char **lptrs = (const char **)calloc(lcap, sizeof(*lptrs));
    if (!lines || !lptrs) { free(lptrs); free(lines); return AIM_ERR_NOMEM; }
    memcpy(lines, buf, len);
    lines[len] = '\0';
    size_t pos = 0;
    while (pos < len) {
        size_t start = pos;
        while (pos < len && lines[pos] != '\n' && lines[pos] != '\r') ++pos;
        if (pos < len && lines[pos] == '\r') lines[pos++] = '\0';
        if (pos < len && lines[pos] == '\n') lines[pos++] = '\0';
        if (nlines == lcap) {
            if (lcap > SIZE_MAX / 2u / sizeof(*lptrs)) {
                free(lptrs); free(lines); return AIM_ERR_RANGE;
            }
            lcap *= 2u;
            const char **np = (const char **)realloc(lptrs, lcap * sizeof(*lptrs));
            if (!np) { free(lptrs); free(lines); return AIM_ERR_NOMEM; }
            lptrs = np;
        }
        lptrs[nlines++] = lines + start;
    }

    int32_t cur_frame = 0;
    size_t idx = 0;
    int32_t expected_nat = -1;

    while (idx < nlines) {
        out->title[0] = '\0';
        out->net_charge = 0;
        out->multiplicity = 0;
        out->units_were_bohr = 0;
        out->n_header_lines = 0;
        int unit_stated = 0; /* 1 bohr, 2 angstrom: what the header lines of this frame say */
        expected_nat = -1;

        /* Skip leading blank lines */
        while (idx < nlines) {
            const char *linebuf = lptrs[idx];
            const char *p = linebuf;
            while (*p == ' ' || *p == '\t') ++p;
            if (*p != '\0') break;
            ++idx;
        }
        if (idx >= nlines) break;

        /* Check if first non-blank line is an integer atom count */
        {
            const char *linebuf = lptrs[idx];
            char *ep = NULL;
            errno = 0;
            long nval = strtol(linebuf, &ep, 10);
            while (ep && (*ep == ' ' || *ep == '\t')) ++ep;
            if (ep != linebuf && *ep == '\0') {
                if (errno || nval < 1 || nval > INT32_MAX / 3 ||
                    (size_t)nval > SIZE_MAX / (3u * sizeof(double))) {
                    free(lptrs); free(lines); return AIM_ERR_RANGE;
                }
                if ((size_t)nval > nlines - idx - 1u) {
                    free(lptrs); free(lines); return AIM_ERR_PARSE;
                }
                expected_nat = (int32_t)nval;
                out->n_header_lines += 1;
                ++idx;
            }
        }

        /* Collect 0, 1, 2, or arbitrary comment lines until first valid coordinate line */
        while (idx < nlines) {
            const char *linebuf = lptrs[idx];
            double dz = 0.0, dm = 0.0, dxyz[3];
            if (aim_xyz_parse_coord_line(linebuf, &dz, &dm, dxyz)) break;
            if (!aim_xyz_scan_comment_meta(linebuf, out, &unit_stated)) {
                free(lptrs); free(lines);
                return AIM_ERR_PARSE;
            }
            if (out->n_header_lines == INT32_MAX) { free(lptrs); free(lines); return AIM_ERR_RANGE; }
            out->n_header_lines += 1;
            ++idx;
        }

        size_t acap = (expected_nat > 0) ? (size_t)expected_nat : 16u;
        double *Za = (double *)calloc(acap, sizeof(double));
        double *Ma = (double *)calloc(acap, sizeof(double));
        double *Xa = (double *)calloc(acap * 3u, sizeof(double));
        if (!Za || !Ma || !Xa) {
            free(Za); free(Ma); free(Xa);
            free(lptrs); free(lines);
            return AIM_ERR_NOMEM;
        }

        int32_t nat = 0;
        while (idx < nlines && (expected_nat < 0 || nat < expected_nat)) {
            const char *linebuf = lptrs[idx];
            double dz = 0.0, dm = 0.0, dxyz[3];
            if (!aim_xyz_parse_coord_line(linebuf, &dz, &dm, dxyz)) {
                const char *p = linebuf;
                while (*p == ' ' || *p == '\t') ++p;
                if (*p == '\0') {
                    ++idx;
                    if (expected_nat < 0 && nat > 0) break;
                    continue;
                }
                break;
            }
            if (nat >= INT32_MAX / 3 || acap > SIZE_MAX / (6u * sizeof(double))) {
                free(Za); free(Ma); free(Xa); free(lptrs); free(lines); return AIM_ERR_RANGE;
            }
            if ((size_t)nat == acap) {
                acap *= 2u;
                double *nZ = (double *)realloc(Za, acap * sizeof(double));
                double *nM = (double *)realloc(Ma, acap * sizeof(double));
                double *nX = (double *)realloc(Xa, acap * 3u * sizeof(double));
                if (!nZ || !nM || !nX) {
                    free(nZ ? nZ : Za); free(nM ? nM : Ma); free(nX ? nX : Xa);
                    free(lptrs); free(lines);
                    return AIM_ERR_NOMEM;
                }
                Za = nZ; Ma = nM; Xa = nX;
            }
            double scale = out->units_were_bohr ? 1.0 : AIM_ANGSTROM_TO_BOHR;
            Za[nat] = dz;
            Ma[nat] = dm;
            Xa[3 * nat + 0] = dxyz[0] * scale;
            Xa[3 * nat + 1] = dxyz[1] * scale;
            Xa[3 * nat + 2] = dxyz[2] * scale;
            ++nat;
            ++idx;
        }

        if (nat > 0 && (expected_nat < 0 || nat == expected_nat)) {
            if (cur_frame == frame_index) {
                out->n_atoms = nat;
                out->atomic_Z = Za;
                out->nuclear_mass_au = Ma;
                out->atom_xyz_bohr = Xa;
                if (out->title[0] == '\0') snprintf(out->title, sizeof(out->title), "XYZ Molecule (%d atoms)", (int)nat);
                free(lptrs); free(lines);
                return AIM_OK;
            }
            if (cur_frame == INT32_MAX) { free(lptrs); free(lines); free(Za); free(Ma); free(Xa); return AIM_ERR_RANGE; }
            ++cur_frame;
        }
        free(Za); free(Ma); free(Xa);
        if (expected_nat > 0 && nat != expected_nat) {
            free(lptrs); free(lines);
            return AIM_ERR_PARSE;
        }
    }

    free(lptrs); free(lines);
    return AIM_ERR_RANGE;
}

int32_t aim_xyz_parse_file(const char *path, int32_t frame_index, aim_xyz_geometry *out)
{
    if (!path || !*path || !out) return AIM_ERR_ARG;
    char fpath[2048];
    const char *hash = strrchr(path, '#');
    int32_t fidx = frame_index;
    if (hash && hash > path && isdigit((unsigned char)hash[1])) {
        size_t fl = (size_t)(hash - path);
        if (fl >= sizeof(fpath)) return AIM_ERR_RANGE;
        memcpy(fpath, path, fl);
        fpath[fl] = '\0';
        char *end = NULL;
        errno = 0;
        long value = strtol(hash + 1, &end, 10);
        if (*end != '\0') return AIM_ERR_PARSE;
        if (errno || value > INT32_MAX) return AIM_ERR_RANGE;
        fidx = (int32_t)value;
    } else {
        if (snprintf(fpath, sizeof(fpath), "%s", path) >= (int)sizeof(fpath)) return AIM_ERR_RANGE;
    }
    size_t len = 0;
    int32_t rc = AIM_OK;
    char *buf = aim_wfx_read_raw_file_buf(fpath, &len, &rc);
    if (!buf) return (rc != AIM_OK) ? rc : AIM_ERR_IO;
    rc = aim_xyz_parse_buffer(buf, len, fidx, out);
    free(buf);
    return rc;
}

aim_wfn *aim_wfn_from_xyz_file(
    aim_ctx *ctx, const char *xyz_path,
    int32_t charge_override_opt, int32_t has_charge_override, int32_t mult_override,
    double *scf_energy_out, int32_t *status_out)
{
    aim_xyz_geometry geo;
    int32_t rc = aim_xyz_parse_file(xyz_path, 0, &geo);
    if (rc != AIM_OK) {
        if (status_out) *status_out = rc;
        return NULL;
    }
    int32_t chg = has_charge_override ? charge_override_opt : geo.net_charge;
    int32_t mult = (mult_override > 0) ? mult_override : geo.multiplicity;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, geo.n_atoms, geo.atomic_Z, geo.atom_xyz_bohr, chg, mult, scf_energy_out);
    aim_xyz_geometry_free(&geo);
    if (!wfn && status_out) *status_out = AIM_ERR_CONVERGE;
    else if (status_out) *status_out = AIM_OK;
    return wfn;
}
