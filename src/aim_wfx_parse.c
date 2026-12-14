/*
 * aim_wfx.c — Keith 1..84 Primitive Mapping, .wfn, Free-Form Wide-WFN,
 *               AIM-WFX-3.0 / PGA-WFX-2.0 Reader & Writer, <EDF>, and
 *               Automatic Analytic Overlap Orthonormality / Permutation Guard
 *
 * Implements CONVENTIONS.md Section 4 in pure ISO C17 (zero VLAs, zero globals).
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"

#include <errno.h>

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
    int32_t ltot = lx + ly + lz;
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
    return 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + (lx * (2 * ltot + 3 - lx)) / 2 + ly;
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
    free(wfn->edf_terms);
    wfn->edf_terms = NULL;
    wfn->n_edf = 0;
    if (n_edf == 0) {
        aim_wfn_detect_mirror_planes(wfn);
        return AIM_OK;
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
    wfn->edf_terms = et;
    wfn->n_edf = n_edf;
    aim_wfn_detect_mirror_planes(wfn);
    return AIM_OK;
}

/* Parse Fortran D/d exponent floats cleanly alongside standard C E/e floats */
AIM_INTERNAL double aim_strtod_fortran(const char *s, char **endptr)
{
    while (*s && isspace((unsigned char)*s)) ++s;
    char tmp[64];
    size_t k = 0;
    while (s[k] && !isspace((unsigned char)s[k]) && s[k] != '<' && k < 62) {
        char c = s[k];
        if (c == 'D' || c == 'd') c = 'E';
        tmp[k] = c;
        ++k;
    }
    tmp[k] = '\0';
    if (k == 0) {
        if (endptr) *endptr = (char *)s;
        return 0.0;
    }
    char *loc_end = NULL;
    double val = strtod(tmp, &loc_end);
    if (endptr) {
        *endptr = (char *)(s + (loc_end - tmp));
    }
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

/* <name> followed by exactly n values and </name> */
AIM_INTERNAL int aim_block_reals(const char *buf, const char *open, const char *close, size_t n, double *out)
{
    const char *p = aim_find_xml_tag(buf, open);
    return p && aim_read_reals(&p, n, out) && aim_expect(&p, close);
}

AIM_INTERNAL int aim_block_ints(const char *buf, const char *open, const char *close, size_t n, int32_t *out)
{
    const char *p = aim_find_xml_tag(buf, open);
    return p && aim_read_ints(&p, n, out) && aim_expect(&p, close);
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
        "Nuclear Velocities",
        "Number of EDF Primitives", "EDF Primitive Centers",
        "EDF Primitive Types", "EDF Primitive Exponents", "EDF Primitive Coefficients",
        "EDF Primitive Exponents Lx Ly Lz", "Small Component Primitive Exponents Lx Ly Lz",
        "Relativistic 4c and X2C Spinor Blocks", "Relativistic Hamiltonian", "Quaternion Kramers Spinor Basis",
        "Kramers State Specific Spinor 1-RDMs", "Kramers State Specific Active 2-RDMs",
        "Active Spinor Map", "AIM Pair Density Unavailable",
        "AIM Results Summary", "AIM Critical Points", "AIM Atomic Basins",
        "AIM IQA", "AIM IQA e_intra", "AIM IQA e_inter_matrix", "AIM IQA v_coul_matrix",
        "AIM IQA v_xc_matrix", "AIM IQA v_gaunt_matrix", "AIM IQA v_breit_retard_matrix",
        "AIM IQA v_nuc_rep_matrix", "AIM IQA 4c Delta AB", "AIM IQA 4c Atoms", "AIM IQA 4c Report",
        "AIM Approximate Density Summary", "AIM Persistence Peaks",
        "AIM Traced Paths", "AIM Traced Path Meta", "AIM Traced Path Points"};
    static const char *const rep_names[] = {
        "Frame", "EM Mode", "FRDM1 Block", "FRDM2 Block", "KRDM Block", "K2RDM Block",
        "RDM Block", "2RDM Block", "Real Part", "Imag Part"};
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
           (size_t)n_mo <= len && n_prims <= 46340 && (uint64_t)n_mo * (uint64_t)n_prims <= (uint64_t)len;
}

/* Analytic MO overlap check max_{p,q} |(C S C^T)_{pq} - delta_{pq}| + third-party f/g permutation repair */
static double aim_check_mo_orthonormality(const aim_wfn *wfn)
{
    int32_t nao = wfn->nao;
    int32_t nmo = wfn->n_no;
    double *S = (double *)calloc((size_t)(nao * nao), sizeof(double));
    if (!S) return 0.0;
    if (aim_md_int1e(wfn, S, NULL, NULL) != AIM_OK) {
        free(S);
        return 0.0;
    }
    double max_err = 0.0;
    for (int32_t p = 0; p < nmo; ++p) {
        const double *cp = wfn->no_C + (size_t)p * (size_t)nao;
        const double *cp_im = wfn->mo_C_im ? wfn->mo_C_im + (size_t)p * (size_t)nao : NULL;
        for (int32_t q = 0; q <= p; ++q) {
            const double *cq = wfn->no_C + (size_t)q * (size_t)nao;
            const double *cq_im = wfn->mo_C_im ? wfn->mo_C_im + (size_t)q * (size_t)nao : NULL;
            double ov = 0.0, ov_im = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double row_s = 0.0, row_s_im = 0.0;
                const double *s_row = S + (size_t)mu * (size_t)nao;
                for (int32_t nu = 0; nu < nao; ++nu) {
                    row_s += s_row[nu] * cq[nu];
                    if (cq_im) row_s_im += s_row[nu] * cq_im[nu];
                }
                ov += cp[mu] * row_s;
                if (cp_im && cq_im) {
                    ov += cp_im[mu] * row_s_im;
                    ov_im += cp[mu] * row_s_im - cp_im[mu] * row_s;
                }
            }
            /* Note: for fractional natural orbitals, <phi_p | phi_q> = delta_{pq} (unit-norm orbitals) */
            if (wfn->no_spin && wfn->no_spin[p] != AIM_SPIN_ANY && wfn->no_spin[q] != AIM_SPIN_ANY &&
                wfn->no_spin[p] != wfn->no_spin[q]) {
                continue; /* alpha and beta spatial orbitals need not be orthogonal */
            }
            double target = (p == q) ? 1.0 : 0.0;
            double err = cp_im ? hypot(ov - target, ov_im) : fabs(ov - target);
            if (err > max_err) max_err = err;
        }
    }
    free(S);
    return max_err;
}

/* Attempt lexicographic shell permutation repair across d, f, g, h, i (l = 2..6) if ortho_err > 1e-6 */
static int32_t aim_try_third_party_shell_repair(aim_wfn *wfn, double *ortho_err_inout)
{
    if (*ortho_err_inout <= 1e-6) {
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
        double new_err = aim_check_mo_orthonormality(wfn);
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
    aim_wfn *wfn = (aim_wfn *)calloc(1, sizeof(aim_wfn));
    if (!wfn) {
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

    /* If an explicit non-diagonal 1-RDM (<State Specific 1-RDMs> ZVEC_RELAXED / CI_UNRELAXED) was supplied,
     * diagonalize it via aim_dsyev to obtain exact natural orbitals & occupations! */
    if (rdm1_mo_override) {
        double *ev = (double *)calloc((size_t)n_mo, sizeof(double));
        double *U  = (double *)calloc((size_t)(n_mo * n_mo), sizeof(double));
        double *C_new = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
        double *C_im_new = mo_C_im ? (double *)calloc((size_t)(n_mo * n_prims), sizeof(double)) : NULL;
        if (ev && U && C_new && (!mo_C_im || C_im_new) && aim_dsyev(n_mo, rdm1_mo_override, ev, U) == AIM_OK) {
            double max_abs_ev = 0.0;
            for (int32_t j = 0; j < n_mo; ++j) {
                double a = fabs(ev[j]);
                if (a > max_abs_ev) max_abs_ev = a;
            }
            const double zero_thr = 1e-14 * fmax(1.0, max_abs_ev);
            for (int32_t j = 0; j < n_mo; ++j) {
                int32_t src = n_mo - 1 - j;
                occ[j] = (fabs(ev[src]) <= zero_thr) ? 0.0 : ev[src];
                for (int32_t ip = 0; ip < n_prims; ++ip) {
                    double acc = 0.0, acc_im = 0.0;
                    for (int32_t p = 0; p < n_mo; ++p) {
                        acc += U[p * n_mo + src] * mo_C[p * n_prims + ip];
                        if (mo_C_im) acc_im += U[p * n_mo + src] * mo_C_im[p * n_prims + ip];
                    }
                    C_new[j * n_prims + ip] = acc;
                    if (C_im_new) C_im_new[j * n_prims + ip] = acc_im;
                }
            }
            memcpy(mo_C, C_new, (size_t)(n_mo * n_prims) * sizeof(double));
            if (mo_C_im && C_im_new) memcpy(mo_C_im, C_im_new, (size_t)(n_mo * n_prims) * sizeof(double));
        } else {
            int32_t rc = (ev && U && C_new && (!mo_C_im || C_im_new)) ? AIM_ERR_CONVERGE : AIM_ERR_NOMEM;
            free(ev); free(U); free(C_new); free(C_im_new);
            aim_wfn_destroy(wfn);
            if (status_out) *status_out = rc;
            return NULL;
        }
        free(ev); free(U); free(C_new); free(C_im_new);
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
        o_err = aim_check_mo_orthonormality(wfn);
        repaired = aim_try_third_party_shell_repair(wfn, &o_err);
    }
    if (ortho_err_out) *ortho_err_out = o_err;
    if (perm_repaired_out) *perm_repaired_out = repaired;

    for (int32_t mu = 0; mu < n_prims; ++mu) {
        for (int32_t nu = 0; nu < n_prims; ++nu) {
            double s = 0.0;
            for (int32_t im = 0; im < n_mo; ++im) {
                s += occ[im] * mo_C[(size_t)im * n_prims + mu] * mo_C[(size_t)im * n_prims + nu];
                if (mo_C_im) {
                    s += occ[im] * mo_C_im[(size_t)im * n_prims + mu] * mo_C_im[(size_t)im * n_prims + nu];
                }
            }
            wfn->dm1_ao[(size_t)mu * n_prims + nu] = s;
        }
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
static void aim_wfx_hamiltonian(const char *buf, char *word, size_t cap)
{
    const char *h = aim_find_xml_tag(buf, "<Relativistic Hamiltonian>");
    size_t k = 0;
    while (h && *h && isspace((unsigned char)*h)) ++h;
    while (h && *h && !isspace((unsigned char)*h) && *h != '<' && k + 1 < cap) word[k++] = (char)toupper((unsigned char)*h++);
    word[k] = '\0';
}

/* Optional speed of light (second token) in <Relativistic Hamiltonian>; falls back to AIM_C_AU. */
AIM_INTERNAL double aim_wfx_hamiltonian_c_light(const char *buf)
{
    const char *h = aim_find_xml_tag(buf, "<Relativistic Hamiltonian>");
    if (!h) return AIM_C_AU;
    while (*h && isspace((unsigned char)*h)) ++h;
    while (*h && !isspace((unsigned char)*h) && *h != '<') ++h;
    while (*h && isspace((unsigned char)*h)) ++h;
    if (*h && *h != '<') {
        errno = 0;
        char *end = NULL;
        double c = strtod(h, &end);
        if (end != h && errno != ERANGE && isfinite(c) && c > 0.0) return c;
    }
    return AIM_C_AU;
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
        if (len == sizeof("CI_UNRELAXED") - 1 && memcmp(word, "CI_UNRELAXED", len) == 0) {
            found_kind = AIM_WFX_CI_UNRELAXED;
        } else if (len == sizeof("ZVEC_RELAXED") - 1 && memcmp(word, "ZVEC_RELAXED", len) == 0) {
            found_kind = AIM_WFX_ZVEC_RELAXED;
        }
        if (want_state && !found_kind) return AIM_ERR_PARSE;

        if (want_state ? ordinal == want_state && found_kind == want_kind : found_kind > *kind) {
            if (want_state && *data) return AIM_ERR_PARSE;
            *data = line + 1;
            *state = (int32_t)ordinal;
            *kind = found_kind;
        }
        open = next;
    }
    return want_state && !*data ? AIM_ERR_UNSUPPORTED : AIM_OK;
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

/* The <Active 2-RDMs> section: 1 if the handle now carries its pair density, or if it declares no active orbitals
 * (then the occupations speak for themselves); 0 if anything in it is missing, unreadable or inconsistent. */
static int aim_wfx_apply_active_2rdm(aim_wfn *wfn, const char *buf, const double *mo_C_orig,
                                       const double *rdm_override, int32_t wfx_state)
{
    const char *p = aim_find_xml_tag(buf, "<Active 2-RDMs>");
    int32_t n_act = -1, n_mo = wfn->n_no;
    if (!p || !mo_C_orig || !aim_read_ints(&p, 1, &n_act)) return 0;
    if (n_act == 0) return aim_expect(&p, "</Active 2-RDMs>");
    if (n_act < 0 || n_act > n_mo || n_act > 200) return 0;
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    if (n4 > strlen(buf)) return 0;
    int32_t *act_idx = (int32_t *)calloc(na, sizeof(int32_t));
    int32_t *is_act  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    int32_t *in_idx  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    double  *d1_act  = (double *)calloc(na * na, sizeof(double));
    double  *p2_act  = (double *)calloc(n4, sizeof(double));
    int ok = act_idx && is_act && in_idx && d1_act && p2_act && aim_read_ints(&p, na, act_idx);
    for (int32_t u = 0; ok && u < n_act; ++u) {
        int32_t id = --act_idx[u];
        ok = id >= 0 && id < n_mo && !is_act[id];
        if (ok) is_act[id] = 1;
    }
    int32_t state = 0;
    ok = ok && aim_expect(&p, "<2RDM Block>") && aim_read_ints(&p, 1, &state) &&
         (!wfx_state || state == wfx_state) &&
         aim_read_reals(&p, n4, p2_act) && aim_expect(&p, "</2RDM Block>");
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

/* Parse classic fixed-column .wfn and arbitrary-width free-form Wide-WFN */
static aim_wfn *aim_parse_wfn_or_wide(
    const char *buf,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    int is_wide = (strncmp(buf, "WIDE WFN", 8) == 0 || strstr(buf, "WIDE_WFN") != NULL);
    const char *line2 = strchr(buf, '\n');
    if (!line2) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    ++line2;

    /* Extract the 3 header integers (n_mo, n_prims, n_atoms) cleanly from line 2 regardless of width! */
    int32_t hdr_ints[3] = {0, 0, 0};
    int n_hdr = 0;
    const char *p = line2;
    while (*p && *p != '\n' && n_hdr < 3) {
        if (isdigit((unsigned char)*p)) {
            char *endp = NULL;
            hdr_ints[n_hdr++] = (int32_t)strtol(p, &endp, 10);
            p = endp;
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
            char *ep = (char *)(lp + 1);
            xyz[3 * a + 0] = aim_strtod_fortran(ep, &ep);
            xyz[3 * a + 1] = aim_strtod_fortran(ep, &ep);
            xyz[3 * a + 2] = aim_strtod_fortran(ep, &ep);
            const char *chg = strstr(ep, "=");
            Z[a] = chg ? aim_strtod_fortran(chg + 1, &ep) : 1.0;
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read CENTRE ASSIGNMENTS (supports both 20I3 fixed-column and free-form Wide-WFN) */
    int32_t n_c_read = 0;
    while (cur && n_c_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "CENTRE ASSIGNMENTS", 18) == 0 || strncmp(cur, "CENTER ASSIGNMENTS", 18) == 0) {
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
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
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_c_read < n_prims) {
                    while (ep < eol && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_ctr[n_c_read++] = (int32_t)v - 1;
                }
            }
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read TYPE ASSIGNMENTS */
    int32_t n_t_read = 0;
    while (cur && n_t_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "TYPE ASSIGNMENTS", 16) == 0) {
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
            if (!is_wide) {
                while (s < (eol ? eol : s + strlen(s)) && n_t_read < n_prims) {
                    if ((eol ? (size_t)(eol - s) : strlen(s)) < 3) break;
                    char f3[4] = {s[0], s[1], s[2], '\0'};
                    if (f3[0] != ' ' || f3[1] != ' ' || f3[2] != ' ') {
                        p_typ[n_t_read++] = (int32_t)strtol(f3, NULL, 10);
                    }
                    s += 3;
                }
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_t_read < n_prims) {
                    while (ep < eol && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_typ[n_t_read++] = (int32_t)v;
                }
            }
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read EXPONENTS */
    int32_t n_e_read = 0;
    while (cur && n_e_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        const char *s = (strncmp(cur, "EXPONENTS", 9) == 0) ? (cur + 9) : cur;
        char *ep = (char *)s;
        while ((!eol || ep < eol) && n_e_read < n_prims) {
            while ((!eol || ep < eol) && isspace((unsigned char)*ep)) ++ep;
            if (eol && ep >= eol) break;
            char *next_ep = NULL;
            double val = aim_strtod_fortran(ep, &next_ep);
            if (next_ep == ep) break;
            p_exp[n_e_read++] = val;
            ep = next_ep;
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read n_mo MO blocks, each complete, then END DATA */
    int complete = n_c_read == n_prims && n_t_read == n_prims && n_e_read == n_prims && cur != NULL;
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


static aim_em_target aim_wfx_bind_wfn_em(aim_wfn *wfn)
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

    int spinor = aim_wfx_is_spinor(buf);
    int spin_free = spinor && aim_wfx_is_spin_free(buf);

    const char *p_nat = aim_find_xml_tag(buf, "<Number of Nuclei>");
    const char *p_npr = aim_find_xml_tag(buf, "<Number of Primitives>");
    const char *p_nmo = aim_find_xml_tag(buf, "<Number of Occupied Molecular Orbitals>");
    if (!p_nat || !p_npr || !p_nmo) {
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    int32_t n_atoms = (int32_t)strtol(p_nat, NULL, 10);
    int32_t n_prims = (int32_t)strtol(p_npr, NULL, 10);
    int32_t n_mo_occ = (int32_t)strtol(p_nmo, NULL, 10);

    /* Check if AIM-WFX-3.0 / PGA-WFX-2.0 provides <Extended MO Count> + <State Specific 1-RDMs> */
    const char *p_ext_mo = aim_find_xml_tag(buf, "<Extended MO Count>");
    const char *p_ext_cf = aim_find_xml_tag(buf, "<Extended MO Primitive Coefficients>");
    const char *p_ss_rdm = aim_find_xml_tag(buf, "<State Specific 1-RDMs>");
    if (want_state && (!p_ss_rdm || !p_ext_mo || !p_ext_cf)) {
        free(mat_buf);
        if (status_out) *status_out = p_ss_rdm ? AIM_ERR_PARSE : AIM_ERR_UNSUPPORTED;
        return NULL;
    }
    int32_t n_mo = (p_ext_mo && p_ext_cf && p_ss_rdm) ? (int32_t)strtol(p_ext_mo, NULL, 10) : n_mo_occ;

    if (!aim_counts_ok(n_atoms, n_prims, n_mo, buf_len) || n_mo_occ <= 0 || n_mo_occ > n_mo) {
        free(mat_buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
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

    const char *s_moc = (p_ext_mo && p_ext_cf && p_ss_rdm)
        ? p_ext_cf
        : aim_find_xml_tag(buf, "<Molecular Orbital Primitive Coefficients>");
    const char *moc_end = (p_ext_mo && p_ext_cf && p_ss_rdm) ? "</Extended MO Primitive Coefficients>"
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
        --p_ctr[ip];
        if (!aim_alpha_ok(p_exp[ip])) fail = AIM_ERR_PARSE;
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
            if (l[0] < 0 || l[1] < 0 || l[2] < 0 || l[0] > AIM_MAX_ANGULAR_MOMENTUM ||
                l[1] > AIM_MAX_ANGULAR_MOMENTUM || l[2] > AIM_MAX_ANGULAR_MOMENTUM ||
                l[0] + l[1] + l[2] > AIM_MAX_ANGULAR_MOMENTUM) {
                fail = AIM_ERR_PARSE;
            }
        }
    }

    if (fail == AIM_OK && p_ss_rdm && p_ext_mo && p_ext_cf) {
        const char *p = NULL;
        fail = aim_wfx_select_rdm(p_ss_rdm, want_state, want_kind, &p, &wfx_state, &density_kind);
        if (fail == AIM_OK && p) {
            size_t n2 = (size_t)n_mo * (size_t)n_mo;
            if (n2 > strlen(p)) {
                fail = AIM_ERR_PARSE;
            } else {
                rdm_override = (double *)calloc(n2, sizeof(double));
                if (!rdm_override) fail = AIM_ERR_NOMEM;
                else if (!aim_read_reals(&p, n2, rdm_override) || !aim_expect(&p, "</RDM Block>") ||
                         (want_state && !aim_wfx_symmetric_rdm(rdm_override, n_mo))) {
                    fail = AIM_ERR_PARSE;
                }
            }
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
    free(p_ctr); free(p_typ); free(p_exp); free(p_lxyz);

    if (wfn) {
        wfn->wfx_state = wfx_state;
        wfn->wfx_density_kind = density_kind;
        wfn->em_frame_index = has_frames ? frame_index : 0;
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
        int pair_unavailable = density_kind == AIM_WFX_ZVEC_RELAXED;
        if (!pair_unavailable && strstr(buf, "<Active 2-RDMs>") && (!spinor || spin_free)) {
            pair_unavailable = !aim_wfx_apply_active_2rdm(wfn, buf, mo_C_orig, rdm_override, wfx_state);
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
        if (fail == AIM_OK && has_frames && !strstr(buf, "<Time Step Index>")) {
            wfn->em_time_step_index = local_meta.time_step_index;
        }
        /* Optional <Number of EDF Primitives> (ECP / core electron density restoration) */
        const char *s_nedf = (fail == AIM_OK) ? aim_find_xml_tag(buf, "<Number of EDF Primitives>") : NULL;
        if (s_nedf) {
            int32_t n_edf = 0;
            if (!aim_read_ints(&s_nedf, 1, &n_edf) || n_edf < 0 || (size_t)n_edf > buf_len) {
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
                    for (int32_t i = 0; i < n_edf; ++i) --ea[i];
                    fail = aim_wfn_set_edf_primitives(wfn, n_edf, ea, ey, ex, ef);
                    if (fail == AIM_OK && strstr(buf, "<EDF Primitive Exponents Lx Ly Lz>")) {
                        int32_t *elxyz = (int32_t *)calloc((size_t)(3 * n_edf), sizeof(int32_t));
                        if (!elxyz) {
                            fail = AIM_ERR_NOMEM;
                        } else if (!aim_block_ints(buf, "<EDF Primitive Exponents Lx Ly Lz>",
                                                     "</EDF Primitive Exponents Lx Ly Lz>",
                                                     3 * (size_t)n_edf, elxyz)) {
                            fail = AIM_ERR_PARSE;
                        } else {
                            for (int32_t i = 0; i < n_edf; ++i) {
                                int32_t lx = elxyz[3 * i + 0], ly = elxyz[3 * i + 1], lz = elxyz[3 * i + 2];
                                if (lx < 0 || ly < 0 || lz < 0 ||
                                    lx + ly + lz > AIM_MAX_ANGULAR_MOMENTUM) {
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
        if (fail == AIM_OK && strstr(buf, "<AIM Pair Density Unavailable>") && wfn->nelec > 1.0 + 1e-10) {
            wfn->no_exchange = 1;
            aim_wfn_mark_pair_unavailable(wfn);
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
    if (wfn && is_h5 && format_out) {
        *format_out = AIM_FMT_H5;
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
    if (wfx_state <= 0 || (density_kind != AIM_WFX_CI_UNRELAXED && density_kind != AIM_WFX_ZVEC_RELAXED)) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    return aim_wfn_load_file_selected(path, NULL, NULL, NULL, wfx_state, density_kind, status_out);
}

int32_t aim_wfn_get_wfx_state(const aim_wfn *wfn, int32_t *wfx_state_out, int32_t *density_kind_out)
{
    if (!wfn || !wfx_state_out || !density_kind_out) return AIM_ERR_ARG;
    *wfx_state_out = wfn->wfx_state;
    *density_kind_out = wfn->wfx_density_kind;
    return wfn->wfx_state ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

