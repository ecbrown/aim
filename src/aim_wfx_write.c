/*
 * aim_wfx_write.c — Raw Primitive Unfolding, Wide-WFN / WFX-3.0 Writers & Auto-SCF Geometry Builder
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"
#include "aim_sym_axial.h"

#include <inttypes.h>
#include <stdarg.h>

#if defined(AIM_HAVE_HDF5) || defined(__wasm__)
AIM_INTERNAL size_t aim_wfx_strip_result_sections(char *buf, size_t len)
{
    static const char *const strip_tags[] = {
        "AIM Results Summary", "AIM Critical Points", "AIM Atomic Basins",
        "AIM BIE", "AIM Approximate Density Summary", "AIM Persistence Peaks",
        "AIM Traced Paths", "End of WFX File"
    };
    size_t cur_len = len;
    for (size_t t = 0; t < sizeof(strip_tags) / sizeof(strip_tags[0]); ++t) {
        char open[64], close[64];
        (void)snprintf(open, sizeof(open), "<%s>", strip_tags[t]);
        (void)snprintf(close, sizeof(close), "</%s>", strip_tags[t]);
        size_t olen = strlen(open), clen = strlen(close);
        for (;;) {
            char *p = strstr(buf, open);
            if (!p) break;
            char *cut_end = NULL;
            if (strcmp(strip_tags[t], "End of WFX File") == 0) {
                cut_end = p + olen;
                while (*cut_end == '\r' || *cut_end == '\n' || *cut_end == ' ' || *cut_end == '\t') ++cut_end;
            } else {
                char *c = strstr(p + olen, close);
                if (!c) {
                    cut_end = p + olen;
                } else {
                    cut_end = c + clen;
                    while (*cut_end == '\r' || *cut_end == '\n') ++cut_end;
                }
            }
            size_t tail_len = strlen(cut_end);
            memmove(p, cut_end, tail_len + 1u);
            cur_len = (size_t)(p - buf) + tail_len;
        }
    }
    while (cur_len > 0 && (buf[cur_len - 1u] == '\r' || buf[cur_len - 1u] == '\n' ||
                           buf[cur_len - 1u] == ' ' || buf[cur_len - 1u] == '\t')) {
        --cur_len;
        buf[cur_len] = '\0';
    }
    return cur_len;
}
#endif

/* WFN and WFX encode primitive centers by atom index. A floating function
 * cannot be serialized onto a different point without changing the orbital. */
AIM_INTERNAL int32_t aim_wfx_center_index(const aim_wfn *wfn, const double center[3])
{
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        const double *xyz = wfn->atom_xyz + 3 * (size_t)a;
        if (center[0] == xyz[0] && center[1] == xyz[1] && center[2] == xyz[2]) return a;
    }
    return -1;
}

typedef struct aim_wfx_raw_key {
    const aim_prim_term *term;
    int32_t atom, original, raw;
} aim_wfx_raw_key;

static int aim_wfx_compare_raw_key(const void *left, const void *right)
{
    const aim_wfx_raw_key *a = left, *b = right;
    if (a->atom != b->atom) return a->atom < b->atom ? -1 : 1;
    for (int k = 0; k < 3; ++k) {
        if (a->term->exp_xyz[k] != b->term->exp_xyz[k])
            return a->term->exp_xyz[k] < b->term->exp_xyz[k] ? -1 : 1;
    }
    return (a->term->alpha > b->term->alpha) - (a->term->alpha < b->term->alpha);
}

/* Return the positive primitive count on success or an AIM error code.
 * Sorting identifies exact duplicates. Rows retain their first-occurrence
 * order, shared with the coefficient rows in trajectory frames. */
AIM_INTERNAL int32_t aim_unfold_raw_primitives_ex(
    const aim_wfn *wfn, int32_t **ctr_out, int32_t **typ_out, int32_t **lxyz_out,
    double **exp_out, double **mo_prim_out, double **mo_prim_im_out)
{
    if (!wfn || !ctr_out || !typ_out || !lxyz_out || !exp_out || !mo_prim_out ||
        wfn->nao <= 0 || wfn->n_no <= 0 || wfn->n_atoms <= 0) return AIM_ERR_ARG;
    const int32_t n_terms = wfn->ao_term_off[wfn->nao];
    if (n_terms <= 0) return AIM_ERR_ARG;
    if ((uintmax_t)n_terms * sizeof(aim_wfx_raw_key) > SIZE_MAX) return AIM_ERR_RANGE;
    aim_wfx_raw_key *keys = malloc((size_t)n_terms * sizeof(*keys));
    int32_t *map = malloc((size_t)n_terms * sizeof(*map));
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL, *mo_p_im = NULL;
    int32_t status = AIM_ERR_NOMEM;
    if (!keys || !map) goto fail;
    for (int32_t it = 0; it < n_terms; ++it) {
        const aim_prim_term *term = &wfn->terms[it];
        int32_t atom = aim_wfx_center_index(wfn, term->center);
        if (atom < 0) { status = AIM_ERR_UNSUPPORTED; goto fail; }
        keys[it] = (aim_wfx_raw_key){term, atom, it, -1};
    }
    qsort(keys, (size_t)n_terms, sizeof(*keys), aim_wfx_compare_raw_key);
    int32_t n_raw = 0, group = 0;
    for (int32_t k = 0; k < n_terms; ++k) {
        if (!k || aim_wfx_compare_raw_key(&keys[k-1], &keys[k])) {
            group = k;
            ++n_raw;
        }
        map[keys[k].original] = group;
    }
    if ((uintmax_t)n_raw * 3 * sizeof(*lxyz) > SIZE_MAX ||
        (size_t)wfn->n_no > SIZE_MAX / sizeof(*mo_p) / (size_t)n_raw) {
        status = AIM_ERR_RANGE;
        goto fail;
    }
    const size_t count = (size_t)wfn->n_no * (size_t)n_raw;
    ctr = malloc((size_t)n_raw * sizeof(*ctr));
    typ = malloc((size_t)n_raw * sizeof(*typ));
    lxyz = malloc(3 * (size_t)n_raw * sizeof(*lxyz));
    exps = malloc((size_t)n_raw * sizeof(*exps));
    mo_p = calloc(count, sizeof(*mo_p));
    if (mo_prim_im_out && wfn->mo_C_im) mo_p_im = calloc(count, sizeof(*mo_p_im));
    if (!ctr || !typ || !lxyz || !exps || !mo_p || (mo_prim_im_out && wfn->mo_C_im && !mo_p_im)) goto fail;
    int32_t next_raw = 0;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *t = &wfn->terms[it];
            aim_wfx_raw_key *key = &keys[map[it]];
            if (key->raw < 0) {
                int32_t r = next_raw++;
                key->raw = r;
                ctr[r] = key->atom;
                typ[r] = aim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
                if (typ[r] < 1) { status = AIM_ERR_UNSUPPORTED; goto fail; }
                memcpy(lxyz + 3 * (size_t)r, t->exp_xyz, 3 * sizeof(*lxyz));
                exps[r] = t->alpha;
            }
            for (int32_t im = 0; im < wfn->n_no; ++im) {
                size_t raw = (size_t)im * (size_t)n_raw + (size_t)key->raw;
                size_t ao = (size_t)im * (size_t)wfn->nao + (size_t)mu;
                mo_p[raw] += wfn->no_C[ao] * t->weight;
                if (mo_p_im) mo_p_im[raw] += wfn->mo_C_im[ao] * t->weight;
            }
        }
    }
    if (!aim_all_finite(mo_p, count) || (mo_p_im && !aim_all_finite(mo_p_im, count))) {
        status = AIM_ERR_RANGE;
        goto fail;
    }
    free(keys); free(map);
    *ctr_out = ctr;
    *typ_out = typ;
    *lxyz_out = lxyz;
    *exp_out = exps;
    *mo_prim_out = mo_p;
    if (mo_prim_im_out) *mo_prim_im_out = mo_p_im;
    return n_raw;
fail:
    free(keys); free(map); free(ctr); free(typ); free(lxyz); free(exps); free(mo_p); free(mo_p_im);
    return status;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_wfx_unfold_raw_primitives_internal(
    const aim_wfn *wfn, int32_t **ctr_out, int32_t **typ_out, int32_t **lxyz_out,
    double **exp_out, double **mo_prim_re_out, double **mo_prim_im_out)
{
    return aim_unfold_raw_primitives_ex(wfn, ctr_out, typ_out, lxyz_out, exp_out, mo_prim_re_out, mo_prim_im_out);
}
#endif

/* The files hold orbitals and occupations only. A reader must not derive an exchange number from them if this
 * handle has none, or has a pair density they cannot carry. */
static int aim_pair_density_is_lost(const aim_wfn *wfn)
{
    return wfn->nelec > 1.0 + 1e-10 &&
           (wfn->pair_unavailable || wfn->no_exchange || wfn->xc_tier == AIM_XC_EXACT_2RDM ||
            wfn->xc_tier == AIM_XC_LOWRANK_MODES || wfn->xc_tier == AIM_XC_KS_DFT ||
            (wfn->xc_tier == AIM_XC_NONE && wfn->n_xc_modes > 0));
}

int32_t aim_wfn_write_wide_wfn(const aim_wfn *wfn, const char *path)
{
    if (!wfn || !path) return AIM_ERR_ARG;
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    if (wfn->n_edf > 0) return AIM_ERR_UNSUPPORTED;
    double *exps = NULL, *mo_p = NULL, *mo_p_im = NULL;
    int32_t n_raw = aim_unfold_raw_primitives_ex(wfn, &ctr, &typ, &lxyz, &exps, &mo_p, &mo_p_im);
    if (n_raw < 0) return n_raw;
    int representable = 1;
    for (int32_t i = 0; representable && i < n_raw; ++i)
        representable = typ[i] <= AIM_KEITH_MAX_WFX_TYPE;
    if (mo_p_im) {
        const size_t count = (size_t)wfn->n_no * (size_t)n_raw;
        for (size_t i = 0; representable && i < count; ++i) representable = mo_p_im[i] == 0.0;
        free(mo_p_im);
    }
    if (!representable) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
        return AIM_ERR_UNSUPPORTED;
    }

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
        return AIM_ERR_IO;
    }
    fprintf(fp, "WIDE WFN — AIM Free-Form Arbitrary-Width Wavefunction\n");
    fprintf(fp, "GAUSSIAN %d MOL ORBITALS %d PRIMITIVES %d NUCLEI\n", wfn->n_no, n_raw, wfn->n_atoms);
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        fprintf(fp, "  ATOM %d (CENTRE %d) %.16e %.16e %.16e CHARGE = %.16e\n",
                a + 1, a + 1,
                wfn->atom_xyz[3 * (size_t)a + 0], wfn->atom_xyz[3 * (size_t)a + 1], wfn->atom_xyz[3 * (size_t)a + 2],
                wfn->atomic_Z[a]);
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 12 == 0) fprintf(fp, "CENTRE ASSIGNMENTS  ");
        fprintf(fp, " %d", ctr[i] + 1);
        if (i % 12 == 11 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 12 == 0) fprintf(fp, "TYPE ASSIGNMENTS    ");
        fprintf(fp, " %d", typ[i]);
        if (i % 12 == 11 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 5 == 0) fprintf(fp, "EXPONENTS ");
        fprintf(fp, " %.16e", exps[i]);
        if (i % 5 == 4 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t im = 0; im < wfn->n_no; ++im) {
        fprintf(fp, "MO %d    OCC NO = %.16e  ORB. ENERGY = 0.0000000000000000e+00\n",
                im + 1, wfn->no_occ[im]);
        for (int32_t ip = 0; ip < n_raw; ++ip) {
            fprintf(fp, " %.16e", mo_p[(size_t)im * n_raw + ip]);
            if (ip % 5 == 4 || ip == n_raw - 1) fprintf(fp, "\n");
        }
    }
    fprintf(fp, "END DATA\n");
    if (aim_pair_density_is_lost(wfn)) fprintf(fp, "AIM PAIR_DENSITY UNAVAILABLE\n");
    int failed = ferror(fp);
    if (fclose(fp) != 0) failed = 1;
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
    return failed ? AIM_ERR_IO : AIM_OK;
}

static const char *aim_em_env_name(int32_t env)
{
    switch (env) {
    case AIM_EM_ENV_STATIC:      return "STATIC";
    case AIM_EM_ENV_CW:          return "CW";
    case AIM_EM_ENV_GAUSSIAN:    return "GAUSSIAN";
    case AIM_EM_ENV_SIN2:        return "SIN2";
    case AIM_EM_ENV_TRAPEZOIDAL: return "TRAPEZOIDAL";
    default:                       return "STATIC";
    }
}

typedef struct aim_wfx_output {
    FILE *file;
    char *text;
    size_t len;
    size_t cap;
    int32_t status;
} aim_wfx_output;

static void aim_wfx_output_printf(aim_wfx_output *out, const char *fmt, ...)
{
    if (out->status != AIM_OK) return;
    va_list ap;
    va_start(ap, fmt);
    if (out->file) {
        if (vfprintf(out->file, fmt, ap) < 0) out->status = AIM_ERR_IO;
    } else {
        va_list measure;
        va_copy(measure, ap);
        int n = vsnprintf(NULL, 0, fmt, measure);
        va_end(measure);
        if (n < 0 || (size_t)n >= SIZE_MAX - out->len) {
            out->status = AIM_ERR_RANGE;
        } else {
            size_t need = out->len + (size_t)n + 1;
            if (need > out->cap) {
                size_t cap = out->cap <= SIZE_MAX / 2 ? 2 * out->cap : need;
                if (cap < need) cap = need;
                char *text = realloc(out->text, cap);
                if (text) {
                    out->text = text;
                    out->cap = cap;
                } else {
                    out->status = AIM_ERR_NOMEM;
                }
            }
            if (out->status == AIM_OK) {
                if (vsnprintf(out->text + out->len, out->cap - out->len, fmt, ap) != n)
                    out->status = AIM_ERR_IO;
                else
                    out->len += (size_t)n;
            }
        }
    }
    va_end(ap);
}

static void aim_wfx_write_freq_section(
    aim_wfx_output *out, const char *sec_name, const char *blk_name, int is_2rdm, int32_t count, const void *blocks_vp)
{
    if (count <= 0 || !blocks_vp) return;
    const aim_freq_rdm_block *blocks = (const aim_freq_rdm_block *)blocks_vp;
    aim_wfx_output_printf(out, "<%s>\n", sec_name);
    for (int32_t b = 0; b < count; ++b) {
        const aim_freq_rdm_block *blk = &blocks[b];
        size_t d = (size_t)blk->dim;
        size_t n_elems = is_2rdm ? (d * d * d * d) : (d * d);
        aim_wfx_output_printf(out, "<%s>\n %s %.16e %.16e %d %d\n <Real Part>\n",
                blk_name, blk->label[0] ? blk->label : "RESP", blk->omega_au, blk->damping_au,
                blk->is_4c ? 1 : 0, blk->dim);
        for (size_t k = 0; k < n_elems; ++k) {
            aim_wfx_output_printf(out, " %.16e%s", blk->re ? blk->re[k] : 0.0, (k % 5 == 4 || k == n_elems - 1) ? "\n" : "");
        }
        aim_wfx_output_printf(out, " </Real Part>\n");
        if (blk->im) {
            int has_nz = 0;
            for (size_t k = 0; k < n_elems; ++k) {
                if (blk->im[k] != 0.0) { has_nz = 1; break; }
            }
            if (has_nz) {
                aim_wfx_output_printf(out, " <Imag Part>\n");
                for (size_t k = 0; k < n_elems; ++k) {
                    aim_wfx_output_printf(out, " %.16e%s", blk->im[k], (k % 5 == 4 || k == n_elems - 1) ? "\n" : "");
                }
                aim_wfx_output_printf(out, " </Imag Part>\n");
            }
        }
        aim_wfx_output_printf(out, "</%s>\n", blk_name);
    }
    aim_wfx_output_printf(out, "</%s>\n", sec_name);
}

static void aim_wfx_write_identity_text(aim_wfx_output *out, const char *tag, const char *value);

static void aim_wfx_write_em_and_meta(aim_wfx_output *out, const aim_wfn *wfn)
{
    /* A handle that was read from a spinor export keeps the mark of one, the word of <Relativistic Hamiltonian> (its speed of
     * light is the tag below, always written). Without it the rewritten file reads as a scalar one, and the rule
     * that picks the density of a catalog's selected state asks links that are spinor tensors for a scalar density (B43b). */
    if (wfn->wfx_is_spinor && wfn->hamiltonian[0])
        aim_wfx_output_printf(out, "<Relativistic Hamiltonian>\n %s\n</Relativistic Hamiltonian>\n", wfn->hamiltonian);
    /* The speed of light the state was evaluated with is always written, equal to aim's default or not, so that the
     * meaning of the file does not depend on the default of the program that reads it (CONVENTIONS.md Section 3.2) */
    if (wfn->c_light > 0.0) {
        aim_wfx_output_printf(out, "<Speed of Light au>\n %.17g\n</Speed of Light au>\n", wfn->c_light);
    }
    if (wfn->scf_conv > 0.0) {
        aim_wfx_output_printf(out, "<AIM SCF Density Convergence>\n %.17g\n</AIM SCF Density Convergence>\n",
                              wfn->scf_conv);
    }
    /* what the point group did to the GASSCF that made this state: a symmetry-adapted GASSCF is a constrained optimization */
    if (wfn->gasscf_constraint[0]) aim_wfx_write_identity_text(out, "AIM GASSCF Constraint", wfn->gasscf_constraint);
    int any_eb = 0;
    for (int k = 0; k < 3; ++k) {
        if (wfn->ext_efield[k] != 0.0 || wfn->ext_bfield[k] != 0.0) any_eb = 1;
    }
    if (wfn->has_ext_field_frame || any_eb) {
        aim_wfx_output_printf(out, "<External Electromagnetic Fields>\n %.16e %.16e %.16e\n %.16e %.16e %.16e\n</External Electromagnetic Fields>\n",
                wfn->ext_efield[0], wfn->ext_efield[1], wfn->ext_efield[2],
                wfn->ext_bfield[0], wfn->ext_bfield[1], wfn->ext_bfield[2]);
    }
    if (wfn->em_has_gauge_origin) {
        aim_wfx_output_printf(out, "<Field Gauge Origin>\n %.16e %.16e %.16e\n</Field Gauge Origin>\n",
                wfn->em_gauge_origin[0], wfn->em_gauge_origin[1], wfn->em_gauge_origin[2]);
    }
    if (wfn->em_has_vec_potential) {
        aim_wfx_output_printf(out, "<External Vector Potential>\n %.16e %.16e %.16e\n</External Vector Potential>\n",
                wfn->em_vec_potential[0], wfn->em_vec_potential[1], wfn->em_vec_potential[2]);
    }
    if (wfn->em_london_giao) {
        aim_wfx_output_printf(out, "<London GIAO Flag>\n %d\n</London GIAO Flag>\n", wfn->em_london_giao ? 1 : 0);
    }
    if (wfn->has_ext_field_frame || wfn->em_time_au != 0.0 || wfn->em_time_step_index != 0) {
        aim_wfx_output_printf(out, "<Time Units>\n AU\n</Time Units>\n<Time Step Index>\n %d\n</Time Step Index>\n<Time>\n %.17e\n</Time>\n",
                wfn->em_time_step_index, wfn->em_time_au);
    }
    if (wfn->nuclear_vel) {
        aim_wfx_output_printf(out, "<Nuclear Velocities>\n");
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            aim_wfx_output_printf(out, " %.16e %.16e %.16e\n",
                    wfn->nuclear_vel[3 * a + 0], wfn->nuclear_vel[3 * a + 1], wfn->nuclear_vel[3 * a + 2]);
        }
        aim_wfx_output_printf(out, "</Nuclear Velocities>\n");
    }
    if (wfn->em_n_pulse_modes > 0 && wfn->em_pulse_modes) {
        aim_wfx_output_printf(out, "<Frequency Dependent Electromagnetic Fields>\n %d\n", wfn->em_n_pulse_modes);
        for (int32_t m = 0; m < wfn->em_n_pulse_modes; ++m) {
            const aim_em_pulse_mode *pm = &wfn->em_pulse_modes[m];
            aim_wfx_output_printf(out, "<EM Mode>\n %s %.16e %.16e %.16e %.16e %.16e\n",
                    aim_em_env_name(pm->envelope),
                    pm->omega_au, pm->damping_au, pm->t0_au, pm->duration_au, pm->phase_rad);
            aim_wfx_output_printf(out, " %.16e %.16e %.16e %.16e %.16e %.16e\n",
                    pm->e_re[0], pm->e_re[1], pm->e_re[2], pm->e_im[0], pm->e_im[1], pm->e_im[2]);
            aim_wfx_output_printf(out, " %.16e %.16e %.16e %.16e %.16e %.16e\n",
                    pm->b_re[0], pm->b_re[1], pm->b_re[2], pm->b_im[0], pm->b_im[1], pm->b_im[2]);
            aim_wfx_output_printf(out, " %.16e %.16e %.16e %.16e %.16e %.16e\n</EM Mode>\n",
                    pm->a_re[0], pm->a_re[1], pm->a_re[2], pm->a_im[0], pm->a_im[1], pm->a_im[2]);
        }
        aim_wfx_output_printf(out, "</Frequency Dependent Electromagnetic Fields>\n");
    }
    aim_wfx_write_freq_section(out, "Frequency Response 1-RDMs", "FRDM1 Block", 0, wfn->n_freq1, wfn->freq1_blocks);
    aim_wfx_write_freq_section(out, "Frequency Response 2-RDMs", "FRDM2 Block", 1, wfn->n_freq2, wfn->freq2_blocks);
}

static void aim_wfx_write_identity_text(aim_wfx_output *out, const char *tag, const char *value)
{
    if (!value) return;
    aim_wfx_output_printf(out, "<%s>\n ", tag);
    for (const unsigned char *p = (const unsigned char *)value; *p; ++p) {
        switch (*p) {
        case '&': aim_wfx_output_printf(out, "&amp;"); break;
        case '<': aim_wfx_output_printf(out, "&lt;"); break;
        case '>': aim_wfx_output_printf(out, "&gt;"); break;
        case '"': aim_wfx_output_printf(out, "&quot;"); break;
        case '\'': aim_wfx_output_printf(out, "&apos;"); break;
        default: aim_wfx_output_printf(out, "%c", (int)*p); break;
        }
    }
    aim_wfx_output_printf(out, "\n</%s>\n", tag);
}

static void aim_wfx_write_text_value(aim_wfx_output *out, const char *tag, const char *value)
{
    aim_wfx_output_printf(out, "<%s>\n ", tag);
    if (value) {
        for (const unsigned char *p = (const unsigned char *)value; *p; ++p) {
            switch (*p) {
            case '&': aim_wfx_output_printf(out, "&amp;"); break;
            case '<': aim_wfx_output_printf(out, "&lt;"); break;
            case '>': aim_wfx_output_printf(out, "&gt;"); break;
            case '"': aim_wfx_output_printf(out, "&quot;"); break;
            case '\'': aim_wfx_output_printf(out, "&apos;"); break;
            default: aim_wfx_output_printf(out, "%c", (int)*p); break;
            }
        }
    }
    aim_wfx_output_printf(out, "\n</%s>\n", tag);
}

static void aim_wfx_write_reals_value(aim_wfx_output *out, const char *tag, size_t count, const double *values)
{
    aim_wfx_output_printf(out, "<%s>\n", tag);
    for (size_t i = 0u; i < count; ++i)
        aim_wfx_output_printf(out, " %.17e%s", values[i], (i % 4u == 3u || i + 1u == count) ? "\n" : "");
    aim_wfx_output_printf(out, "</%s>\n", tag);
}

static void aim_wfx_write_u64_values(aim_wfx_output *out, const char *tag, size_t count, const uint64_t *values)
{
    aim_wfx_output_printf(out, "<%s>\n", tag);
    for (size_t i = 0u; i < count; ++i)
        aim_wfx_output_printf(out, " %" PRIu64 "%s", values[i], (i % 8u == 7u || i + 1u == count) ? "\n" : "");
    aim_wfx_output_printf(out, "</%s>\n", tag);
}

static void aim_wfx_write_state_record(aim_wfx_output *out, const aim_rdm_archive *archive, const aim_rdm_state *state)
{
    aim_wfx_output_printf(out, "<AIM State Identity Record>\n<AIM State ID>\n %" PRId64 "\n</AIM State ID>\n", state->state_id);
    aim_wfx_write_identity_text(out, "AIM Producer", state->producer);
    aim_wfx_write_identity_text(out, "AIM Method", state->method);
    aim_wfx_output_printf(out, "<AIM Has Native Root>\n %d\n</AIM Has Native Root>\n", state->has_native_root);
    if (state->has_native_root) {
        aim_wfx_output_printf(out, "<AIM Native Root>\n %" PRId64 "\n</AIM Native Root>\n", state->native_root);
        aim_wfx_output_printf(out, "<AIM Native Root Index Base>\n %d\n</AIM Native Root Index Base>\n", state->root_index_base);
        aim_wfx_output_printf(out, "<AIM Native Root Resolved>\n %d\n</AIM Native Root Resolved>\n", state->root_resolved);
    }
    aim_wfx_write_identity_text(out, "AIM State Symmetry", state->symmetry);
    aim_wfx_write_identity_text(out, "AIM State Spin Sector", state->spin_sector);
    aim_wfx_output_printf(out, "<AIM Has State Multiplicity>\n %d\n</AIM Has State Multiplicity>\n", state->has_multiplicity);
    if (state->has_multiplicity)
        aim_wfx_output_printf(out, "<AIM State Multiplicity>\n %d\n</AIM State Multiplicity>\n", state->multiplicity);
    aim_wfx_output_printf(out, "<AIM Has State Spin Projection>\n %d\n</AIM Has State Spin Projection>\n",
            state->has_spin_projection);
    if (state->has_spin_projection)
        aim_wfx_output_printf(out, "<AIM State Spin Projection>\n %.17e\n</AIM State Spin Projection>\n", state->spin_projection);
    aim_wfx_write_identity_text(out, "AIM State Label", state->label);
    aim_wfx_output_printf(out, "<AIM Has State Energy>\n %d\n</AIM Has State Energy>\n", state->has_energy);
    if (state->has_energy)
        aim_wfx_output_printf(out, "<AIM State Energy Hartree>\n %.17e\n</AIM State Energy Hartree>\n", state->energy);
    aim_wfx_output_printf(out, "<AIM Has Ensemble ID>\n %d\n</AIM Has Ensemble ID>\n", state->has_ensemble_id);
    if (state->has_ensemble_id)
        aim_wfx_output_printf(out, "<AIM Ensemble ID>\n %" PRId64 "\n</AIM Ensemble ID>\n", state->ensemble_id);
    aim_wfx_write_identity_text(out, "AIM Ensemble Label", state->ensemble_label);
    aim_wfx_output_printf(out, "<AIM Has Ensemble Member>\n %d\n</AIM Has Ensemble Member>\n", state->has_ensemble_member);
    if (state->has_ensemble_member)
        aim_wfx_output_printf(out, "<AIM Ensemble Member>\n %d\n</AIM Ensemble Member>\n", state->ensemble_member);
    aim_wfx_output_printf(out, "<AIM Has Ensemble Weight>\n %d\n</AIM Has Ensemble Weight>\n", state->has_ensemble_weight);
    if (state->has_ensemble_weight)
        aim_wfx_output_printf(out, "<AIM Ensemble Weight>\n %.17e\n</AIM Ensemble Weight>\n", state->ensemble_weight);
    aim_wfx_output_printf(out, "<AIM State Solved>\n %d\n</AIM State Solved>\n", state->solved);
    aim_wfx_output_printf(out, "<AIM State Converged>\n %d\n</AIM State Converged>\n", state->converged);
    aim_wfx_output_printf(out, "<AIM State Selected>\n %d\n</AIM State Selected>\n", state->selected);
    aim_wfx_write_identity_text(out, "AIM State Data Status", state->data_status);
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK || link.state_id != state->state_id) continue;
        aim_wfx_output_printf(out, "<AIM RDM Block Link>\n");
        aim_wfx_output_printf(out, "<AIM RDM Record ID>\n %" PRId64 "\n</AIM RDM Record ID>\n", link.record_id);
        aim_wfx_output_printf(out, "<AIM RDM Rank>\n %" PRIu64 "\n</AIM RDM Rank>\n", link.rank);
        aim_wfx_write_identity_text(out, "AIM Density Kind", link.density_kind);
        aim_wfx_output_printf(out, "<AIM WFX State Ordinal>\n %d\n</AIM WFX State Ordinal>\n", link.wfx_ordinal);
        aim_wfx_write_identity_text(out, "AIM RDM Storage", link.storage);
        aim_wfx_output_printf(out, "</AIM RDM Block Link>\n");
    }
    aim_wfx_output_printf(out, "</AIM State Identity Record>\n");
}

static int aim_wfx_rdm_map_matches_primary(const aim_rdm_archive *archive,
                                          const aim_rdm_basis_map *map,
                                          int32_t n_prim, int32_t n_mo,
                                          const double *mo_prim, const double *mo_prim_im)
{
    if (!archive || !map || !mo_prim || n_prim <= 0 || n_mo <= 0 ||
        map->n_parent_functions != (uint64_t)n_prim || map->n_functions != (uint64_t)n_mo ||
        map->n_parent_functions > (uint64_t)(SIZE_MAX / (size_t)map->n_functions)) return 0;
    int64_t selected_state_id = -1;
    size_t selected_count = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return 0;
        if (state.selected) { selected_state_id = state.state_id; ++selected_count; }
    }
    if (selected_count != 1u || (map->state_id >= 0 && map->state_id != selected_state_id)) return 0;
    if (mo_prim_im) {
        for (size_t i = 0u; i < (size_t)n_prim * (size_t)n_mo; ++i)
            if (mo_prim_im[i] != 0.0) return 0;
    }
    size_t n_values = (size_t)n_prim * (size_t)n_mo;
    for (int32_t mo = 0; mo < n_mo; ++mo) {
        for (int32_t prim = 0; prim < n_prim; ++prim) {
            size_t map_i = (size_t)prim * (size_t)n_mo + (size_t)mo;
            size_t wfx_i = (size_t)mo * (size_t)n_prim + (size_t)prim;
            if (map_i >= n_values || map->coefficients_real[map_i] != mo_prim[wfx_i] ||
                (map->coefficients_imag && map->coefficients_imag[map_i] != 0.0)) return 0;
        }
    }
    return 1;
}

static int aim_wfx_has_exact_real_scalar_pair(const aim_wfn *wfn, int32_t n_prim,
                                               const double *mo_prim, const double *mo_prim_im)
{
    if (!wfn || !wfn->rdm_archive || wfn->wfx_is_spinor || wfn->pair_unavailable || wfn->no_exchange ||
        wfn->xc_tier != AIM_XC_EXACT_2RDM || aim_wfx_density_kind_has_no_pair_density(wfn->wfx_density_kind) ||
        (wfn->wfx_identity.identity_record_present &&
         aim_wfx_density_kind_has_no_pair_density(wfn->wfx_identity.density_kind))) return 0;
    const aim_rdm_archive *archive = wfn->rdm_archive;
    const char *orbital_basis_id = NULL;
    if (aim_rdm_archive_get_wfx_orbital_basis_id(archive, &orbital_basis_id) != AIM_OK || !orbital_basis_id)
        return 0;
    int64_t selected_id = -1;
    size_t selected_count = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return 0;
        if (!state.selected) continue;
        if (!state.solved || !state.converged) return 0;
        selected_id = state.state_id;
        ++selected_count;
    }
    if (selected_count != 1u ||
        (wfn->wfx_identity.identity_record_present && wfn->wfx_identity.state_id != selected_id)) return 0;
    size_t primary_links = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) return 0;
        if (link.state_id == selected_id && link.record_id == -1 && link.rank == 1u && link.wfx_ordinal == 1 &&
            strcmp(link.density_kind, "PRIMARY_ORBITALS") == 0 && strcmp(link.storage, "PRIMARY_ORBITALS") == 0)
            ++primary_links;
    }
    if (primary_links != 1u) return 0;
    size_t map_count = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_basis_map_count(archive); ++i) {
        aim_rdm_basis_map map;
        if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK) return 0;
        if (strcmp(map.basis_id, orbital_basis_id) != 0 ||
            (map.state_id >= 0 && map.state_id != selected_id)) continue;
        if (aim_wfx_rdm_map_matches_primary(archive, &map, n_prim, wfn->n_no,
                                            mo_prim, mo_prim_im)) ++map_count;
    }
    if (map_count != 1u) return 0;
    int rank1 = 0, rank2 = 0;
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) return 0;
        if (record.bra_state_id != selected_id || record.ket_state_id != selected_id ||
            strcmp(record.density_kind, "CI_UNRELAXED") != 0 || strcmp(record.basis_scope, "full") != 0 ||
            strcmp(record.representation, "real_spin_summed_spatial") != 0) continue;
        if (record.rank != 1u && record.rank != 2u) continue;
        if (strcmp(record.normalization, "particle_number") != 0 ||
            strcmp(record.index_convention, AIM_RDM_INDEX_CANONICAL_V1) != 0 ||
            strcmp(record.metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0 ||
            !record.has_trace || !record.trace_verified || !record.has_expected_trace) return 0;
        int shape_ok = 1;
        if (record.n_axes != (size_t)(2u * record.rank)) return 0;
        for (size_t axis = 0u; axis < record.n_axes; ++axis)
            if (record.dimensions[axis] != (uint64_t)wfn->n_no ||
                strcmp(record.species_by_axis[axis], "electron") != 0 ||
                strcmp(record.basis_by_axis[axis], orbital_basis_id) != 0) shape_ok = 0;
        for (size_t value = 0u; shape_ok && record.imag_values && value < record.value_count; ++value)
            if (record.imag_values[value] != 0.0) shape_ok = 0;
        if (record.rank == 2u &&
            (!record.source_index_convention ||
             strcmp(record.source_index_convention, "chemist_spin_summed_spatial_pqrs.v1") != 0 ||
             !record.source_axis_permutation || record.source_axis_permutation[0] != 0u ||
             record.source_axis_permutation[1] != 2u || record.source_axis_permutation[2] != 1u ||
             record.source_axis_permutation[3] != 3u)) shape_ok = 0;
        if (!shape_ok) return 0;
        const size_t n = (size_t)wfn->n_no;
        if (n == 0u || n > SIZE_MAX / n) return 0;
        const size_t n2 = n * n;
        if (n2 > SIZE_MAX / n2) return 0;
        const size_t n4 = n2 * n2;
        const double trace = record.rank == 1u ? wfn->nelec : wfn->nelec * (wfn->nelec - 1.0);
        const size_t expected_values = record.rank == 1u ? n2 : n4;
        if (record.value_count != expected_values ||
            fabs(record.trace_real - trace) > 1e-8 || fabs(record.expected_trace_real - trace) > 1e-8 ||
            fabs(record.trace_imag) > 1e-10 || fabs(record.expected_trace_imag) > 1e-10) return 0;
        if (record.rank == 1u) {
            for (size_t p = 0u; p < n; ++p) {
                for (size_t q = 0u; q < n; ++q) {
                    double expected = p == q ? wfn->no_occ[p] : 0.0;
                    if (fabs(record.real_values[p * n + q] - expected) > 1e-8 ||
                        fabs(record.real_values[p * n + q] - record.real_values[q * n + p]) > 1e-8) return 0;
                }
            }
        }
        if (record.rank == 1u) ++rank1;
        else ++rank2;
    }
    if (rank1 != 1 || rank2 != 1) return 0;
    int coverage1 = 0, coverage2 = 0;
    for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
        aim_rdm_coverage coverage;
        if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK) return 0;
        if (coverage.state_id != selected_id || strcmp(coverage.density_kind, "CI_UNRELAXED") != 0 ||
            strcmp(coverage.status, AIM_RDM_COVERAGE_AVAILABLE) != 0 || coverage.species_count != coverage.rank ||
            !coverage.species_by_leg) continue;
        int electron_legs = 1;
        for (size_t leg = 0u; leg < coverage.species_count; ++leg)
            if (strcmp(coverage.species_by_leg[leg], "electron") != 0) electron_legs = 0;
        if (electron_legs && coverage.rank == 1u) coverage1 = 1;
        if (electron_legs && coverage.rank == 2u) coverage2 = 1;
    }
    return coverage1 && coverage2;
}

static int32_t aim_wfx_write_rdm_archive(aim_wfx_output *out, const aim_wfn *wfn,
                                         int32_t n_prim, const double *mo_prim,
                                         const double *mo_prim_im)
{
    const aim_rdm_archive *archive = wfn->rdm_archive;
    if (!archive) return AIM_OK;
    const char *orbital_basis_id = NULL;
    if (aim_rdm_archive_get_wfx_orbital_basis_id(archive, &orbital_basis_id) == AIM_OK) {
        for (size_t i = 0u; i < aim_rdm_archive_basis_map_count(archive); ++i) {
            aim_rdm_basis_map map;
            if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK) return AIM_ERR_PARSE;
            if (strcmp(map.basis_id, orbital_basis_id) != 0 ||
                !aim_wfx_rdm_map_matches_primary(archive, &map, n_prim, wfn->n_no, mo_prim, mo_prim_im)) continue;
            aim_wfx_write_identity_text(out, "AIM RDM WFX Orbital Basis ID", orbital_basis_id);
            aim_wfx_output_printf(out, "<Extended MO Count>\n %d\n</Extended MO Count>\n", wfn->n_no);
            aim_wfx_output_printf(out, "<Extended MO Primitive Coefficients>\n");
            for (int32_t mo = 0; mo < wfn->n_no; ++mo) {
                aim_wfx_output_printf(out, "<MO Number>\n %d\n</MO Number>\n", mo + 1);
                for (int32_t prim = 0; prim < n_prim; ++prim) {
                    size_t offset = (size_t)mo * (size_t)n_prim + (size_t)prim;
                    aim_wfx_output_printf(out, " %.17e%s", mo_prim[offset], (prim % 5 == 4 || prim + 1 == n_prim) ? "\n" : "");
                }
            }
            aim_wfx_output_printf(out, "</Extended MO Primitive Coefficients>\n");
            break;
        }
    }
    if (aim_rdm_archive_state_count(archive) > 0u) {
        aim_wfx_output_printf(out, "<AIM RDM State Catalog>\n");
        for (size_t i = 0u; i < aim_rdm_archive_state_count(archive); ++i) {
            aim_rdm_state state;
            if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return AIM_ERR_PARSE;
            aim_wfx_write_state_record(out, archive, &state);
        }
        aim_wfx_output_printf(out, "</AIM RDM State Catalog>\n");
    }
    if (aim_rdm_archive_basis_root_count(archive) || aim_rdm_archive_basis_map_count(archive)) {
        aim_wfx_output_printf(out, "<AIM RDM Basis Maps>\n");
        for (size_t i = 0u; i < aim_rdm_archive_basis_root_count(archive); ++i) {
            aim_rdm_basis_root root;
            if (aim_rdm_archive_basis_root_info(archive, i, &root) != AIM_OK) return AIM_ERR_PARSE;
            aim_wfx_output_printf(out, "<AIM RDM Basis Root>\n");
            aim_wfx_write_identity_text(out, "AIM RDM Basis ID", root.basis_id);
            aim_wfx_output_printf(out, "<AIM RDM Basis Function Count>\n %" PRIu64 "\n</AIM RDM Basis Function Count>\n",
                    root.n_functions);
            aim_wfx_output_printf(out, "</AIM RDM Basis Root>\n");
        }
        for (size_t i = 0u; i < aim_rdm_archive_basis_map_count(archive); ++i) {
            aim_rdm_basis_map map;
            if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK) return AIM_ERR_PARSE;
            size_t n_values = (size_t)map.n_parent_functions * (size_t)map.n_functions;
            aim_wfx_output_printf(out, "<AIM RDM Basis Map>\n");
            aim_wfx_write_identity_text(out, "AIM RDM Basis ID", map.basis_id);
            aim_wfx_write_identity_text(out, "AIM RDM Parent Basis ID", map.parent_basis_id);
            aim_wfx_output_printf(out, "<AIM State ID>\n %" PRId64 "\n</AIM State ID>\n", map.state_id);
            aim_wfx_output_printf(out, "<AIM RDM Parent Function Count>\n %" PRIu64 "\n</AIM RDM Parent Function Count>\n",
                    map.n_parent_functions);
            aim_wfx_output_printf(out, "<AIM RDM Function Count>\n %" PRIu64 "\n</AIM RDM Function Count>\n", map.n_functions);
            aim_wfx_write_reals_value(out, "AIM RDM Coefficients Real", n_values, map.coefficients_real);
            if (map.coefficients_imag)
                aim_wfx_write_reals_value(out, "AIM RDM Coefficients Imag", n_values, map.coefficients_imag);
            if (map.active_to_parent)
                aim_wfx_write_u64_values(out, "AIM Active-to-Parent Map", (size_t)map.n_functions, map.active_to_parent);
            aim_wfx_output_printf(out, "</AIM RDM Basis Map>\n");
        }
        aim_wfx_output_printf(out, "</AIM RDM Basis Maps>\n");
    }
    if (aim_rdm_archive_record_count(archive)) {
        aim_wfx_output_printf(out, "<AIM RDM Tensor Blocks>\n");
        for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
            aim_rdm_record record;
            if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) return AIM_ERR_PARSE;
            aim_wfx_output_printf(out, "<AIM RDM Tensor Block>\n");
            aim_wfx_output_printf(out, "<AIM RDM Record ID>\n %" PRId64 "\n</AIM RDM Record ID>\n", record.record_id);
            aim_wfx_output_printf(out, "<AIM Bra State ID>\n %" PRId64 "\n</AIM Bra State ID>\n", record.bra_state_id);
            aim_wfx_output_printf(out, "<AIM Ket State ID>\n %" PRId64 "\n</AIM Ket State ID>\n", record.ket_state_id);
            aim_wfx_output_printf(out, "<AIM RDM Rank>\n %" PRIu64 "\n</AIM RDM Rank>\n", record.rank);
            for (size_t axis = 0u; axis < record.n_axes; ++axis) {
                aim_wfx_write_identity_text(out, "AIM RDM Species Axis", record.species_by_axis[axis]);
                aim_wfx_write_identity_text(out, "AIM RDM Basis Axis", record.basis_by_axis[axis]);
                aim_wfx_write_text_value(out, "AIM RDM Spin Component Axis", record.spin_component_by_axis[axis]);
                aim_wfx_output_printf(out, "<AIM RDM Axis Dimension>\n %" PRIu64 "\n</AIM RDM Axis Dimension>\n",
                        record.dimensions[axis]);
            }
            aim_wfx_write_identity_text(out, "AIM RDM Density Kind", record.density_kind);
            aim_wfx_write_identity_text(out, "AIM RDM Normalization", record.normalization);
            aim_wfx_write_identity_text(out, "AIM RDM Basis Scope", record.basis_scope);
            aim_wfx_write_identity_text(out, "AIM RDM Representation", record.representation);
            aim_wfx_write_identity_text(out, "AIM RDM Index Convention", record.index_convention);
            aim_wfx_write_identity_text(out, "AIM RDM Source Index Convention", record.source_index_convention);
            if (record.source_axis_permutation)
                aim_wfx_write_u64_values(out, "AIM RDM Source Axis Permutation", record.n_axes,
                                         record.source_axis_permutation);
            aim_wfx_write_identity_text(out, "AIM RDM Metric Convention", record.metric_convention);
            aim_wfx_write_identity_text(out, "AIM RDM Label", record.label);
            aim_wfx_output_printf(out, "<AIM RDM Has Trace>\n %d\n</AIM RDM Has Trace>\n", record.has_trace);
            if (record.has_trace) {
                double trace[2] = {record.trace_real, record.trace_imag};
                aim_wfx_write_reals_value(out, "AIM RDM Trace", 2u, trace);
            }
            aim_wfx_output_printf(out, "<AIM RDM Has Expected Trace>\n %d\n</AIM RDM Has Expected Trace>\n",
                    record.has_expected_trace);
            if (record.has_expected_trace) {
                double trace[2] = {record.expected_trace_real, record.expected_trace_imag};
                aim_wfx_write_reals_value(out, "AIM RDM Expected Trace", 2u, trace);
            }
            aim_wfx_output_printf(out, "<AIM RDM Trace Tolerance>\n %.17e\n</AIM RDM Trace Tolerance>\n", record.trace_tolerance);
            aim_wfx_output_printf(out, "<AIM RDM Trace Verified>\n %d\n</AIM RDM Trace Verified>\n", record.trace_verified);
            aim_wfx_write_reals_value(out, "AIM RDM Real Values", record.value_count, record.real_values);
            if (record.imag_values)
                aim_wfx_write_reals_value(out, "AIM RDM Imag Values", record.value_count, record.imag_values);
            aim_wfx_output_printf(out, "</AIM RDM Tensor Block>\n");
        }
        aim_wfx_output_printf(out, "</AIM RDM Tensor Blocks>\n");
    }
    if (aim_rdm_archive_coverage_count(archive)) {
        aim_wfx_output_printf(out, "<AIM RDM Coverage>\n");
        for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
            aim_rdm_coverage coverage;
            if (aim_rdm_archive_coverage_info(archive, i, &coverage) != AIM_OK) return AIM_ERR_PARSE;
            aim_wfx_output_printf(out, "<AIM RDM Coverage Record>\n");
            aim_wfx_output_printf(out, "<AIM State ID>\n %" PRId64 "\n</AIM State ID>\n", coverage.state_id);
            aim_wfx_output_printf(out, "<AIM RDM Rank>\n %" PRIu64 "\n</AIM RDM Rank>\n", coverage.rank);
            for (size_t leg = 0u; leg < coverage.species_count; ++leg)
                aim_wfx_write_identity_text(out, "AIM RDM Species Leg", coverage.species_by_leg[leg]);
            aim_wfx_write_identity_text(out, "AIM Density Kind", coverage.density_kind);
            aim_wfx_write_identity_text(out, "AIM RDM Coverage Status", coverage.status);
            aim_wfx_write_identity_text(out, "AIM RDM Coverage Reason", coverage.reason);
            aim_wfx_output_printf(out, "</AIM RDM Coverage Record>\n");
        }
        aim_wfx_output_printf(out, "</AIM RDM Coverage>\n");
    }
    return out->status;
}

static int32_t aim_wfx_write_1rdm_provenance(aim_wfx_output *out, const aim_wfn *wfn)
{
    if (wfn->wfx_state == 0 && wfn->wfx_density_kind == AIM_WFX_DEFAULT_ORBITALS) return AIM_OK;
    if (wfn->wfx_state <= 0 || !aim_wfx_density_kind_is_state_rdm(wfn->wfx_density_kind)) return AIM_ERR_ARG;
    const char *kind = aim_wfx_density_kind_token(wfn->wfx_density_kind);
    aim_wfx_output_printf(out, "<AIM WFX 1-RDM Provenance>\n %d %s\n</AIM WFX 1-RDM Provenance>\n",
                          (int)wfn->wfx_state, kind);
    return out->status;
}

static int aim_wfx_basis_shell_archive_valid(const aim_wfn *wfn)
{
    if (wfn->n_basis_shells == 0) return 1;
    if (wfn->n_basis_shells < 0 || wfn->n_basis_shell_primitives <= 0 ||
        !wfn->basis_shell_center || !wfn->basis_shell_l || !wfn->basis_shell_cart ||
        !wfn->basis_shell_group || !wfn->basis_shell_coeffs_normalized ||
        !wfn->basis_shell_prim_off || !wfn->basis_shell_exponents || !wfn->basis_shell_coefficients ||
        wfn->basis_shell_prim_off[0] != 0 ||
        wfn->basis_shell_prim_off[wfn->n_basis_shells] != wfn->n_basis_shell_primitives ||
        !aim_alphas_ok(wfn->basis_shell_exponents, (size_t)wfn->n_basis_shell_primitives) ||
        !aim_all_finite(wfn->basis_shell_coefficients, (size_t)wfn->n_basis_shell_primitives)) return 0;
    for (int32_t i = 0; i < wfn->n_basis_shells; ++i) {
        int32_t p0 = wfn->basis_shell_prim_off[i], p1 = wfn->basis_shell_prim_off[i + 1];
        if (p0 < 0 || p1 <= p0 || p1 > wfn->n_basis_shell_primitives ||
            wfn->basis_shell_center[i] < 0 || wfn->basis_shell_center[i] >= wfn->n_atoms ||
            wfn->basis_shell_l[i] < 0 || wfn->basis_shell_l[i] > AIM_MAX_ANGULAR_MOMENTUM ||
            (wfn->basis_shell_cart[i] != 0 && wfn->basis_shell_cart[i] != 1) ||
            wfn->basis_shell_group[i] < 0 ||
            (wfn->basis_shell_coeffs_normalized[i] != 0 && wfn->basis_shell_coeffs_normalized[i] != 1)) return 0;
    }
    return 1;
}

static int aim_wfx_write_basis_shell_archive(aim_wfx_output *out, const aim_wfn *wfn)
{
    if (!aim_wfx_basis_shell_archive_valid(wfn)) return 0;
    if (wfn->n_basis_shells == 0) return 1;
    aim_wfx_output_printf(out, "<AIM Basis Shell Record Count>\n %d\n</AIM Basis Shell Record Count>\n", wfn->n_basis_shells);
    aim_wfx_output_printf(out, "<AIM Basis Shell Records>\n");
    for (int32_t i = 0; i < wfn->n_basis_shells; ++i) {
        int32_t p0 = wfn->basis_shell_prim_off[i], p1 = wfn->basis_shell_prim_off[i + 1];
        aim_wfx_output_printf(out, " %d %d %d %d %d %d\n", wfn->basis_shell_center[i] + 1,
                wfn->basis_shell_l[i], wfn->basis_shell_cart[i], wfn->basis_shell_group[i],
                wfn->basis_shell_coeffs_normalized[i], p1 - p0);
    }
    aim_wfx_output_printf(out, "</AIM Basis Shell Records>\n<AIM Basis Shell Primitive Offsets>\n");
    for (int32_t i = 0; i <= wfn->n_basis_shells; ++i) {
        aim_wfx_output_printf(out, " %d%s", wfn->basis_shell_prim_off[i],
                (i % 8 == 7 || i == wfn->n_basis_shells) ? "\n" : "");
    }
    aim_wfx_output_printf(out, "</AIM Basis Shell Primitive Offsets>\n<AIM Basis Shell Primitive Exponents>\n");
    for (int32_t i = 0; i < wfn->n_basis_shell_primitives; ++i) {
        aim_wfx_output_printf(out, " %.16e%s", wfn->basis_shell_exponents[i], (i % 5 == 4 || i == wfn->n_basis_shell_primitives - 1) ? "\n" : "");
    }
    aim_wfx_output_printf(out, "</AIM Basis Shell Primitive Exponents>\n<AIM Basis Shell Contraction Coefficients>\n");
    for (int32_t i = 0; i < wfn->n_basis_shell_primitives; ++i) {
        aim_wfx_output_printf(out, " %.16e%s", wfn->basis_shell_coefficients[i], (i % 5 == 4 || i == wfn->n_basis_shell_primitives - 1) ? "\n" : "");
    }
    aim_wfx_output_printf(out, "</AIM Basis Shell Contraction Coefficients>\n");
    return out->status == AIM_OK;
}

static int32_t aim_wfx_write(const aim_wfn *wfn, const char *path, char **buffer)
{
    if (!wfn) return AIM_ERR_ARG;
    if (!aim_wfx_basis_shell_archive_valid(wfn)) return AIM_ERR_ARG;
    for (int32_t i = 0; i < wfn->n_edf; ++i) {
        const aim_edf_term *t = &wfn->edf_terms[i];
        int32_t type = aim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
        if (type < 1 || type > AIM_KEITH_MAX_WFX_TYPE || aim_wfx_center_index(wfn, t->center) < 0)
            return AIM_ERR_UNSUPPORTED;
    }
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL, *mo_p_im = NULL;
    int32_t n_raw = aim_unfold_raw_primitives_ex(wfn, &ctr, &typ, &lxyz, &exps, &mo_p, &mo_p_im);
    if (n_raw < 0) return n_raw;

    aim_wfx_output output = {0}, *out = &output;
    if (path && !(out->file = fopen(path, "wb"))) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p); free(mo_p_im);
        return AIM_ERR_IO;
    }
    double z_tot = 0.0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) z_tot += wfn->atomic_Z[a];

    aim_wfx_output_printf(out, "<Title>\n AIM-WFX-3.0 Wavefunction\n</Title>\n");
    aim_wfx_output_printf(out, "<Keywords>\n GTO\n</Keywords>\n");
    /* The model the producer declared. When no <Relativistic Hamiltonian> is declared, the model alone can name an operator
     * that AIM does not evaluate (SF-X2C-RHF; CONVENTIONS.md 4.4), so a rewrite keeps it as it keeps the Hamiltonian: a
     * file that was judged unevaluated must not be judged evaluated because it was written again. */
    if (wfn->model[0]) aim_wfx_output_printf(out, "<Model>\n %s\n</Model>\n", wfn->model);
    aim_wfx_output_printf(out, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", wfn->n_atoms);
    aim_wfx_output_printf(out, "<Number of Primitives>\n %d\n</Number of Primitives>\n", n_raw);
    aim_wfx_output_printf(out, "<Number of Occupied Molecular Orbitals>\n %d\n</Number of Occupied Molecular Orbitals>\n", wfn->n_no);
    aim_wfx_output_printf(out, "<Net Charge>\n %.16e\n</Net Charge>\n", z_tot - wfn->nelec);
    if (fabs(wfn->nelec) < 1e9 && wfn->nelec == trunc(wfn->nelec)) {
        aim_wfx_output_printf(out, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)wfn->nelec);
    } else {
        aim_wfx_output_printf(out, "<Number of Electrons>\n %.16e\n</Number of Electrons>\n", wfn->nelec);
    }
    if (wfn->no_spin) {
        int n_alpha = 0, n_beta = 0;
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            double occ = wfn->no_occ[im];
            int n = (occ > -0.5 && occ < 2.5) ? (int)(occ + 0.5) : 0; /* any other value is no spin count */
            if (n == 2) { ++n_alpha; ++n_beta; }
            else if (n == 1 && wfn->no_spin[im] == AIM_SPIN_BETA) ++n_beta;
            else if (n == 1) ++n_alpha;
        }
        aim_wfx_output_printf(out, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", n_alpha);
        aim_wfx_output_printf(out, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", n_beta);
        aim_wfx_output_printf(out, "<Molecular Orbital Spin Types>\n");
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            aim_wfx_output_printf(out, " %s\n", wfn->no_spin[im] == AIM_SPIN_ALPHA  ? "Alpha"
                                  : wfn->no_spin[im] == AIM_SPIN_BETA ? "Beta"
                                                                        : "Alpha and Beta");
        }
        aim_wfx_output_printf(out, "</Molecular Orbital Spin Types>\n");
    } else {
        /* every orbital doubly occupied: the counts and labels follow from the occupations. Multiwfn reads them without asking
         * whether they are there. AIM itself reads "Alpha and Beta" as no label. */
        int closed_shell = wfn->n_no > 0 && wfn->nelec == 2.0 * wfn->n_no;
        for (int32_t im = 0; im < wfn->n_no; ++im) closed_shell = closed_shell && wfn->no_occ[im] == 2.0;
        if (closed_shell) {
            aim_wfx_output_printf(out, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", (int)wfn->n_no);
            aim_wfx_output_printf(out, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", (int)wfn->n_no);
            aim_wfx_output_printf(out, "<Molecular Orbital Spin Types>\n");
            for (int32_t im = 0; im < wfn->n_no; ++im) aim_wfx_output_printf(out, " Alpha and Beta\n");
            aim_wfx_output_printf(out, "</Molecular Orbital Spin Types>\n");
        }
    }
    if (aim_charges_are_elements(wfn->atomic_Z, wfn->n_atoms)) {
        aim_wfx_output_printf(out, "<Nuclear Names>\n");
        for (int32_t a = 0; a < wfn->n_atoms; ++a)
            aim_wfx_output_printf(out, " %s%d\n", aim_element_symbol((int32_t)wfn->atomic_Z[a]), (int)a + 1);
        aim_wfx_output_printf(out, "</Nuclear Names>\n<Atomic Numbers>\n");
        for (int32_t a = 0; a < wfn->n_atoms; ++a) aim_wfx_output_printf(out, " %d\n", (int)wfn->atomic_Z[a]);
        aim_wfx_output_printf(out, "</Atomic Numbers>\n");
    }
    aim_wfx_output_printf(out, "<Nuclear Charges>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) aim_wfx_output_printf(out, " %.16e\n", wfn->atomic_Z[a]);
    aim_wfx_output_printf(out, "</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        aim_wfx_output_printf(out, " %.16e %.16e %.16e\n",
                wfn->atom_xyz[3 * (size_t)a + 0], wfn->atom_xyz[3 * (size_t)a + 1], wfn->atom_xyz[3 * (size_t)a + 2]);
    }
    aim_wfx_output_printf(out, "</Nuclear Cartesian Coordinates>\n");
    if (wfn->nuclear_zeta) {
        aim_wfx_output_printf(out, "<Nuclear Charge Distribution>\n GAUSSIAN\n</Nuclear Charge Distribution>\n"
                                   "<Nuclear Gaussian Exponents>\n");
        for (int32_t a = 0; a < wfn->n_atoms; ++a) aim_wfx_output_printf(out, " %.16e\n", wfn->nuclear_zeta[a]);
        aim_wfx_output_printf(out, "</Nuclear Gaussian Exponents>\n");
    }
    aim_wfx_output_printf(out, "<Primitive Centers>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        aim_wfx_output_printf(out, " %d%s", ctr[i] + 1, (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    aim_wfx_output_printf(out, "</Primitive Centers>\n<Primitive Types>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        aim_wfx_output_printf(out, " %d%s", typ[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    aim_wfx_output_printf(out, "</Primitive Types>\n<Primitive Exponents>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        aim_wfx_output_printf(out, " %.16e%s", exps[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    aim_wfx_output_printf(out, "</Primitive Exponents>\n<Molecular Orbital Occupation Numbers>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) aim_wfx_output_printf(out, " %.16e\n", wfn->no_occ[im]);
    aim_wfx_output_printf(out, "</Molecular Orbital Occupation Numbers>\n<Molecular Orbital Primitive Coefficients>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) {
        aim_wfx_output_printf(out, "<MO Number>\n %d\n</MO Number>\n", im + 1);
        for (int32_t ip = 0; ip < n_raw; ++ip) {
            aim_wfx_output_printf(out, " %.16e%s", mo_p[(size_t)im * n_raw + ip], (ip % 5 == 4 || ip == n_raw - 1) ? "\n" : "");
        }
    }
    aim_wfx_output_printf(out, "</Molecular Orbital Primitive Coefficients>\n");
    if (mo_p_im) {
        aim_wfx_output_printf(out, "<Molecular Orbital Primitive Coefficients Imag>\n");
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            aim_wfx_output_printf(out, "<MO Number>\n %d\n</MO Number>\n", im + 1);
            for (int32_t ip = 0; ip < n_raw; ++ip) {
                aim_wfx_output_printf(out, " %.16e%s", mo_p_im[(size_t)im * n_raw + ip], (ip % 5 == 4 || ip == n_raw - 1) ? "\n" : "");
            }
        }
        aim_wfx_output_printf(out, "</Molecular Orbital Primitive Coefficients Imag>\n");
    }
    aim_wfx_output_printf(out, "<AIM Extended WFX Version>\n AIM-WFX-3.0  libaim\n</AIM Extended WFX Version>\n");
    aim_wfx_output_printf(out, "<Primitive Exponents Lx Ly Lz>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        aim_wfx_output_printf(out, " %d %d %d\n", lxyz[3 * (size_t)i + 0], lxyz[3 * (size_t)i + 1], lxyz[3 * (size_t)i + 2]);
    }
    aim_wfx_output_printf(out, "</Primitive Exponents Lx Ly Lz>\n");
    if (!aim_wfx_write_basis_shell_archive(out, wfn)) {
        if (out->status == AIM_OK) out->status = AIM_ERR_RANGE;
        goto done;
    }
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        aim_wfx_output_printf(out, "<Number of EDF Primitives>\n %d\n</Number of EDF Primitives>\n", wfn->n_edf);
        aim_wfx_output_printf(out, "<EDF Primitive Centers>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t atom = aim_wfx_center_index(wfn, wfn->edf_terms[i].center);
            aim_wfx_output_printf(out, " %d%s", atom + 1, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        aim_wfx_output_printf(out, "</EDF Primitive Centers>\n<EDF Primitive Types>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t kt = aim_lxyz_to_keith_type(
                wfn->edf_terms[i].exp_xyz[0], wfn->edf_terms[i].exp_xyz[1], wfn->edf_terms[i].exp_xyz[2]);
            aim_wfx_output_printf(out, " %d%s", kt, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        aim_wfx_output_printf(out, "</EDF Primitive Types>\n<EDF Primitive Exponents>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            aim_wfx_output_printf(out, " %.16e%s", wfn->edf_terms[i].alpha, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        aim_wfx_output_printf(out, "</EDF Primitive Exponents>\n<EDF Primitive Coefficients>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            aim_wfx_output_printf(out, " %.16e%s", wfn->edf_terms[i].coeff, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        aim_wfx_output_printf(out, "</EDF Primitive Coefficients>\n");
        aim_wfx_output_printf(out, "<EDF Primitive Exponents Lx Ly Lz>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            aim_wfx_output_printf(out, " %d %d %d\n",
                    wfn->edf_terms[i].exp_xyz[0], wfn->edf_terms[i].exp_xyz[1], wfn->edf_terms[i].exp_xyz[2]);
        }
        aim_wfx_output_printf(out, "</EDF Primitive Exponents Lx Ly Lz>\n");
    }
    aim_wfx_write_em_and_meta(out, wfn);
    int32_t provenance_status = aim_wfx_write_1rdm_provenance(out, wfn);
    if (provenance_status != AIM_OK) {
        out->status = provenance_status;
        goto done;
    }
    int32_t rdm_status = aim_wfx_write_rdm_archive(out, wfn, n_raw, mo_p, mo_p_im);
    if (rdm_status != AIM_OK) {
        out->status = rdm_status;
        goto done;
    }
    if (wfn->import.present) {
        /* what a foreign-format import did (the Molden reader): kept with the state, so that a rewrite names it again */
        char record[1024];
        if (aim_import_record_format(&wfn->import, record, sizeof(record)) < 0) {
            out->status = AIM_ERR_RANGE;
            goto done;
        }
        aim_wfx_output_printf(out, "%s", record);
    }
    if (aim_pair_density_is_lost(wfn) &&
        !aim_wfx_has_exact_real_scalar_pair(wfn, n_raw, mo_p, mo_p_im)) {
        aim_wfx_output_printf(out, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n");
    }
    if (wfn->ks_defined) {
        /* a Kohn-Sham model is written with its definition, so that a reader partitions the same state (4.11.14) */
        char *definition = aim_ks_definition_format(&wfn->ks_def);
        if (!definition) {
            out->status = AIM_ERR_NOMEM;
            goto done;
        }
        aim_wfx_output_printf(out, "<AIM Exchange-Correlation Functional Definition>\n%s</AIM Exchange-Correlation Functional Definition>\n",
                              definition);
        free(definition);
    }
    aim_wfx_output_printf(out, "<End of WFX File>\n");
done:
    if (out->file && fclose(out->file) != 0 && out->status == AIM_OK) out->status = AIM_ERR_IO;
    if (buffer && out->status == AIM_OK) *buffer = out->text;
    else free(out->text);
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p); free(mo_p_im);
    return out->status;
}

int32_t aim_wfn_write_wfx3(const aim_wfn *wfn, const char *path)
{
    return path ? aim_wfx_write(wfn, path, NULL) : AIM_ERR_ARG;
}

#if defined(__wasm__)
static char *aim_wfx_serialize_wfn(const aim_wfn *wfn, int32_t *status)
{
    char *text = NULL;
    *status = aim_wfx_write(wfn, NULL, &text);
    return text;
}
#endif

aim_wfn *aim_wfn_create_raw_prims(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_prims,
    const int32_t *prim_center_0based,
    const int32_t *prim_keith_type,
    const int32_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int32_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int32_t check_unit_mos,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz || n_prims < 1 || !prim_center_0based ||
        (!prim_keith_type && !prim_lxyz_explicit) || !prim_exponents ||
        n_mo < 1 || !mo_occ || !mo_prim_coeffs) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (n_atoms > (INT32_MAX - 1) / 3 || (uint64_t)n_atoms * 3 > SIZE_MAX / sizeof(double) ||
        n_prims > AIM_MAX_SQUARE || n_mo > AIM_MAX_SQUARE ||
        (uint64_t)n_prims * n_prims > SIZE_MAX / sizeof(double) ||
        (uint64_t)n_mo * n_mo > SIZE_MAX / sizeof(double)) { /* the square matrices over them are indexed in 32 bits */
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    if (!aim_all_finite(atomic_Z, (size_t)n_atoms) || !aim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        !aim_alphas_ok(prim_exponents, (size_t)n_prims) || !aim_all_finite(mo_occ, (size_t)n_mo) ||
        !aim_all_finite(mo_prim_coeffs, (size_t)n_mo * (size_t)n_prims) ||
        (rdm1_mo_optional && !aim_all_finite(rdm1_mo_optional, (size_t)n_mo * (size_t)n_mo))) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    double *Z   = (double *)malloc((size_t)n_atoms * sizeof(double));
    double *xyz = (double *)malloc((size_t)(3 * n_atoms) * sizeof(double));
    double *occ = (double *)malloc((size_t)n_mo * sizeof(double));
    double *C   = (double *)malloc((size_t)n_mo * (size_t)n_prims * sizeof(double));
    if (!Z || !xyz || !occ || !C) {
        free(Z); free(xyz); free(occ); free(C);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    memcpy(Z,   atomic_Z,       (size_t)n_atoms * sizeof(double));
    memcpy(xyz, atom_xyz,       (size_t)(3 * n_atoms) * sizeof(double));
    memcpy(occ, mo_occ,         (size_t)n_mo * sizeof(double));
    memcpy(C,   mo_prim_coeffs, (size_t)n_mo * (size_t)n_prims * sizeof(double));

    aim_wfn *wfn = aim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, prim_center_0based, prim_keith_type, prim_lxyz_explicit,
        prim_exponents, n_mo, occ, C, NULL, rdm1_mo_optional, check_unit_mos, NULL,
        ortho_err_out, perm_repaired_out, status_out);
    if (wfn && !check_unit_mos && ortho_err_out) {
        /* Report |Tr(D_AO S_prim) - nelec| for multi-channel 2c/4c spinor expansions. */
        *ortho_err_out = NAN;
        double *S = (double *)calloc((size_t)n_prims * (size_t)n_prims, sizeof(double));
        if (S && aim_md_int1e(wfn, S, NULL, NULL) == AIM_OK) {
            double tr = 0.0;
            int32_t rc = aim_ddot((int32_t)((size_t)n_prims * (size_t)n_prims), wfn->dm1_ao, S, &tr);
            if (rc != AIM_OK) {
                free(S);
                aim_wfn_destroy(wfn);
                if (status_out) *status_out = rc;
                return NULL;
            }
            *ortho_err_out = fabs(tr - wfn->nelec);
        }
        free(S);
    }
    return wfn;
}

aim_wfn *aim_wfn_create_raw_prims_i64(
    int64_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int64_t n_prims,
    const int64_t *prim_center_0based,
    const int64_t *prim_keith_type,
    const int64_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int64_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int64_t check_unit_mos,
    double *ortho_err_out,
    int64_t *perm_repaired_out,
    int64_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (perm_repaired_out) *perm_repaired_out = 0;
    if (n_atoms < 1 || n_prims < 1 || n_mo < 1 || check_unit_mos < 0 || check_unit_mos > 1) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (n_atoms > (INT32_MAX - 1) / 3 || (uint64_t)n_atoms * 3 > SIZE_MAX / sizeof(double) || n_prims > AIM_MAX_SQUARE || n_mo > AIM_MAX_SQUARE) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    if (!atomic_Z || !atom_xyz || !prim_center_0based || (!prim_keith_type && !prim_lxyz_explicit) ||
        !prim_exponents || !mo_occ || !mo_prim_coeffs) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    int32_t *ctr = (int32_t *)malloc((size_t)n_prims * sizeof(int32_t));
    int32_t *typ = !prim_lxyz_explicit ? (int32_t *)malloc((size_t)n_prims * sizeof(int32_t)) : NULL;
    int32_t *lxyz = prim_lxyz_explicit ? (int32_t *)malloc(3u * (size_t)n_prims * sizeof(int32_t)) : NULL;
    if (!ctr || (!prim_lxyz_explicit && !typ) || (prim_lxyz_explicit && !lxyz)) {
        free(ctr); free(typ); free(lxyz);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    for (int64_t i = 0; i < n_prims; ++i) {
        if (prim_center_0based[i] < 0 || prim_center_0based[i] >= n_atoms) {
            free(ctr); free(typ); free(lxyz);
            if (status_out) *status_out = AIM_ERR_RANGE;
            return NULL;
        }
        ctr[i] = (int32_t)prim_center_0based[i];
        if (typ) {
            if (prim_keith_type[i] < 1 || prim_keith_type[i] > INT32_MAX) {
                free(ctr); free(typ); free(lxyz);
                if (status_out) *status_out = AIM_ERR_RANGE;
                return NULL;
            }
            typ[i] = (int32_t)prim_keith_type[i];
        }
        if (lxyz) {
            for (int a = 0; a < 3; ++a) {
                int64_t v = prim_lxyz_explicit[3 * (size_t)i + (size_t)a];
                if (v < INT32_MIN || v > INT32_MAX) {
                    free(ctr); free(typ); free(lxyz);
                    if (status_out) *status_out = AIM_ERR_RANGE;
                    return NULL;
                }
                lxyz[3 * (size_t)i + (size_t)a] = (int32_t)v;
            }
        }
    }
    int32_t perm32 = 0, st32 = AIM_OK;
    aim_wfn *wfn = aim_wfn_create_raw_prims(
        (int32_t)n_atoms, atomic_Z, atom_xyz, (int32_t)n_prims, ctr, typ, lxyz, prim_exponents,
        (int32_t)n_mo, mo_occ, mo_prim_coeffs, rdm1_mo_optional, (int32_t)check_unit_mos,
        ortho_err_out, perm_repaired_out ? &perm32 : NULL, status_out ? &st32 : NULL);
    free(ctr); free(typ); free(lxyz);
    if (perm_repaired_out) *perm_repaired_out = (int64_t)perm32;
    if (status_out) *status_out = (int64_t)st32;
    return wfn;
}

/* -------------------------------------------------------------------------
 * Restricted (open-shell) Hartree-Fock for the geometry-only constructor
 * ------------------------------------------------------------------------- */


/* What the integral handle of the SCF did: the shell quartets that its engine evaluated and that it digested from its store
 * (aim_ints_store_info), for the whole run, whatever the kind of build (tests/test_ints_store.c bounds the first). */
static void aim_scf_report_ints(const aim_ints *ints, aim_scf_sym_report *rep)
{
    aim_ints_store_report sr;
    if (ints && aim_ints_store_info(ints, &sr) == AIM_OK) {
        rep->ints_builds = sr.n_builds;
        rep->ints_evaluated = sr.n_evaluated;
        rep->ints_replayed = sr.n_replayed;
        rep->ints_store_state = sr.state;
    }
}

/* The Coulomb and exchange matrices of one iteration. With the group of the molecule (sym) the build evaluates one
 * quartet per orbit of the operations under which the density is invariant (measured here, every call, against
 * AIM_SCF_SYM_DENSITY_TOL) and projects J and K onto the invariant matrices; the first reduced build of the run is
 * checked on a few shell-pair blocks against explicit integrals and, if it differs, the run drops the group and builds
 * in C1 from then on. Without a group, or when the density is invariant under nothing but the identity, this is the
 * plain C1 build. The report counts the shell quartets evaluated and the ones the same build evaluates in C1. */
#define AIM_SCF_SYM_DENSITY_TOL 1e-9
#define AIM_SCF_SYM_BLOCK_TOL   1e-8

static int32_t aim_scf_build_jk(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *rep, int32_t n_dm, size_t nn,
    const double *D, double tau, double *J, double *K,
    int32_t *active_ops_out, double *density_defect_out, uint8_t *active_mask_out)
{
    int32_t rc = AIM_OK;
    ++rep->n_builds;
    uint8_t act[AIM_SYM_MAX_OPS];
    int32_t n_act = 1;
    double defect = 0.0;
    if (active_ops_out) *active_ops_out = n_act;
    if (density_defect_out) *density_defect_out = defect;
    if (active_mask_out) {
        memset(active_mask_out, 0, AIM_SYM_MAX_OPS * sizeof(*active_mask_out));
        active_mask_out[0] = 1;
    }
    if (sym && rep->block_check != 0) {
        n_act = aim_ints_sym_select(sym, n_dm, D, AIM_SCF_SYM_DENSITY_TOL, act, &defect);
        if (n_act < 0) return n_act;
        if (active_ops_out) *active_ops_out = n_act;
        if (density_defect_out) *density_defect_out = defect;
        if (active_mask_out) memcpy(active_mask_out, act, (size_t)aim_ints_sym_n_ops(sym) * sizeof(*active_mask_out));
    }
    /* operations that move no shell leave the quartets where they are: with only those, the build is the C1 build */
    if (n_act > 1 && aim_ints_sym_n_perm(sym, act) > 1) {
        aim_ints_sym_counts c;
        rc = aim_ints_jk_sym(ctx, ints, sym, act, n_dm, D, tau, J, K, &c);
        if (rc != AIM_OK) return rc;
        /* the first reduced build of each group (usually one, a few when the density is invariant under less at the
         * start) is checked on a few shell-pair blocks against explicit integrals */
        uint32_t sig = 2166136261u;
        for (int32_t k = 0; k < aim_ints_sym_n_ops(sym); ++k) sig = (sig ^ (uint32_t)(k == 0 || act[k])) * 16777619u;
        int seen = 0;
        for (int32_t i = 0; i < rep->n_checked && !seen; ++i) seen = (rep->checked_sig[i] == sig);
        if (!seen && rep->n_checked < 8) {
            double err = 0.0, scale = 1.0;
            rc = aim_ints_sym_check_blocks(ints, n_dm, D, J, K, &err);
            if (rc != AIM_OK) return rc;
            for (size_t i = 0; i < (size_t)n_dm * nn; ++i) {
                if (fabs(J[i]) > scale) scale = fabs(J[i]);
            }
            rep->checked_sig[rep->n_checked++] = sig;
            if (err > rep->block_error) rep->block_error = err;
            if (err <= AIM_SCF_SYM_BLOCK_TOL * scale) {
                if (rep->block_check < 0) rep->block_check = 1;
            } else {
                rep->block_check = 0;
                snprintf(rep->note, sizeof(rep->note),
                         "the reduced Fock build differs from explicit integrals by %.1e: the group was dropped", err);
                snprintf(rep->label, sizeof(rep->label), "%s", "C1");
                n_act = 1;
                if (active_ops_out) *active_ops_out = n_act;
                if (active_mask_out) {
                    memset(active_mask_out, 0, AIM_SYM_MAX_OPS * sizeof(*active_mask_out));
                    active_mask_out[0] = 1;
                }
            }
        }
        if (n_act > 1) {
            ++rep->n_builds_reduced;
            if (n_act == aim_ints_sym_n_ops(sym)) ++rep->n_builds_full;
            rep->n_used = n_act;
            if (defect > rep->density_defect) rep->density_defect = defect;
            rep->quartets_computed += c.n_computed;
            rep->quartets_equivalent += c.n_equivalent;
            return AIM_OK;
        }
    }
    /* The direct fallback below is a C1 build, including a selected subgroup that moves
     * no shell. Record the group that actually formed J/K, not just the density stabilizer. */
    if (active_ops_out) *active_ops_out = 1;
    if (active_mask_out) {
        memset(active_mask_out, 0, AIM_SYM_MAX_OPS * sizeof(*active_mask_out));
        active_mask_out[0] = 1;
    }
    aim_ints_stats st;
    memset(&st, 0, sizeof(st));
    rc = aim_ints_jk(ctx, ints, n_dm, D, tau, J, K, &st);
    if (rc != AIM_OK) return rc;
    rep->n_used = 1;
    rep->quartets_computed += st.n_quartets - st.n_screened;
    rep->quartets_equivalent += st.n_quartets - st.n_screened;
    return AIM_OK;
}


/* The Hessian-vector product of the Newton solver (aim_scf_hvp_callback) may screen its Coulomb and exchange response
 * relative to the response itself: a shell quartet is skipped when its Cauchy-Schwarz bound times the density elements it
 * multiplies is below AIM_SCF_CG_HVP_EPS times the largest element of the trial density (aim_ints_jk_response), so every
 * element of the response is off by at most that fraction of the largest integral times the number of quartets it loses,
 * about 1e-12 of the response. The conjugate-gradient solve only needs a Newton direction: the step is accepted or refused by
 * the exact energy of the trial orbitals (aim_scf_trial_energy), and the SCF stops on the orbital gradient and the density
 * rotation of the exact Fock matrix, none of which comes from this operator. Every certification of a converged state (the
 * linearity check, the dense inertia, the Lanczos search for a negative mode) calls aim_scf_hessian_apply, which is exact. */
#define AIM_SCF_CG_HVP_EPS 1e-13

/* Exact Hessian action for the native restricted orbital energy in exponential coordinates.
 * pair_p/pair_q are the nonredundant rotations (different alpha or beta occupations); x is
 * their coefficient vector.  The Hessian contains both the response of J/K to the first-order
 * density and the curvature of C exp(K) P exp(-K) C^T at the current, not necessarily canonical,
 * orbitals.  Keeping the latter term is what distinguishes a Newton Hessian away from the
 * stationary canonical CPHF matrix. */
static int32_t aim_scf_hessian_apply_eps(
    aim_ctx *ctx, const aim_ints *ints,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Fa_mo, const double *Fb_mo,
    const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    const double *x, double *hx, double eps_rel)
{
    if (!ints || !C || !Fa_mo || !Fb_mo || !pair_p || !pair_q || nrot < 1 || !x || !hx)
        return AIM_ERR_ARG;
    if (m < 1 || nao < 1 || (size_t)nao > SIZE_MAX / (size_t)m) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nm = (size_t)nao * (size_t)m;
    const int32_t n_dm = (n_open > 0) ? 2 : 1;
    if (nn > SIZE_MAX / sizeof(double) / (size_t)(3 * n_dm + 2) ||
        mm > SIZE_MAX / sizeof(double) / 5u || nm > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;

    double *Krot = (double *)calloc(mm, sizeof(double));
    double *Ba = (double *)calloc(mm, sizeof(double));
    double *Bb = (double *)calloc(mm, sizeof(double));
    double *T = (double *)calloc(nm, sizeof(double));
    double *D = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *J = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *K = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *dFa_ao = (double *)calloc(nn, sizeof(double));
    double *dFb_ao = (double *)calloc(nn, sizeof(double));
    double *dFa_mo = (double *)calloc(mm, sizeof(double));
    double *dFb_mo = (double *)calloc(mm, sizeof(double));
    if (!Krot || !Ba || !Bb || !T || !D || !J || !K || !dFa_ao || !dFb_ao || !dFa_mo || !dFb_mo) {
        free(Krot); free(Ba); free(Bb); free(T); free(D); free(J); free(K);
        free(dFa_ao); free(dFb_ao); free(dFa_mo); free(dFb_mo);
        return AIM_ERR_NOMEM;
    }

    for (int32_t k = 0; k < nrot; ++k) {
        const int32_t p = pair_p[k], q = pair_q[k];
        const double v = x[k];
        const double da = ((p < n_closed + n_open) ? 1.0 : 0.0) - ((q < n_closed + n_open) ? 1.0 : 0.0);
        const double db = ((p < n_closed) ? 1.0 : 0.0) - ((q < n_closed) ? 1.0 : 0.0);
        Krot[(size_t)p * (size_t)m + (size_t)q] = v;
        Krot[(size_t)q * (size_t)m + (size_t)p] = -v;
        /* [K,P] is symmetric. */
        Ba[(size_t)p * (size_t)m + (size_t)q] = -da * v;
        Ba[(size_t)q * (size_t)m + (size_t)p] = -da * v;
        Bb[(size_t)p * (size_t)m + (size_t)q] = -db * v;
        Bb[(size_t)q * (size_t)m + (size_t)p] = -db * v;
    }

    int32_t rc = aim_dgemm(0, 0, nao, m, m, 1.0, C, Ba, 0.0, T);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, nao, m, 1.0, T, C, 0.0, D);
    if (rc == AIM_OK && n_dm == 2) rc = aim_dgemm(0, 0, nao, m, m, 1.0, C, Bb, 0.0, T);
    if (rc == AIM_OK && n_dm == 2) rc = aim_dgemm(0, 1, nao, nao, m, 1.0, T, C, 0.0, D + nn);
    /* The trial density C B C^t is symmetric, B being the symmetric commutator [K, P]; the two products that form it
     * round differently, so it is a rounding off symmetric and the J/K build would take its general route, twice the
     * updates for the same result. Its symmetric part is the density (the antisymmetric part is rounding and makes no
     * Coulomb response, and its exchange response is antisymmetric and as small). */
    if (rc == AIM_OK) {
        for (int32_t d = 0; d < n_dm; ++d) {
            double *Dd = D + (size_t)d * nn;
            for (int32_t i = 0; i < nao; ++i) {
                for (int32_t j = 0; j < i; ++j) {
                    const double v = 0.5 * (Dd[(size_t)i * (size_t)nao + (size_t)j] + Dd[(size_t)j * (size_t)nao + (size_t)i]);
                    Dd[(size_t)i * (size_t)nao + (size_t)j] = v;
                    Dd[(size_t)j * (size_t)nao + (size_t)i] = v;
                }
            }
        }
    }
    /* A Hessian-vector product must be linear in x. Use the full direct response here rather
     * than selecting a different density stabilizer subgroup for each trial vector. The base
     * Fock builds still use the automatically certified symmetry path. */
    if (rc == AIM_OK) rc = aim_ints_jk_response(ctx, ints, NULL, NULL, n_dm, D, eps_rel, J, K, NULL);
    if (rc == AIM_OK) {
        for (size_t u = 0; u < nn; ++u) {
            if (n_dm == 1) {
                dFa_ao[u] = 2.0 * J[u] - K[u];
                dFb_ao[u] = dFa_ao[u];
            } else {
                dFa_ao[u] = J[u] + J[nn + u] - K[u];
                dFb_ao[u] = J[u] + J[nn + u] - K[nn + u];
            }
        }
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, dFa_ao, C, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T, 0.0, dFa_mo);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, nao, 1.0, dFb_ao, C, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T, 0.0, dFb_mo);
    }
    if (rc == AIM_OK) {
        for (int32_t k = 0; k < nrot; ++k) {
            const int32_t p = pair_p[k], q = pair_q[k];
            double a_sum = 0.0;
            for (int spin = 0; spin < 2; ++spin) {
                const double *F = (spin == 0) ? Fa_mo : Fb_mo;
                const double *dF = (spin == 0) ? dFa_mo : dFb_mo;
                const double *B = (spin == 0) ? Ba : Bb;
                const double np = (spin == 0) ? ((p < n_closed + n_open) ? 1.0 : 0.0)
                                               : ((p < n_closed) ? 1.0 : 0.0);
                const double nq = (spin == 0) ? ((q < n_closed + n_open) ? 1.0 : 0.0)
                                               : ((q < n_closed) ? 1.0 : 0.0);
                double fk = 0.0, bf = 0.0;
                for (int32_t r = 0; r < m; ++r) {
                    fk += F[(size_t)p * (size_t)m + (size_t)r] * Krot[(size_t)r * (size_t)m + (size_t)q]
                        - Krot[(size_t)p * (size_t)m + (size_t)r] * F[(size_t)r * (size_t)m + (size_t)q];
                    bf += B[(size_t)p * (size_t)m + (size_t)r] * F[(size_t)r * (size_t)m + (size_t)q]
                        - F[(size_t)p * (size_t)m + (size_t)r] * B[(size_t)r * (size_t)m + (size_t)q];
                }
                const double d_occ = np - nq;
                a_sum += 0.5 * (d_occ * fk + bf) + d_occ * dF[(size_t)p * (size_t)m + (size_t)q];
            }
            hx[k] = -2.0 * a_sum;
            if (!isfinite(hx[k])) { rc = AIM_ERR_RANGE; break; }
        }
    }

    free(Krot); free(Ba); free(Bb); free(T); free(D); free(J); free(K);
    free(dFa_ao); free(dFb_ao); free(dFa_mo); free(dFb_mo);
    return rc;
}

AIM_INTERNAL int32_t aim_scf_hessian_apply(
    aim_ctx *ctx, const aim_ints *ints,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Fa_mo, const double *Fb_mo,
    const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    const double *x, double *hx)
{
    return aim_scf_hessian_apply_eps(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo, pair_p, pair_q, nrot, x, hx, 0.0);
}

/* Exact UHF Hessian action. Alpha and beta use separate MO frames and occupied
 * projectors. Coulomb response couples both sectors; exchange response stays in
 * its own sector. The commutator terms below retain exponential-chart curvature
 * away from a stationary canonical Fock basis. */
AIM_INTERNAL int32_t aim_scf_uhf_hessian_apply(
    aim_ctx *ctx, const aim_ints *ints,
    int32_t nao, int32_t m, int32_t n_alpha, int32_t n_beta,
    const double *C_alpha, const double *C_beta,
    const double *F_alpha_mo, const double *F_beta_mo,
    const int32_t *pair_spin, const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    const double *x, double *hx)
{
    if (!ctx || !C_alpha || !C_beta || !F_alpha_mo || !F_beta_mo || !pair_spin || !pair_p ||
        !pair_q || nrot < 1 || !x || !hx || nao < 1 || m < 1 || n_alpha < 0 || n_beta < 0 ||
        n_alpha > m || n_beta > m) return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao || (size_t)m > SIZE_MAX / (size_t)m ||
        (size_t)nao > SIZE_MAX / (size_t)m) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nm = (size_t)nao * (size_t)m;
    if (m > nao || nn > SIZE_MAX / (20u * sizeof(double))) return AIM_ERR_RANGE;

    double *work = (double *)calloc(8u * nn + 8u * mm + 4u * nm, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *D_alpha = work;
    double *D_beta = D_alpha + nn;
    double *J_alpha = D_beta + nn;
    double *J_beta = J_alpha + nn;
    double *K_alpha = J_beta + nn;
    double *K_beta = K_alpha + nn;
    double *dF_alpha_ao = K_beta + nn;
    double *dF_beta_ao = dF_alpha_ao + nn;
    double *Krot_alpha = dF_beta_ao + nn;
    double *Krot_beta = Krot_alpha + mm;
    double *B_alpha = Krot_beta + mm;
    double *B_beta = B_alpha + mm;
    double *dF_alpha_mo = B_beta + mm;
    double *dF_beta_mo = dF_alpha_mo + mm;
    double *T = dF_beta_mo + mm;
    if (T + 2u * nm > work + 8u * nn + 8u * mm + 4u * nm) {
        free(work);
        return AIM_ERR_RANGE;
    }

    int32_t rc = AIM_OK;
    for (int32_t k = 0; k < nrot; ++k) {
        const int32_t spin = pair_spin[k], p = pair_p[k], q = pair_q[k];
        if ((spin != 0 && spin != 1) || p < 0 || q < 0 || p >= m || q >= m || p >= q ||
            (spin == 0 && (p >= n_alpha || q < n_alpha)) ||
            (spin == 1 && (p >= n_beta || q < n_beta)) || !isfinite(x[k])) {
            rc = AIM_ERR_ARG;
            break;
        }
        double *Krot = (spin == 0) ? Krot_alpha : Krot_beta;
        double *B = (spin == 0) ? B_alpha : B_beta;
        Krot[(size_t)p * (size_t)m + (size_t)q] = x[k];
        Krot[(size_t)q * (size_t)m + (size_t)p] = -x[k];
        /* [K,P] for an occupied p / virtual q rotation. */
        B[(size_t)p * (size_t)m + (size_t)q] = -x[k];
        B[(size_t)q * (size_t)m + (size_t)p] = -x[k];
    }
    if (rc == AIM_OK && ints) {
        rc = aim_dgemm(0, 0, nao, m, m, 1.0, C_alpha, B_alpha, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, nao, m, 1.0, T, C_alpha, 0.0, D_alpha);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, C_beta, B_beta, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, nao, m, 1.0, T, C_beta, 0.0, D_beta);
        /* D, J and K each hold the two contiguous spin blocks expected by the
         * batched integral response API. */
        if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, 2, D_alpha, 0.0, J_alpha, K_alpha, NULL);
        if (rc == AIM_OK) {
            for (size_t u = 0; u < nn; ++u) {
                dF_alpha_ao[u] = J_alpha[u] + J_beta[u] - K_alpha[u];
                dF_beta_ao[u] = J_alpha[u] + J_beta[u] - K_beta[u];
            }
            rc = aim_dgemm(0, 0, nao, m, nao, 1.0, dF_alpha_ao, C_alpha, 0.0, T);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C_alpha, T, 0.0, dF_alpha_mo);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, nao, 1.0, dF_beta_ao, C_beta, 0.0, T);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C_beta, T, 0.0, dF_beta_mo);
        }
    }
    if (rc == AIM_OK) {
        for (int32_t k = 0; k < nrot; ++k) {
            const int32_t spin = pair_spin[k], p = pair_p[k], q = pair_q[k];
            const double *F = (spin == 0) ? F_alpha_mo : F_beta_mo;
            const double *dF = (spin == 0) ? dF_alpha_mo : dF_beta_mo;
            const double *Krot = (spin == 0) ? Krot_alpha : Krot_beta;
            const double *B = (spin == 0) ? B_alpha : B_beta;
            double fk = 0.0, bf = 0.0;
            for (int32_t r = 0; r < m; ++r) {
                fk += F[(size_t)p * (size_t)m + (size_t)r] * Krot[(size_t)r * (size_t)m + (size_t)q]
                    - Krot[(size_t)p * (size_t)m + (size_t)r] * F[(size_t)r * (size_t)m + (size_t)q];
                bf += B[(size_t)p * (size_t)m + (size_t)r] * F[(size_t)r * (size_t)m + (size_t)q]
                    - F[(size_t)p * (size_t)m + (size_t)r] * B[(size_t)r * (size_t)m + (size_t)q];
            }
            hx[k] = -(fk + bf + 2.0 * dF[(size_t)p * (size_t)m + (size_t)q]);
            if (!isfinite(hx[k])) { rc = AIM_ERR_RANGE; break; }
        }
    }
    free(work);
    return rc;
}

/* The Cayley transform of a real skew-symmetric rotation is exactly orthogonal. */
static int32_t aim_scf_apply_cayley_step(
    int32_t m, int32_t nrot, const int32_t *pair_p, const int32_t *pair_q,
    const double *step, const double *U, double *U_out, double *delta_rotation_out)
{
    if (m < 1 || nrot < 1 || !pair_p || !pair_q || !step || !U || !U_out ||
        (size_t)m > SIZE_MAX / (size_t)m / sizeof(double)) return AIM_ERR_ARG;
    const size_t mm = (size_t)m * (size_t)m;
    double *A = (double *)calloc(mm, sizeof(double));
    double *B = (double *)calloc(mm, sizeof(double));
    double *R = (double *)calloc(mm, sizeof(double));
    int32_t *piv = (int32_t *)calloc((size_t)m, sizeof(int32_t));
    if (!A || !B || !R || !piv) {
        free(A); free(B); free(R); free(piv);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < m; ++i) {
        A[(size_t)i * (size_t)m + (size_t)i] = 1.0;
        B[(size_t)i * (size_t)m + (size_t)i] = 1.0;
    }
    for (int32_t k = 0; k < nrot; ++k) {
        const int32_t p = pair_p[k], q = pair_q[k];
        const double half = 0.5 * step[k];
        A[(size_t)p * (size_t)m + (size_t)q] -= half;
        A[(size_t)q * (size_t)m + (size_t)p] += half;
        B[(size_t)p * (size_t)m + (size_t)q] += half;
        B[(size_t)q * (size_t)m + (size_t)p] -= half;
    }
    int32_t rc = aim_dgetrf(m, A, piv, NULL);
    if (rc == AIM_OK) rc = aim_dgetrs(m, m, A, piv, B, R);
    if (rc == AIM_OK && delta_rotation_out) {
        memset(B, 0, mm * sizeof(double));
        for (int32_t k = 0; k < nrot; ++k) {
            const int32_t p = pair_p[k], q = pair_q[k];
            B[(size_t)p * (size_t)m + (size_t)q] = step[k];
            B[(size_t)q * (size_t)m + (size_t)p] = -step[k];
        }
        /* R - I = (I - K/2)^(-1) K. Solve for the small chart increment directly
         * rather than subtracting two near-identity rotation matrices. */
        rc = aim_dgetrs(m, m, A, piv, B, delta_rotation_out);
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, 1.0, U, R, 0.0, U_out);
    free(A); free(B); free(R); free(piv);
    return rc;
}

/* Complete the n_have orthonormal columns of U (m x m, row-major) with projected unit vectors. One pass of Gram-Schmidt leaves a
 * column whose residual norm is r with an overlap of about eps / r on the others: up to 1e-6 at the residuals that are met, which
 * the SCF gradient then reads as a rotation. The projection is repeated until it no longer shortens the column. work holds m. */
AIM_INTERNAL int32_t aim_scf_complete_orthonormal(int32_t m, int32_t n_have, double *U, double *work)
{
    if (m < 1 || n_have < 0 || n_have > m || !U || !work) return AIM_ERR_ARG;
    const size_t ld = (size_t)m;
    int32_t next = n_have;
    for (int32_t col = 0; col < m && next < m; ++col) {
        for (int32_t r = 0; r < m; ++r) work[r] = (r == col) ? 1.0 : 0.0;
        int accepted = 0;
        for (int pass = 0; pass < 4 && !accepted; ++pass) {
            for (int32_t k = 0; k < next; ++k) {
                double dot = 0.0;
                for (int32_t r = 0; r < m; ++r) dot += U[(size_t)r * ld + (size_t)k] * work[r];
                for (int32_t r = 0; r < m; ++r) work[r] -= dot * U[(size_t)r * ld + (size_t)k];
            }
            double norm2 = 0.0;
            for (int32_t r = 0; r < m; ++r) norm2 += work[r] * work[r];
            if (!isfinite(norm2)) return AIM_ERR_PRECISION;
            if (!(norm2 > 1e-16)) break; /* the unit vector lies in the span of the columns */
            const double inv_norm = 1.0 / sqrt(norm2);
            for (int32_t r = 0; r < m; ++r) work[r] *= inv_norm;
            accepted = pass > 0 && norm2 > 0.5;
        }
        if (!accepted) continue;
        for (int32_t r = 0; r < m; ++r) U[(size_t)r * ld + (size_t)next] = work[r];
        ++next;
    }
    return (next == m) ? AIM_OK : AIM_ERR_PRECISION;
}

static void aim_scf_compensated_add(double value, double *sum, double *correction)
{
    const double adjusted = value - *correction;
    const double next = *sum + adjusted;
    *correction = (next - *sum) - adjusted;
    *sum = next;
}

AIM_INTERNAL int32_t aim_scf_hf_energy_change(
    int32_t m, int32_t n_closed, int32_t n_open, const double *delta_rotation,
    const double *Fa_base_mo, const double *Fb_base_mo,
    const double *Fa_trial_mo, const double *Fb_trial_mo, double *delta_energy_out)
{
    if (!delta_energy_out || !delta_rotation || !Fa_base_mo || !Fa_trial_mo ||
        (n_open > 0 && (!Fb_base_mo || !Fb_trial_mo)) || m < 1 || n_closed < 0 || n_open < 0 ||
        n_closed > m || n_open > m - n_closed) return AIM_ERR_ARG;
    if ((size_t)m > SIZE_MAX / (size_t)m / sizeof(double)) return AIM_ERR_RANGE;
    const size_t mm = (size_t)m * (size_t)m;
    if (n_open > 0 && mm > SIZE_MAX / (2u * sizeof(double))) return AIM_ERR_RANGE;
    if (!aim_all_finite(delta_rotation, mm) || !aim_all_finite(Fa_base_mo, mm) ||
        !aim_all_finite(Fa_trial_mo, mm) ||
        (n_open > 0 && (!aim_all_finite(Fb_base_mo, mm) || !aim_all_finite(Fb_trial_mo, mm))))
        return AIM_ERR_PRECISION;
    double *delta_density = (double *)calloc((n_open > 0 ? 2u : 1u) * mm, sizeof(double));
    if (!delta_density) return AIM_ERR_NOMEM;
    double *delta_pa = delta_density;
    double *delta_pb = (n_open > 0) ? delta_density + mm : NULL;
    const int32_t n_alpha = n_closed + n_open;
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < m; ++j) {
            double a = (j < n_alpha) ? delta_rotation[(size_t)i * (size_t)m + (size_t)j] : 0.0;
            if (i < n_alpha) a += delta_rotation[(size_t)j * (size_t)m + (size_t)i];
            for (int32_t k = 0; k < n_alpha; ++k)
                a += delta_rotation[(size_t)i * (size_t)m + (size_t)k] *
                     delta_rotation[(size_t)j * (size_t)m + (size_t)k];
            delta_pa[(size_t)i * (size_t)m + (size_t)j] = a;
            if (n_open > 0) {
                double b = (j < n_closed) ? delta_rotation[(size_t)i * (size_t)m + (size_t)j] : 0.0;
                if (i < n_closed) b += delta_rotation[(size_t)j * (size_t)m + (size_t)i];
                for (int32_t k = 0; k < n_closed; ++k)
                    b += delta_rotation[(size_t)i * (size_t)m + (size_t)k] *
                         delta_rotation[(size_t)j * (size_t)m + (size_t)k];
                delta_pb[(size_t)i * (size_t)m + (size_t)j] = b;
            }
        }
    }
    double linear_a = 0.0, linear_a_c = 0.0, response_a = 0.0, response_a_c = 0.0;
    double linear_b = 0.0, linear_b_c = 0.0, response_b = 0.0, response_b_c = 0.0;
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < m; ++j) {
            const size_t ij = (size_t)i * (size_t)m + (size_t)j;
            const size_t ji = (size_t)j * (size_t)m + (size_t)i;
            const double dpa = delta_pa[ij];
            aim_scf_compensated_add(dpa * Fa_base_mo[ji], &linear_a, &linear_a_c);
            aim_scf_compensated_add(dpa * (Fa_trial_mo[ji] - Fa_base_mo[ji]), &response_a, &response_a_c);
            if (n_open > 0) {
                const double dpb = delta_pb[ij];
                aim_scf_compensated_add(dpb * Fb_base_mo[ji], &linear_b, &linear_b_c);
                aim_scf_compensated_add(dpb * (Fb_trial_mo[ji] - Fb_base_mo[ji]), &response_b, &response_b_c);
            }
        }
    }
    if (n_open == 0) {
        /* The closed-shell density is per spin, so both identical channels contribute. */
        *delta_energy_out = 2.0 * linear_a + response_a;
    } else {
        *delta_energy_out = linear_a + linear_b + 0.5 * (response_a + response_b);
    }
    free(delta_density);
    return isfinite(*delta_energy_out) ? AIM_OK : AIM_ERR_PRECISION;
}

AIM_INTERNAL int32_t aim_scf_hf_energy_change_ao(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t n_closed, int32_t n_open,
    const double *delta_pa, const double *delta_pb,
    const double *Fa_base_ao, const double *Fb_base_ao, double *delta_energy_out)
{
    if (!ints || nao < 1 || n_closed < 0 || n_open < 0 || n_closed > nao || n_open > nao - n_closed ||
        !delta_pa || !Fa_base_ao || !delta_energy_out || (n_open > 0 && (!delta_pb || !Fb_base_ao)))
        return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    const int32_t n_dm = (n_open > 0) ? 2 : 1;
    if ((size_t)n_dm > SIZE_MAX / nn / sizeof(double)) return AIM_ERR_RANGE;
    const size_t work_count = (size_t)n_dm * nn;
    if (work_count > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
    double *work = (double *)calloc(3u * work_count, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *D_delta = work;
    double *J_delta = work + work_count;
    double *K_delta = work + 2u * work_count;
    memcpy(D_delta, delta_pa, nn * sizeof(double));
    if (n_dm == 2) memcpy(D_delta + nn, delta_pb, nn * sizeof(double));
    double delta_energy = 0.0, delta_energy_correction = 0.0;
    int32_t rc = aim_ints_jk(ctx, ints, n_dm, D_delta, 0.0, J_delta, K_delta, NULL);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nao; ++i) {
            for (int32_t j = 0; j < nao; ++j) {
                const size_t ij = (size_t)i * (size_t)nao + (size_t)j;
                const size_t ji = (size_t)j * (size_t)nao + (size_t)i;
                const double delta_fa = (n_dm == 1) ? 2.0 * J_delta[ji] - K_delta[ji] :
                    J_delta[ji] + J_delta[nn + ji] - K_delta[ji];
                double value;
                if (n_dm == 2) {
                    value = delta_pa[ij] * Fa_base_ao[ji] + 0.5 * delta_pa[ij] * delta_fa;
                    const double delta_fb = J_delta[ji] + J_delta[nn + ji] - K_delta[nn + ji];
                    value += delta_pb[ij] * Fb_base_ao[ji] + 0.5 * delta_pb[ij] * delta_fb;
                } else {
                    value = 2.0 * delta_pa[ij] * Fa_base_ao[ji] + delta_pa[ij] * delta_fa;
                }
                aim_scf_compensated_add(value, &delta_energy, &delta_energy_correction);
            }
        }
    }
    free(work);
    if (rc != AIM_OK) return rc;
    *delta_energy_out = delta_energy;
    return isfinite(delta_energy) ? AIM_OK : AIM_ERR_PRECISION;
}

static double aim_scf_hf_energy_contraction_abs_terms(
    int32_t n_dm, size_t nn, const double *D, const double *H, const double *Fa, const double *Fb);

static int32_t aim_scf_trial_energy(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *rep,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *H, const double *C, double *energy_out,
    const double *C_base, const double *delta_rotation,
    const double *Fa_base_mo, const double *Fb_base_mo, double *delta_energy_out,
    double *energy_abs_terms_out, int32_t *active_ops_out, double *density_defect_out,
    uint8_t *active_mask_out)
{
    if (!ints || !rep || !H || !C || !energy_out || nao < 1 || m < 1) return AIM_ERR_ARG;
    const int want_delta = delta_energy_out != NULL;
    if (want_delta && (!C_base || !delta_rotation || !Fa_base_mo || (n_open > 0 && !Fb_base_mo)))
        return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao || (size_t)nao > SIZE_MAX / (size_t)m ||
        (size_t)m > SIZE_MAX / (size_t)m) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nm = (size_t)nao * (size_t)m;
    const int32_t n_occ = n_closed + n_open;
    const int32_t n_dm = (n_open > 0) ? 2 : 1;
    if (nn > SIZE_MAX / sizeof(double) / (size_t)(3 * n_dm + 2) ||
        (size_t)n_occ > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (want_delta && (mm > SIZE_MAX / (2u * sizeof(double)) ||
                        nm > SIZE_MAX / sizeof(double) - 2u * mm))) return AIM_ERR_RANGE;
    double *D = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *J = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *K = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *Fa = (double *)calloc(nn, sizeof(double));
    double *Fb = (double *)calloc(nn, sizeof(double));
    double *occ_rows = (double *)calloc((size_t)n_occ * (size_t)nao, sizeof(double));
    double *mo_work = want_delta ? (double *)calloc(nm + 2u * mm, sizeof(double)) : NULL;
    if (!D || !J || !K || !Fa || !Fb || !occ_rows || (want_delta && !mo_work)) {
        free(D); free(J); free(K); free(Fa); free(Fb); free(occ_rows); free(mo_work);
        return AIM_ERR_NOMEM;
    }
    double *transform_work = want_delta ? mo_work : NULL;
    double *Fa_trial_mo = want_delta ? mo_work + nm : NULL;
    double *Fb_trial_mo = want_delta ? mo_work + nm + mm : NULL;
    for (int32_t i = 0; i < n_occ; ++i)
        for (int32_t mu = 0; mu < nao; ++mu)
            occ_rows[(size_t)i * (size_t)nao + (size_t)mu] = C[(size_t)mu * (size_t)m + (size_t)i];
    int32_t rc = aim_dgemm(1, 0, nao, nao, n_occ, 1.0, occ_rows, occ_rows, 0.0, D);
    if (rc == AIM_OK && n_dm == 2) {
        rc = aim_dgemm(1, 0, nao, nao, n_closed, 1.0, occ_rows, occ_rows, 0.0, D + nn);
    }
    if (rc == AIM_OK)
        rc = aim_scf_build_jk(ctx, ints, sym, rep, n_dm, nn, D, 0.0, J, K,
                              active_ops_out, density_defect_out, active_mask_out);
    const int32_t nn_i = (int32_t)nn;
    if (rc == AIM_OK) {
        for (size_t u = 0; u < nn; ++u) {
            if (n_dm == 1) {
                Fa[u] = H[u] + 2.0 * J[u] - K[u];
                Fb[u] = Fa[u];
            } else {
                Fa[u] = H[u] + J[u] + J[nn + u] - K[u];
                Fb[u] = H[u] + J[u] + J[nn + u] - K[nn + u];
            }
        }
        double ea = 0.0, eb = 0.0;
        rc = aim_ddot(nn_i, D, Fa, &ea);
        if (rc == AIM_OK) rc = aim_ddot(nn_i, D, H, &eb);
        ea += eb;
        eb = 0.0;
        if (rc == AIM_OK) rc = aim_ddot(nn_i, (n_dm == 2) ? D + nn : D, Fb, &eb);
        if (rc == AIM_OK && n_dm == 2) {
            double one_b = 0.0;
            rc = aim_ddot(nn_i, D + nn, H, &one_b);
            eb += one_b;
        }
        if (rc == AIM_OK) {
            *energy_out = (n_dm == 1) ? ea : 0.5 * (ea + eb);
            if (!isfinite(*energy_out)) rc = AIM_ERR_RANGE;
        }
    }
    if (rc == AIM_OK && energy_abs_terms_out)
        *energy_abs_terms_out = aim_scf_hf_energy_contraction_abs_terms(n_dm, nn, D, H, Fa, Fb);
    if (rc == AIM_OK && want_delta) {
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fa, C_base, 0.0, transform_work);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C_base, transform_work, 0.0, Fa_trial_mo);
        if (rc == AIM_OK && n_dm == 2)
            rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fb, C_base, 0.0, transform_work);
        if (rc == AIM_OK && n_dm == 2)
            rc = aim_dgemm(1, 0, m, m, nao, 1.0, C_base, transform_work, 0.0, Fb_trial_mo);
        if (rc == AIM_OK)
            rc = aim_scf_hf_energy_change(m, n_closed, n_open, delta_rotation,
                                          Fa_base_mo, Fb_base_mo, Fa_trial_mo, Fb_trial_mo,
                                          delta_energy_out);
    }
    free(D); free(J); free(K); free(Fa); free(Fb); free(occ_rows); free(mo_work);
    return rc;
}

typedef struct aim_scf_newton_state {
    aim_ctx *ctx;
    const aim_ints *ints;
    int32_t nao, m, n_closed, n_open, nrot, ncoord;
    const double *C, *Fa_mo, *Fb_mo;
    const int32_t *pair_p, *pair_q;
    const double *coordinate_scale;
    const double *tangent_basis;
} aim_scf_newton_state;

static int32_t aim_scf_hvp_callback(void *user, int32_t n, const double *v, double *Hv)
{
    aim_scf_newton_state *st = (aim_scf_newton_state *)user;
    if (!st || n != st->ncoord) return AIM_ERR_ARG;
    const int32_t nfull = st->nrot;
    double *physical = (double *)calloc((size_t)nfull, sizeof(double));
    double *product = (double *)calloc((size_t)nfull, sizeof(double));
    if (!physical || !product) { free(physical); free(product); return AIM_ERR_NOMEM; }
    if (st->tangent_basis) {
        for (int32_t k = 0; k < nfull; ++k)
            for (int32_t j = 0; j < n; ++j)
                physical[k] += st->tangent_basis[(size_t)k * (size_t)nfull + (size_t)j] * v[j];
    } else {
        if (n != nfull || !st->coordinate_scale) { free(physical); free(product); return AIM_ERR_ARG; }
        for (int32_t k = 0; k < n; ++k) physical[k] = v[k] / st->coordinate_scale[k];
    }
    int32_t rc = aim_scf_hessian_apply_eps(st->ctx, st->ints,
                                           st->nao, st->m, st->n_closed, st->n_open,
                                           st->C, st->Fa_mo, st->Fb_mo, st->pair_p, st->pair_q, st->nrot,
                                           physical, product, AIM_SCF_CG_HVP_EPS);
    if (rc == AIM_OK && st->tangent_basis) {
        for (int32_t j = 0; j < n; ++j) {
            Hv[j] = 0.0;
            for (int32_t k = 0; k < nfull; ++k)
                Hv[j] += st->tangent_basis[(size_t)k * (size_t)nfull + (size_t)j] * product[k];
        }
    } else if (rc == AIM_OK) {
        for (int32_t k = 0; k < n; ++k) Hv[k] = product[k] / st->coordinate_scale[k];
    }
    free(physical); free(product);
    return rc;
}

/* A stationary point of the energy is a saddle when any direction has negative curvature, and one such direction is a proof: no
 * eigenvalue has to be converged for it. Beyond the dense limit below the Lanczos process on the preconditioned operator
 * A = S^-1 H S^-1 (S = diag(coordinate_scale), the whitened coordinates of the Newton solver, in which the spectrum of the
 * Hessian is compact) searches for one. Its Ritz vector x is mapped back to the rotation coordinates, p = S^-1 x, and the
 * curvature that is certified is the Rayleigh quotient of p with the Hessian H itself, recomputed with one more exact
 * Hessian-vector product, below -1e-8 of the largest squared scale of the whitened coordinates (the orbital-gap curvature of the
 * preconditioner, floored at 0.05; the dense classification measures against its largest eigenvalue). The
 * Rayleigh quotient is an upper bound of the lowest eigenvalue, so a negative one certifies a negative mode whatever the
 * convergence of the process. No negative direction in the budget leaves the state unclassified, never stable: the process is
 * not a minimum certificate. The start vector is a fixed sequence, the process is deterministic, and the vectors are kept
 * orthonormal (two passes of Gram-Schmidt), the Ritz pair is the lowest of the explicit projection Q^T A Q. */
#define AIM_SCF_DENSE_STABILITY_MAX      64
#define AIM_SCF_LANCZOS_MAX_ROTATIONS    400
#define AIM_SCF_LANCZOS_MAX_AO           120   /* each step is a Fock build: the cost of the search is bounded by the size of the basis as well */
#define AIM_SCF_LANCZOS_MAX_STEPS        40
#define AIM_SCF_LANCZOS_MIN_STEPS        10

static int32_t aim_scf_hessian_negative_mode(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Fa_mo, const double *Fb_mo, const int32_t *pair_p, const int32_t *pair_q,
    int32_t nrot, const double *coordinate_scale,
    int32_t *status_out, double *minimum_out, double *negative_vector_out)
{
    *status_out = AIM_SCF_STABILITY_UNCLASSIFIED;
    *minimum_out = NAN;
    if (!coordinate_scale || nrot < 1 || nrot > AIM_SCF_LANCZOS_MAX_ROTATIONS || nao > AIM_SCF_LANCZOS_MAX_AO) return AIM_OK;
    const size_t n = (size_t)nrot;
    const int32_t kmax = (nrot < AIM_SCF_LANCZOS_MAX_STEPS) ? nrot : AIM_SCF_LANCZOS_MAX_STEPS;
    double hscale = 1.0;
    for (int32_t k = 0; k < nrot; ++k) {
        if (!(coordinate_scale[k] > 0.0) || !isfinite(coordinate_scale[k])) return AIM_OK;
        hscale = fmax(hscale, coordinate_scale[k] * coordinate_scale[k]);
    }
    const double tolerance = 1e-8 * hscale;
    double *Q = (double *)calloc((size_t)(kmax + 1) * n, sizeof(double));
    double *w = (double *)calloc(n, sizeof(double));
    double *phys = (double *)calloc(n, sizeof(double));
    double *prod = (double *)calloc(n, sizeof(double));
    double *T = (double *)calloc((size_t)kmax * (size_t)kmax, sizeof(double));
    double *Tw = (double *)calloc((size_t)kmax * (size_t)kmax, sizeof(double));
    double *Ty = (double *)calloc((size_t)kmax * (size_t)kmax, sizeof(double));
    double *theta = (double *)calloc((size_t)kmax, sizeof(double));
    if (!Q || !w || !phys || !prod || !T || !Tw || !Ty || !theta) {
        free(Q); free(w); free(phys); free(prod); free(T); free(Tw); free(Ty); free(theta);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    /* The start vector: the rotations of the smallest diagonal curvature, the pairs of the smallest orbital-energy gap, where the
     * instabilities of a closed shell live (the unit vectors of Davidson's start), and a tenth of a fixed generic sequence, so
     * that no symmetry block of the Hessian is missed by the start. */
    {
        const int32_t n_low = (nrot < 24) ? nrot : 24;
        for (int32_t t = 0; t < n_low; ++t) {
            int32_t pick = -1;
            for (int32_t k = 0; k < nrot; ++k) {
                if (Q[k] >= 1.0) continue;   /* already taken */
                if (pick < 0 || coordinate_scale[k] < coordinate_scale[pick]) pick = k;
            }
            if (pick >= 0) Q[pick] = 1.0;
        }
    }
    double norm = 0.0;
    for (int32_t k = 0; k < nrot; ++k) {
        Q[k] += 0.1 * (sin(0.731 * (double)(k + 1)) + 0.5 * cos(0.417 * (double)(k + 1)));
        norm += Q[k] * Q[k];
    }
    norm = sqrt(norm);
    for (int32_t k = 0; k < nrot; ++k) Q[k] /= norm;
    int32_t dim = 0;    /* the dimension of the Krylov space of the last Ritz decomposition */
    double lowest_prev = 0.0, lowest_prev2 = 0.0;
    for (int32_t j = 0; j < kmax && rc == AIM_OK; ++j) {
        const double *qj = Q + (size_t)j * n;
        for (int32_t k = 0; k < nrot; ++k) phys[k] = qj[k] / coordinate_scale[k];
        rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                   pair_p, pair_q, nrot, phys, prod);
        if (rc != AIM_OK) break;
        for (int32_t k = 0; k < nrot; ++k) w[k] = prod[k] / coordinate_scale[k];   /* w = A q_j */
        /* column j of the explicit projection Q^T A Q (the upper triangle; A is symmetric), and its Ritz decomposition */
        for (int32_t i = 0; i <= j; ++i) {
            double dot = 0.0;
            for (int32_t k = 0; k < nrot; ++k) dot += Q[(size_t)i * n + (size_t)k] * w[k];
            T[(size_t)i * (size_t)kmax + (size_t)j] = dot;
        }
        dim = j + 1;
        for (int32_t i = 0; i < dim; ++i)
            for (int32_t l = 0; l < dim; ++l)
                Tw[(size_t)i * (size_t)dim + (size_t)l] = (i <= l) ? T[(size_t)i * (size_t)kmax + (size_t)l]
                                                                   : T[(size_t)l * (size_t)kmax + (size_t)i];
        rc = aim_dsyev(dim, Tw, theta, Ty);
        if (rc != AIM_OK) break;
        /* a Ritz value far below zero ends the search; so does a lowest Ritz value that is not negative and has not moved in
         * its last two steps after AIM_SCF_LANCZOS_MIN_STEPS (the cost of the search on a stable state: it is not a proof, and
         * the state stays unclassified); otherwise the budget is spent (or the space is invariant) */
        const double move1 = (j >= 1) ? fabs(theta[0] - lowest_prev) : INFINITY;
        const double move2 = (j >= 2) ? fabs(lowest_prev - lowest_prev2) : INFINITY;
        lowest_prev2 = lowest_prev;
        lowest_prev = theta[0];
        if (theta[0] < -1e-3 || j + 1 == kmax) break;
        if (j + 1 >= AIM_SCF_LANCZOS_MIN_STEPS && theta[0] >= 0.0 && move1 <= 1e-6 * fmax(1.0, fabs(theta[0])) &&
            move2 <= 1e-6 * fmax(1.0, fabs(theta[0]))) break;
        /* the next vector: A q_j orthogonalized against all the previous ones, twice */
        for (int pass = 0; pass < 2; ++pass)
            for (int32_t i = 0; i <= j; ++i) {
                double dot = 0.0;
                for (int32_t k = 0; k < nrot; ++k) dot += Q[(size_t)i * n + (size_t)k] * w[k];
                for (int32_t k = 0; k < nrot; ++k) w[k] -= dot * Q[(size_t)i * n + (size_t)k];
            }
        double beta = 0.0;
        for (int32_t k = 0; k < nrot; ++k) beta += w[k] * w[k];
        beta = sqrt(beta);
        if (!(beta > 1e-12) || !isfinite(beta)) break; /* an invariant subspace: the Ritz values are eigenvalues */
        for (int32_t k = 0; k < nrot; ++k) Q[(size_t)(j + 1) * n + (size_t)k] = w[k] / beta;
    }
    if (rc == AIM_OK && dim > 0 && theta[0] < 0.0) {
        /* the Ritz vector of the lowest Ritz value, in the rotation coordinates, and its curvature against H itself */
        double pnorm = 0.0;
        for (int32_t k = 0; k < nrot; ++k) {
            double x = 0.0;
            for (int32_t i = 0; i < dim; ++i) x += Ty[(size_t)i * (size_t)dim] * Q[(size_t)i * n + (size_t)k];
            phys[k] = x / coordinate_scale[k];
            pnorm += phys[k] * phys[k];
        }
        pnorm = sqrt(pnorm);
        if (pnorm > 0.0 && isfinite(pnorm)) {
            for (int32_t k = 0; k < nrot; ++k) phys[k] /= pnorm;
            rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                       pair_p, pair_q, nrot, phys, prod);
            if (rc == AIM_OK) {
                double rayleigh = 0.0;
                for (int32_t k = 0; k < nrot; ++k) rayleigh += phys[k] * prod[k];
                if (isfinite(rayleigh) && rayleigh < -tolerance) {
                    *status_out = AIM_SCF_STABILITY_UNSTABLE;
                    *minimum_out = rayleigh;
                    if (negative_vector_out) memcpy(negative_vector_out, phys, n * sizeof(double));
                }
            }
        }
    }
    free(Q); free(w); free(phys); free(prod); free(T); free(Tw); free(Ty); free(theta);
    return rc;
}

/* Exact dense inertia is inexpensive for small tangent spaces and gives incoming stationary
 * seeds a real minimum/saddle classification. Larger spaces (up to AIM_SCF_LANCZOS_MAX_ROTATIONS, when the caller
 * passes the coordinate scale of its whitened coordinates) are searched for a negative mode by
 * aim_scf_hessian_negative_mode, which certifies an instability and never a minimum; the rest remain explicitly unclassified. */
static int32_t aim_scf_hessian_stability(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Fa_mo, const double *Fb_mo, const int32_t *pair_p, const int32_t *pair_q,
    int32_t nrot, const double *coordinate_scale, int32_t dense_limit, int32_t *status_out, double *minimum_out,
    double *symmetry_error_out, double *negative_vector_out, int32_t *n_negative_out)
{
    if (!status_out || !minimum_out || !symmetry_error_out || nrot < 1) return AIM_ERR_ARG;
    *status_out = AIM_SCF_STABILITY_UNCLASSIFIED;
    *minimum_out = NAN;
    *symmetry_error_out = NAN;
    if (n_negative_out) *n_negative_out = 0;
    if (nrot > dense_limit) {
        const int32_t rc_search = aim_scf_hessian_negative_mode(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo, pair_p, pair_q,
                                                                nrot, coordinate_scale, status_out, minimum_out, negative_vector_out);
        if (rc_search == AIM_OK && *status_out == AIM_SCF_STABILITY_UNSTABLE && n_negative_out) *n_negative_out = 1;
        return rc_search;
    }
    if ((size_t)nrot > SIZE_MAX / (size_t)nrot / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nrot * (size_t)nrot;
    double *H = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *evals = (double *)calloc((size_t)nrot, sizeof(double));
    double *unit = (double *)calloc((size_t)nrot, sizeof(double));
    double *product = (double *)calloc((size_t)nrot, sizeof(double));
    if (!H || !V || !evals || !unit || !product) {
        free(H); free(V); free(evals); free(unit); free(product);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t j = 0; j < nrot && rc == AIM_OK; ++j) {
        memset(unit, 0, (size_t)nrot * sizeof(double));
        unit[j] = 1.0;
        rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                   pair_p, pair_q, nrot, unit, product);
        if (rc == AIM_OK)
            for (int32_t i = 0; i < nrot; ++i) H[(size_t)i * (size_t)nrot + (size_t)j] = product[i];
    }
    double hscale = 1.0, asym = 0.0;
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nrot; ++i)
            for (int32_t j = 0; j < nrot; ++j) {
                hscale = fmax(hscale, fabs(H[(size_t)i * (size_t)nrot + (size_t)j]));
                asym = fmax(asym, fabs(H[(size_t)i * (size_t)nrot + (size_t)j] -
                                       H[(size_t)j * (size_t)nrot + (size_t)i]));
            }
        if (asym > 1e-7 * hscale) rc = AIM_ERR_PRECISION;
        *symmetry_error_out = asym / hscale;
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nrot; ++i)
            for (int32_t j = i + 1; j < nrot; ++j) {
                const double avg = 0.5 * (H[(size_t)i * (size_t)nrot + (size_t)j] +
                                          H[(size_t)j * (size_t)nrot + (size_t)i]);
                H[(size_t)i * (size_t)nrot + (size_t)j] = avg;
                H[(size_t)j * (size_t)nrot + (size_t)i] = avg;
            }
        rc = aim_dsyev(nrot, H, evals, V);
    }
    if (rc == AIM_OK) {
        const double tol = 1e-8 * fmax(1.0, fabs(evals[nrot - 1]));
        if (evals[0] > tol) {
            *status_out = AIM_SCF_STABILITY_STABLE;
            *minimum_out = evals[0];
        } else if (evals[0] < -tol) {
            *status_out = AIM_SCF_STABILITY_UNSTABLE;
            *minimum_out = evals[0];
            if (negative_vector_out)
                for (int32_t i = 0; i < nrot; ++i) negative_vector_out[i] = V[(size_t)i * (size_t)nrot];
            if (n_negative_out) {
                int32_t count = 0;
                while (count < nrot && evals[count] < -tol) ++count;
                *n_negative_out = count;
            }
        }
    }
    free(H); free(V); free(evals); free(unit); free(product);
    return rc;
}

static int32_t aim_scf_hessian_stability_restricted(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Fa_mo, const double *Fb_mo, const int32_t *pair_p, const int32_t *pair_q,
    int32_t nrot, const double *Q, int32_t ncoord,
    int32_t *status_out, double *minimum_out, double *symmetry_error_out)
{
    if (!status_out || !minimum_out || !symmetry_error_out || !Q || nrot < 1 || ncoord < 0 || ncoord > nrot)
        return AIM_ERR_ARG;
    *status_out = AIM_SCF_STABILITY_UNCLASSIFIED;
    *minimum_out = NAN;
    *symmetry_error_out = NAN;
    if (ncoord == 0) {
        *status_out = AIM_SCF_STABILITY_STABLE;
        *minimum_out = NAN;
        *symmetry_error_out = 0.0;
        return AIM_OK;
    }
    if (ncoord > 64) return AIM_OK;
    if ((size_t)ncoord > SIZE_MAX / (size_t)ncoord / sizeof(double) ||
        (size_t)nrot > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)ncoord * (size_t)ncoord;
    double *H = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *evals = (double *)calloc((size_t)ncoord, sizeof(double));
    double *full = (double *)calloc((size_t)nrot, sizeof(double));
    double *product = (double *)calloc((size_t)nrot, sizeof(double));
    if (!H || !V || !evals || !full || !product) {
        free(H); free(V); free(evals); free(full); free(product);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t j = 0; j < ncoord && rc == AIM_OK; ++j) {
        for (int32_t k = 0; k < nrot; ++k) full[k] = Q[(size_t)k * (size_t)nrot + (size_t)j];
        rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                   pair_p, pair_q, nrot, full, product);
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < ncoord; ++i) {
                double value = 0.0;
                for (int32_t k = 0; k < nrot; ++k)
                    value += Q[(size_t)k * (size_t)nrot + (size_t)i] * product[k];
                H[(size_t)i * (size_t)ncoord + (size_t)j] = value;
            }
        }
    }
    double hscale = 1.0, asym = 0.0;
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < ncoord; ++i)
            for (int32_t j = 0; j < ncoord; ++j) {
                hscale = fmax(hscale, fabs(H[(size_t)i * (size_t)ncoord + (size_t)j]));
                asym = fmax(asym, fabs(H[(size_t)i * (size_t)ncoord + (size_t)j] -
                                       H[(size_t)j * (size_t)ncoord + (size_t)i]));
            }
        if (asym > 1e-7 * hscale) rc = AIM_ERR_PRECISION;
        *symmetry_error_out = asym / hscale;
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < ncoord; ++i)
            for (int32_t j = i + 1; j < ncoord; ++j) {
                const double avg = 0.5 * (H[(size_t)i * (size_t)ncoord + (size_t)j] +
                                          H[(size_t)j * (size_t)ncoord + (size_t)i]);
                H[(size_t)i * (size_t)ncoord + (size_t)j] = avg;
                H[(size_t)j * (size_t)ncoord + (size_t)i] = avg;
            }
        rc = aim_dsyev(ncoord, H, evals, V);
    }
    if (rc == AIM_OK) {
        const double tol = 1e-8 * fmax(1.0, fabs(evals[ncoord - 1]));
        if (evals[0] > tol) {
            *status_out = AIM_SCF_STABILITY_STABLE;
            *minimum_out = evals[0];
        } else if (evals[0] < -tol) {
            *status_out = AIM_SCF_STABILITY_UNSTABLE;
            *minimum_out = evals[0];
        }
    }
    free(H); free(V); free(evals); free(full); free(product);
    return rc;
}

static int32_t aim_scf_hvp_linearity_check(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Fa_mo, const double *Fb_mo, const int32_t *pair_p, const int32_t *pair_q,
    int32_t nrot, double *relative_error_out)
{
    if (!relative_error_out || nrot < 1) return AIM_ERR_ARG;
    const size_t n = (size_t)nrot;
    if (n > SIZE_MAX / (5u * sizeof(double))) return AIM_ERR_RANGE;
    double *work = (double *)calloc(5u * n, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *a = work, *b = work + n, *ab = work + 2u * n;
    double *Ha = work + 3u * n, *Hb = work + 4u * n;
    double *Hab = (double *)calloc(n, sizeof(double));
    if (!Hab) { free(work); return AIM_ERR_NOMEM; }
    for (int32_t i = 0; i < nrot; ++i) {
        const double t = (double)(i + 1);
        a[i] = sin(0.731 * t);
        b[i] = cos(0.417 * t);
        ab[i] = a[i] + 2.0 * b[i];
    }
    int32_t rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                       pair_p, pair_q, nrot, a, Ha);
    if (rc == AIM_OK) rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                                  pair_p, pair_q, nrot, b, Hb);
    if (rc == AIM_OK) rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                                  pair_p, pair_q, nrot, ab, Hab);
    if (rc == AIM_OK) {
        double residual2 = 0.0, scale2 = 0.0;
        for (int32_t i = 0; i < nrot; ++i) {
            const double expected = Ha[i] + 2.0 * Hb[i];
            const double d = Hab[i] - expected;
            residual2 += d * d;
            scale2 += Hab[i] * Hab[i] + expected * expected;
        }
        *relative_error_out = sqrt(residual2) / fmax(1.0, sqrt(scale2));
        if (!isfinite(*relative_error_out) || *relative_error_out > 1e-10) rc = AIM_ERR_PRECISION;
    }
    free(work); free(Hab);
    return rc;
}

static int32_t aim_scf_block_extrema(
    int32_t m, const double *F, int32_t first, int32_t count, double *lo_out, double *hi_out)
{
    if (!F || !lo_out || !hi_out || m < 1 || first < 0 || count < 0 || first > m || count > m - first)
        return AIM_ERR_ARG;
    *lo_out = INFINITY;
    *hi_out = -INFINITY;
    if (count == 0) return AIM_OK;
    if ((size_t)count > SIZE_MAX / (size_t)count / sizeof(double)) return AIM_ERR_RANGE;
    const size_t cc = (size_t)count * (size_t)count;
    double *A = (double *)calloc(cc, sizeof(double));
    double *V = (double *)calloc(cc, sizeof(double));
    double *e = (double *)calloc((size_t)count, sizeof(double));
    if (!A || !V || !e) { free(A); free(V); free(e); return AIM_ERR_NOMEM; }
    for (int32_t i = 0; i < count; ++i)
        for (int32_t j = 0; j < count; ++j)
            A[(size_t)i * (size_t)count + (size_t)j] = F[(size_t)(first + i) * (size_t)m + (size_t)(first + j)];
    int32_t rc = aim_dsyev(count, A, e, V);
    if (rc == AIM_OK) { *lo_out = e[0]; *hi_out = e[count - 1]; }
    free(A); free(V); free(e);
    return rc;
}


/* A degenerate set of orbitals that the aufbau cutoff of a closed shell splits has no density that the group of the molecule
 * leaves invariant when some of its members are occupied and the others are not; the core Hamiltonian, whose orbitals are
 * ordered by an energy that the symmetry degenerates, does that at the first iteration (benzene: the cutoff falls between the
 * members of a pair, 9e-15 apart), and the density then reaches the symmetric solution only as the iteration converges. While
 * the orbitals still move (the orbital gradient of the previous iteration above AIM_SCF_FRAC_GRADIENT), the electrons of the
 * set that the cutoff splits are shared equally by all its members: the density is the symmetric one, the Fock operator built
 * from it is symmetric, and the sets stay whole from the second iteration on. Orbitals whose energies are within
 * AIM_SCF_DEGENERACY_TOL are one set. The converged density has whole occupations. */
#define AIM_SCF_DEGENERACY_TOL  1e-5
#define AIM_SCF_FRAC_GRADIENT   1e-4

/* What the converged iteration is, apart from converged. The occupations of the iteration are the lowest orbital energies of the
 * Fock operator of each step, so the converged state is aufbau unless the operator that the energies come from (the extrapolated
 * one) differs from the true one by more than the gradient allows: the effective Fock operator of the converged density is
 * checked, an occupied orbital above a virtual one by more than AIM_SCF_AUFBAU_TOL is refused. A degenerate level of the core
 * Hamiltonian (an exact one: eigenvalues within AIM_SCF_LEVEL_TOL) is a shell of the point group; a closed-shell density that the
 * verified group of the molecule does not leave invariant and that occupies the members of the level unlike one another (the
 * projection of the density on the level, whose eigenvalues are the occupations of the members, has a spread above
 * AIM_SCF_SPLIT_TOL) has broken the symmetry of the shell. Without the group (--symmetry off or report) it is not looked for. That is flagged, not refused: it can be
 * the ground state, as OH- is in a basis that does not bind the pi shell of the anion. The run is repeated with whole levels
 * occupied (the symmetric configuration) and the two energies say which it is. */
#define AIM_SCF_AUFBAU_TOL 1e-5
#define AIM_SCF_LEVEL_TOL  1e-9
#define AIM_SCF_SPLIT_TOL  1e-3
#define AIM_SCF_SPLIT_DENSITY_TOL 1e-5 /* the invariance defect of a density, relative to its largest element, above which the group is broken */
#define AIM_SCF_ROHF_MULTIPLET_RESEEDS 8

typedef struct aim_scf_quality {
    int32_t aufbau_ok;
    double  aufbau_gap;
    int32_t whole_rohf_pattern; /* -1 not requested/unavailable, 0 no complete-irrep occupation, 1 pattern found */
    int32_t stability_status;
    double  hessian_min_eigenvalue;
    int32_t constrained_stability_status;
    double  constrained_hessian_min_eigenvalue;
    int32_t n_negative_modes; /* certified negative eigenvalues of the unrestricted orbital Hessian: the exact count of the dense
                               * inertia, at least one when only the negative-mode search certified the instability */
    int32_t n_split;
    double  split_spread, split_energy;
    int32_t split_members, split_occupied;
    double *split_V;    /* [nao x split_members] the core-Hamiltonian orbitals of the most split level, owned by whoever holds the struct */
} aim_scf_quality;

enum {
    AIM_SCF_WHOLE_LEVELS_NONE = 0,
    AIM_SCF_WHOLE_LEVELS_CLOSED = 1,
    AIM_SCF_WHOLE_LEVELS_ROHF = 2
};

static int32_t aim_scf_check_aufbau(
    int32_t m, int32_t n_closed, int32_t n_open, const double *Feff, aim_scf_quality *quality)
{
    if (!Feff || !quality) return AIM_ERR_ARG;
    const int32_t n_occ = n_closed + n_open;
    double lo_closed = INFINITY, hi_closed = -INFINITY;
    double lo_open = INFINITY, hi_open = -INFINITY;
    double lo_virt = INFINITY, hi_virt = -INFINITY;
    int32_t rc = aim_scf_block_extrema(m, Feff, 0, n_closed, &lo_closed, &hi_closed);
    if (rc == AIM_OK) rc = aim_scf_block_extrema(m, Feff, n_closed, n_open, &lo_open, &hi_open);
    if (rc == AIM_OK) rc = aim_scf_block_extrema(m, Feff, n_occ, m - n_occ, &lo_virt, &hi_virt);
    if (rc != AIM_OK) return rc;
    double gap = -INFINITY;
    if (n_closed > 0 && isfinite(fmin(lo_open, lo_virt))) gap = fmax(gap, hi_closed - fmin(lo_open, lo_virt));
    if (n_open > 0 && isfinite(lo_virt)) gap = fmax(gap, hi_open - lo_virt);
    quality->aufbau_gap = gap;
    quality->aufbau_ok = !(gap > AIM_SCF_AUFBAU_TOL);
    return AIM_OK;
}

/* The symmetric configurations are converged with the split level held occupied (sign +1: the shell completed) or empty (-1: the
 * shell emptied), whatever its energy: the two states that the broken one is a symmetry-broken form of. V [nao x d] is the level. */
typedef struct aim_scf_force {
    const double *V;
    int32_t       d;
    int           sign;
} aim_scf_force;

/* The occupations that whole degenerate levels allow: the orbitals of a level are occupied together or not at all, and of the sets
 * of levels that have n_occ members in all the one of the lowest sum of obj (the energies, by default) is the occupied space.
 * ev ascending. perm lists the orbitals, those of the occupied set first; sum_ev is the sum of ev over them. Returns 0 if no set of
 * whole levels has n_occ members. */
static int aim_scf_whole_level_pick(int32_t m, int32_t n_occ, const double *ev, const double *obj_opt, int32_t *perm, double *sum_ev)
{
    int32_t *start = (int32_t *)malloc((size_t)(m + 1) * sizeof(int32_t));
    if (!start) return 0;
    int32_t nl = 0;
    start[0] = 0;
    for (int32_t i = 1; i < m; ++i) {
        if (ev[i] - ev[i - 1] > AIM_SCF_DEGENERACY_TOL) start[++nl] = i;
    }
    ++nl;
    start[nl] = m;
    const size_t cols = (size_t)n_occ + 1u;
    double *best = (double *)malloc(((size_t)nl + 1u) * cols * sizeof(double));
    uint8_t *take = (uint8_t *)calloc(((size_t)nl + 1u) * cols, 1u);
    uint8_t *sel = (uint8_t *)calloc((size_t)nl, 1u);
    int ok = best && take && sel;
    if (ok) {
        for (size_t k = 0; k < ((size_t)nl + 1u) * cols; ++k) best[k] = INFINITY;
        best[0] = 0.0;
        for (int32_t l = 0; l < nl; ++l) {
            const int32_t sz = start[l + 1] - start[l];
            double w = 0.0;
            for (int32_t i = start[l]; i < start[l + 1]; ++i) w += obj_opt ? obj_opt[i] : ev[i];
            for (int32_t s = 0; s <= n_occ; ++s) {
                double v = best[(size_t)l * cols + (size_t)s];
                uint8_t t = 0;
                if (s >= sz && best[(size_t)l * cols + (size_t)(s - sz)] + w < v) { v = best[(size_t)l * cols + (size_t)(s - sz)] + w; t = 1; }
                best[((size_t)l + 1u) * cols + (size_t)s] = v;
                take[((size_t)l + 1u) * cols + (size_t)s] = t;
            }
        }
        ok = isfinite(best[(size_t)nl * cols + (size_t)n_occ]);
    }
    if (ok) {
        int32_t s = n_occ;
        for (int32_t l = nl; l >= 1; --l) {
            if (take[(size_t)l * cols + (size_t)s]) { sel[l - 1] = 1; s -= start[l] - start[l - 1]; }
        }
        int32_t k = 0;
        double sum = 0.0;
        for (int32_t l = 0; l < nl; ++l) if (sel[l]) for (int32_t i = start[l]; i < start[l + 1]; ++i) { perm[k++] = i; sum += ev[i]; }
        for (int32_t l = 0; l < nl; ++l) if (!sel[l]) for (int32_t i = start[l]; i < start[l + 1]; ++i) perm[k++] = i;
        if (sum_ev) *sum_ev = sum;
    }
    free(start); free(best); free(take); free(sel);
    return ok;
}

/* A high-spin ROHF start is full-group only when both nested spin occupation spaces are sums of complete degenerate
 * core-H eigenspaces. Assign each complete level one of three roles: empty, doubly occupied, or alpha-only. This
 * joint dynamic program avoids choosing incompatible alpha and beta level sets independently. The energy objective
 * is the one-electron energy of those occupations (2 E for a closed block, E for an alpha-only block). */
static int32_t aim_scf_whole_rohf_pick(
    int32_t m, int32_t n_closed, int32_t n_open, const double *ev, int32_t *perm)
{
    if (m < 1 || n_closed < 0 || n_open < 1 || n_open > m || n_closed > m - n_open || !ev || !perm)
        return AIM_ERR_ARG;
    if ((size_t)m + 1u > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    int32_t *start = (int32_t *)malloc(((size_t)m + 1u) * sizeof(int32_t));
    if (!start) return AIM_ERR_NOMEM;
    int32_t n_level = 0;
    start[0] = 0;
    for (int32_t i = 1; i < m; ++i) {
        if (fabs(ev[i] - ev[i - 1]) > AIM_SCF_LEVEL_TOL * fmax(1.0, fabs(ev[i])))
            start[++n_level] = i;
    }
    ++n_level;
    start[n_level] = m;

    const size_t n_closed_states = (size_t)n_closed + 1u;
    const size_t n_open_states = (size_t)n_open + 1u;
    if (n_closed_states > SIZE_MAX / n_open_states) { free(start); return AIM_ERR_RANGE; }
    const size_t n_state = n_closed_states * n_open_states;
    if ((size_t)n_level > SIZE_MAX / n_state) { free(start); return AIM_ERR_RANGE; }
    const size_t n_choice = (size_t)n_level * n_state;
    if (n_state > SIZE_MAX / sizeof(double)) {
        free(start);
        return AIM_ERR_RANGE;
    }
    uint8_t *choice = (uint8_t *)calloc(n_choice, sizeof(uint8_t));
    double *prev = (double *)malloc(n_state * sizeof(double));
    double *next = (double *)malloc(n_state * sizeof(double));
    uint8_t *role = (uint8_t *)calloc((size_t)n_level, sizeof(uint8_t));
    if (!choice || !prev || !next || !role) {
        free(start); free(choice); free(prev); free(next); free(role);
        return AIM_ERR_NOMEM;
    }
    for (size_t s = 0; s < n_state; ++s) prev[s] = INFINITY;
    prev[0] = 0.0;
    const size_t open_stride = n_open_states;
    for (int32_t level = 0; level < n_level; ++level) {
        const int32_t first = start[level], last = start[level + 1];
        const int32_t d = last - first;
        double level_energy = 0.0;
        for (int32_t i = first; i < last; ++i) level_energy += ev[i];
        for (size_t s = 0; s < n_state; ++s) next[s] = INFINITY;
        uint8_t *take = choice + (size_t)level * n_state;
        for (int32_t closed = 0; closed <= n_closed; ++closed) {
            for (int32_t open = 0; open <= n_open; ++open) {
                const size_t from = (size_t)closed * open_stride + (size_t)open;
                const double base = prev[from];
                if (!isfinite(base)) continue;
                if (base < next[from]) { next[from] = base; take[from] = 0u; }
                if (closed <= n_closed - d) {
                    const size_t to = (size_t)(closed + d) * open_stride + (size_t)open;
                    const double value = base + 2.0 * level_energy;
                    if (value < next[to]) { next[to] = value; take[to] = 1u; }
                }
                if (open <= n_open - d) {
                    const size_t to = (size_t)closed * open_stride + (size_t)(open + d);
                    const double value = base + level_energy;
                    if (value < next[to]) { next[to] = value; take[to] = 2u; }
                }
            }
        }
        double *swap = prev; prev = next; next = swap;
    }
    const size_t target = (size_t)n_closed * open_stride + (size_t)n_open;
    int32_t rc = isfinite(prev[target]) ? AIM_OK : AIM_ERR_UNSUPPORTED;
    int32_t closed = n_closed, open = n_open;
    if (rc == AIM_OK) {
        for (int32_t level = n_level; level-- > 0;) {
            const size_t state = (size_t)closed * open_stride + (size_t)open;
            const uint8_t selected = choice[(size_t)level * n_state + state];
            const int32_t d = start[level + 1] - start[level];
            role[level] = selected;
            if (selected == 1u) closed -= d;
            else if (selected == 2u) open -= d;
        }
        if (closed != 0 || open != 0) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        int32_t k = 0;
        for (int32_t level = 0; level < n_level; ++level) if (role[level] == 1u)
            for (int32_t i = start[level]; i < start[level + 1]; ++i) perm[k++] = i;
        if (k != n_closed) rc = AIM_ERR_PRECISION;
        for (int32_t level = 0; level < n_level && rc == AIM_OK; ++level) if (role[level] == 2u)
            for (int32_t i = start[level]; i < start[level + 1]; ++i) perm[k++] = i;
        if (rc == AIM_OK && k != n_closed + n_open) rc = AIM_ERR_PRECISION;
        for (int32_t level = 0; level < n_level && rc == AIM_OK; ++level) if (role[level] == 0u)
            for (int32_t i = start[level]; i < start[level + 1]; ++i) perm[k++] = i;
        if (rc == AIM_OK && k != m) rc = AIM_ERR_PRECISION;
    }
    free(start); free(choice); free(prev); free(next); free(role);
    return rc;
}

static int32_t aim_scf_whole_rohf_choose(int32_t m, int32_t n_closed, int32_t n_open, double *ev, double *U)
{
    if (!ev || !U || m < 1) return AIM_ERR_ARG;
    if ((size_t)m > SIZE_MAX / (size_t)m / sizeof(double)) return AIM_ERR_RANGE;
    int32_t *perm = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    double *ev2 = (double *)malloc((size_t)m * sizeof(double));
    double *U2 = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    if (!perm || !ev2 || !U2) { free(perm); free(ev2); free(U2); return AIM_ERR_NOMEM; }
    int32_t rc = aim_scf_whole_rohf_pick(m, n_closed, n_open, ev, perm);
    if (rc == AIM_OK) {
        for (int32_t j = 0; j < m; ++j) {
            ev2[j] = ev[perm[j]];
            for (int32_t i = 0; i < m; ++i)
                U2[(size_t)i * (size_t)m + (size_t)j] = U[(size_t)i * (size_t)m + (size_t)perm[j]];
        }
        memcpy(ev, ev2, (size_t)m * sizeof(double));
        memcpy(U, U2, (size_t)m * (size_t)m * sizeof(double));
    }
    free(perm); free(ev2); free(U2);
    return rc;
}

/* Choose complete real irreducible orbital copies. Unlike whole-core-level
 * selection, these units can occupy different irreps inside one accidentally
 * reducible degenerate eigenspace. unit_start is a contiguous partition of
 * [0,m); unit_energy is the sum of the core-H eigenvalues in each unit. */
static int32_t aim_scf_rohf_irrep_pick(
    int32_t m, int32_t n_closed, int32_t n_open, int32_t n_unit,
    const int32_t *unit_start, const double *unit_energy, int32_t *perm, uint8_t *role_out)
{
    if (m < 1 || n_closed < 0 || n_open < 0 || n_closed > m - n_open || n_unit < 1 ||
        !unit_start || !unit_energy || !perm || unit_start[0] != 0 || unit_start[n_unit] != m)
        return AIM_ERR_ARG;
    for (int32_t u = 0; u < n_unit; ++u)
        if (unit_start[u + 1] <= unit_start[u] || !isfinite(unit_energy[u])) return AIM_ERR_ARG;
    const size_t n_closed_states = (size_t)n_closed + 1u;
    const size_t n_open_states = (size_t)n_open + 1u;
    if (n_closed_states > SIZE_MAX / n_open_states) return AIM_ERR_RANGE;
    const size_t n_state = n_closed_states * n_open_states;
    if ((size_t)n_unit > SIZE_MAX / n_state || n_state > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n_choice = (size_t)n_unit * n_state;
    uint8_t *choice = (uint8_t *)calloc(n_choice, sizeof(uint8_t));
    double *prev = (double *)malloc(n_state * sizeof(double));
    double *next = (double *)malloc(n_state * sizeof(double));
    uint8_t *role = (uint8_t *)calloc((size_t)n_unit, sizeof(uint8_t));
    if (!choice || !prev || !next || !role) {
        free(choice); free(prev); free(next); free(role);
        return AIM_ERR_NOMEM;
    }
    for (size_t s = 0; s < n_state; ++s) prev[s] = INFINITY;
    prev[0] = 0.0;
    const size_t open_stride = n_open_states;
    for (int32_t u = 0; u < n_unit; ++u) {
        const int32_t d = unit_start[u + 1] - unit_start[u];
        for (size_t s = 0; s < n_state; ++s) next[s] = INFINITY;
        uint8_t *take = choice + (size_t)u * n_state;
        for (int32_t closed = 0; closed <= n_closed; ++closed) {
            for (int32_t open = 0; open <= n_open; ++open) {
                const size_t from = (size_t)closed * open_stride + (size_t)open;
                const double base = prev[from];
                if (!isfinite(base)) continue;
                if (base < next[from]) { next[from] = base; take[from] = 0u; }
                if (d <= n_closed - closed) {
                    const size_t to = (size_t)(closed + d) * open_stride + (size_t)open;
                    const double value = base + 2.0 * unit_energy[u];
                    if (value < next[to]) { next[to] = value; take[to] = 1u; }
                }
                if (d <= n_open - open) {
                    const size_t to = (size_t)closed * open_stride + (size_t)(open + d);
                    const double value = base + unit_energy[u];
                    if (value < next[to]) { next[to] = value; take[to] = 2u; }
                }
            }
        }
        double *swap = prev; prev = next; next = swap;
    }
    const size_t target = (size_t)n_closed * open_stride + (size_t)n_open;
    int32_t rc = isfinite(prev[target]) ? AIM_OK : AIM_ERR_UNSUPPORTED;
    int32_t closed = n_closed, open = n_open;
    if (rc == AIM_OK) {
        for (int32_t u = n_unit; u-- > 0;) {
            const uint8_t selected = choice[(size_t)u * n_state + (size_t)closed * open_stride + (size_t)open];
            role[u] = selected;
            const int32_t d = unit_start[u + 1] - unit_start[u];
            if (selected == 1u) closed -= d;
            else if (selected == 2u) open -= d;
        }
        if (closed != 0 || open != 0) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        int32_t k = 0;
        for (int32_t u = 0; u < n_unit; ++u) if (role[u] == 1u)
            for (int32_t i = unit_start[u]; i < unit_start[u + 1]; ++i) perm[k++] = i;
        if (k != n_closed) rc = AIM_ERR_PRECISION;
        for (int32_t u = 0; u < n_unit && rc == AIM_OK; ++u) if (role[u] == 2u)
            for (int32_t i = unit_start[u]; i < unit_start[u + 1]; ++i) perm[k++] = i;
        if (rc == AIM_OK && k != n_closed + n_open) rc = AIM_ERR_PRECISION;
        for (int32_t u = 0; u < n_unit && rc == AIM_OK; ++u) if (role[u] == 0u)
            for (int32_t i = unit_start[u]; i < unit_start[u + 1]; ++i) perm[k++] = i;
        if (rc == AIM_OK && k != m) rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK && role_out) memcpy(role_out, role, (size_t)n_unit * sizeof(uint8_t));
    }
    free(choice); free(prev); free(next); free(role);
    return rc;
}

/* Return the candidate_rank-th least one-electron occupation made from complete irreducible units. Each DP state
 * retains only the best candidate_rank + 1 distinct paths, which is sufficient for the same rank at the target. */
static int32_t aim_scf_rohf_irrep_pick_rank(
    int32_t m, int32_t n_closed, int32_t n_open, int32_t n_unit,
    const int32_t *unit_start, const double *unit_energy, int32_t candidate_rank,
    int32_t *perm, uint8_t *role_out, double *energy_out)
{
    if (energy_out) *energy_out = NAN;
    if (candidate_rank < 0 || candidate_rank > 15) return AIM_ERR_RANGE;
    if (candidate_rank == 0) {
        if (energy_out && !role_out) return AIM_ERR_ARG;
        const int32_t rc = aim_scf_rohf_irrep_pick(
            m, n_closed, n_open, n_unit, unit_start, unit_energy, perm, role_out);
        if (rc == AIM_OK && energy_out) {
            double energy = 0.0;
            for (int32_t u = 0; u < n_unit; ++u) {
                const uint8_t role = role_out ? role_out[u] : 0u;
                if (role == 1u) energy += 2.0 * unit_energy[u];
                else if (role == 2u) energy += unit_energy[u];
            }
            *energy_out = energy;
        }
        return rc;
    }
    if (m < 1 || n_closed < 0 || n_open < 0 || n_closed > m - n_open || n_unit < 1 ||
        !unit_start || !unit_energy || !perm || !role_out || unit_start[0] != 0 || unit_start[n_unit] != m)
        return AIM_ERR_ARG;
    for (int32_t u = 0; u < n_unit; ++u)
        if (unit_start[u + 1] <= unit_start[u] || !isfinite(unit_energy[u])) return AIM_ERR_ARG;
    const size_t closed_states = (size_t)n_closed + 1u;
    const size_t open_states = (size_t)n_open + 1u;
    if (closed_states > SIZE_MAX / open_states) return AIM_ERR_RANGE;
    const size_t n_state = closed_states * open_states;
    const size_t n_keep = (size_t)candidate_rank + 1u;
    if (n_state > SIZE_MAX / n_keep || (n_unit > 0 && n_state * n_keep > SIZE_MAX / (size_t)n_unit))
        return AIM_ERR_RANGE;
    const size_t state_keep = n_state * n_keep;
    const size_t n_back = (size_t)n_unit * state_keep;
    if (state_keep > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *prev = (double *)malloc(state_keep * sizeof(double));
    double *next = (double *)malloc(state_keep * sizeof(double));
    uint8_t *back_role = (uint8_t *)calloc(n_back, sizeof(uint8_t));
    uint8_t *back_rank = (uint8_t *)calloc(n_back, sizeof(uint8_t));
    if (!prev || !next || !back_role || !back_rank) {
        free(prev); free(next); free(back_role); free(back_rank);
        return AIM_ERR_NOMEM;
    }
    for (size_t i = 0; i < state_keep; ++i) prev[i] = INFINITY;
    prev[0] = 0.0;
    const size_t open_stride = open_states;
    for (int32_t u = 0; u < n_unit; ++u) {
        for (size_t i = 0; i < state_keep; ++i) next[i] = INFINITY;
        const int32_t d = unit_start[u + 1] - unit_start[u];
        for (int32_t closed = 0; closed <= n_closed; ++closed) {
            for (int32_t open = 0; open <= n_open; ++open) {
                const size_t state = (size_t)closed * open_stride + (size_t)open;
                for (size_t previous_rank = 0; previous_rank < n_keep; ++previous_rank) {
                    const double base = prev[state * n_keep + previous_rank];
                    if (!isfinite(base)) continue;
                    for (uint8_t role = 0u; role <= 2u; ++role) {
                        int32_t next_closed = closed, next_open = open;
                        double value = base;
                        if (role == 1u) {
                            if (d > n_closed - closed) continue;
                            next_closed += d;
                            value += 2.0 * unit_energy[u];
                        } else if (role == 2u) {
                            if (d > n_open - open) continue;
                            next_open += d;
                            value += unit_energy[u];
                        }
                        const size_t next_state = (size_t)next_closed * open_stride + (size_t)next_open;
                        double *row = next + next_state * n_keep;
                        const size_t back_off = (size_t)u * state_keep + next_state * n_keep;
                        uint8_t *role_row = back_role + back_off;
                        uint8_t *rank_row = back_rank + back_off;
                        size_t insert = 0;
                        while (insert < n_keep && value >= row[insert]) ++insert;
                        if (insert >= n_keep) continue;
                        for (size_t k = n_keep - 1u; k > insert; --k) {
                            row[k] = row[k - 1u];
                            role_row[k] = role_row[k - 1u];
                            rank_row[k] = rank_row[k - 1u];
                        }
                        row[insert] = value;
                        role_row[insert] = role;
                        rank_row[insert] = (uint8_t)previous_rank;
                    }
                }
            }
        }
        double *swap = prev; prev = next; next = swap;
    }
    const size_t target = (size_t)n_closed * open_stride + (size_t)n_open;
    int32_t rc = isfinite(prev[target * n_keep + (size_t)candidate_rank]) ? AIM_OK : AIM_ERR_UNSUPPORTED;
    int32_t closed = n_closed, open = n_open;
    size_t current_rank = (size_t)candidate_rank;
    if (rc == AIM_OK) {
        for (int32_t u = n_unit; u-- > 0;) {
            const size_t state = (size_t)closed * open_stride + (size_t)open;
            const size_t back = (size_t)u * state_keep + state * n_keep + current_rank;
            const uint8_t role = back_role[back];
            const int32_t d = unit_start[u + 1] - unit_start[u];
            role_out[u] = role;
            current_rank = back_rank[back];
            if (role == 1u) closed -= d;
            else if (role == 2u) open -= d;
        }
        if (closed != 0 || open != 0) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        int32_t k = 0;
        for (int32_t u = 0; u < n_unit; ++u) if (role_out[u] == 1u)
            for (int32_t i = unit_start[u]; i < unit_start[u + 1]; ++i) perm[k++] = i;
        if (k != n_closed) rc = AIM_ERR_PRECISION;
        for (int32_t u = 0; u < n_unit && rc == AIM_OK; ++u) if (role_out[u] == 2u)
            for (int32_t i = unit_start[u]; i < unit_start[u + 1]; ++i) perm[k++] = i;
        if (rc == AIM_OK && k != n_closed + n_open) rc = AIM_ERR_PRECISION;
        for (int32_t u = 0; u < n_unit && rc == AIM_OK; ++u) if (role_out[u] == 0u)
            for (int32_t i = unit_start[u]; i < unit_start[u + 1]; ++i) perm[k++] = i;
        if (rc == AIM_OK && k != m) rc = AIM_ERR_PRECISION;
        if (energy_out) *energy_out = prev[target * n_keep + (size_t)candidate_rank];
    }
    free(prev); free(next); free(back_role); free(back_rank);
    return rc;
}

/* The dense scratch of the symmetry-preserving orbital tangent: the projector of the rotations on the invariant ones, its
 * eigenvectors and the orthonormal basis of the invariant subspace, three nrot x nrot arrays of doubles (24 nrot^2 bytes, nrot the
 * occupied-virtual rotation pairs of the determinant). The limit is 1 GiB, nrot up to 6688 (C20 in STO-3G has 2400 rotations, C60
 * in STO-3G 21600); a larger tangent is refused by name, AIM_ERR_RANGE, with the rotations and the bytes in the report
 * (rohf_target_tangent_rotations, rohf_target_tangent_bytes). Until 1.1.1 the count was capped at 512 whatever the memory, which
 * refused every full-group target above it and hid the physics of an open shell (CONVENTIONS.md, Section 9, the open-shell C20
 * item). The only entry that reaches it is the full-group target, closed shell and ROHF, through aim_geometry_scf_newton with
 * whole levels (the core-H start and the effective-Fock restarts): the lowest-state route of the public entry points is the
 * driver aim_wfn_scf_shells_field, which never builds the tangent. */
#define AIM_SCF_TANGENT_SCRATCH_BYTES ((size_t)1u << 30)

/* Build the exact full-group invariant subspace of the nonredundant orbital
 * rotation tangent. Finite groups use their verified operation average on the
 * exterior-square rotation representation. Linear molecules use the exact
 * continuous axial labels and never the finite operation sampler. Q is stored
 * row-major [nrot][nrot], with its first n_invariant columns orthonormal. */
static int32_t aim_scf_group_tangent_basis(
    const aim_wfn *basis, const aim_ints_sym *sym, int axial_exact,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *S, const double *H, const double *C_ao_major,
    const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    double **Q_out, int32_t *n_invariant_out)
{
    if (Q_out) *Q_out = NULL;
    if (n_invariant_out) *n_invariant_out = 0;
    const int32_t n_occ = n_closed + n_open;
    if (!basis || !sym || !S || !H || !C_ao_major || !pair_p || !pair_q ||
        !Q_out || !n_invariant_out || nao < 1 || m < 1 || nrot < 1 ||
        n_closed < 0 || n_open < 0 || n_occ > m || aim_ints_sym_n_ops(sym) <= 1)
        return AIM_ERR_ARG;
    if ((size_t)nrot > SIZE_MAX / (size_t)nrot / sizeof(double) ||
        (size_t)m > SIZE_MAX / (size_t)m / sizeof(double) ||
        (size_t)nao > SIZE_MAX / (size_t)m / sizeof(double)) return AIM_ERR_RANGE;
    if (24.0 * (double)nrot * (double)nrot > (double)AIM_SCF_TANGENT_SCRATCH_BYTES) return AIM_ERR_RANGE;
    const size_t mm = (size_t)m * (size_t)m;
    double *Q = (double *)calloc((size_t)nrot * (size_t)nrot, sizeof(double));
    if (!Q) return AIM_ERR_NOMEM;
    int32_t n_invariant = 0;
    int32_t rc = AIM_OK;
    if (axial_exact) {
        if ((size_t)m > SIZE_MAX / (5u * sizeof(int32_t))) { free(Q); return AIM_ERR_RANGE; }
        double *C_mo = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
        int32_t *space = (int32_t *)calloc((size_t)m, sizeof(int32_t));
        if (!C_mo || !space) { free(C_mo); free(space); free(Q); return AIM_ERR_NOMEM; }
        for (int32_t p = 0; p < m; ++p) {
            for (int32_t mu = 0; mu < nao; ++mu)
                C_mo[(size_t)p * (size_t)nao + (size_t)mu] = C_ao_major[(size_t)mu * (size_t)m + (size_t)p];
            space[p] = (p < n_closed) ? 0 : (p < n_occ) ? 1 : 2;
        }
        aim_axial_orbitals *plan = NULL;
        rc = aim_axial_orbitals_create(basis, S, H, m, C_mo, space, 1e-7, &plan);
        if (rc == AIM_OK && plan) {
            int32_t *unit_first = (int32_t *)malloc((size_t)m * sizeof(int32_t));
            int32_t *unit_partner = (int32_t *)malloc((size_t)m * sizeof(int32_t));
            int32_t *unit_class = (int32_t *)malloc((size_t)m * sizeof(int32_t));
            int32_t *unit_lambda = (int32_t *)malloc((size_t)m * sizeof(int32_t));
            int32_t *unit_parity = (int32_t *)malloc((size_t)m * sizeof(int32_t));
            int32_t *unit_reflection = (int32_t *)malloc((size_t)m * sizeof(int32_t));
            double *Krot = (double *)calloc(mm, sizeof(double));
            double *v = (double *)calloc((size_t)nrot, sizeof(double));
            if (!unit_first || !unit_partner || !unit_class || !unit_lambda || !unit_parity ||
                !unit_reflection || !Krot || !v) rc = AIM_ERR_NOMEM;
            int32_t n_unit = 0;
            for (int32_t i = 0; i < m && rc == AIM_OK; ++i) {
                const int32_t partner = plan->partner[i];
                if (partner < i) continue;
                if (partner < 0 || partner >= m || plan->space[i] != plan->space[partner]) { rc = AIM_ERR_PRECISION; break; }
                if (n_unit >= m) { rc = AIM_ERR_RANGE; break; }
                unit_first[n_unit] = i;
                unit_partner[n_unit] = partner;
                unit_class[n_unit] = plan->space[i];
                unit_lambda[n_unit] = plan->lambda[i];
                unit_parity[n_unit] = plan->parity[i];
                unit_reflection[n_unit] = plan->reflection[i];
                ++n_unit;
            }
            for (int32_t a = 0; a < n_unit && rc == AIM_OK; ++a) {
                const int32_t da = (unit_partner[a] == unit_first[a]) ? 1 : 2;
                for (int32_t b = a + 1; b < n_unit && rc == AIM_OK; ++b) {
                    const int32_t db = (unit_partner[b] == unit_first[b]) ? 1 : 2;
                    if (unit_class[a] == unit_class[b] || da != db || unit_lambda[a] != unit_lambda[b] ||
                        unit_parity[a] != unit_parity[b] ||
                        (unit_lambda[a] == 0 && unit_reflection[a] != unit_reflection[b])) continue;
                    memset(Krot, 0, mm * sizeof(double));
                    const int32_t ca[2] = {unit_first[a], unit_partner[a]};
                    const int32_t cb[2] = {unit_first[b], unit_partner[b]};
                    for (int32_t i = 0; i < m; ++i) {
                        for (int32_t j = 0; j < m; ++j) {
                            double x = 0.0, y = 0.0;
                            for (int32_t t = 0; t < da; ++t)
                                x += plan->Q[(size_t)i * (size_t)m + (size_t)ca[t]] *
                                     plan->Q[(size_t)j * (size_t)m + (size_t)cb[t]];
                            for (int32_t t = 0; t < da; ++t)
                                y += plan->Q[(size_t)i * (size_t)m + (size_t)cb[t]] *
                                     plan->Q[(size_t)j * (size_t)m + (size_t)ca[t]];
                            Krot[(size_t)i * (size_t)m + (size_t)j] = x - y;
                        }
                    }
                    memset(v, 0, (size_t)nrot * sizeof(double));
                    for (int32_t k = 0; k < nrot; ++k)
                        v[k] = Krot[(size_t)pair_p[k] * (size_t)m + (size_t)pair_q[k]];
                    for (int32_t j = 0; j < n_invariant; ++j) {
                        double dot = 0.0;
                        for (int32_t k = 0; k < nrot; ++k) dot += Q[(size_t)k * (size_t)nrot + (size_t)j] * v[k];
                        for (int32_t k = 0; k < nrot; ++k) v[k] -= dot * Q[(size_t)k * (size_t)nrot + (size_t)j];
                    }
                    double norm2 = 0.0;
                    for (int32_t k = 0; k < nrot; ++k) norm2 += v[k] * v[k];
                    if (norm2 > 1e-16) {
                        if (n_invariant >= nrot) { rc = AIM_ERR_PRECISION; break; }
                        const double inv_norm = 1.0 / sqrt(norm2);
                        for (int32_t k = 0; k < nrot; ++k)
                            Q[(size_t)k * (size_t)nrot + (size_t)n_invariant] = v[k] * inv_norm;
                        ++n_invariant;
                    }
                }
            }
            free(unit_first); free(unit_partner); free(unit_class); free(unit_lambda);
            free(unit_parity); free(unit_reflection); free(Krot); free(v);
        }
        aim_axial_orbitals_destroy(plan);
        free(C_mo); free(space);
    } else {
        const int32_t n_ops = aim_ints_sym_n_ops(sym);
        if ((size_t)n_ops > SIZE_MAX / (size_t)m / (size_t)m / sizeof(double)) {
            free(Q);
            return AIM_ERR_UNSUPPORTED;
        }
        const size_t nm = (size_t)m * (size_t)nao;
        double *C_mo = (double *)malloc(nm * sizeof(double));
        double *Cimage = (double *)malloc(nm * sizeof(double));
        double *SC = (double *)malloc(nm * sizeof(double));
        double *Uop = (double *)malloc(mm * sizeof(double));
        double *P = (double *)calloc((size_t)nrot * (size_t)nrot, sizeof(double));
        if (!C_mo || !Cimage || !SC || !Uop || !P) {
            free(C_mo); free(Cimage); free(SC); free(Uop); free(P); free(Q);
            return AIM_ERR_NOMEM;
        }
        for (int32_t p = 0; p < m; ++p)
            for (int32_t mu = 0; mu < nao; ++mu)
                C_mo[(size_t)p * (size_t)nao + (size_t)mu] = C_ao_major[(size_t)mu * (size_t)m + (size_t)p];
        rc = aim_dgemm(0, 0, m, nao, nao, 1.0, C_mo, S, 0.0, SC);
        double op_weight = 1.0 / (double)n_ops;
        for (int32_t g = 0; g < n_ops && rc == AIM_OK; ++g) {
            rc = aim_ints_sym_ao_image(sym, g, m, C_mo, Cimage);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, nao, 1.0, SC, Cimage, 0.0, Uop);
            double defect = 0.0;
            if (rc == AIM_OK) {
                for (int32_t i = 0; i < m; ++i) {
                    for (int32_t j = 0; j < m; ++j) {
                        double dot = 0.0;
                        for (int32_t k = 0; k < m; ++k)
                            dot += Uop[(size_t)k * (size_t)m + (size_t)i] * Uop[(size_t)k * (size_t)m + (size_t)j];
                        defect = fmax(defect, fabs(dot - (i == j ? 1.0 : 0.0)));
                        const int32_t ci = (i < n_closed) ? 0 : (i < n_occ) ? 1 : 2;
                        const int32_t cj = (j < n_closed) ? 0 : (j < n_occ) ? 1 : 2;
                        if (ci != cj) defect = fmax(defect, fabs(Uop[(size_t)i * (size_t)m + (size_t)j]));
                    }
                }
                if (defect > AIM_NATIVE_SCF_DENSITY_TOL) rc = AIM_ERR_UNSUPPORTED;
            }
            for (int32_t k = 0; k < nrot && rc == AIM_OK; ++k) {
                const int32_t p = pair_p[k], q = pair_q[k];
                for (int32_t j = 0; j < nrot; ++j) {
                    const int32_t a = pair_p[j], b = pair_q[j];
                    const double coefficient = Uop[(size_t)a * (size_t)m + (size_t)p] *
                                               Uop[(size_t)b * (size_t)m + (size_t)q] -
                                               Uop[(size_t)b * (size_t)m + (size_t)p] *
                                               Uop[(size_t)a * (size_t)m + (size_t)q];
                    P[(size_t)k * (size_t)nrot + (size_t)j] += op_weight * coefficient;
                }
            }
        }
        double *eval = NULL, *V = NULL;
        if (rc == AIM_OK) {
            eval = (double *)malloc((size_t)nrot * sizeof(double));
            V = (double *)malloc((size_t)nrot * (size_t)nrot * sizeof(double));
            if (!eval || !V) rc = AIM_ERR_NOMEM;
        }
        if (rc == AIM_OK) {
            double scale = 1.0, defect = 0.0;
            for (int32_t i = 0; i < nrot; ++i) {
                for (int32_t j = i; j < nrot; ++j) {
                    const double a = P[(size_t)i * (size_t)nrot + (size_t)j];
                    const double b = P[(size_t)j * (size_t)nrot + (size_t)i];
                    scale = fmax(scale, fabs(a));
                    const double avg = 0.5 * (a + b);
                    P[(size_t)i * (size_t)nrot + (size_t)j] = avg;
                    P[(size_t)j * (size_t)nrot + (size_t)i] = avg;
                }
            }
            /* P is a projector: P P = P, by one product (the array of the eigenvectors is its scratch) */
            rc = aim_dgemm(0, 0, nrot, nrot, nrot, 1.0, P, P, 0.0, V);
            if (rc == AIM_OK) {
                const size_t n_elem = (size_t)nrot * (size_t)nrot;
                for (size_t k = 0; k < n_elem; ++k) defect = fmax(defect, fabs(V[k] - P[k]));
                if (defect > 1e-7 * scale) rc = AIM_ERR_PRECISION;
            }
        }
        if (rc == AIM_OK) {
            rc = aim_dsyev(nrot, P, eval, V);
            if (rc == AIM_OK) {
                for (int32_t j = 0; j < nrot; ++j) {
                    if (eval[j] > 0.5) {
                        if (fabs(eval[j] - 1.0) > 1e-6) { rc = AIM_ERR_PRECISION; break; }
                        for (int32_t i = 0; i < nrot; ++i)
                            Q[(size_t)i * (size_t)nrot + (size_t)n_invariant] = V[(size_t)i * (size_t)nrot + (size_t)j];
                        ++n_invariant;
                    } else if (fabs(eval[j]) > 1e-6) {
                        rc = AIM_ERR_PRECISION;
                        break;
                    }
                }
            }
        }
        free(eval); free(V);
        free(C_mo); free(Cimage); free(SC); free(Uop); free(P);
    }
    if (rc != AIM_OK) { free(Q); return rc; }
    *Q_out = Q;
    *n_invariant_out = n_invariant;
    return AIM_OK;
}

static void aim_scf_apply_perm(int32_t m, const int32_t *perm, double *ev, double *U)
{
    double *ev2 = (double *)malloc((size_t)m * sizeof(double));
    double *U2 = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    if (ev2 && U2) {
        for (int32_t j = 0; j < m; ++j) {
            ev2[j] = ev[perm[j]];
            for (int32_t r = 0; r < m; ++r) U2[(size_t)r * (size_t)m + (size_t)j] = U[(size_t)r * (size_t)m + (size_t)perm[j]];
        }
        memcpy(ev, ev2, (size_t)m * sizeof(double));
        memcpy(U, U2, (size_t)m * (size_t)m * sizeof(double));
    }
    free(ev2); free(U2);
}

/* The whole-level occupation of an iteration of the symmetric configuration. The set of levels whose orbitals overlap most with the
 * occupied space of the orbitals C of the iteration (maximum overlap; none at the guess) keeps the configuration from one iteration
 * to the next, which the set of the lowest energies does not when two configurations are close; it is left for the set of the lowest
 * energies when that is lower by more than AIM_SCF_KEEP_TOL in the sum of the eigenvalues. With a forced level, the orbitals that
 * lie in it (the weight of their projection on the level) are occupied or empty, whatever their energies. C [nao x m] holds the
 * orbitals of the iteration in columns, the occupied ones first (NULL: the guess); X U are the new ones. */
#define AIM_SCF_KEEP_TOL 1e-3
#define AIM_SCF_FORCE_ENERGY 1e3

static void aim_scf_whole_level_choose(int32_t nao, int32_t m, int32_t n_occ, const double *X, const double *S, const double *C,
                                       const aim_scf_force *force, double *ev, double *U)
{
    if (n_occ <= 0 || n_occ >= m) return;
    double *Cn = (double *)malloc((size_t)nao * (size_t)m * sizeof(double));
    double *SCn = (double *)malloc((size_t)nao * (size_t)m * sizeof(double));
    double *Co = C ? (double *)malloc((size_t)nao * (size_t)n_occ * sizeof(double)) : NULL;
    double *O = C ? (double *)malloc((size_t)n_occ * (size_t)m * sizeof(double)) : NULL;
    double *Wf = (force && force->V) ? (double *)malloc((size_t)force->d * (size_t)m * sizeof(double)) : NULL;
    double *obj_a = (double *)calloc((size_t)m, sizeof(double));
    double *obj_b = (double *)calloc((size_t)m, sizeof(double));
    int32_t *perm_a = (int32_t *)calloc((size_t)m, sizeof(int32_t));
    int32_t *perm_b = (int32_t *)calloc((size_t)m, sizeof(int32_t));
    int ok = Cn && SCn && obj_a && obj_b && perm_a && perm_b && (!C || (Co && O)) && (!(force && force->V) || Wf);
    if (ok) {
        ok = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, Cn) == AIM_OK && aim_dgemm(0, 0, nao, m, nao, 1.0, S, Cn, 0.0, SCn) == AIM_OK;
    }
    if (ok && C) {
        for (int32_t mu = 0; mu < nao; ++mu)
            for (int32_t i = 0; i < n_occ; ++i) Co[(size_t)mu * (size_t)n_occ + (size_t)i] = C[(size_t)mu * (size_t)m + (size_t)i];
        ok = aim_dgemm(1, 0, n_occ, m, nao, 1.0, Co, SCn, 0.0, O) == AIM_OK;
    }
    if (ok && Wf) ok = aim_dgemm(1, 0, force->d, m, nao, 1.0, force->V, SCn, 0.0, Wf) == AIM_OK;
    if (ok) {
        /* the level of the iteration that holds the forced one: the degenerate level of the Fock eigenvalues with the largest weight of
         * the projection on it (the orbitals of the shell and the ones of the same symmetry that mix with them, which are other
         * levels, are not forced) */
        int32_t force_lo = 0, force_hi = 0;
        if (Wf) {
            double best_w = -1.0;
            int32_t lo = 0;
            while (lo < m) {
                int32_t hi = lo + 1;
                while (hi < m && ev[hi] - ev[hi - 1] <= AIM_SCF_DEGENERACY_TOL) ++hi;
                double w = 0.0;
                for (int32_t k = lo; k < hi; ++k)
                    for (int32_t j = 0; j < force->d; ++j) w += Wf[(size_t)j * (size_t)m + (size_t)k] * Wf[(size_t)j * (size_t)m + (size_t)k];
                if (w > best_w) { best_w = w; force_lo = lo; force_hi = hi; }
                lo = hi;
            }
        }
        for (int32_t k = 0; k < m; ++k) {
            double keep = 0.0;
            if (C) for (int32_t i = 0; i < n_occ; ++i) keep += O[(size_t)i * (size_t)m + (size_t)k] * O[(size_t)i * (size_t)m + (size_t)k];
            const double pull = (Wf && k >= force_lo && k < force_hi) ? -(double)force->sign * AIM_SCF_FORCE_ENERGY : 0.0;
            obj_a[k] = -keep + 1e-9 * ev[k] + pull;
            obj_b[k] = ev[k] + pull;
        }
        double sum_a = 0.0, sum_b = 0.0;
        const int ok_b = aim_scf_whole_level_pick(m, n_occ, ev, obj_b, perm_b, &sum_b);
        const int ok_a = C ? aim_scf_whole_level_pick(m, n_occ, ev, obj_a, perm_a, &sum_a) : 0;
        if (ok_a && ok_b) {
            /* compare the two sets by the objective of the energies, which carries the forced level */
            double ea = 0.0, eb = 0.0;
            for (int32_t t = 0; t < n_occ; ++t) { ea += obj_b[perm_a[t]]; eb += obj_b[perm_b[t]]; }
            aim_scf_apply_perm(m, (ea - eb > AIM_SCF_KEEP_TOL) ? perm_b : perm_a, ev, U);
        } else if (ok_b) {
            aim_scf_apply_perm(m, perm_b, ev, U);
        }
        (void)sum_a; (void)sum_b;
    }
    free(Cn); free(SCn); free(Co); free(O); free(Wf); free(obj_a); free(obj_b); free(perm_a); free(perm_b);
}

/* The members of each degenerate level of the guess (ev0 ascending, C0 [nao x m] the guess orbitals in columns), and how alike the
 * density D (the density of one spin, [nao x nao]) occupies them. */
static int32_t aim_scf_split_analysis(int32_t nao, int32_t m, const double *S, const double *D, const double *ev0, const double *C0,
                                      aim_scf_quality *q)
{
    int32_t i = 0;
    while (i < m) {
        int32_t j = i + 1;
        while (j < m && fabs(ev0[j] - ev0[j - 1]) <= AIM_SCF_LEVEL_TOL * fmax(1.0, fabs(ev0[j]))) ++j;
        const int32_t d = j - i;
        if (d >= 2) {
            double *V = (double *)malloc((size_t)nao * (size_t)d * sizeof(double));
            double *SV = (double *)malloc((size_t)nao * (size_t)d * sizeof(double));
            double *T = (double *)malloc((size_t)nao * (size_t)d * sizeof(double));
            double *B = (double *)malloc((size_t)d * (size_t)d * sizeof(double));
            double *w = (double *)malloc((size_t)d * sizeof(double));
            double *Q = (double *)malloc((size_t)d * (size_t)d * sizeof(double));
            int32_t rc = (V && SV && T && B && w && Q) ? AIM_OK : AIM_ERR_NOMEM;
            if (rc == AIM_OK) {
                for (int32_t mu = 0; mu < nao; ++mu)
                    for (int32_t k = 0; k < d; ++k) V[(size_t)mu * (size_t)d + (size_t)k] = C0[(size_t)mu * (size_t)m + (size_t)(i + k)];
                rc = aim_dgemm(0, 0, nao, d, nao, 1.0, S, V, 0.0, SV);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, d, nao, 1.0, D, SV, 0.0, T);
                if (rc == AIM_OK) rc = aim_dgemm(1, 0, d, d, nao, 1.0, SV, T, 0.0, B);
                if (rc == AIM_OK) rc = aim_dsyev(d, B, w, Q);
            }
            if (rc == AIM_OK) {
                const double spread = w[d - 1] - w[0];
                if (spread > AIM_SCF_SPLIT_TOL) {
                    ++q->n_split;
                    if (spread > q->split_spread) {
                        double sum = 0.0;
                        for (int32_t k = 0; k < d; ++k) sum += w[k];
                        q->split_spread = spread;
                        q->split_energy = ev0[i];
                        q->split_members = d;
                        q->split_occupied = (int32_t)llround(sum);
                        free(q->split_V);
                        q->split_V = (double *)malloc((size_t)nao * (size_t)d * sizeof(double));
                        if (q->split_V) memcpy(q->split_V, V, (size_t)nao * (size_t)d * sizeof(double));
                    }
                }
            }
            free(V); free(SV); free(T); free(B); free(w); free(Q);
            if (rc == AIM_ERR_NOMEM) return rc;
        }
        i = j;
    }
    return AIM_OK;
}

/* RHF / ROHF (Roothaan effective Fock operator) with a matrix-free analytic Newton Hessian. ints may be NULL for one electron.
 * C_out[nao * nao] holds the orbitals in columns, occupied first; e_out is the electronic energy. Every trial is an
 * orthogonal Cayley rotation in the nonredundant occupation-changing tangent space. The shared trust solver sees
 * whitened Euclidean coordinates and an exact symmetric Hessian-vector product, including exponential-chart curvature.
 * C_initial (nullable) is the start: a PACKED row-major [nao x n_initial] matrix with the leading dimension n_initial
 * (orbitals in columns, occupied first; n_initial is the number of occupied orbitals or the retained overlap rank). It is not
 * the layout of C_out, whose leading dimension is nao: a caller that restarts from an earlier C_out repacks its first
 * n_initial columns (aim_scf_pack_start), as the legacy-orbital restart of the LOWEST route does and the effective-Fock start
 * returns. */
static int32_t aim_scf_rohf_density_certificate(
    const aim_wfn *basis, const aim_ints_sym *sym, int axial_exact, int32_t nao, int32_t m,
    const double *S, const double *H,
    int32_t n_closed, int32_t n_open, const double *C_ao_major,
    double *alpha_defect_out, double *beta_defect_out);

static double aim_scf_hf_energy_contraction_abs_terms(
    int32_t n_dm, size_t nn, const double *D, const double *H, const double *Fa, const double *Fb)
{
    if ((n_dm != 1 && n_dm != 2) || nn == 0 || !D || !H || !Fa || !Fb) return NAN;
    long double sum = 0.0L;
    for (size_t ij = 0; ij < nn; ++ij) {
        if (n_dm == 1) {
            sum += fabsl((long double)D[ij] * (long double)H[ij]);
            sum += fabsl((long double)D[ij] * (long double)Fa[ij]);
        } else {
            sum += 0.5L * fabsl((long double)D[ij] * (long double)H[ij]);
            sum += 0.5L * fabsl((long double)D[ij] * (long double)Fa[ij]);
            sum += 0.5L * fabsl((long double)D[nn + ij] * (long double)H[ij]);
            sum += 0.5L * fabsl((long double)D[nn + ij] * (long double)Fb[ij]);
        }
    }
    /* Bound the long-double products/sum as well, then round the result upward to binary64. */
    const long double operations = (n_dm == 1 ? 4.0L : 8.0L) * (long double)nn + 2.0L;
    const long double neps = operations * (long double)LDBL_EPSILON;
    if (!(neps < 0.25L) || !isfinite(sum)) return INFINITY;
    const long double upper = sum / (1.0L - 2.0L * neps);
    if (!(upper >= 0.0L) || upper > (long double)DBL_MAX) return INFINITY;
    double result = (double)upper;
    if ((long double)result < upper) result = nextafter(result, INFINITY);
    return result;
}

/* This envelope covers final double dot products and their additions. It does not claim a
 * universal bound for integral recurrence or J/K construction error. */
static double aim_scf_hf_energy_dot_roundoff(size_t nn, double sum_abs, double energy)
{
    /* Each dot has rounded products and rounded accumulation; allow both for every term. */
    const double operations = 2.0 * (double)nn + 4.0;
    const double neps = operations * DBL_EPSILON;
    const double gamma = neps < 0.5 ? neps / (1.0 - neps) : INFINITY;
    const double bound = gamma * sum_abs + 4.0 * DBL_EPSILON * (sum_abs + fabs(energy));
    return isfinite(bound) ? nextafter(bound, INFINITY) : INFINITY;
}

int32_t aim_scf_hf_trial_delta_accept(
    size_t nn, double base_energy, double trial_energy,
    double base_abs_terms, double trial_abs_terms,
    double stable_energy_change, double predicted_reduction, int direct_comparable,
    int32_t *accepted_out, double *direct_roundoff_out, double *ratio_out)
{
    if (nn == 0 || (direct_comparable != 0 && direct_comparable != 1) ||
        !accepted_out || !direct_roundoff_out || !ratio_out)
        return AIM_ERR_ARG;
    if (!isfinite(base_energy) || !isfinite(trial_energy) ||
        !(base_abs_terms >= 0.0) || !(trial_abs_terms >= 0.0) ||
        !isfinite(base_abs_terms) || !isfinite(trial_abs_terms) || !isfinite(stable_energy_change) ||
        !isfinite(predicted_reduction))
        return AIM_ERR_PRECISION;
    const double base_bound = aim_scf_hf_energy_dot_roundoff(nn, base_abs_terms, base_energy);
    const double trial_bound = aim_scf_hf_energy_dot_roundoff(nn, trial_abs_terms, trial_energy);
    const double direct_roundoff = base_bound + trial_bound;
    const double actual_reduction = base_energy - trial_energy;
    const double ratio = -stable_energy_change / predicted_reduction;
    if (!isfinite(direct_roundoff) || !isfinite(actual_reduction) || !isfinite(ratio))
        return AIM_ERR_PRECISION;
    const double disagreement = fabs(actual_reduction + stable_energy_change);
    const int sign_conflict =
        (actual_reduction > 0.0 && stable_energy_change > 0.0) ||
        (actual_reduction < 0.0 && stable_energy_change < 0.0);
    const int resolved_conflict = direct_comparable && sign_conflict && disagreement > direct_roundoff;
    *accepted_out = (ratio > 0.1 && stable_energy_change < 0.0 && !resolved_conflict) ? 1 : 0;
    *direct_roundoff_out = direct_roundoff;
    *ratio_out = ratio;
    return AIM_OK;
}

static int32_t aim_scf_hf_chart_density_increment_ao(
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Ctrial, const double *delta_rotation, const double *Dbase,
    double *delta_pa_ao, double *delta_pb_ao, double *chart_defect_out)
{
    if (!C || !Ctrial || !delta_rotation || !Dbase || !delta_pa_ao || !delta_pb_ao ||
        !chart_defect_out || nao < 1 || m < 1 || m > nao ||
        n_closed < 0 || n_open < 0 || n_closed > m || n_open > m - n_closed) return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao) return AIM_ERR_RANGE;
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t nm = (size_t)nao * (size_t)m;
    const size_t max_doubles = SIZE_MAX / sizeof(double);
    if (mm > max_doubles / 2u || nm > max_doubles - 2u * mm) return AIM_ERR_RANGE;
    double *work = (double *)calloc(2u * mm + nm, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *delta_pa_mo = work;
    double *delta_pb_mo = work + mm;
    double *tmp = work + 2u * mm;
    const int32_t n_alpha = n_closed + n_open;
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < m; ++j) {
            double a = (j < n_alpha) ? delta_rotation[(size_t)i * (size_t)m + (size_t)j] : 0.0;
            if (i < n_alpha) a += delta_rotation[(size_t)j * (size_t)m + (size_t)i];
            for (int32_t k = 0; k < n_alpha; ++k)
                a += delta_rotation[(size_t)i * (size_t)m + (size_t)k] *
                     delta_rotation[(size_t)j * (size_t)m + (size_t)k];
            delta_pa_mo[(size_t)i * (size_t)m + (size_t)j] = a;
            double b = (j < n_closed) ? delta_rotation[(size_t)i * (size_t)m + (size_t)j] : 0.0;
            if (i < n_closed) b += delta_rotation[(size_t)j * (size_t)m + (size_t)i];
            for (int32_t k = 0; k < n_closed; ++k)
                b += delta_rotation[(size_t)i * (size_t)m + (size_t)k] *
                     delta_rotation[(size_t)j * (size_t)m + (size_t)k];
            delta_pb_mo[(size_t)i * (size_t)m + (size_t)j] = b;
        }
    }
    int32_t rc = aim_dgemm(0, 0, nao, m, m, 1.0, C, delta_pa_mo, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, nao, m, 1.0, tmp, C, 0.0, delta_pa_ao);
    if (rc == AIM_OK && n_open > 0) rc = aim_dgemm(0, 0, nao, m, m, 1.0, C, delta_pb_mo, 0.0, tmp);
    if (rc == AIM_OK && n_open > 0) rc = aim_dgemm(0, 1, nao, nao, m, 1.0, tmp, C, 0.0, delta_pb_ao);
    if (rc == AIM_OK && n_open == 0) memset(delta_pb_ao, 0, (size_t)nao * (size_t)nao * sizeof(double));
    if (rc == AIM_OK) {
        double defect = 0.0, scale = 1.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int32_t nu = 0; nu < nao; ++nu) {
                const size_t ij = (size_t)mu * (size_t)nao + (size_t)nu;
                double trial_a = 0.0, trial_b = 0.0;
                for (int32_t p = 0; p < n_alpha; ++p)
                    trial_a += Ctrial[(size_t)mu * (size_t)m + (size_t)p] *
                               Ctrial[(size_t)nu * (size_t)m + (size_t)p];
                defect = fmax(defect, fabs((trial_a - Dbase[ij]) - delta_pa_ao[ij]));
                scale = fmax(scale, fmax(fabs(trial_a), fabs(Dbase[ij])));
                if (n_open > 0) {
                    for (int32_t p = 0; p < n_closed; ++p)
                        trial_b += Ctrial[(size_t)mu * (size_t)m + (size_t)p] *
                                   Ctrial[(size_t)nu * (size_t)m + (size_t)p];
                    defect = fmax(defect, fabs((trial_b - Dbase[nn + ij]) - delta_pb_ao[ij]));
                    scale = fmax(scale, fmax(fabs(trial_b), fabs(Dbase[nn + ij])));
                }
            }
        }
        *chart_defect_out = defect;
        if (defect > 64.0 * DBL_EPSILON * (double)(m + 1) * scale) rc = AIM_ERR_PRECISION;
    }
    free(work);
    return rc;
}

static int32_t aim_scf_hf_c1_base_fock(
    aim_ctx *ctx, const aim_ints *ints, aim_scf_sym_report *rep, int32_t nao, int32_t n_open,
    const double *D, const double *H, double *Fa, double *Fb)
{
    if (!ints || !rep || !D || !H || !Fa || !Fb || nao < 1 || n_open < 0) return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    const int32_t n_dm = (n_open > 0) ? 2 : 1;
    if (nn > SIZE_MAX / (2u * (size_t)n_dm * sizeof(double))) return AIM_ERR_RANGE;
    double *work = (double *)calloc(2u * (size_t)n_dm * nn, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *J = work;
    double *K = work + (size_t)n_dm * nn;
    aim_ints_stats stats;
    memset(&stats, 0, sizeof(stats));
    ++rep->n_builds;
    int32_t rc = aim_ints_jk(ctx, ints, n_dm, D, 0.0, J, K, &stats);
    if (rc == AIM_OK) {
        rep->quartets_computed += stats.n_quartets - stats.n_screened;
        rep->quartets_equivalent += stats.n_quartets - stats.n_screened;
        for (size_t ij = 0; ij < nn; ++ij) {
            if (n_dm == 1) {
                Fa[ij] = H[ij] + 2.0 * J[ij] - K[ij];
                Fb[ij] = Fa[ij];
            } else {
                Fa[ij] = H[ij] + J[ij] + J[nn + ij] - K[ij];
                Fb[ij] = H[ij] + J[ij] + J[nn + ij] - K[nn + ij];
            }
        }
    }
    free(work);
    return rc;
}

static int32_t aim_scf_hf_ao_chart_energy_change(
    aim_ctx *ctx, const aim_ints *ints, aim_scf_sym_report *rep,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *Dbase, const double *H, const double *C, const double *Ctrial,
    const double *delta_rotation, double *delta_energy_out, double *chart_defect_out)
{
    if (!Dbase || !H || !C || !Ctrial || !delta_rotation || !delta_energy_out ||
        !chart_defect_out || nao < 1 || m < 1) return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    if (nn > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;
    double *work = (double *)calloc(4u * nn, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *delta_pa = work;
    double *delta_pb = delta_pa + nn;
    double *Fa = work + 2u * nn;
    double *Fb = Fa + nn;
    int32_t rc = aim_scf_hf_chart_density_increment_ao(
        nao, m, n_closed, n_open,
        C, Ctrial, delta_rotation, Dbase, delta_pa, delta_pb, chart_defect_out);
    if (rc == AIM_OK) rc = aim_scf_hf_c1_base_fock(ctx, ints, rep, nao, n_open, Dbase, H, Fa, Fb);
    if (rc == AIM_OK)
        rc = aim_scf_hf_energy_change_ao(
            ctx, ints, nao, n_closed, n_open, delta_pa, delta_pb, Fa, Fb, delta_energy_out);
    free(work);
    return rc;
}

/* The largest ratio of the error of the density to the rotation estimate (aim_scf_rotation) that was met: 19 at the benzene iterate
 * whose density was 3.9e-7 from the solution where the estimate read 2.1e-8, the Hessian being softer than the orbital energy
 * differences. */
#define AIM_SCF_ESTIMATE_RESPONSE 20.0

static int aim_geometry_scf_newton(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *rep,
    int32_t nao, int32_t n_closed, int32_t n_open, const double *S, const double *H,
    double initial_radius, int32_t max_iter, double *C_out, double *e_out,
    int whole_levels, const aim_scf_force *force, aim_scf_quality *quality,
    const double *C_initial, int32_t n_initial, aim_scf_solve_report *solve_report,
    const aim_wfn *symmetry_basis, int symmetry_axial, int preserve_seed_identity,
    int *seed_initially_stationary_out, double tolerance_scale)
{
    if (seed_initially_stationary_out) *seed_initially_stationary_out = 0;
    if (solve_report) {
        memset(solve_report, 0, sizeof(*solve_report));
        solve_report->status = AIM_ERR_ARG;
        solve_report->hessian_min_eigenvalue = NAN;
        solve_report->hessian_symmetry_error = NAN;
        solve_report->hvp_linearity_error = NAN;
        solve_report->seed_overlap_defect = NAN;
        solve_report->stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
    }
    if (!S || !H || !C_out || !e_out || nao < 1 || n_closed < 0 || n_open < 0 ||
        (C_initial && n_initial < n_closed + n_open) || (!C_initial && n_initial != 0) ||
        !(initial_radius > 0.0) || !isfinite(initial_radius) || max_iter < 1 ||
        !(tolerance_scale > 0.0) || !(tolerance_scale <= 1.0)) return 0;
    aim_error_detail_clear();
    /* The stopping criteria are those of the declared convergence (AIM_NATIVE_SCF_GRADIENT_TOL, AIM_NATIVE_SCF_DENSITY_TOL); a
     * polish of a state whose orientation about an axis is then fixed asks for a fraction of them. */
    const double gradient_tol = AIM_NATIVE_SCF_GRADIENT_TOL * tolerance_scale;
    const double density_tol = AIM_NATIVE_SCF_DENSITY_TOL * tolerance_scale;
    const int full_group_target = whole_levels == AIM_SCF_WHOLE_LEVELS_ROHF && sym &&
        aim_ints_sym_n_ops(sym) > 1 && symmetry_basis;
    if (full_group_target && rep) ++rep->rohf_target_solver_calls;
    const size_t n = (size_t)nao;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof(double)) return 0;
    const size_t nn = n * n;
    const int32_t n_occ = n_closed + n_open;
    const int32_t n_dm = (n_open > 0) ? 2 : 1;
    if (n_occ > nao || nn > INT32_MAX) return 0;

    double *Us = (double *)calloc(nn, sizeof(double));
    double *X = (double *)calloc(nn, sizeof(double));
    double *U = (double *)calloc(nn, sizeof(double));
    double *Utrial = (double *)calloc(nn, sizeof(double));
    double *C = (double *)calloc(nn, sizeof(double));
    double *Ctrial = (double *)calloc(nn, sizeof(double));
    double *Ccert = (double *)calloc(nn, sizeof(double));
    double *D = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *J = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *K = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *Fa = (double *)calloc(nn, sizeof(double));
    double *Fb = (double *)calloc(nn, sizeof(double));
    double *Fa_mo = (double *)calloc(nn, sizeof(double));
    double *Fb_mo = (double *)calloc(nn, sizeof(double));
    double *Feff = (double *)calloc(nn, sizeof(double));
    double *T1 = (double *)calloc(nn, sizeof(double));
    double *T2 = (double *)calloc(nn, sizeof(double));
    double *occ_rows = (double *)calloc((size_t)n_occ * n, sizeof(double));
    double *evals = (double *)calloc(n, sizeof(double));
    double *sevals = (double *)calloc(n, sizeof(double));
    int32_t *pair_p = NULL, *pair_q = NULL;
    double *gradient = NULL, *step = NULL, *coordinate_scale = NULL, *physical_step = NULL;
    double *delta_rotation = NULL;
    double *gradient_reduced = NULL, *tangent_basis = NULL;
    int32_t ncoord = 0;
    double *ev0 = NULL, *C0 = NULL;
    int32_t nrot = 0;
    int done = 0;
    int32_t rc = AIM_OK;
    const char *failure_stage = "setup";
    double radius = initial_radius;
    double last_gradient_max = NAN, last_energy = NAN, last_trial_energy = NAN;
    double last_actual_reduction = NAN, last_stable_energy_change = NAN;
    double last_step_norm = NAN, last_predicted_reduction = NAN, last_energy_ratio = NAN;
    int32_t last_trust_status = AIM_ERR_ARG;
    int last_trial_accepted = 0;
    int stationary_seed_refused = 0;
    /* The state is declared converged by an estimate of its density error: the orbital gradient and the rotation that the next
     * Roothaan step would make (aim_scf_rotation). The estimate omits the response of the Fock operator to the rotation and reads
     * low where the orbital Hessian is softer than the orbital energy differences (benzene: 2e-8 for an iterate whose density was
     * 4e-7 from the solution). When the criteria first hold, a solve that selects a state takes one Newton step more if the
     * estimate times AIM_SCF_ESTIMATE_RESPONSE is not inside the declared density tolerance, and returns the state that step
     * reaches, whose error is, by the quadratic convergence of the step, the square of the one that the estimate allowed; a step
     * that cannot be taken or is not accepted leaves the state at which the criteria held as the result. A state that the
     * estimate certifies, a polish (a fraction of the declared convergence), a seed whose root is kept and a symmetry-preserving
     * tangent do not confirm. confirm_done is that of the state at which the criteria hold now: it is cleared when they do not. */
    const int confirm_enabled = tolerance_scale >= 1.0 && !preserve_seed_identity && whole_levels == AIM_SCF_WHOLE_LEVELS_NONE;
    int confirm_done = 0;
#if defined(AIM_NATIVE_SCF_DELTA_DIAGNOSTIC)
    int delta_diagnostic_emitted = 0;
#endif
    if (!Us || !X || !U || !Utrial || !C || !Ctrial || !Ccert || !D || !J || !K || !Fa || !Fb ||
        !Fa_mo || !Fb_mo || !Feff || !T1 || !T2 || (n_occ > 0 && !occ_rows) || !evals || !sevals) {
        rc = AIM_ERR_NOMEM;
        goto out;
    }
    if (quality) {
        quality->aufbau_ok = 1;
        quality->aufbau_gap = -INFINITY;
        quality->whole_rohf_pattern = -1;
        quality->stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
        quality->hessian_min_eigenvalue = NAN;
        quality->constrained_stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
        quality->constrained_hessian_min_eigenvalue = NAN;
    }

    /* Canonical orthogonalization retains precisely the overlap range used by the existing basis contract. */
    failure_stage = "overlap eigensolve";
    rc = aim_dsyev(nao, S, sevals, Us);
    if (rc != AIM_OK) goto out;
    const double s_max = (sevals[nao - 1] > 0.0) ? sevals[nao - 1] : 1.0;
    int32_t m = 0;
    for (int32_t i = 0; i < nao; ++i) m += (sevals[i] > 1e-9 * s_max);
    if (m < n_occ || (C_initial && n_initial != n_occ && n_initial != m) ||
        (size_t)m * (size_t)m > INT32_MAX) { rc = AIM_ERR_RANGE; goto out; }
    const size_t mm = (size_t)m * (size_t)m;
    for (int32_t i = 0, k = 0; i < nao; ++i) {
        if (!(sevals[i] > 1e-9 * s_max)) continue;
        for (int32_t mu = 0; mu < nao; ++mu)
            X[(size_t)mu * (size_t)m + (size_t)k] = Us[(size_t)mu * n + (size_t)i] / sqrt(sevals[i]);
        ++k;
    }

    /* The core Hamiltonian supplies the initial point only. It is not used as a convergence algorithm. */
    failure_stage = "core-Hamiltonian eigensolve";
    rc = aim_dgemm(0, 0, nao, m, nao, 1.0, H, X, 0.0, T1);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, X, T1, 0.0, T2);
    if (rc == AIM_OK) rc = aim_dsyev(m, T2, evals, U);
    if (rc == AIM_OK && quality && n_open == 0 && ints) {
        ev0 = (double *)malloc((size_t)m * sizeof(double));
        C0 = (double *)malloc((size_t)nao * (size_t)m * sizeof(double));
        if (!ev0 || !C0) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            memcpy(ev0, evals, (size_t)m * sizeof(double));
            rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C0);
        }
    }
    if (rc == AIM_OK && C_initial && ints) {
        /* Project the seed occupied orbitals into the retained overlap range, orthonormalize only
         * their roundoff-level defects, then complete a deterministic orthonormal virtual basis. */
        rc = aim_dgemm(0, 0, nao, n_initial, nao, 1.0, S, C_initial, 0.0, T1);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, n_initial, nao, 1.0, X, T1, 0.0, T2);
        if (rc == AIM_OK) {
            for (int32_t j = 0; j < n_initial; ++j) {
                double *col = U + (size_t)j;
                for (int32_t r = 0; r < m; ++r) col[(size_t)r * (size_t)m] = T2[(size_t)r * (size_t)n_initial + (size_t)j];
                for (int32_t k = 0; k < j; ++k) {
                    double dot = 0.0;
                    for (int32_t r = 0; r < m; ++r) dot += U[(size_t)r * (size_t)m + (size_t)k] * col[(size_t)r * (size_t)m];
                    for (int32_t r = 0; r < m; ++r) col[(size_t)r * (size_t)m] -= dot * U[(size_t)r * (size_t)m + (size_t)k];
                }
                double norm2 = 0.0;
                for (int32_t r = 0; r < m; ++r) norm2 += col[(size_t)r * (size_t)m] * col[(size_t)r * (size_t)m];
                if (!(norm2 > 1e-16) || !isfinite(norm2)) { rc = AIM_ERR_PRECISION; break; }
                const double inv_norm = 1.0 / sqrt(norm2);
                for (int32_t r = 0; r < m; ++r) col[(size_t)r * (size_t)m] *= inv_norm;
            }
            if (rc == AIM_OK) rc = aim_scf_complete_orthonormal(m, n_initial, U, T1);
        }
    }
    if (rc == AIM_OK && !C_initial && whole_levels == AIM_SCF_WHOLE_LEVELS_ROHF && n_open > 0) {
        rc = aim_scf_whole_rohf_choose(m, n_closed, n_open, evals, U);
        if (quality) quality->whole_rohf_pattern = (rc == AIM_OK) ? 1 : (rc == AIM_ERR_UNSUPPORTED) ? 0 : -1;
        if (rc == AIM_ERR_UNSUPPORTED)
            (void)aim_error_detail_set("no nested integer occupation of complete core-H eigenspaces matches the requested ROHF closed and open counts; this does not establish that no full-group determinant exists");
        if (rc != AIM_OK) goto out;
    }
    if (rc == AIM_OK && !C_initial && whole_levels == AIM_SCF_WHOLE_LEVELS_CLOSED && n_open == 0)
        aim_scf_whole_level_choose(nao, m, n_closed, X, S, NULL, force, evals, U);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
    if (rc != AIM_OK) goto out;

    /* Check the actual S-orthonormalized full-group start before forming its tangent. This separates an
     * irrep-packing defect from drift introduced by a later accepted Cayley update. The certificate expects
     * AO-major columns with stride nao; the orthogonalized work arrays have stride m. */
    if (full_group_target) {
        memset(Ccert, 0, nn * sizeof(double));
        for (int32_t mu = 0; mu < nao; ++mu)
            memcpy(Ccert + (size_t)mu * n, C + (size_t)mu * (size_t)m, (size_t)m * sizeof(double));
        double da = NAN, db = NAN;
        const int32_t cert_rc = aim_scf_rohf_density_certificate(
            symmetry_basis, sym, symmetry_axial, nao, m, S, H, n_closed, n_open, Ccert, &da, &db);
        if (rep) {
            ++rep->rohf_target_solver_start_checks;
            if (isfinite(da)) rep->rohf_target_solver_start_alpha_defect =
                fmax(rep->rohf_target_solver_start_alpha_defect, da);
            if (isfinite(db)) rep->rohf_target_solver_start_beta_defect =
                fmax(rep->rohf_target_solver_start_beta_defect, db);
            if (cert_rc != AIM_OK) ++rep->rohf_target_solver_start_failures;
        }
        if (cert_rc != AIM_OK) {
            rc = cert_rc;
            (void)aim_error_detail_set(
                "S-orthonormalized full-group ROHF start failed alpha/beta density covariance (%.6e, %.6e; status %d)",
                da, db, (int)cert_rc);
            goto out;
        }
    }

    if (!ints) {
        *e_out = evals[0];
        if (C_initial && n_occ == 1 && seed_initially_stationary_out) {
            rc = aim_dgemm(0, 0, nao, 1, nao, 1.0, H, C_initial, 0.0, T1);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, 1, nao, 1.0, S, C_initial, 0.0, T2);
            if (rc != AIM_OK) goto out;
            double seed_energy = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu)
                seed_energy += C_initial[mu] * T1[mu];
            for (int32_t mu = 0; mu < nao; ++mu)
                T1[mu] -= seed_energy * T2[mu];
            double seed_gradient_max = 0.0;
            for (int32_t p = 0; p < m; ++p) {
                double component = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu)
                    component += C[(size_t)mu * (size_t)m + (size_t)p] * T1[mu];
                seed_gradient_max = fmax(seed_gradient_max, 2.0 * fabs(component));
            }
            *seed_initially_stationary_out = seed_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL;
        }
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, S, C, 0.0, T1);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, T2);
        if (rc != AIM_OK) goto out;
        double defect = 0.0;
        for (int32_t p = 0; p < n_occ; ++p)
            for (int32_t q = 0; q < n_occ; ++q)
                defect = fmax(defect, fabs(T2[(size_t)p * (size_t)m + (size_t)q] - ((p == q) ? 1.0 : 0.0)));
        if (defect > 1e-9) { rc = AIM_ERR_PRECISION; goto out; }
        for (int32_t mu = 0; mu < nao; ++mu)
            memcpy(C_out + (size_t)mu * n, C + (size_t)mu * (size_t)m, (size_t)m * sizeof(double));
        done = 1;
        if (solve_report) {
            solve_report->converged = 1;
            solve_report->stationary = 1;
            solve_report->energy_ha = *e_out;
            solve_report->orbital_gradient_max = 0.0;
            solve_report->overlap_defect = defect;
        }
        goto out;
    }

    const size_t max_pairs = (size_t)m * (size_t)(m - 1) / 2u;
    if (max_pairs > INT32_MAX || max_pairs > SIZE_MAX / sizeof(int32_t) ||
        max_pairs > SIZE_MAX / sizeof(double)) { rc = AIM_ERR_RANGE; goto out; }
    pair_p = (int32_t *)malloc(max_pairs * sizeof(int32_t));
    pair_q = (int32_t *)malloc(max_pairs * sizeof(int32_t));
    gradient = (double *)calloc(max_pairs, sizeof(double));
    gradient_reduced = (double *)calloc(max_pairs, sizeof(double));
    step = (double *)calloc(max_pairs, sizeof(double));
    coordinate_scale = (double *)calloc(max_pairs, sizeof(double));
    physical_step = (double *)calloc(max_pairs, sizeof(double));
    delta_rotation = (double *)calloc(mm, sizeof(double));
    if ((max_pairs > 0 && (!pair_p || !pair_q || !gradient || !gradient_reduced || !step || !coordinate_scale || !physical_step)) ||
        !delta_rotation) {
        rc = AIM_ERR_NOMEM;
        goto out;
    }
    for (int32_t p = 0; p < m; ++p) {
        const double npa = (p < n_occ) ? 1.0 : 0.0;
        const double npb = (p < n_closed) ? 1.0 : 0.0;
        for (int32_t q = p + 1; q < m; ++q) {
            const double da = npa - ((q < n_occ) ? 1.0 : 0.0);
            const double db = npb - ((q < n_closed) ? 1.0 : 0.0);
            if (da == 0.0 && db == 0.0) continue;
            pair_p[nrot] = p;
            pair_q[nrot] = q;
            ++nrot;
        }
    }
    if (nrot == 0) {
        rc = aim_scf_trial_energy(ctx, ints, sym, rep, nao, m, n_closed, n_open, H, C, e_out,
                                  NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
        if (rc != AIM_OK) goto out;
        for (int32_t mu = 0; mu < nao; ++mu)
            memcpy(C_out + (size_t)mu * n, C + (size_t)mu * (size_t)m, (size_t)m * sizeof(double));
        done = 1;
        if (quality) {
            quality->stability_status = AIM_SCF_STABILITY_STABLE;
            quality->hessian_min_eigenvalue = NAN;
            quality->constrained_stability_status = AIM_SCF_STABILITY_STABLE;
            quality->constrained_hessian_min_eigenvalue = NAN;
        }
        if (solve_report) {
            solve_report->n_rotations = 0;
            solve_report->converged = 1;
            solve_report->stationary = 1;
            solve_report->energy_ha = *e_out;
            solve_report->orbital_gradient_max = 0.0;
        }
        goto out;
    }
    if (solve_report) solve_report->n_rotations = nrot;

    ncoord = nrot;
    if (whole_levels != AIM_SCF_WHOLE_LEVELS_NONE && sym && aim_ints_sym_n_ops(sym) > 1) {
        failure_stage = "full-group orbital tangent certification";
        if (!symmetry_basis) { rc = AIM_ERR_ARG; goto out; }
        rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
        if (rc == AIM_OK)
            rc = aim_scf_group_tangent_basis(symmetry_basis, sym, symmetry_axial, nao, m,
                                             n_closed, n_open, S, H, C, pair_p, pair_q, nrot,
                                             &tangent_basis, &ncoord);
        if (rc != AIM_OK) {
            if (rc == AIM_ERR_RANGE) {
                /* above the scratch limit: refused by name, with the size (AIM_SCF_TANGENT_SCRATCH_BYTES) */
                const double tangent_bytes = 24.0 * (double)nrot * (double)nrot;
                if (rep) {
                    rep->rohf_target_tangent_rotations = nrot;
                    rep->rohf_target_tangent_bytes = tangent_bytes;
                }
                (void)aim_error_detail_set(
                    "the symmetry-preserving orbital tangent of %d rotations needs %.0f MiB of dense scratch, above the limit of %.0f MiB",
                    (int)nrot, tangent_bytes / 1048576.0, (double)AIM_SCF_TANGENT_SCRATCH_BYTES / 1048576.0);
            } else {
                (void)aim_error_detail_set("full-group ROHF symmetry-preserving orbital tangent could not be certified (status %d)", (int)rc);
            }
            goto out;
        }
    }

    for (int32_t iter = 0; iter < max_iter; ++iter) {
        int32_t base_active_ops = 1;
        double base_density_defect = 0.0;
        double base_energy_abs_terms = NAN;
        uint8_t base_active_mask[AIM_SYM_MAX_OPS] = {0};
        failure_stage = "occupied density construction";
        rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
        if (rc != AIM_OK) goto out;
        for (int32_t k = 0; k < n_occ; ++k)
            for (int32_t mu = 0; mu < nao; ++mu)
                occ_rows[(size_t)k * n + (size_t)mu] = C[(size_t)mu * (size_t)m + (size_t)k];
        rc = aim_dgemm(1, 0, nao, nao, n_occ, 1.0, occ_rows, occ_rows, 0.0, D);
        if (rc == AIM_OK && n_dm == 2)
            rc = aim_dgemm(1, 0, nao, nao, n_closed, 1.0, occ_rows, occ_rows, 0.0, D + nn);
        if (rc != AIM_OK) goto out;
        failure_stage = "Coulomb/exchange build";
        rc = aim_scf_build_jk(ctx, ints, sym, rep, n_dm, nn, D, 0.0, J, K,
                              &base_active_ops, &base_density_defect, base_active_mask);
        if (rc != AIM_OK) goto out;
        failure_stage = "Fock contraction and energy";
        for (size_t i = 0; i < nn; ++i) {
            if (n_dm == 1) {
                Fa[i] = H[i] + 2.0 * J[i] - K[i];
                Fb[i] = Fa[i];
            } else {
                Fa[i] = H[i] + J[i] + J[nn + i] - K[i];
                Fb[i] = H[i] + J[i] + J[nn + i] - K[nn + i];
            }
        }
        double ea = 0.0, eb = 0.0;
        rc = aim_ddot((int32_t)nn, D, Fa, &ea);
        if (rc == AIM_OK && n_dm == 2) rc = aim_ddot((int32_t)nn, D + nn, Fb, &eb);
        if (rc != AIM_OK) goto out;
        /* Evaluate E = 1/2 sum_sigma Tr[D_sigma (H + F_sigma)]. */
        double dh = 0.0;
        rc = aim_ddot((int32_t)nn, D, H, &dh);
        if (rc == AIM_OK && n_dm == 2) {
            double dhb = 0.0;
            rc = aim_ddot((int32_t)nn, D + nn, H, &dhb);
            dh += dhb;
        }
        if (rc != AIM_OK) goto out;
        const double energy = (n_dm == 1) ? dh + ea : 0.5 * (dh + ea + eb);
        if (!isfinite(energy)) { rc = AIM_ERR_PRECISION; goto out; }
        base_energy_abs_terms = aim_scf_hf_energy_contraction_abs_terms(n_dm, nn, D, H, Fa, Fb);

        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fa, C, 0.0, T1);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, Fa_mo);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fb, C, 0.0, T1);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, Fb_mo);
        if (rc != AIM_OK) goto out;

        double gmax = 0.0;
        for (int32_t p = 0; p < m; ++p) {
            const int32_t cp = (p < n_closed) ? 0 : ((p < n_occ) ? 1 : 2);
            for (int32_t q = 0; q < m; ++q) {
                const int32_t cq = (q < n_closed) ? 0 : ((q < n_occ) ? 1 : 2);
                const double favg = 0.5 * (Fa_mo[(size_t)p * (size_t)m + (size_t)q] +
                                           Fb_mo[(size_t)p * (size_t)m + (size_t)q]);
                double f = favg;
                if (cp + cq == 1) f = Fb_mo[(size_t)p * (size_t)m + (size_t)q];
                else if (cp + cq == 3) f = Fa_mo[(size_t)p * (size_t)m + (size_t)q];
                Feff[(size_t)p * (size_t)m + (size_t)q] = f;
            }
        }
        for (int32_t k = 0; k < nrot; ++k) {
            const int32_t p = pair_p[k], q = pair_q[k];
            const double da = ((p < n_occ) ? 1.0 : 0.0) - ((q < n_occ) ? 1.0 : 0.0);
            const double db = ((p < n_closed) ? 1.0 : 0.0) - ((q < n_closed) ? 1.0 : 0.0);
            const double fapq = Fa_mo[(size_t)p * (size_t)m + (size_t)q];
            const double fbpq = Fb_mo[(size_t)p * (size_t)m + (size_t)q];
            const double gp = -2.0 * (da * fapq + db * fbpq);
            const double hdiag = 2.0 * (da * (Fa_mo[(size_t)q * (size_t)m + (size_t)q] -
                                                  Fa_mo[(size_t)p * (size_t)m + (size_t)p]) +
                                           db * (Fb_mo[(size_t)q * (size_t)m + (size_t)q] -
                                                  Fb_mo[(size_t)p * (size_t)m + (size_t)p]));
            const double sc = sqrt(fmax(fabs(hdiag), 0.05));
            if (!isfinite(gp) || !isfinite(sc)) { rc = AIM_ERR_PRECISION; goto out; }
            if (tangent_basis) {
                gradient[k] = gp;
                coordinate_scale[k] = 1.0;
            } else {
                gradient[k] = gp / sc;
                coordinate_scale[k] = sc;
                gmax = fmax(gmax, fabs(gp));
            }
        }
        if (tangent_basis) {
            memset(physical_step, 0, (size_t)nrot * sizeof(double));
            for (int32_t j = 0; j < ncoord; ++j) {
                double value = 0.0;
                for (int32_t k = 0; k < nrot; ++k)
                    value += tangent_basis[(size_t)k * (size_t)nrot + (size_t)j] * gradient[k];
                gradient_reduced[j] = value;
                gmax = fmax(gmax, fabs(value));
                for (int32_t k = 0; k < nrot; ++k)
                    physical_step[k] += tangent_basis[(size_t)k * (size_t)nrot + (size_t)j] * value;
            }
            double residual = 0.0, gradient_scale = 1.0;
            for (int32_t k = 0; k < nrot; ++k) {
                residual = fmax(residual, fabs(gradient[k] - physical_step[k]));
                gradient_scale = fmax(gradient_scale, fabs(gradient[k]));
            }
            if (residual > 10.0 * AIM_NATIVE_SCF_GRADIENT_TOL * gradient_scale) {
                rc = AIM_ERR_UNSUPPORTED;
                (void)aim_error_detail_set("a full-group SCF candidate has a non-invariant orbital gradient outside the certified symmetry-preserving tangent");
                goto out;
            }
        }

        last_gradient_max = gmax;
        last_energy = energy;
        if (iter == 0 && C_initial && seed_initially_stationary_out)
            *seed_initially_stationary_out = gmax <= AIM_NATIVE_SCF_GRADIENT_TOL;
        if (solve_report) {
            solve_report->orbital_gradient_max = gmax;
            solve_report->energy_ha = energy;
        }

        /* The first-order density error is the spectral norm of the occupied-to-virtual rotation
         * requested by the current effective Fock. A small gradient alone can still imply a larger
         * density error when the occupied-virtual gap is small. Require a decade of margin here so
         * independently rounded C1 and symmetry paths remain within the declared raw-AO density
         * comparison after basis transformation. */
        double density_rotation = INFINITY;
        if (gmax <= gradient_tol) {
            rc = aim_scf_rotation(m, n_closed, n_occ, Feff, &density_rotation);
            if (rc != AIM_OK) goto out;
        }

        /* Recompute energy and S-orthogonality before declaring the current Hamiltonian stationary. A polish (a fraction of the
         * declared convergence) stops on the orbital gradient alone: its density criterion, the rotation that the gradient asks
         * for over the orbital-energy gap, cannot be met below the gradient that rounding allows when the gap is small. */
        const int criteria_hold = gmax <= gradient_tol && (tolerance_scale < 1.0 || density_rotation < 0.1 * density_tol);
        int confirming = 0;
        if (!criteria_hold) {
            confirm_done = 0;
        } else if (confirm_enabled && !confirm_done) {
            confirm_done = 1;
            /* the density is within the estimate times AIM_SCF_ESTIMATE_RESPONSE of the solution: a state whose estimate leaves that
             * inside the declared convergence has no step to take (a marginal state, one the criteria only just admit, is confirmed) */
            confirming = !(density_rotation * AIM_SCF_ESTIMATE_RESPONSE <= density_tol);
        }
        if (criteria_hold && !confirming) {
            failure_stage = "converged-state validation";
            rc = aim_dgemm(0, 0, nao, m, nao, 1.0, S, C, 0.0, T1);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, T2);
            if (rc != AIM_OK) goto out;
            double defect = 0.0;
            for (int32_t p = 0; p < n_occ; ++p)
                for (int32_t q = 0; q < n_occ; ++q) {
                    const double d = T2[(size_t)p * (size_t)m + (size_t)q] - ((p == q) ? 1.0 : 0.0);
                    defect = fmax(defect, fabs(d));
                }
            if (defect > 1e-9) { rc = AIM_ERR_PRECISION; goto out; }
            if (quality) {
                quality->aufbau_ok = 1;
                quality->aufbau_gap = -INFINITY;
                if (n_occ < m) {
                    rc = aim_scf_check_aufbau(m, n_closed, n_open, Feff, quality);
                    if (rc != AIM_OK) goto out;
                }
                /* each stationary state is analysed on its own: a state reached by the escape from a saddle does not inherit the
                 * split shells of the saddle */
                quality->n_split = 0;
                quality->split_spread = 0.0;
                quality->split_energy = 0.0;
                quality->split_members = 0;
                quality->split_occupied = 0;
                free(quality->split_V);
                quality->split_V = NULL;
                if (ev0 && C0 && sym) {
                    uint8_t act_ops[AIM_SYM_MAX_OPS];
                    double dfx = 0.0;
                    const int32_t n_act_ops = aim_ints_sym_select(sym, 1, D, AIM_SCF_SPLIT_DENSITY_TOL,
                                                                  act_ops, &dfx);
                    if (n_act_ops >= 0 && n_act_ops < aim_ints_sym_n_ops(sym)) {
                        rc = aim_scf_split_analysis(nao, m, S, D, ev0, C0, quality);
                        if (rc != AIM_OK) goto out;
                    }
                }
            }
            double linearity_error = NAN;
            rc = aim_scf_hvp_linearity_check(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                             pair_p, pair_q, nrot, &linearity_error);
            if (rc != AIM_OK) goto out;
            int32_t stability = AIM_SCF_STABILITY_UNCLASSIFIED;
            double hessian_min = NAN, hessian_symmetry_error = NAN;
            /* A state that this solver selects (not an incoming seed whose root is kept, and not a symmetry-preserving
             * tangent) is also searched for a negative mode beyond the dense limit: a stationary saddle is not returned as
             * a state, it is escaped below. */
            const double *search_scale = (!tangent_basis && !preserve_seed_identity && tolerance_scale >= 1.0) ? coordinate_scale : NULL;
            /* The symmetric closed-shell state that is asked for by name (the full-group target) is not escaped, it is labelled:
             * its unrestricted inertia is computed densely up to the size of the search, so that a saddle says how many negative
             * modes it has. The other states keep the dense limit of the classification. */
            const int32_t dense_limit = (tangent_basis && n_open == 0) ? AIM_SCF_LANCZOS_MAX_ROTATIONS : AIM_SCF_DENSE_STABILITY_MAX;
            int32_t n_negative = 0;
            rc = aim_scf_hessian_stability(ctx, ints, nao, m, n_closed, n_open, C, Fa_mo, Fb_mo,
                                           pair_p, pair_q, nrot, search_scale, dense_limit, &stability, &hessian_min,
                                           &hessian_symmetry_error, physical_step, &n_negative);
            if (rc != AIM_OK) goto out;
            int32_t constrained_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
            double constrained_min = NAN, constrained_symmetry_error = NAN;
            if (tangent_basis) {
                rc = aim_scf_hessian_stability_restricted(ctx, ints, nao, m, n_closed, n_open,
                                                          C, Fa_mo, Fb_mo, pair_p, pair_q, nrot,
                                                          tangent_basis, ncoord, &constrained_stability,
                                                          &constrained_min, &constrained_symmetry_error);
                if (rc != AIM_OK) goto out;
            }
            if (quality) {
                quality->stability_status = stability;
                quality->hessian_min_eigenvalue = hessian_min;
                quality->n_negative_modes = n_negative;
                quality->constrained_stability_status = constrained_stability;
                quality->constrained_hessian_min_eigenvalue = constrained_min;
            }
            if (preserve_seed_identity && iter == 0 && C_initial && seed_initially_stationary_out &&
                *seed_initially_stationary_out && stability == AIM_SCF_STABILITY_UNSTABLE) {
                stationary_seed_refused = 1;
                rc = AIM_ERR_CONVERGE;
                failure_stage = "seed-root stability";
                (void)aim_error_detail_set(
                    "imported HF seed is already stationary but has a certified negative orbital-Hessian mode; "
                    "root-preserving refinement refused the instability escape");
                if (solve_report) {
                    solve_report->converged = 1;
                    solve_report->stationary = 1;
                    solve_report->energy_ha = energy;
                    solve_report->orbital_gradient_max = gmax;
                    solve_report->overlap_defect = defect;
                    solve_report->stability_status = stability;
                    solve_report->hessian_min_eigenvalue = hessian_min;
                    solve_report->hvp_linearity_error = linearity_error;
                    solve_report->hessian_symmetry_error = hessian_symmetry_error;
                    snprintf(solve_report->detail, sizeof(solve_report->detail), "%.*s",
                             (int)sizeof(solve_report->detail) - 1, aim_last_error_detail());
                }
                goto out;
            }
            if (stability == AIM_SCF_STABILITY_UNSTABLE && !tangent_basis) {
                if (solve_report) ++solve_report->iterations;
                /* The mode (a unit vector of rotations) is followed and its opposite is followed too, at three amplitudes, near a
                 * bifurcation a cubic term can make one sign and a smaller amplitude the lower; the lowest energy under that of the
                 * saddle is taken. */
                static const double amplitudes[3] = {0.05, 0.02, 0.005};
                double *mode = (double *)malloc((size_t)nrot * sizeof(double));
                double *U_best = (double *)malloc(mm * sizeof(double));
                if (!mode || !U_best) { free(mode); free(U_best); rc = AIM_ERR_NOMEM; goto out; }
                memcpy(mode, physical_step, (size_t)nrot * sizeof(double));
                double best_escape = energy - 64.0 * DBL_EPSILON * fmax(1.0, fabs(energy));
                int have_escape = 0;
                for (int ia = 0; ia < 3 && rc == AIM_OK; ++ia) {
                    for (int sg = 0; sg < 2 && rc == AIM_OK; ++sg) {
                        for (int32_t k = 0; k < nrot; ++k) physical_step[k] = (sg ? -1.0 : 1.0) * amplitudes[ia] * mode[k];
                        rc = aim_scf_apply_cayley_step(m, nrot, pair_p, pair_q, physical_step, U, Utrial, NULL);
                        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, Utrial, 0.0, Ctrial);
                        double escape_energy = 0.0;
                        if (rc == AIM_OK)
                            rc = aim_scf_trial_energy(ctx, ints, sym, rep, nao, m, n_closed, n_open, H, Ctrial,
                                                      &escape_energy, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
                        if (rc == AIM_OK && escape_energy < best_escape) {
                            best_escape = escape_energy;
                            memcpy(U_best, Utrial, mm * sizeof(double));
                            have_escape = 1;
                        }
                    }
                }
                free(mode);
                if (rc != AIM_OK) { free(U_best); goto out; }
                if (have_escape) {
                    memcpy(U, U_best, mm * sizeof(double));
                    free(U_best);
                    radius = fmax(radius, 0.15);
                    continue;
                }
                free(U_best);
                rc = AIM_ERR_CONVERGE;
                (void)aim_error_detail_set("the stationary HF point has a negative exact orbital-Hessian mode but an energy-lowering escape step was not resolved");
                goto out;
            }
            double energy_final = energy;
            if (ints && base_active_ops > 1) {
                /* A reduced build is exact for a density that the group leaves invariant and wrong to the first order of the defect
                 * for one that it leaves invariant to AIM_SCF_SYM_DENSITY_TOL only (the representative quartets contract the
                 * density that is not symmetrized): benzene at a defect of 5e-10 had an energy 1.2e-10 Ha below that of the same
                 * density in C1. The energy that the state returns is that of its density with the explicit integrals. */
                double ea_x = 0.0, eb_x = 0.0, dh_x = 0.0;
                rc = aim_ints_jk(ctx, ints, n_dm, D, 0.0, J, K, NULL);
                if (rc != AIM_OK) goto out;
                for (size_t i = 0; i < nn; ++i) {
                    if (n_dm == 1) {
                        Fa[i] = H[i] + 2.0 * J[i] - K[i];
                    } else {
                        Fa[i] = H[i] + J[i] + J[nn + i] - K[i];
                        Fb[i] = H[i] + J[i] + J[nn + i] - K[nn + i];
                    }
                }
                rc = aim_ddot((int32_t)nn, D, Fa, &ea_x);
                if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, D, H, &dh_x);
                if (rc == AIM_OK && n_dm == 2) {
                    double dhb_x = 0.0;
                    rc = aim_ddot((int32_t)nn, D + nn, Fb, &eb_x);
                    if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, D + nn, H, &dhb_x);
                    dh_x += dhb_x;
                }
                if (rc != AIM_OK) goto out;
                energy_final = (n_dm == 1) ? dh_x + ea_x : 0.5 * (dh_x + ea_x + eb_x);
                if (!isfinite(energy_final)) { rc = AIM_ERR_PRECISION; goto out; }
            }
            *e_out = energy_final;
            for (int32_t mu = 0; mu < nao; ++mu)
                memcpy(C_out + (size_t)mu * n, C + (size_t)mu * (size_t)m, (size_t)m * sizeof(double));
            done = 1;
            if (solve_report) {
                solve_report->converged = 1;
                solve_report->stationary = 1;
                solve_report->energy_ha = energy_final;
                solve_report->orbital_gradient_max = gmax;
                solve_report->overlap_defect = defect;
                solve_report->stability_status = stability;
                solve_report->hessian_min_eigenvalue = hessian_min;
                solve_report->hvp_linearity_error = linearity_error;
                solve_report->hessian_symmetry_error = hessian_symmetry_error;
            }
            goto out;
        }

        aim_scf_newton_state state;
        memset(&state, 0, sizeof(state));
        state.ctx = ctx;
        state.ints = ints;
        state.nao = nao;
        state.m = m;
        state.n_closed = n_closed;
        state.n_open = n_open;
        state.nrot = nrot;
        state.ncoord = tangent_basis ? ncoord : nrot;
        state.C = C;
        state.Fa_mo = Fa_mo;
        state.Fb_mo = Fb_mo;
        state.pair_p = pair_p;
        state.pair_q = pair_q;
        state.coordinate_scale = coordinate_scale;
        state.tangent_basis = tangent_basis;
        aim_newton_trust_options options;
        options.radius = radius;
        options.gradient_tol = 1e-13;
        options.curvature_tol = 1e-12;
        options.max_iterations = (state.ncoord < 80) ? state.ncoord : 80;
        aim_newton_trust_report report;
        if (solve_report) ++solve_report->iterations;
        const double *step_gradient = tangent_basis ? gradient_reduced : gradient;
        failure_stage = "Newton trust-region step";
        memset(&report, 0, sizeof(report));
        const int32_t trust_rc = aim_newton_trust_step(state.ncoord, step_gradient,
                                                       aim_scf_hvp_callback, NULL, &state,
                                                       &options, step, &report);
        last_trust_status = trust_rc;
        last_step_norm = report.step_norm;
        last_predicted_reduction = report.predicted_reduction;
        const int32_t bounded_iteration_limited =
            (trust_rc == AIM_ERR_CONVERGE && report.iteration_limited);
        if ((trust_rc != AIM_OK && !bounded_iteration_limited) || report.stationary_candidate ||
            !(report.predicted_reduction > 0.0)) {
            if (confirming) { rc = AIM_OK; continue; }
            rc = (trust_rc != AIM_OK && !bounded_iteration_limited) ? trust_rc : AIM_ERR_PRECISION;
            goto out;
        }
        /* A validated Krylov-budget step is still only a model candidate. It goes through the same exact
         * retracted-state energy recomputation and trust-ratio acceptance test as a fully converged inner solve. */
        rc = AIM_OK;
        if (tangent_basis) {
            for (int32_t k = 0; k < nrot; ++k) {
                physical_step[k] = 0.0;
                for (int32_t j = 0; j < ncoord; ++j)
                    physical_step[k] += tangent_basis[(size_t)k * (size_t)nrot + (size_t)j] * step[j];
            }
        } else {
            for (int32_t k = 0; k < nrot; ++k) physical_step[k] = step[k] / coordinate_scale[k];
        }
        failure_stage = "Cayley orbital update";
        rc = aim_scf_apply_cayley_step(m, nrot, pair_p, pair_q, physical_step, U, Utrial, delta_rotation);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, Utrial, 0.0, Ctrial);
        if (rc != AIM_OK) {
            if (confirming) { rc = AIM_OK; continue; }
            goto out;
        }
        double trial_energy = 0.0;
        double stable_energy_change = NAN;
        double trial_energy_abs_terms = NAN;
        int32_t trial_active_ops = 1;
        double trial_density_defect = 0.0;
        uint8_t trial_active_mask[AIM_SYM_MAX_OPS] = {0};
        failure_stage = "trial Fock energy";
        rc = aim_scf_trial_energy(ctx, ints, sym, rep, nao, m, n_closed, n_open, H, Ctrial, &trial_energy,
                                  C, delta_rotation, Fa_mo, Fb_mo, &stable_energy_change,
                                  &trial_energy_abs_terms, &trial_active_ops, &trial_density_defect, trial_active_mask);
        if (rc != AIM_OK) {
            if (confirming) { rc = AIM_OK; continue; }
            goto out;
        }
        last_trial_energy = trial_energy;
        last_actual_reduction = energy - trial_energy;
#if defined(AIM_NATIVE_SCF_DELTA_DIAGNOSTIC)
        const double mo_energy_change = stable_energy_change;
#endif
        double ao_energy_change = NAN, chart_defect = NAN;
        int32_t ao_delta_rc = AIM_OK;
        const int32_t n_active_sym_ops = sym ? aim_ints_sym_n_ops(sym) : 1;
        const int active_group_same =
            (n_active_sym_ops > 0 && n_active_sym_ops <= AIM_SYM_MAX_OPS &&
             memcmp(base_active_mask, trial_active_mask, (size_t)n_active_sym_ops) == 0);
        const int mo_sign_conflict =
            (last_actual_reduction > 0.0 && stable_energy_change > 0.0) ||
            (last_actual_reduction < 0.0 && stable_energy_change < 0.0);
        if (!active_group_same && mo_sign_conflict) {
            /* A changing symmetry subgroup makes the two reduced Fock builds a poor basis
             * for comparing tiny energy increments. Re-evaluate this chart step in C1. */
            failure_stage = "C1 analytic energy increment";
            ao_delta_rc = aim_scf_hf_ao_chart_energy_change(
                ctx, ints, rep, nao, m, n_closed, n_open, D, H, C, Ctrial, delta_rotation,
                &ao_energy_change, &chart_defect);
            if (ao_delta_rc != AIM_OK) {
                if (confirming) { rc = AIM_OK; continue; }
                rc = ao_delta_rc;
                goto out;
            }
            stable_energy_change = ao_energy_change;
        }
        double ratio = NAN;
        double direct_energy_roundoff = NAN;
        failure_stage = "trial energy resolution check";
        rc = aim_scf_hf_trial_delta_accept(
            nn, energy, trial_energy, base_energy_abs_terms, trial_energy_abs_terms,
            stable_energy_change, report.predicted_reduction, active_group_same,
            &last_trial_accepted, &direct_energy_roundoff, &ratio);
        if (rc != AIM_OK) {
            if (confirming) { rc = AIM_OK; continue; }
            goto out;
        }
        last_stable_energy_change = stable_energy_change;
        last_energy_ratio = ratio;
#if defined(AIM_NATIVE_SCF_DELTA_DIAGNOSTIC)
        if (!delta_diagnostic_emitted && nao == 30 && n_closed == 3 && n_open == 0 &&
            mo_energy_change < 0.0 && last_actual_reduction < 0.0) {
            delta_diagnostic_emitted = 1;
            if (!isfinite(ao_energy_change)) {
                ao_delta_rc = aim_scf_hf_ao_chart_energy_change(
                    ctx, ints, rep, nao, m, n_closed, n_open, D, H, C, Ctrial, delta_rotation,
                    &ao_energy_change, &chart_defect);
            }
            const double raw_change = trial_energy - energy;
            fprintf(stderr,
                    "AIM_NATIVE_SCF_DELTA_DIAGNOSTIC stage=%s iter=%d status=%d group_same=%d "
                    "base_n_act=%d base_density_defect=%.6e trial_n_act=%d trial_density_defect=%.6e "
                    "E_base=%.17e E_trial=%.17e raw_delta=%.17e mo_delta=%.17e used_delta=%.17e ao_c1_delta=%.17e "
                    "raw_minus_mo=%.6e ao_minus_mo=%.6e dot_abs_base=%.6e dot_abs_trial=%.6e "
                    "dot_roundoff_bound=%.6e chart_density_defect=%.6e step_norm=%.6e predicted_reduction=%.6e\n",
                    failure_stage, (int)iter, (int)ao_delta_rc, active_group_same,
                    (int)base_active_ops, base_density_defect, (int)trial_active_ops, trial_density_defect,
                    energy, trial_energy, raw_change, mo_energy_change, stable_energy_change, ao_energy_change,
                    raw_change - mo_energy_change, ao_energy_change - mo_energy_change,
                    base_energy_abs_terms, trial_energy_abs_terms, direct_energy_roundoff, chart_defect,
                    report.step_norm, report.predicted_reduction);
        }
#endif
        if (last_trial_accepted) {
            if (ratio < 0.25) radius *= 0.25;
            else if (ratio > 0.75 && report.boundary_hit) radius = fmin(2.0 * radius, 4.0);
            if (full_group_target) {
                memset(Ccert, 0, nn * sizeof(double));
                for (int32_t mu = 0; mu < nao; ++mu)
                    memcpy(Ccert + (size_t)mu * n, Ctrial + (size_t)mu * (size_t)m, (size_t)m * sizeof(double));
                double da = NAN, db = NAN;
                const int32_t cert_rc = aim_scf_rohf_density_certificate(
                    symmetry_basis, sym, symmetry_axial, nao, m, S, H, n_closed, n_open, Ccert, &da, &db);
                if (rep) {
                    if (isfinite(da)) rep->rohf_target_cayley_alpha_defect =
                        fmax(rep->rohf_target_cayley_alpha_defect, da);
                    if (isfinite(db)) rep->rohf_target_cayley_beta_defect =
                        fmax(rep->rohf_target_cayley_beta_defect, db);
                    if (cert_rc != AIM_OK) {
                        rep->rohf_target_covariance_failure_step = rep->rohf_target_cayley_accepted_steps + 1;
                        rep->rohf_target_covariance_failure_status = cert_rc;
                        rep->rohf_target_covariance_failure_alpha_defect = da;
                        rep->rohf_target_covariance_failure_beta_defect = db;
                    } else {
                        ++rep->rohf_target_cayley_accepted_steps;
                    }
                }
                if (cert_rc != AIM_OK) {
                    rc = cert_rc;
                    (void)aim_error_detail_set(
                        "energy-accepted full-group ROHF Cayley candidate failed alpha/beta density covariance at candidate %d (%.6e, %.6e; status %d)",
                        rep ? rep->rohf_target_covariance_failure_step : 0, da, db, (int)cert_rc);
                    goto out;
                }
            }
            memcpy(U, Utrial, mm * sizeof(double));
        } else {
            radius *= 0.25;
            /* a confirmation that is not accepted leaves the state at which the criteria held, whatever the radius */
            if (radius < 1e-10 && !confirming) {
                failure_stage = "trust radius floor";
                rc = AIM_ERR_PRECISION;
                goto out;
            }
        }
        if (!confirming && (!(radius > 0.0) || !isfinite(radius))) { rc = AIM_ERR_PRECISION; goto out; }
    }

    if (!done && rc == AIM_OK) failure_stage = "outer iteration limit";

out:
    if (rc != AIM_OK && !done) {
        if (!aim_last_error_detail()[0])
            (void)aim_error_detail_set("native analytic RHF/ROHF Newton solver failed during %s (status %d)",
                                       failure_stage, (int)rc);
    } else if (!done) {
        if (!aim_last_error_detail()[0])
            (void)aim_error_detail_set("native analytic RHF/ROHF Newton solver reached its iteration limit before satisfying the orbital-gradient tolerance");
    }
    if (full_group_target && rep) {
        rep->rohf_target_last_solver_status = done ? AIM_OK : ((rc == AIM_OK) ? AIM_ERR_CONVERGE : rc);
        snprintf(rep->rohf_target_last_solver_detail, sizeof(rep->rohf_target_last_solver_detail), "%.*s",
                 (int)sizeof(rep->rohf_target_last_solver_detail) - 1, aim_last_error_detail());
    }
    if (solve_report) {
        if (done) {
            solve_report->status = AIM_OK;
        } else {
            solve_report->status = (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
            if (!stationary_seed_refused) {
                solve_report->converged = 0;
                solve_report->stationary = 0;
                snprintf(solve_report->detail, sizeof(solve_report->detail),
                         "stage=%.18s rc=%d it=%d/%d g=%.2e E=%.8f Et=%.8f raw=%.3e stable=%.3e R=%.2e tr=%d d=%.2e p=%.2e rho=%.3e a=%d",
                         failure_stage, (int)solve_report->status, (int)solve_report->iterations, (int)max_iter,
                         last_gradient_max, last_energy, last_trial_energy, last_actual_reduction, last_stable_energy_change,
                         radius, (int)last_trust_status,
                         last_step_norm, last_predicted_reduction, last_energy_ratio, last_trial_accepted);
            }
        }
    }
    free(Us); free(X); free(U); free(Utrial); free(C); free(Ctrial); free(Ccert); free(D); free(J); free(K);
    free(Fa); free(Fb); free(Fa_mo); free(Fb_mo); free(Feff); free(T1); free(T2); free(occ_rows);
    free(evals); free(sevals); free(pair_p); free(pair_q); free(gradient); free(gradient_reduced);
    free(step); free(coordinate_scale); free(tangent_basis); free(delta_rotation);
    free(physical_step); free(ev0); free(C0);
    return done;
}

/* Certify alpha and beta separately. Finite groups use the exact group-average projector retained by the verified
 * integral symmetry object; linear molecules use the continuous axial orbital plan, never its sampled operations. */
static int32_t aim_scf_retained_rank(int32_t nao, const double *S, int32_t *rank_out)
{
    if (rank_out) *rank_out = 0;
    if (nao < 1 || !S || !rank_out || (size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_ARG;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *A = (double *)malloc(nn * sizeof(double));
    double *V = (double *)malloc(nn * sizeof(double));
    double *e = (double *)malloc((size_t)nao * sizeof(double));
    if (!A || !V || !e) { free(A); free(V); free(e); return AIM_ERR_NOMEM; }
    memcpy(A, S, nn * sizeof(double));
    int32_t rc = aim_dsyev(nao, A, e, V);
    if (rc == AIM_OK) {
        const double s_max = (e[nao - 1] > 0.0) ? e[nao - 1] : 1.0;
        for (int32_t i = 0; i < nao; ++i) *rank_out += (e[i] > 1e-9 * s_max);
    }
    free(A); free(V); free(e);
    return rc;
}

/* The complete irreducible units that aim_scf_rohf_full_group_start builds from the degenerate levels of an operator, in
 * ascending energy: the orbitals of each unit and the orbital energy of the level that it lies in. Filled whenever the units
 * were built, whether or not an occupation of them matched the counts. */
typedef struct aim_scf_unit_spectrum {
    int32_t n_unit;
    int32_t *dim;      /* [n_unit] orbitals of the unit (the dimension of its irrep) */
    double *energy;    /* [n_unit] orbital energy of its level, Ha */
} aim_scf_unit_spectrum;

static void aim_scf_unit_spectrum_free(aim_scf_unit_spectrum *sp)
{
    if (!sp) return;
    free(sp->dim);
    free(sp->energy);
    memset(sp, 0, sizeof(*sp));
}

/* Construct an entire symmetry-adapted core-H orbital basis and choose a
 * nested ROHF occupation from its complete finite or exact axial irreps.
 * C_out is AO-major [nao][m], occupied closed orbitals first, then alpha-only
 * multiplets, then virtuals. A no-pattern result is explicitly unsupported;
 * representation or allocation failures retain their distinct status.
 * H_start is the operator whose levels are the units: the core Hamiltonian, or the Fock operator of a symmetric density
 * (the units of its levels, in ascending energy, are returned in spectrum_out, which may be NULL). */
static int32_t aim_scf_rohf_full_group_start(
    const aim_wfn *basis, const aim_ints_sym *sym, int axial_exact, int32_t nao,
    const double *S, const double *H_start, int32_t n_closed, int32_t n_open, int32_t candidate_rank,
    double **C_out, int32_t *pattern_out, char *unit_map_out, size_t unit_map_cap,
    aim_scf_unit_spectrum *spectrum_out)
{
    if (C_out) *C_out = NULL;
    if (pattern_out) *pattern_out = -1;
    if (unit_map_out && unit_map_cap) unit_map_out[0] = '\0';
    if (spectrum_out) memset(spectrum_out, 0, sizeof(*spectrum_out));
    if (!basis || !sym || !S || !H_start || !C_out || !pattern_out || nao < 1 || n_closed < 0 || n_open < 0)
        return AIM_ERR_ARG;
    int32_t m = 0;
    int32_t rc = aim_scf_retained_rank(nao, S, &m);
    if (rc != AIM_OK) return rc;
    if (m < n_closed + n_open || (size_t)nao > SIZE_MAX / (size_t)m / sizeof(double) ||
        (size_t)m > SIZE_MAX / (size_t)m / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t nm = (size_t)nao * (size_t)m;
    const size_t mm = (size_t)m * (size_t)m;
    double *Swork = (double *)malloc(nn * sizeof(double));
    double *Se = (double *)malloc((size_t)nao * sizeof(double));
    double *SV = (double *)malloc(nn * sizeof(double));
    double *X = (double *)calloc(nm, sizeof(double));
    double *T = (double *)calloc(nm, sizeof(double));
    double *Fcore = (double *)calloc(mm, sizeof(double));
    double *Ucore = (double *)calloc(mm, sizeof(double));
    double *Ccore = (double *)calloc(nm, sizeof(double));
    double *Ccore_mo = (double *)calloc(nm, sizeof(double));
    double *Uadapt = (double *)calloc(mm, sizeof(double));
    double *Uordered = (double *)calloc(mm, sizeof(double));
    double *Cfull = (double *)calloc(nm, sizeof(double));
    double *core_ev = (double *)calloc((size_t)m, sizeof(double));
    int32_t *level_start = (int32_t *)malloc(((size_t)m + 1u) * sizeof(int32_t));
    int32_t *unit_start = (int32_t *)malloc(((size_t)m + 1u) * sizeof(int32_t));
    double *unit_energy = (double *)calloc((size_t)m, sizeof(double));
    int32_t *perm = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    uint8_t *unit_role = (uint8_t *)calloc((size_t)m, sizeof(uint8_t));
    int32_t *space = axial_exact ? (int32_t *)calloc((size_t)m, sizeof(int32_t)) : NULL;
    if (!Swork || !Se || !SV || !X || !T || !Fcore || !Ucore || !Ccore || !Ccore_mo ||
        !Uadapt || !Uordered || !Cfull || !core_ev || !level_start || !unit_start || !unit_energy ||
        !perm || !unit_role || (axial_exact && !space)) {
        free(Swork); free(Se); free(SV); free(X); free(T); free(Fcore); free(Ucore);
        free(Ccore); free(Ccore_mo); free(Uadapt); free(Uordered); free(Cfull); free(core_ev);
        free(level_start); free(unit_start); free(unit_energy); free(perm); free(unit_role); free(space);
        return AIM_ERR_NOMEM;
    }
    memcpy(Swork, S, nn * sizeof(double));
    rc = aim_dsyev(nao, Swork, Se, SV);
    const double s_max = (rc == AIM_OK && Se[nao - 1] > 0.0) ? Se[nao - 1] : 1.0;
    if (rc == AIM_OK) {
        int32_t col = 0;
        for (int32_t i = 0; i < nao; ++i) {
            if (!(Se[i] > 1e-9 * s_max)) continue;
            if (col >= m) { rc = AIM_ERR_PRECISION; break; }
            for (int32_t mu = 0; mu < nao; ++mu)
                X[(size_t)mu * (size_t)m + (size_t)col] = SV[(size_t)mu * (size_t)nao + (size_t)i] / sqrt(Se[i]);
            ++col;
        }
        if (rc == AIM_OK && col != m) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, nao, 1.0, H_start, X, 0.0, T);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, X, T, 0.0, Fcore);
    if (rc == AIM_OK) rc = aim_dsyev(m, Fcore, core_ev, Ucore);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, Ucore, 0.0, Ccore);
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < m; ++p)
            for (int32_t mu = 0; mu < nao; ++mu)
                Ccore_mo[(size_t)p * (size_t)nao + (size_t)mu] = Ccore[(size_t)mu * (size_t)m + (size_t)p];
    }
    int32_t n_level = 0;
    if (rc == AIM_OK) {
        level_start[0] = 0;
        for (int32_t i = 1; i < m; ++i) {
            if (fabs(core_ev[i] - core_ev[i - 1]) > AIM_SCF_LEVEL_TOL * fmax(1.0, fabs(core_ev[i])))
                level_start[++n_level] = i;
        }
        ++n_level;
        level_start[n_level] = m;
    }
    int32_t n_unit = 0;
    if (rc == AIM_OK && axial_exact) {
        for (int32_t lev = 0; lev < n_level; ++lev)
            for (int32_t i = level_start[lev]; i < level_start[lev + 1]; ++i) space[i] = lev;
        aim_axial_orbitals *plan = NULL;
        rc = aim_axial_orbitals_create(basis, S, H_start, m, Ccore_mo, space, 1e-7, &plan);
        if (rc == AIM_OK && plan) {
            for (int32_t lev = 0; lev < n_level && rc == AIM_OK; ++lev) {
                const int32_t first = level_start[lev], last = level_start[lev + 1];
                double level_mean = 0.0;
                for (int32_t i = first; i < last; ++i) level_mean += core_ev[i];
                level_mean /= (double)(last - first);
                int32_t copied = 0;
                for (int32_t i = first; i < last; ++i) {
                    const int32_t partner = plan->partner[i];
                    if (partner < first || partner >= last) { rc = AIM_ERR_PRECISION; break; }
                    if (partner < i) continue;
                    const int32_t d = (partner == i) ? 1 : 2;
                    if (n_unit >= m || copied + d > last - first) { rc = AIM_ERR_PRECISION; break; }
                    unit_start[n_unit] = first + copied;
                    unit_energy[n_unit] = level_mean * (double)d;
                    ++n_unit;
                    const int32_t out_col = first + copied;
                    for (int32_t a = 0; a < d; ++a) {
                        const int32_t src_col = (a == 0) ? i : partner;
                        for (int32_t r = 0; r < m; ++r)
                            Uadapt[(size_t)r * (size_t)m + (size_t)(out_col + a)] =
                                plan->Q[(size_t)r * (size_t)m + (size_t)src_col];
                    }
                    copied += d;
                }
                if (rc == AIM_OK && copied != last - first) rc = AIM_ERR_PRECISION;
            }
        }
        aim_axial_orbitals_destroy(plan);
    } else if (rc == AIM_OK) {
        const int32_t n_ops = aim_ints_sym_n_ops(sym);
        if (n_ops <= 1 || (size_t)n_ops > SIZE_MAX / (size_t)n_ops / sizeof(int32_t) ||
            (size_t)n_ops > SIZE_MAX / 9u / sizeof(double)) rc = AIM_ERR_UNSUPPORTED;
        int32_t *mul = (rc == AIM_OK) ? (int32_t *)malloc((size_t)n_ops * (size_t)n_ops * sizeof(int32_t)) : NULL;
        double *R = (rc == AIM_OK) ? (double *)malloc((size_t)n_ops * 9u * sizeof(double)) : NULL;
        aim_sym_rep *rep = NULL;
        if (rc == AIM_OK && (!mul || !R)) rc = AIM_ERR_NOMEM;
        for (int32_t g = 0; g < n_ops && rc == AIM_OK; ++g) {
            if (aim_ints_sym_op_matrix(sym, g, R + 9u * (size_t)g) != AIM_OK) { rc = AIM_ERR_PRECISION; break; }
            for (int32_t h = 0; h < n_ops; ++h)
                mul[(size_t)g * (size_t)n_ops + (size_t)h] = aim_ints_sym_mul(sym, g, h);
        }
        if (rc == AIM_OK) rc = aim_sym_rep_create(n_ops, mul, R, 1e-7, &rep);
        for (int32_t lev = 0; lev < n_level && rc == AIM_OK; ++lev) {
            const int32_t first = level_start[lev], last = level_start[lev + 1];
            const int32_t dlevel = last - first;
            if (dlevel > 256 || (size_t)n_ops > SIZE_MAX / (size_t)dlevel / (size_t)dlevel / sizeof(double)) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            const size_t d2 = (size_t)dlevel * (size_t)dlevel;
            double *Clevel = (double *)malloc((size_t)dlevel * (size_t)nao * sizeof(double));
            double *SClevel = (double *)malloc((size_t)dlevel * (size_t)nao * sizeof(double));
            double *Cimage = (double *)malloc((size_t)dlevel * (size_t)nao * sizeof(double));
            double *Ulevel = (double *)calloc((size_t)n_ops * d2, sizeof(double));
            if (!Clevel || !SClevel || !Cimage || !Ulevel) {
                free(Clevel); free(SClevel); free(Cimage); free(Ulevel);
                rc = AIM_ERR_NOMEM;
                break;
            }
            memcpy(Clevel, Ccore_mo + (size_t)first * (size_t)nao,
                   (size_t)dlevel * (size_t)nao * sizeof(double));
            rc = aim_dgemm(0, 0, dlevel, nao, nao, 1.0, Clevel, S, 0.0, SClevel);
            for (int32_t g = 0; g < n_ops && rc == AIM_OK; ++g) {
                rc = aim_ints_sym_ao_image(sym, g, dlevel, Clevel, Cimage);
                if (rc == AIM_OK)
                    rc = aim_dgemm(0, 1, dlevel, dlevel, nao, 1.0, SClevel, Cimage, 0.0,
                                   Ulevel + (size_t)g * d2);
            }
            double level_mean = 0.0;
            for (int32_t i = first; i < last; ++i) level_mean += core_ev[i];
            level_mean /= (double)dlevel;
            int32_t copied = 0;
            const int32_t n_irrep = aim_sym_rep_n_irrep(rep);
            for (int32_t ir = 0; ir < n_irrep && rc == AIM_OK; ++ir) {
                const int32_t d = aim_sym_rep_irrep_dim(rep, ir);
                if (d < 1 || d > dlevel || dlevel % d != 0) continue;
                const int32_t max_copies = dlevel / d;
                const size_t nb = (size_t)max_copies * (size_t)d * (size_t)dlevel;
                double *irrep_basis = (double *)calloc(nb, sizeof(double));
                if (!irrep_basis) { rc = AIM_ERR_NOMEM; break; }
                int32_t copies = 0;
                double residual = 0.0;
                rc = aim_sym_rep_partner_bases(rep, ir, dlevel, Ulevel, max_copies,
                                               irrep_basis, &copies, &residual);
                for (int32_t copy = 0; copy < copies && rc == AIM_OK; ++copy) {
                    if (n_unit >= m || copied + d > dlevel) { rc = AIM_ERR_PRECISION; break; }
                    const int32_t out_first = copied;
                    for (int32_t a = 0; a < d; ++a)
                        for (int32_t i = 0; i < dlevel; ++i)
                            Uadapt[(size_t)(first + i) * (size_t)m + (size_t)(first + out_first + a)] =
                                irrep_basis[((size_t)copy * (size_t)d + (size_t)a) * (size_t)dlevel + (size_t)i];
                    unit_start[n_unit] = first + out_first;
                    unit_energy[n_unit] = level_mean * (double)d;
                    ++n_unit;
                    copied += d;
                }
                free(irrep_basis);
            }
            if (rc == AIM_OK && copied != dlevel) rc = AIM_ERR_PRECISION;
            free(Clevel); free(SClevel); free(Cimage); free(Ulevel);
        }
        aim_sym_rep_destroy(rep);
        free(mul); free(R);
    }
    if (rc == AIM_OK) {
        unit_start[n_unit] = m;
        if (n_unit < 1) rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc == AIM_OK && spectrum_out) {
        spectrum_out->dim = (int32_t *)malloc((size_t)n_unit * sizeof(int32_t));
        spectrum_out->energy = (double *)malloc((size_t)n_unit * sizeof(double));
        if (!spectrum_out->dim || !spectrum_out->energy) {
            aim_scf_unit_spectrum_free(spectrum_out);
            rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t u = 0; u < n_unit; ++u) {
                spectrum_out->dim[u] = unit_start[u + 1] - unit_start[u];
                spectrum_out->energy[u] = unit_energy[u] / (double)spectrum_out->dim[u];
            }
            spectrum_out->n_unit = n_unit;
        }
    }
    if (rc == AIM_OK) rc = aim_scf_rohf_irrep_pick_rank(m, n_closed, n_open, n_unit,
                                                         unit_start, unit_energy, candidate_rank,
                                                         perm, unit_role, NULL);
    if (rc == AIM_ERR_UNSUPPORTED) *pattern_out = 0;
    else if (rc == AIM_OK) *pattern_out = 1;
    if (rc == AIM_OK && unit_map_out && unit_map_cap) {
        size_t used = 0;
        for (int32_t u = 0; u < n_unit; ++u) {
            const int32_t d = unit_start[u + 1] - unit_start[u];
            const char role = unit_role[u] == 1u ? 'C' : unit_role[u] == 2u ? 'O' : 'V';
            const int wrote = snprintf(unit_map_out + used, unit_map_cap - used, "%s%c%d",
                                       u ? "," : "", role, (int)d);
            if (wrote < 0 || (size_t)wrote >= unit_map_cap - used) {
                if (unit_map_cap > 4u) memcpy(unit_map_out + unit_map_cap - 4u, "...", 4u);
                break;
            }
            used += (size_t)wrote;
        }
    }
    if (rc == AIM_OK) {
        for (int32_t col = 0; col < m; ++col)
            for (int32_t r = 0; r < m; ++r)
                Uordered[(size_t)r * (size_t)m + (size_t)col] =
                    Uadapt[(size_t)r * (size_t)m + (size_t)perm[col]];
        /* Uadapt and the irrep permutation are expressed in the core-H MO basis, not in the
         * overlap-orthonormalizer basis. Apply them to Ccore so the complete-irrep labels
         * attached to each unit remain attached to the returned AO orbitals. */
        rc = aim_dgemm(0, 0, nao, m, m, 1.0, Ccore, Uordered, 0.0, Cfull);
        if (rc == AIM_OK) {
            *C_out = Cfull;
            Cfull = NULL;
        }
    }
    free(Swork); free(Se); free(SV); free(X); free(T); free(Fcore); free(Ucore);
    free(Ccore); free(Ccore_mo); free(Uadapt); free(Uordered); free(Cfull); free(core_ev);
    free(level_start); free(unit_start); free(unit_energy); free(perm); free(unit_role); free(space);
    return rc;
}

/* The ROHF Aufbau test uses a symmetry-preserving effective Fock matrix in the converged orbital basis. Convert that
 * same operator back to the retained AO span so a non-Aufbau full-group stationary point can seed the lowest complete
 * multiplet occupation of its own effective Hamiltonian. C_ao_major is the solver's [nao][nao] output layout; the
 * first m columns span the retained overlap range. */
static int32_t aim_scf_rohf_effective_fock_ao(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *rep,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open, const double *S, const double *H,
    const double *C_ao_major, double *F_ao_out)
{
    const int32_t n_occ = n_closed + n_open;
    const int32_t n_dm = (n_open > 0) ? 2 : 1;
    if (!ctx || !ints || !rep || !S || !H || !C_ao_major || !F_ao_out || nao < 1 || m < 1 || m > nao ||
        n_closed < 0 || n_open < 0 || n_closed > m - n_open) return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double) ||
        (size_t)nao > SIZE_MAX / (size_t)m / sizeof(double) ||
        (size_t)m > SIZE_MAX / (size_t)m / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t nm = (size_t)nao * (size_t)m;
    const size_t mm = (size_t)m * (size_t)m;
    if ((size_t)n_dm > SIZE_MAX / nn / sizeof(double)) return AIM_ERR_RANGE;
    double *D = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *J = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *K = (double *)calloc((size_t)n_dm * nn, sizeof(double));
    double *Fa = (double *)malloc(nn * sizeof(double));
    double *Fb = (double *)malloc(nn * sizeof(double));
    double *C = (double *)malloc(nm * sizeof(double));
    double *SC = (double *)malloc(nm * sizeof(double));
    double *T = (double *)malloc(nm * sizeof(double));
    double *Fa_mo = (double *)malloc(mm * sizeof(double));
    double *Fb_mo = (double *)malloc(mm * sizeof(double));
    double *Feff = (double *)malloc(mm * sizeof(double));
    int32_t rc = (D && J && K && Fa && Fb && C && SC && T && Fa_mo && Fb_mo && Feff) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        for (int32_t mu = 0; mu < nao; ++mu)
            memcpy(C + (size_t)mu * (size_t)m, C_ao_major + (size_t)mu * (size_t)nao, (size_t)m * sizeof(double));
        for (int32_t p = 0; p < n_occ; ++p) {
            for (int32_t mu = 0; mu < nao; ++mu) {
                const double c_mu = C[(size_t)mu * (size_t)m + (size_t)p];
                for (int32_t nu = 0; nu < nao; ++nu)
                    D[(size_t)mu * (size_t)nao + (size_t)nu] +=
                        c_mu * C[(size_t)nu * (size_t)m + (size_t)p];
            }
        }
        if (n_dm == 2) {
            for (int32_t p = 0; p < n_closed; ++p) {
                for (int32_t mu = 0; mu < nao; ++mu) {
                    const double c_mu = C[(size_t)mu * (size_t)m + (size_t)p];
                    for (int32_t nu = 0; nu < nao; ++nu)
                        D[nn + (size_t)mu * (size_t)nao + (size_t)nu] +=
                            c_mu * C[(size_t)nu * (size_t)m + (size_t)p];
                }
            }
        }
        rc = aim_scf_build_jk(ctx, ints, sym, rep, n_dm, nn, D, 0.0, J, K, NULL, NULL, NULL);
    }
    if (rc == AIM_OK) {
        for (size_t i = 0; i < nn; ++i) {
            if (n_dm == 1) {
                Fa[i] = H[i] + 2.0 * J[i] - K[i];
                Fb[i] = Fa[i];
            } else {
                Fa[i] = H[i] + J[i] + J[nn + i] - K[i];
                Fb[i] = H[i] + J[i] + J[nn + i] - K[nn + i];
            }
        }
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fa, C, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T, 0.0, Fa_mo);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fb, C, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T, 0.0, Fb_mo);
    }
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < m; ++p) {
            const int32_t cp = (p < n_closed) ? 0 : (p < n_occ) ? 1 : 2;
            for (int32_t q = 0; q < m; ++q) {
                const int32_t cq = (q < n_closed) ? 0 : (q < n_occ) ? 1 : 2;
                double value = 0.5 * (Fa_mo[(size_t)p * (size_t)m + (size_t)q] +
                                      Fb_mo[(size_t)p * (size_t)m + (size_t)q]);
                if (cp + cq == 1) value = Fb_mo[(size_t)p * (size_t)m + (size_t)q];
                else if (cp + cq == 3) value = Fa_mo[(size_t)p * (size_t)m + (size_t)q];
                Feff[(size_t)p * (size_t)m + (size_t)q] = value;
            }
        }
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, S, C, 0.0, SC);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, SC, Feff, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, nao, m, 1.0, T, SC, 0.0, F_ao_out);
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nao; ++i) {
            for (int32_t j = i; j < nao; ++j) {
                const double x = F_ao_out[(size_t)i * (size_t)nao + (size_t)j];
                const double y = F_ao_out[(size_t)j * (size_t)nao + (size_t)i];
                if (!isfinite(x) || !isfinite(y)) { rc = AIM_ERR_PRECISION; break; }
                const double v = 0.5 * (x + y);
                F_ao_out[(size_t)i * (size_t)nao + (size_t)j] = v;
                F_ao_out[(size_t)j * (size_t)nao + (size_t)i] = v;
            }
            if (rc != AIM_OK) break;
        }
    }
    free(D); free(J); free(K); free(Fa); free(Fb); free(C); free(SC); free(T);
    free(Fa_mo); free(Fb_mo); free(Feff);
    return rc;
}

static void aim_scf_rohf_trace_append(
    aim_scf_sym_report *rep, int32_t rank, int32_t start_status, int32_t certificate_status,
    int32_t solver_status, double alpha_defect, double beta_defect,
    double energy, int32_t aufbau_ok, const char *unit_map)
{
    if (!rep || !unit_map) return;
    const size_t cap = sizeof(rep->rohf_target_reoccupation_trace);
    const size_t used = strlen(rep->rohf_target_reoccupation_trace);
    if (used >= cap) return;
    const int wrote = snprintf(rep->rohf_target_reoccupation_trace + used, cap - used,
                               "%sr%d(start=%d,cert=%d,solve=%d,d=%.1e/%.1e,E=%.10f,auf=%d,%s)",
                               used ? ";" : "", rank, (int)start_status, (int)certificate_status,
                               (int)solver_status, alpha_defect, beta_defect, energy,
                               (int)aufbau_ok, unit_map);
    if (wrote < 0 || (size_t)wrote >= cap - used)
        rep->rohf_target_reoccupation_trace[cap - 1u] = '\0';
}

static void aim_scf_rohf_rank0_attempt_append(
    aim_scf_sym_report *rep, const char *origin, int32_t attempt,
    double initial_radius, int32_t max_iter, const aim_scf_solve_report *solve_report)
{
    if (!rep || !origin || !solve_report) return;
    char *trace = (strcmp(origin, "core0") == 0)
        ? rep->rohf_target_core_rank0_attempts : rep->rohf_target_rank0_attempts;
    const size_t cap = (strcmp(origin, "core0") == 0)
        ? sizeof(rep->rohf_target_core_rank0_attempts) : sizeof(rep->rohf_target_rank0_attempts);
    const size_t used = strlen(trace);
    if (used >= cap) return;
    const int wrote = snprintf(
        trace + used, cap - used,
        "%s%s-a%d(R=%.2g/%d,rc=%d,it=%d,g=%.2e,E=%.8f,%.*s)",
        used ? ";" : "", origin, (int)attempt, initial_radius, (int)max_iter,
        (int)solve_report->status, (int)solve_report->iterations,
        solve_report->orbital_gradient_max, solve_report->energy_ha,
        strcmp(origin, "core0") == 0 ? 60 : 190, solve_report->detail);
    if (wrote < 0 || (size_t)wrote >= cap - used)
        trace[cap - 1u] = '\0';
}

static int32_t aim_scf_rohf_density_certificate(
    const aim_wfn *basis, const aim_ints_sym *sym, int axial_exact, int32_t nao, int32_t m,
    const double *S, const double *H,
    int32_t n_closed, int32_t n_open, const double *C_ao_major,
    double *alpha_defect_out, double *beta_defect_out)
{
    if (alpha_defect_out) *alpha_defect_out = NAN;
    if (beta_defect_out) *beta_defect_out = NAN;
    if (nao < 1 || m < 1 || m > nao || n_closed < 0 || n_open < 0 || n_open > m ||
        n_closed > m - n_open || !C_ao_major)
        return AIM_ERR_ARG;
    const int32_t n_occ = n_closed + n_open;
    if (axial_exact) {
        if (!basis || !S || !H || (size_t)nao > SIZE_MAX / (size_t)m / sizeof(double) ||
            (size_t)m > SIZE_MAX / (size_t)m / (2u * sizeof(double))) return AIM_ERR_RANGE;
        double *C_mo_major = (double *)malloc((size_t)nao * (size_t)m * sizeof(double));
        double *D = (double *)calloc(2u * (size_t)m * (size_t)m, sizeof(double));
        double *P = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
        if (!C_mo_major || !D || !P) { free(C_mo_major); free(D); free(P); return AIM_ERR_NOMEM; }
        for (int32_t p = 0; p < m; ++p) {
            for (int32_t mu = 0; mu < nao; ++mu)
                C_mo_major[(size_t)p * (size_t)nao + (size_t)mu] = C_ao_major[(size_t)mu * (size_t)nao + (size_t)p];
            if (p < n_occ) D[(size_t)p * (size_t)m + (size_t)p] = 1.0;
            if (p < n_closed) D[(size_t)m * (size_t)m + (size_t)p * (size_t)m + (size_t)p] = 1.0;
        }
        aim_axial_orbitals *plan = NULL;
        int32_t rc = aim_axial_orbitals_create(basis, S, H, m, C_mo_major, NULL, 1e-7, &plan);
        double *defect_out[2] = {alpha_defect_out, beta_defect_out};
        int32_t certificate_status = rc;
        const size_t mm = (size_t)m * (size_t)m;
        for (int spin = 0; spin < 2 && plan; ++spin) {
            const double *original = D + (size_t)spin * mm;
            memcpy(P, original, mm * sizeof(double));
            const int32_t project_rc = aim_axial_orbitals_project(plan, P);
            if (project_rc != AIM_OK) {
                if (certificate_status == AIM_OK) certificate_status = project_rc;
                continue;
            }
            double defect = 0.0, scale = 1.0;
            for (size_t k = 0; k < mm; ++k) {
                scale = fmax(scale, fabs(original[k]));
                defect = fmax(defect, fabs(original[k] - P[k]));
            }
            defect /= scale;
            if (defect_out[spin]) *defect_out[spin] = defect;
            if (defect > AIM_NATIVE_SCF_DENSITY_TOL && certificate_status == AIM_OK)
                certificate_status = AIM_ERR_UNSUPPORTED;
        }
        aim_axial_orbitals_destroy(plan);
        free(C_mo_major); free(D); free(P);
        return certificate_status;
    }
    if (!sym || aim_ints_sym_n_ops(sym) <= 1 ||
        (size_t)nao > SIZE_MAX / (size_t)nao / (4u * sizeof(double)) ||
        (size_t)n_occ > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_UNSUPPORTED;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *rows = (double *)calloc((size_t)(n_occ > 0 ? n_occ : 1) * (size_t)nao, sizeof(double));
    double *D = (double *)calloc(4u * nn, sizeof(double));
    if (!rows || !D) { free(rows); free(D); return AIM_ERR_NOMEM; }
    for (int32_t p = 0; p < n_occ; ++p)
        for (int32_t mu = 0; mu < nao; ++mu)
            rows[(size_t)p * (size_t)nao + (size_t)mu] = C_ao_major[(size_t)mu * (size_t)nao + (size_t)p];
    int32_t rc = AIM_OK;
    if (n_occ > 0) rc = aim_dgemm(1, 0, nao, nao, n_occ, 1.0, rows, rows, 0.0, D);
    if (rc == AIM_OK && n_closed > 0)
        rc = aim_dgemm(1, 0, nao, nao, n_closed, 1.0, rows, rows, 0.0, D + nn);
    if (rc == AIM_OK) {
        memcpy(D + 2u * nn, D, 2u * nn * sizeof(double));
        rc = aim_ints_sym_project_density(sym, NULL, 2, D);
    }
    if (rc == AIM_OK) {
        double da = 0.0, db = 0.0, scale_a = 1.0, scale_b = 1.0;
        for (size_t k = 0; k < nn; ++k) {
            scale_a = fmax(scale_a, fabs(D[2u * nn + k]));
            scale_b = fmax(scale_b, fabs(D[3u * nn + k]));
            da = fmax(da, fabs(D[2u * nn + k] - D[k]));
            db = fmax(db, fabs(D[3u * nn + k] - D[nn + k]));
        }
        da /= scale_a;
        db /= scale_b;
        if (alpha_defect_out) *alpha_defect_out = da;
        if (beta_defect_out) *beta_defect_out = db;
        if (da > AIM_NATIVE_SCF_DENSITY_TOL || db > AIM_NATIVE_SCF_DENSITY_TOL) rc = AIM_ERR_UNSUPPORTED;
    }
    free(rows); free(D);
    return rc;
}

/* The normal RHF/ROHF path is the analytic Newton solver above. */

#define QCAVE_DIIS 8

/* Gaussian elimination with partial pivoting; returns 0 for a numerically singular system */
static int qcave_solve(int n, double *A, double *b)
{
    if (n <= 0 || n > QCAVE_DIIS + 1) return 0;
    int32_t piv[QCAVE_DIIS + 1];
    return aim_dgetrf(n, A, piv, NULL) == AIM_OK && aim_dgetrs(n, 1, A, piv, b, b) == AIM_OK;
}

/* out = op(A) B op(C) for square m x m matrices */
static int32_t qcave_triple(int m, int ta, const double *A, const double *B, int tc, const double *C, double *tmp,
                            double *out)
{
    int32_t rc = aim_dgemm(0, tc, m, m, m, 1.0, B, C, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(ta, 0, m, m, m, 1.0, A, tmp, 0.0, out);
    return rc;
}
/* The rotation of the occupied space that the next Roothaan step would make: the matrix K_ab = Feff_ab / (e_b - e_a) between each
 * occupied orbital a (closed, then open) and the orbitals b of a higher class (open, virtual), the denominator not below
 * AIM_SCF_GAP_MIN, and its largest singular value, sqrt of the largest eigenvalue of K K^t. The e are the energies of the
 * canonical orbitals of Feff, the eigenvalues of its closed, open and virtual diagonal blocks, and the Feff_ab are its elements
 * between those orbitals: a Roothaan step diagonalizes the blocks and rotates by K. It is the sine of the largest principal
 * angle to the next Roothaan iterate, an estimate of the error of the density that omits the response of the Fock operator to
 * the rotation and so reads low where the Hessian is softer than the orbital energy differences (benzene: 2e-8 at an iterate
 * whose density was 4e-7, in the sense of the root of the sum of the squares of the sines of the angles, from the solution).
 * The orbitals of an analytic Newton iterate are not canonical (each Cayley step mixes the orbitals of a class among themselves),
 * the diagonal elements of Feff in them are averages of orbital energies, and the matrix read from them is not the rotation of
 * the next step: the same iterate read 1e-9. */
#define AIM_SCF_GAP_MIN 0.05

int32_t aim_scf_rotation(int32_t m, int32_t n_closed, int32_t n_occ, const double *Feff_in, double *kappa_out)
{
    *kappa_out = 0.0;
    if (n_occ < 1 || n_occ >= m) return AIM_OK;
    const size_t mo = (size_t)m, no = (size_t)n_occ;
    double *Uc = (double *)calloc(mo * mo, sizeof(double));
    double *Tc = (double *)malloc(mo * mo * sizeof(double));
    double *Fc = (double *)malloc(mo * mo * sizeof(double));
    double *K = (double *)calloc(no * mo, sizeof(double));
    double *Gm = (double *)malloc(no * no * sizeof(double));
    double *w = (double *)malloc(no * sizeof(double));
    double *V = (double *)malloc(no * no * sizeof(double));
    int32_t rc = (Uc && Tc && Fc && K && Gm && w && V) ? AIM_OK : AIM_ERR_NOMEM;
    /* the canonical orbitals of each class, in the orbitals of the iterate: Uc = U_closed + U_open + U_virtual (block diagonal) */
    const int32_t lo[3] = {0, n_closed, n_occ}, hi[3] = {n_closed, n_occ, m};
    for (int cls = 0; cls < 3 && rc == AIM_OK; ++cls) {
        const size_t s = (size_t)(hi[cls] - lo[cls]), l0 = (size_t)lo[cls];
        if (s == 0) continue;
        double *B = (double *)malloc(s * s * sizeof(double));
        double *e = (double *)malloc(s * sizeof(double));
        double *Vb = (double *)malloc(s * s * sizeof(double));
        if (!B || !e || !Vb) {
            rc = AIM_ERR_NOMEM;
        } else {
            for (size_t i = 0; i < s; ++i)
                for (size_t j = 0; j < s; ++j) B[i * s + j] = Feff_in[(l0 + i) * mo + (l0 + j)];
            rc = aim_dsyev((int32_t)s, B, e, Vb);
            if (rc == AIM_OK)
                for (size_t i = 0; i < s; ++i)
                    for (size_t j = 0; j < s; ++j) Uc[(l0 + i) * mo + (l0 + j)] = Vb[i * s + j];
        }
        free(B); free(e); free(Vb);
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, 1.0, Feff_in, Uc, 0.0, Tc);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, m, 1.0, Uc, Tc, 0.0, Fc);
    if (rc == AIM_OK) {
        for (int32_t a = 0; a < n_occ; ++a) {
            for (int32_t b = (a < n_closed) ? n_closed : n_occ; b < m; ++b) {
                double den = Fc[(size_t)b * mo + (size_t)b] - Fc[(size_t)a * mo + (size_t)a];
                if (!(den > AIM_SCF_GAP_MIN)) den = AIM_SCF_GAP_MIN;
                K[(size_t)a * mo + (size_t)b] = Fc[(size_t)a * mo + (size_t)b] / den;
            }
        }
        rc = aim_dgemm(0, 1, n_occ, n_occ, m, 1.0, K, K, 0.0, Gm);
    }
    if (rc == AIM_OK) rc = aim_dsyev(n_occ, Gm, w, V);
    if (rc == AIM_OK) *kappa_out = sqrt(fabs(w[n_occ - 1]));
    free(Uc); free(Tc); free(Fc); free(K); free(Gm); free(w); free(V);
    return rc;
}
/* The average-of-configuration density of a closed shell (a symmetric reference of an open shell): the degenerate set that the
 * aufbau cutoff splits keeps its electrons shared equally by all its members to convergence, where the ordinary iteration shares
 * them only while the orbitals still move. The density and the Fock operator built from it have the whole group of the integrals
 * whatever the occupation of the shell, and the shell is the set [first, last) of the orbitals in ascending energy with the
 * electron pairs of the count that lie in it, (n_closed - first) / (last - first) per member. F is the AO matrix of the Fock
 * operator of the converged density (the caller's [nao * nao]); the spectrum of its levels, which are shells of the group, is
 * what says whether the cutoff is a boundary between shells (aim_scf_open_shell_find). */
typedef struct aim_scf_average {
    double *F;          /* [nao * nao] out: the Fock operator of the converged density */
    int32_t first, last;/* out: the shared set of the converged iteration, empty when the cutoff is a boundary of sets */
    double weight;      /* out: electron pairs per member of the shared set (1 when whole) */
    int32_t iterations; /* out */
} aim_scf_average;

/* RHF / ROHF (Roothaan effective Fock operator) with direct J and K and DIIS. ints may be NULL for one electron.
 * C_out[nao * nao]: orbitals in columns, occupied first. e_out: electronic energy. Returns 1 only if the orbital
 * gradient fell below AIM_NATIVE_SCF_GRADIENT_TOL (1e-7), the energy change below 1e-10 and the rotation of the occupied
 * space (aim_scf_rotation) below AIM_NATIVE_SCF_DENSITY_TOL. With avg (a closed shell, whole_levels 0) the iteration is the
 * average-of-configuration one (aim_scf_average): the shared set is held to convergence, the rotations among its members
 * are no part of the gradient or of the rotation that the criteria bound, and the Fock operator of the converged density is
 * returned. */
static int aim_geometry_scf_legacy(
    aim_ctx *ctx,
    const aim_ints *ints,
    const aim_ints_sym *sym,
    aim_scf_sym_report *rep,
    int32_t nao,
    int32_t n_closed,
    int32_t n_open,
    const double *S,
    const double *H,
    double level_shift,
    int damped_start,
    int max_iter,
    double *C_out,
    double *e_out,
    int whole_levels,
    const aim_scf_force *force,
    aim_scf_quality *quality,
    aim_scf_average *avg)
{
    size_t n = (size_t)nao, nn = n * n;
    int32_t n_occ = n_closed + n_open, n_dm = (n_open > 0) ? 2 : 1;
    if (nn > (SIZE_MAX / sizeof(double) - 2 * n) / (20 + 2 * QCAVE_DIIS)) return 0;
    double *work = (double *)calloc((size_t)(20 + 2 * QCAVE_DIIS) * nn + 2 * n, sizeof(double));
    if (!work) return 0;
    double *Us = work, *X = Us + nn, *U = X + nn, *C = U + nn, *D = C + nn, *J = D + 2 * nn, *K = J + 2 * nn;
    double *Fa = K + 2 * nn, *Fb = Fa + nn, *fa = Fb + nn, *fb = fa + nn, *Feff = fb + nn, *G = Feff + nn;
    double *T1 = G + nn, *T2 = T1 + nn, *Fx = T2 + nn, *hist_F = Fx + nn, *hist_e = hist_F + QCAVE_DIIS * nn;
    double *Fdamp = hist_e + QCAVE_DIIS * nn, *ev = Fdamp + nn, *s_ev = ev + n;
    int done = 0;
    int32_t rc = AIM_OK;
    double *ev0 = NULL, *C0 = NULL; /* the levels and orbitals of the core-Hamiltonian guess, for the split-shell analysis */
    if (quality) quality->aufbau_ok = 1; /* until the converged operator says otherwise (one electron has nothing to compare) */

    /* canonical orthogonalisation, dropping eigenvalues below 1e-9 of the largest (Principle 6) */
    rc = aim_dsyev(nao, S, s_ev, Us);
    if (rc != AIM_OK) goto out;
    double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    int m = 0;
    for (int32_t i = 0; i < nao; ++i) m += (s_ev[i] > 1e-9 * s_max);
    if (m < n_occ) goto out;
    if ((size_t)m * (size_t)m > INT32_MAX) goto out;
    int32_t mm = (int32_t)((size_t)m * (size_t)m);
    for (int32_t i = 0, k = 0; i < nao; ++i) {
        if (!(s_ev[i] > 1e-9 * s_max)) continue;
        for (int32_t mu = 0; mu < nao; ++mu) X[(size_t)mu * m + k] = Us[(size_t)mu * n + i] / sqrt(s_ev[i]);
        ++k;
    }
    /* core-Hamiltonian guess */
    rc = aim_dgemm(0, 0, nao, m, nao, 1.0, H, X, 0.0, T1);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, X, T1, 0.0, Fx);
    if (rc == AIM_OK) rc = aim_dsyev(m, Fx, ev, U);
    if (rc == AIM_OK && quality && n_open == 0 && ints) {
        ev0 = (double *)malloc((size_t)m * sizeof(double));
        C0 = (double *)malloc((size_t)nao * (size_t)m * sizeof(double));
        if (!ev0 || !C0) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            memcpy(ev0, ev, (size_t)m * sizeof(double));
            rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C0);
        }
    }
    if (rc == AIM_OK && whole_levels && n_open == 0) aim_scf_whole_level_choose(nao, m, n_closed, X, S, NULL, force, ev, U);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
    if (rc != AIM_OK) goto out;
    if (!ints) {
        *e_out = ev[0];
        for (int32_t mu = 0; mu < nao; ++mu) {
            rc = aim_dcopy(m, C + (size_t)mu * (size_t)m, C_out + (size_t)mu * n);
            if (rc != AIM_OK) goto out;
        }
        done = 1;
        goto out;
    }

    double e_prev = 0.0, g_prev = INFINITY;
    int n_hist = 0, next = 0;
    for (int iter = 0; iter < max_iter; ++iter) {
        rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
        if (rc != AIM_OK) goto out;
        /* the degenerate set that the cutoff of a closed shell splits: [f_lo, f_hi), occupied alike (an equal share) */
        int32_t f_lo = 0, f_hi = 0;
        double f_w = 1.0;
        if (!whole_levels && n_open == 0 && n_closed > 0 && n_closed < m && (avg || g_prev > AIM_SCF_FRAC_GRADIENT) &&
            ev[n_closed] - ev[n_closed - 1] <= AIM_SCF_DEGENERACY_TOL) {
            f_lo = n_closed - 1;
            f_hi = n_closed + 1;
            while (f_lo > 0 && ev[f_lo] - ev[f_lo - 1] <= AIM_SCF_DEGENERACY_TOL) --f_lo;
            while (f_hi < m && ev[f_hi] - ev[f_hi - 1] <= AIM_SCF_DEGENERACY_TOL) ++f_hi;
            f_w = (double)(n_closed - f_lo) / (double)(f_hi - f_lo);
        }
        const int32_t n_rows = (f_hi > f_lo) ? f_hi : n_occ;
        for (int32_t k = 0; k < n_rows; ++k) {
            const double sc = (k >= f_lo && k < f_hi) ? sqrt(f_w) : 1.0;
            for (int32_t mu = 0; mu < nao; ++mu)
                T2[(size_t)k * n + (size_t)mu] = sc * C[(size_t)mu * (size_t)m + (size_t)k];
        }
        rc = aim_dgemm(1, 0, nao, nao, n_rows, 1.0, T2, T2, 0.0, D);
        if (rc == AIM_OK && n_dm == 2)
            rc = aim_dgemm(1, 0, nao, nao, n_closed, 1.0, T2, T2, 0.0, D + nn);
        if (rc != AIM_OK) goto out;
        rc = aim_scf_build_jk(ctx, ints, sym, rep, n_dm, nn, D, AIM_INTS_TAU_DEFAULT, J, K, NULL, NULL, NULL);
        if (rc != AIM_OK) goto out;
        const double *Db = (n_dm == 2) ? D + nn : D;
        int32_t nn_i = (int32_t)nn;
        rc = aim_dcopy(nn_i, H, Fa);
        if (rc == AIM_OK) rc = aim_dcopy(nn_i, H, Fb);
        if (rc == AIM_OK) rc = aim_daxpy(nn_i, 1.0, J, Fa);
        if (rc == AIM_OK && n_dm == 2) rc = aim_daxpy(nn_i, 1.0, J + nn, Fa);
        if (rc == AIM_OK && n_dm == 1) rc = aim_daxpy(nn_i, 1.0, J, Fa);
        if (rc == AIM_OK) rc = aim_daxpy(nn_i, -1.0, K, Fa);
        if (rc == AIM_OK) rc = aim_daxpy(nn_i, 1.0, J, Fb);
        if (rc == AIM_OK && n_dm == 2) rc = aim_daxpy(nn_i, 1.0, J + nn, Fb);
        if (rc == AIM_OK && n_dm == 1) rc = aim_daxpy(nn_i, 1.0, J, Fb);
        if (rc == AIM_OK) rc = aim_daxpy(nn_i, -1.0, (n_dm == 2) ? K + nn : K, Fb);
        if (rc != AIM_OK) goto out;
        rc = aim_dcopy(nn_i, H, T2);
        if (rc == AIM_OK) rc = aim_daxpy(nn_i, 1.0, Fa, T2);
        if (rc == AIM_OK) rc = aim_dcopy(nn_i, H, T1);
        if (rc == AIM_OK) rc = aim_daxpy(nn_i, 1.0, Fb, T1);
        double e_a = 0.0, e_b = 0.0;
        if (rc == AIM_OK) rc = aim_ddot(nn_i, D, T2, &e_a);
        if (rc == AIM_OK) rc = aim_ddot(nn_i, Db, T1, &e_b);
        if (rc != AIM_OK) goto out;
        double e = 0.5 * (e_a + e_b);
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fa, C, 0.0, T1);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fa);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fb, C, 0.0, T1);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fb);
        if (rc != AIM_OK) goto out;
        double g_max = 0.0;
        for (int a = 0; a < m; ++a) {
            int ca = (a < n_closed) ? 0 : ((a < n_occ) ? 1 : 2);
            for (int b = 0; b < m; ++b) {
                int cb = (b < n_closed) ? 0 : ((b < n_occ) ? 1 : 2);
                double v = 0.5 * (fa[a * m + b] + fb[a * m + b]);
                if (ca + cb == 1) v = fb[a * m + b];        /* closed-open */
                else if (ca + cb == 3) v = fa[a * m + b];   /* open-virtual */
                Feff[a * m + b] = v;
                /* members of the set that the cutoff splits share their electrons: no rotation among them */
                const int shared = (a >= f_lo && a < f_hi && b >= f_lo && b < f_hi);
                G[a * m + b] = (ca == cb || shared) ? 0.0 : ((ca < cb) ? v : -v);
                if (ca != cb && !shared) g_max = fmax(g_max, fabs(v));
            }
        }
        g_prev = g_max;
        if (iter > 0 && (f_hi == f_lo || avg) && g_max < AIM_NATIVE_SCF_GRADIENT_TOL && fabs(e - e_prev) < 1e-10) {
            /* the gradient is small; the density is when the rotation that the gradient asks for is */
            double kappa = 0.0;
            const double *F_rot = Feff;
            if (avg && f_hi > f_lo) {
                /* the members of the shared set rotate into one another without changing the density: no part of the rotation */
                rc = aim_dcopy(mm, Feff, T2);
                if (rc != AIM_OK) goto out;
                for (int32_t a = f_lo; a < f_hi; ++a)
                    for (int32_t b = f_lo; b < f_hi; ++b)
                        if (a != b) T2[(size_t)a * (size_t)m + (size_t)b] = 0.0;
                F_rot = T2;
            }
            rc = aim_scf_rotation(m, n_closed, n_occ, F_rot, &kappa);
            if (rc != AIM_OK) goto out;
            if (kappa < AIM_NATIVE_SCF_DENSITY_TOL) {
                if (avg) {
                    if (avg->F) {
                        rc = aim_dcopy((int32_t)nn, Fa, avg->F);
                        if (rc != AIM_OK) goto out;
                    }
                    avg->first = f_lo;
                    avg->last = f_hi;
                    avg->weight = f_w;
                    avg->iterations = iter + 1;
                }
                if (quality) {
                    /* the energies of the effective Fock operator: closed below open below virtual */
                    double hi_closed = -INFINITY, lo_open = INFINITY, hi_open = -INFINITY, lo_virt = INFINITY;
                    for (int a = 0; a < m; ++a) {
                        const double e_diag = Feff[(size_t)a * (size_t)m + (size_t)a];
                        if (a < n_closed) hi_closed = fmax(hi_closed, e_diag);
                        else if (a < n_occ) { lo_open = fmin(lo_open, e_diag); hi_open = fmax(hi_open, e_diag); }
                        else lo_virt = fmin(lo_virt, e_diag);
                    }
                    double gap = -INFINITY;
                    if (n_closed > 0 && isfinite(fmin(lo_open, lo_virt))) gap = fmax(gap, hi_closed - fmin(lo_open, lo_virt));
                    if (n_open > 0 && isfinite(lo_virt)) gap = fmax(gap, hi_open - lo_virt);
                    quality->aufbau_gap = gap;
                    quality->aufbau_ok = !(gap > AIM_SCF_AUFBAU_TOL);
                    if (ev0 && C0 && sym) {
                        /* only a density that the group of the molecule does not leave invariant is a broken symmetry: two orbitals of
                         * different irreps that the core Hamiltonian has within AIM_SCF_LEVEL_TOL (the 2s combinations of two atoms far
                         * apart) are a level of it and not a shell, and their occupations are the business of the aufbau principle */
                        uint8_t act_ops[AIM_SYM_MAX_OPS];
                        double dfx = 0.0;
                        const int32_t n_act_ops = aim_ints_sym_select(sym, 1, D, AIM_SCF_SPLIT_DENSITY_TOL, act_ops, &dfx);
                        if (n_act_ops >= 0 && n_act_ops < aim_ints_sym_n_ops(sym)) {
                            rc = aim_scf_split_analysis(nao, m, S, D, ev0, C0, quality);
                            if (rc != AIM_OK) goto out;
                        }
                    }
                }
                *e_out = e;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    rc = aim_dcopy(m, C + (size_t)mu * (size_t)m, C_out + (size_t)mu * n);
                    if (rc != AIM_OK) goto out;
                }
                done = 1;
                goto out;
            }
        }
        e_prev = e;
        rc = qcave_triple(m, 0, U, Feff, 1, U, T1, Fx);
        if (rc != AIM_OK) goto out;
        if (damped_start && g_max > 0.1 && iter < 40 && n_hist == 0) {
            /* average with the previous operator until the gradient is small enough for extrapolation */
            if (iter > 0) {
                rc = aim_dscal(mm, 0.7, Fx);
                if (rc == AIM_OK) rc = aim_daxpy(mm, 0.3, Fdamp, Fx);
                if (rc != AIM_OK) goto out;
            }
            rc = aim_dcopy(mm, Fx, Fdamp);
            if (rc == AIM_OK) rc = aim_dcopy(mm, Fx, T2);
            if (rc != AIM_OK) goto out;
            rc = aim_dsyev(m, T2, ev, U);
            if (rc != AIM_OK) goto out;
            if (whole_levels && n_open == 0) aim_scf_whole_level_choose(nao, m, n_closed, X, S, C, force, ev, U);
            continue;
        }
        /* DIIS in the orthonormal basis X */
        rc = aim_dcopy(mm, Fx, hist_F + (size_t)next * nn);
        if (rc == AIM_OK)
            rc = qcave_triple(m, 0, U, G, 1, U, T1, hist_e + (size_t)next * nn);
        if (rc != AIM_OK) goto out;
        next = (next + 1) % QCAVE_DIIS;
        if (n_hist < QCAVE_DIIS) ++n_hist;
        int last = (next + QCAVE_DIIS - 1) % QCAVE_DIIS;
        rc = aim_dcopy(mm, hist_F + (size_t)last * nn, Fx);
        if (rc != AIM_OK) goto out;
        for (int used = n_hist; used >= 2; --used) {
            double B[(QCAVE_DIIS + 1) * (QCAVE_DIIS + 1)], rhs[QCAVE_DIIS + 1];
            int dim = used + 1, slot[QCAVE_DIIS];
            for (int i = 0; i < used; ++i) slot[i] = (next + QCAVE_DIIS - 1 - i) % QCAVE_DIIS;
            double scale = 0.0;
            for (int i = 0; i < used; ++i) {
                for (int j = 0; j < used; ++j) {
                    double v = 0.0;
                    rc = aim_ddot(mm, hist_e + (size_t)slot[i] * nn,
                                  hist_e + (size_t)slot[j] * nn, &v);
                    if (rc != AIM_OK) goto out;
                    B[i * dim + j] = v;
                    scale = fmax(scale, fabs(v));
                }
            }
            if (!(scale > 0.0)) break;
            for (int i = 0; i < used; ++i) {
                for (int j = 0; j < used; ++j) B[i * dim + j] /= scale;
                B[i * dim + used] = B[used * dim + i] = 1.0;
                rhs[i] = 0.0;
            }
            B[used * dim + used] = 0.0;
            rhs[used] = 1.0;
            if (!qcave_solve(dim, B, rhs)) continue;
            memset(Fx, 0, (size_t)m * m * sizeof(double));
            for (int i = 0; i < used; ++i) {
                rc = aim_daxpy(mm, rhs[i], hist_F + (size_t)slot[i] * nn, Fx);
                if (rc != AIM_OK) goto out;
            }
            break;
        }
        if (level_shift > 0.0) {
            for (int a = 0; a < m; ++a)
                for (int k = 0; k < m; ++k)
                    T2[(size_t)a * (size_t)m + (size_t)k] = U[(size_t)a * (size_t)m + (size_t)k] *
                        ((k < n_closed) ? 0.0 : ((k < n_occ) ? 0.5 : 1.0));
            rc = aim_dgemm(0, 1, m, m, m, level_shift, T2, U, 1.0, Fx);
            if (rc != AIM_OK) goto out;
        }
        rc = aim_dcopy(mm, Fx, T2);
        if (rc != AIM_OK) goto out;
        rc = aim_dsyev(m, T2, ev, U);
        if (rc != AIM_OK) goto out;
        if (whole_levels && n_open == 0) aim_scf_whole_level_choose(nao, m, n_closed, X, S, C, force, ev, U);
    }
out:
    free(work);
    free(ev0); free(C0);
    return done;
}

/* ---------------------------------------------------------------------------------------------------------------------------
 * The open degenerate shell of a closed-shell full-group target.
 *
 * A closed-shell determinant of the whole group occupies complete shells (irreducible units) of the group, so one with an aufbau
 * occupation exists only when the n_closed lowest orbitals of its Fock operator end at a boundary between shells. When the cutoff
 * falls inside a shell the determinant is not a state of the group: neutral dodecahedral C20 (Ih) holds two electrons in the
 * four-fold g_u shell (the Hueckel HOMO), whose terms are 1A_g + 1G_g + 1H_g and 3T_1g + 3T_2g, and no closed-shell singlet determinant
 * has Ih symmetry whatever the basis. The state of the group is multiconfigurational (GASSCF with the shell active).
 *
 * The test is the average-of-configuration density of the group: the electrons of the shell that the cutoff splits are shared equally
 * by its members (aim_scf_average), the density and the Fock operator have the whole group, and the levels of that Fock operator, split
 * into the irreducible units that the target start builds (aim_scf_rohf_full_group_start), say whether the count of closed orbitals can
 * be made of whole units in ascending energy. It is checked before the search of full-group candidates, which costs a trust-region
 * Newton solve per candidate and ends with a generic refusal (the orbital rotations of C20 in STO-3G, 2400, were above a cap of 512
 * until 1.1.1 and the target refused with a status of the tangent before any physics). The verdict is taken only when the iteration
 * converged and the shell is isolated, a gap of AIM_SCF_OPEN_SHELL_GAP below and above (a near-degenerate pair of shells is the
 * business of the search, which compares occupations); a closed shell with a gap at the cutoff passes unchanged.
 * ------------------------------------------------------------------------------------------------------------------------ */
#define AIM_SCF_OPEN_SHELL_GAP 0.05 /* Ha: the shell that the cutoff ends in is this far from the shells below and above */
#define AIM_SCF_OPEN_SHELL_SWAP_WINDOW 2.0 /* Ha: valence frontier window around the open AOC level for whole-unit inversion */
#define AIM_SCF_AVERAGE_MAX_ITER 60 /* the iteration is DIIS from the core-H guess: C20 converges in 10; a count that does not in 60 takes the search of candidates */

typedef struct aim_scf_open_shell {
    int32_t dim;        /* orbitals of the shell that the cutoff ends in */
    int32_t pairs;      /* electron pairs of the count that lie in it: n_closed minus the orbitals of the shells below */
    double  energy;     /* its orbital energy, Ha */
    double  gap_below, gap_above; /* to the next shell below and above, Ha (INFINITY: none) */
    int     invertible; /* 1 when a contiguous valence frontier block below or above matches the hole/particle deficit */
} aim_scf_open_shell;

static int aim_scf_units_reach(const int32_t *dims, int32_t lo, int32_t hi, int32_t target)
{
    if (target == 0) return 1;
    if (target < 0 || lo >= hi) return 0;
    uint8_t *reach = (uint8_t *)calloc((size_t)target + 1u, 1u);
    if (!reach) return 1;
    reach[0] = 1u;
    for (int32_t w = lo; w < hi; ++w)
        for (int32_t t = target; t >= dims[w]; --t)
            if (reach[t - dims[w]]) reach[t] = 1u;
    const int ok = reach[target];
    free(reach);
    return ok;
}

/* Whether the n_closed lowest orbitals of the spectrum of units end inside a shell that no whole combination of its units
 * completes: 1 with the shell in *out, 0 when the cutoff is a boundary between shells, or when the units of the level that it
 * ends in (an accidental degeneracy of two irreps) add up to the count. */
static int aim_scf_open_shell_find(const aim_scf_unit_spectrum *sp, int32_t n_closed, aim_scf_open_shell *out)
{
    memset(out, 0, sizeof(*out));
    out->gap_below = out->gap_above = INFINITY;
    if (!sp || sp->n_unit < 1 || n_closed < 1) return 0;
    int32_t u = 0, cum = 0;
    double below = NAN;
    while (u < sp->n_unit) {
        const double e = sp->energy[u];
        int32_t v = u + 1, level_dim = sp->dim[u];
        while (v < sp->n_unit && fabs(sp->energy[v] - e) <= AIM_SCF_LEVEL_TOL * fmax(1.0, fabs(e))) {
            level_dim += sp->dim[v];
            ++v;
        }
        if (cum + level_dim < n_closed) {
            cum += level_dim;
            below = e;
            u = v;
            continue;
        }
        if (cum + level_dim == n_closed) return 0;
        const int32_t r = n_closed - cum;
        uint8_t *reach = (uint8_t *)calloc((size_t)r + 1u, 1u);
        if (!reach) return 0;
        reach[0] = 1u;
        for (int32_t w = u; w < v; ++w)
            for (int32_t t = r; t >= sp->dim[w]; --t)
                if (reach[t - sp->dim[w]]) reach[t] = 1u;
        const int whole = reach[r];
        free(reach);
        if (whole) return 0;
        out->dim = level_dim;
        out->pairs = r;
        out->energy = e;
        if (isfinite(below)) out->gap_below = e - below;
        if (v < sp->n_unit) out->gap_above = sp->energy[v] - e;
        /* Check whether inverting a contiguous valence frontier block below or above the split AOC level can yield a
         * whole-unit closed-shell boundary (e.g. compact-basis HF: 4s^2 1p^2 can vacate 4s to fill 1p^4, whereas Ih C20
         * g_u^2 is flanked by h_g of dim 5 != 3 and t_2u of dim 3 != 1 and cannot invert). */
        const int32_t need_hole = level_dim - r;
        int invertible = 0;
        int32_t b_hi = u, hole_sum = 0;
        while (b_hi > 0 && hole_sum < need_hole) {
            const double eb = sp->energy[b_hi - 1];
            if (e - eb > AIM_SCF_OPEN_SHELL_SWAP_WINDOW) break;
            int32_t b_lo = b_hi - 1, b_dim = sp->dim[b_lo];
            while (b_lo > 0 && fabs(eb - sp->energy[b_lo - 1]) <= AIM_SCF_LEVEL_TOL * fmax(1.0, fabs(eb))) {
                --b_lo;
                b_dim += sp->dim[b_lo];
            }
            if (aim_scf_units_reach(sp->dim, b_lo, b_hi, need_hole - hole_sum)) {
                invertible = 1;
                break;
            }
            hole_sum += b_dim;
            if (hole_sum == need_hole) {
                invertible = 1;
                break;
            }
            b_hi = b_lo;
        }
        const int32_t need_part = r;
        int32_t a_lo = v, part_sum = 0;
        while (!invertible && a_lo < sp->n_unit && part_sum < need_part) {
            const double ea = sp->energy[a_lo];
            if (ea - e > AIM_SCF_OPEN_SHELL_SWAP_WINDOW) break;
            int32_t a_hi = a_lo + 1, a_dim = sp->dim[a_lo];
            while (a_hi < sp->n_unit && fabs(sp->energy[a_hi] - ea) <= AIM_SCF_LEVEL_TOL * fmax(1.0, fabs(ea))) {
                a_dim += sp->dim[a_hi];
                ++a_hi;
            }
            if (aim_scf_units_reach(sp->dim, a_lo, a_hi, need_part - part_sum)) {
                invertible = 1;
                break;
            }
            part_sum += a_dim;
            if (part_sum == need_part) {
                invertible = 1;
                break;
            }
            a_lo = a_hi;
        }
        out->invertible = invertible;
        return 1;
    }
    return 0;
}

/* The average-of-configuration density of a closed-shell count and the verdict on its shells. Returns 1 when the cutoff ends inside
 * an isolated open shell (the report holds it), 0 when it is a boundary of shells, when the iteration did not converge, or when the
 * shell is not isolated: the search of full-group candidates follows in each of those. v_nn is the nuclear repulsion (and field)
 * energy that makes the total energy of the report. */
static int aim_scf_open_shell_probe(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *srep, const aim_wfn *basis, int axial_exact,
    int32_t nao, int32_t n_closed, const double *S, const double *H, double v_nn)
{
    /* An Abelian finite group has only one-dimensional irreps, so that no shell of it can be split by a count of orbitals (an
     * accidental degeneracy is the business of the aufbau comparison of the search); the continuous axial group of a linear
     * molecule has two-dimensional ones whatever the finite group of its integrals. */
    if (!axial_exact) {
        const int32_t n_ops = aim_ints_sym_n_ops(sym);
        int abelian = 1;
        for (int32_t g = 0; g < n_ops && abelian; ++g)
            for (int32_t h = g + 1; h < n_ops && abelian; ++h)
                abelian = aim_ints_sym_mul(sym, g, h) == aim_ints_sym_mul(sym, h, g);
        if (abelian) return 0;
    }
    srep->rohf_target_open_checked = 1;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *C = (double *)calloc(nn, sizeof(double));
    double *F = (double *)calloc(nn, sizeof(double));
    if (!C || !F) { free(C); free(F); return 0; }
    aim_scf_average avg;
    memset(&avg, 0, sizeof(avg));
    avg.F = F;
    double e_avg = 0.0;
    const int ok = aim_geometry_scf_legacy(ctx, ints, sym, srep, nao, n_closed, 0, S, H, 0.0, 1, AIM_SCF_AVERAGE_MAX_ITER,
                                           C, &e_avg, 0, NULL, NULL, &avg);
    free(C);
    srep->rohf_target_open_iterations = avg.iterations;
    int open = 0;
    if (ok) {
        srep->rohf_target_open_converged = 1;
        srep->rohf_target_open_total_energy = e_avg + v_nn;
        aim_scf_unit_spectrum sp;
        memset(&sp, 0, sizeof(sp));
        double *C_units = NULL;
        int32_t pattern = -1;
        /* the units are built whether or not an occupation of them matches the count: the spectrum is what is read */
        (void)aim_scf_rohf_full_group_start(basis, sym, axial_exact, nao, S, F, n_closed, 0, 0, &C_units, &pattern, NULL, 0, &sp);
        free(C_units);
        aim_scf_open_shell shell;
        if (aim_scf_open_shell_find(&sp, n_closed, &shell) &&
            shell.gap_below >= AIM_SCF_OPEN_SHELL_GAP && shell.gap_above >= AIM_SCF_OPEN_SHELL_GAP) {
            open = shell.invertible ? 2 : 1;
            srep->rohf_target_open_dim = shell.dim;
            srep->rohf_target_open_pairs = shell.pairs;
            srep->rohf_target_open_energy = shell.energy;
            srep->rohf_target_open_gap_below = shell.gap_below;
            srep->rohf_target_open_gap_above = shell.gap_above;
        }
        aim_scf_unit_spectrum_free(&sp);
    }
    free(F);
    return open;
}

/* The wavefunction of the average-of-configuration reference (the internal target AIM_SCF_TARGET_AVERAGE_INTERNAL): the iteration of
 * aim_scf_average on a closed-shell count, then the canonical orbitals of the Fock operator of its density in ascending energy, all
 * of the retained span, with the occupations of the shared set (2 below it, 2 times the electron pairs per member in it, 0 above;
 * the shared set is the degenerate set of that Fock operator that the cutoff splits, the same rule as the iteration). The rows are
 * the seed of a GASSCF with the shell active whose orbital spaces are closed under the whole group: the closed rows below the shell
 * and the shell are complete sets of irreducible units. A count whose cutoff is a boundary of shells returns the closed-shell
 * determinant (occupations 2 and 0). It is a reference, not a determinant (the exchange cumulant of a determinant is not set). */
static aim_wfn *aim_scf_average_reference_wfn(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *srep, int32_t nao, int32_t n_closed,
    const double *S, const double *H, double v_nn, int32_t n_atoms, const double *atomic_Z, const double *atom_xyz, int32_t n_sh,
    const int32_t *sh_a, const int32_t *sh_l, const int32_t *sh_n, const double *exps, const double *cfs, int32_t is_cartesian,
    int32_t coeffs_are_norm, double *energy_out)
{
    const size_t n = (size_t)nao, nn = n * n;
    double *C = (double *)calloc(nn, sizeof(double));
    double *F = (double *)calloc(nn, sizeof(double));
    aim_scf_average avg;
    memset(&avg, 0, sizeof(avg));
    avg.F = F;
    double e_avg = 0.0;
    aim_wfn *res = NULL;
    double *Us = NULL, *s_ev = NULL, *X = NULL, *T = NULL, *Fx = NULL, *U = NULL, *ev = NULL, *Cc = NULL, *occ = NULL, *rows = NULL;
    int32_t m = 0;
    if (!C || !F) goto out;
    srep->rohf_target_open_checked = 1;
    if (!aim_geometry_scf_legacy(ctx, ints, sym, srep, nao, n_closed, 0, S, H, 0.0, 1, AIM_SCF_AVERAGE_MAX_ITER, C, &e_avg, 0,
                                 NULL, NULL, &avg)) {
        aim_error_detail_set("the average-of-configuration iteration of %d closed orbitals did not converge in %d iterations",
                             (int)n_closed, (int)AIM_SCF_AVERAGE_MAX_ITER);
        goto out;
    }
    srep->rohf_target_open_converged = 1;
    srep->rohf_target_open_iterations = avg.iterations;
    srep->rohf_target_open_total_energy = e_avg + v_nn;
    /* canonical orbitals of the converged Fock operator in the retained span (canonical orthogonalization, as the iteration) */
    Us = (double *)calloc(nn, sizeof(double));
    s_ev = (double *)calloc(n, sizeof(double));
    if (!Us || !s_ev || aim_dsyev(nao, S, s_ev, Us) != AIM_OK) goto out;
    const double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    for (int32_t i = 0; i < nao; ++i) m += (s_ev[i] > 1e-9 * s_max);
    if (m < n_closed + 1) goto out;
    X = (double *)calloc(n * (size_t)m, sizeof(double));
    T = (double *)calloc(n * (size_t)m, sizeof(double));
    Fx = (double *)calloc((size_t)m * (size_t)m, sizeof(double));
    U = (double *)calloc((size_t)m * (size_t)m, sizeof(double));
    ev = (double *)calloc((size_t)m, sizeof(double));
    Cc = (double *)calloc(n * (size_t)m, sizeof(double));
    occ = (double *)calloc((size_t)m, sizeof(double));
    rows = (double *)calloc(n * (size_t)m, sizeof(double));
    if (!X || !T || !Fx || !U || !ev || !Cc || !occ || !rows) goto out;
    for (int32_t i = 0, k = 0; i < nao; ++i) {
        if (!(s_ev[i] > 1e-9 * s_max)) continue;
        for (int32_t mu = 0; mu < nao; ++mu) X[(size_t)mu * (size_t)m + (size_t)k] = Us[(size_t)mu * n + (size_t)i] / sqrt(s_ev[i]);
        ++k;
    }
    if (aim_dgemm(0, 0, nao, m, nao, 1.0, F, X, 0.0, T) != AIM_OK || aim_dgemm(1, 0, m, m, nao, 1.0, X, T, 0.0, Fx) != AIM_OK ||
        aim_dsyev(m, Fx, ev, U) != AIM_OK || aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, Cc) != AIM_OK) goto out;
    /* the shared set of this operator: the degenerate set that the cutoff splits, as in the iteration */
    int32_t lo = n_closed, hi = n_closed;
    if (n_closed < m && ev[n_closed] - ev[n_closed - 1] <= AIM_SCF_DEGENERACY_TOL) {
        lo = n_closed - 1;
        hi = n_closed + 1;
        while (lo > 0 && ev[lo] - ev[lo - 1] <= AIM_SCF_DEGENERACY_TOL) --lo;
        while (hi < m && ev[hi] - ev[hi - 1] <= AIM_SCF_DEGENERACY_TOL) ++hi;
    }
    const double pairs_per_member = (hi > lo) ? (double)(n_closed - lo) / (double)(hi - lo) : 1.0;
    for (int32_t p = 0; p < m; ++p) occ[p] = (p < lo) ? 2.0 : ((p < hi) ? 2.0 * pairs_per_member : 0.0);
    for (int32_t p = 0; p < m; ++p)
        for (int32_t mu = 0; mu < nao; ++mu) rows[(size_t)p * n + (size_t)mu] = Cc[(size_t)mu * (size_t)m + (size_t)p];
    res = aim_wfn_create_gto(n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, is_cartesian ? 1 : 0,
                             coeffs_are_norm ? 1 : 0, m, occ, rows);
    if (!res) goto out;
    res->pair_unavailable = 1;
    res->scf_conv = AIM_NATIVE_SCF_DENSITY_TOL;
    double norm = 0.0;
    for (int32_t p = 0; p < m; ++p) {
        double orbital_norm = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            double overlap_c = 0.0;
            for (int32_t nu = 0; nu < nao; ++nu) overlap_c += S[(size_t)mu * n + (size_t)nu] * rows[(size_t)p * n + (size_t)nu];
            orbital_norm += rows[(size_t)p * n + (size_t)mu] * overlap_c;
        }
        norm += occ[p] * orbital_norm;
    }
    if (!(fabs(norm - res->nelec) <= 1e-8 * fmax(1.0, fabs(res->nelec)))) {
        aim_error_detail_set("average-of-configuration reference: the density norm %.16g disagrees with %.16g electrons", norm, res->nelec);
        aim_wfn_destroy(res);
        res = NULL;
        goto out;
    }
    res->norm_n = norm;
    res->norm_nelec = res->nelec;
    res->norm_known = 1;
    srep->rohf_target_open_dim = (hi > lo) ? hi - lo : 0;
    srep->rohf_target_open_pairs = (hi > lo) ? n_closed - lo : 0;
    srep->rohf_target_open_energy = (hi > lo) ? ev[lo] : 0.0;
    if (hi > lo) {
        srep->rohf_target_open_gap_below = (lo > 0) ? ev[lo] - ev[lo - 1] : INFINITY;
        srep->rohf_target_open_gap_above = (hi < m) ? ev[hi] - ev[hi - 1] : INFINITY;
        snprintf(srep->flag, sizeof(srep->flag),
                 "average-of-configuration reference, not a determinant: %d closed orbitals below a shell of %d degenerate orbitals "
                 "(%.6f Ha) that holds %d of its %d spin orbitals, shared equally by its members; the density has the whole group of "
                 "the integrals; E %.9f Ha of the density (the Hartree-Fock functional of the shared occupations)",
                 (int)lo, (int)(hi - lo), ev[lo], (int)(2 * (n_closed - lo)), (int)(2 * (hi - lo)), e_avg + v_nn);
    } else {
        snprintf(srep->flag, sizeof(srep->flag),
                 "average-of-configuration reference of a count whose cutoff is a boundary of shells: the closed-shell determinant, E %.9f Ha",
                 e_avg + v_nn);
    }
    res->scf_sym = *srep;
    if (energy_out) *energy_out = e_avg + v_nn;
out:
    free(C); free(F); free(Us); free(s_ev); free(X); free(T); free(Fx); free(U); free(ev); free(Cc); free(occ); free(rows);
    return res;
}

static int32_t aim_scf_axial_orientation(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *srep, const aim_wfn *basis,
    int32_t nao, int32_t n_closed, int32_t n_open, const double *S, const double *H,
    const double *electric_field_xyz, double *C_orb, double *e_scf);

aim_wfn *aim_wfn_scf_shells_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_sh,
    const int32_t *sh_a,
    const int32_t *sh_l,
    const int32_t *sh_n,
    const double *exps,
    const double *cfs,
    int32_t is_cartesian,
    int32_t coeffs_are_norm,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    if (!atomic_Z || !atom_xyz || n_atoms < 1 || n_atoms > AIM_MAX_SQUARE / 7 || multiplicity < 0 ||
        (target != AIM_SCF_TARGET_LOWEST && target != AIM_SCF_TARGET_FULL_GROUP &&
         (int32_t)target != AIM_SCF_TARGET_AVERAGE_INTERNAL) ||
        n_sh < 1 || !sh_a || !sh_l || !sh_n || !exps || !cfs ||
        !aim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        (electric_field_xyz && !aim_all_finite(electric_field_xyz, 3))) return NULL;
    double electrons = -(double)net_charge;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (!(atomic_Z[a] > 0.0 && atomic_Z[a] <= INT32_MAX)) return NULL;
        electrons += atomic_Z[a];
    }
    double integer_electrons = round(electrons);
    if (integer_electrons < 1 || integer_electrons > INT32_MAX || fabs(electrons - integer_electrons) > 1e-9) return NULL;
    int32_t nelec = (int32_t)integer_electrons;
    int32_t mult = (multiplicity >= 1) ? multiplicity : ((nelec & 1) ? 2 : 1);
    int32_t n_open = mult - 1;
    if (n_open < 0 || n_open > nelec || ((nelec - n_open) & 1) != 0) {
        return NULL;
    }
    int32_t n_closed = (nelec - n_open) / 2;
    int32_t n_occ = n_closed + n_open;

    int64_t nao64 = 0;
    for (int32_t s = 0; s < n_sh; ++s) {
        if (sh_a[s] < 0 || sh_a[s] >= n_atoms || sh_n[s] <= 0) return NULL;
        int32_t ncomp = aim_shell_ncomp(sh_l[s], is_cartesian ? 1 : 0);
        if (ncomp <= 0) return NULL;
        nao64 += ncomp;
        if (nao64 > AIM_MAX_SQUARE) return NULL;
    }
    int32_t nao = (int32_t)nao64;

    double dummy_occ[1] = {1.0};
    double *dummy_C = (double *)calloc((size_t)nao, sizeof(double));
    if (!dummy_C) return NULL;
    dummy_C[0] = 1.0;
    aim_wfn *seed = aim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs,
        is_cartesian ? 1 : 0, coeffs_are_norm ? 1 : 0, 1, dummy_occ, dummy_C);
    free(dummy_C);
    if (seed && electric_field_xyz) {
        aim_em_field_spec spec = {0};
        memcpy(spec.efield, electric_field_xyz, sizeof(spec.efield));
        if (aim_wfn_set_em_field(seed, &spec) != AIM_OK) {
            aim_wfn_destroy(seed);
            seed = NULL;
        }
    }
    if (!seed || n_occ > nao) {
        aim_wfn_destroy(seed);
        return NULL;
    }

    size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *H = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *C_orb = (double *)calloc(nn, sizeof(double));

    double v_nn = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            double dx = atom_xyz[3*a+0] - atom_xyz[3*b+0];
            double dy = atom_xyz[3*a+1] - atom_xyz[3*b+1];
            double dz = atom_xyz[3*a+2] - atom_xyz[3*b+2];
            double r = sqrt(dx*dx + dy*dy + dz*dz);
            if (r == 0.0) {
                v_nn = INFINITY;
                break;
            }
            v_nn += atomic_Z[a] * atomic_Z[b] / r;
        }
    }

    double e_scf = 0.0;
    int converged = 0;
    aim_scf_quality q_best;
    memset(&q_best, 0, sizeof(q_best));
    q_best.aufbau_ok = 1;
    aim_error_detail_clear();
    int32_t one_electron_status = AIM_ERR_ARG;
    int32_t hamiltonian_status = AIM_ERR_ARG;
    int integral_handle_available = 0;
    int integrals_ok = isfinite(v_nn) && S && H && V && C_orb;
    if (integrals_ok) {
        one_electron_status = aim_md_int1e(seed, S, H, V);
        hamiltonian_status = one_electron_status;
        integrals_ok = one_electron_status == AIM_OK;
    }
    int32_t nn_i = (int32_t)nn;
    if (integrals_ok) {
        hamiltonian_status = aim_daxpy(nn_i, 1.0, V, H);
        integrals_ok = hamiltonian_status == AIM_OK;
    }
    if (integrals_ok && electric_field_xyz) {
        /* -mu.E gives +E.r for an electron and -Z E.R for a fixed nucleus. */
        double *r = (double *)calloc(nn, 3 * sizeof(double));
        hamiltonian_status = r ? aim_md_int1e_multipole(seed, NULL, 1, r, NULL) : AIM_ERR_NOMEM;
        integrals_ok = hamiltonian_status == AIM_OK;
        if (integrals_ok) {
            for (int axis = 0; axis < 3; ++axis) {
                double field = electric_field_xyz[axis];
                hamiltonian_status = aim_daxpy(nn_i, field, r + (size_t)axis * nn, H);
                if (hamiltonian_status != AIM_OK) {
                    integrals_ok = 0;
                    break;
                }
                for (int32_t a = 0; a < n_atoms; ++a) v_nn -= field * atomic_Z[a] * atom_xyz[3*a + axis];
            }
        }
        free(r);
    }
    aim_scf_sym_report srep;
    memset(&srep, 0, sizeof(srep));
    srep.block_check = -1;
    srep.rohf_reference_symmetry = -1;
    srep.rohf_reference_energy = NAN;
    srep.rohf_reference_alpha_defect = srep.rohf_reference_beta_defect = NAN;
    srep.rohf_target_alpha_defect = srep.rohf_target_beta_defect = NAN;
    srep.rohf_target_seed_alpha_defect = srep.rohf_target_seed_beta_defect = NAN;
    srep.rohf_target_solver_start_alpha_defect = srep.rohf_target_solver_start_beta_defect = NAN;
    srep.rohf_target_cayley_alpha_defect = srep.rohf_target_cayley_beta_defect = NAN;
    srep.rohf_target_covariance_failure_alpha_defect = srep.rohf_target_covariance_failure_beta_defect = NAN;
    srep.rohf_target_unrestricted_hessian_min = NAN;
    srep.rohf_target_constrained_hessian_min = NAN;
    srep.rohf_target_group_detection_status = AIM_ERR_UNSUPPORTED;
    srep.rohf_target_symmetry_build_status = AIM_ERR_UNSUPPORTED;
    srep.mode = aim_sym_mode(ctx);
    snprintf(srep.label, sizeof(srep.label), "%s", "C1");
    int axial_exact = 0;
    if (integrals_ok) {
        aim_ints *ints = (nelec >= 2) ? aim_ints_create(seed) : NULL;
        integral_handle_available = ints != NULL;
        /* The point group of the integrals: the nuclear frame and the field (the engine of the symmetry state), then the
         * basis, S and the core Hamiltonian, which must be invariant, so that the Fock builds below evaluate one shell
         * quartet per orbit (aim_ints_sym.c). --symmetry report and off, and --c1, build in C1. */
        aim_ints_sym *sym = NULL;
        if (ints && srep.mode == AIM_SYM_MODE_AUTO) {
            aim_sym_tols tols;
            aim_sym_group grp = {0};
            const int32_t tol_status = aim_sym_tolerances(ctx, AIM_NATIVE_SCF_DENSITY_TOL, &tols);
            if (tol_status == AIM_OK) {
                srep.rohf_target_group_detection_status = aim_sym_detect_atoms(
                    atomic_Z, NULL, electric_field_xyz, NULL, n_atoms, atom_xyz, tols.geom_tol, tols.field_tol, &grp);
            } else {
                srep.rohf_target_group_detection_status = tol_status;
            }
            if (srep.rohf_target_group_detection_status == AIM_OK) {
                axial_exact = grp.is_linear && grp.is_axial_exact;
                srep.rohf_target_symmetry_build_status = aim_ints_sym_create(
                    ints, &grp, atom_xyz, S, H, 1e-10, &sym, &srep);
                if (srep.rohf_target_symmetry_build_status != AIM_OK) {
                    aim_ints_sym_destroy(sym);
                    sym = NULL;
                }
                aim_sym_group_free(&grp);
            }
        }
        if ((int32_t)target == AIM_SCF_TARGET_AVERAGE_INTERNAL) {
            /* the internal target: the average-of-configuration reference, a seed of GASSCF with an open shell active */
            aim_wfn *reference = NULL;
            if (n_open != 0 || nelec < 2 || !ints || n_closed < 1)
                aim_error_detail_set("the average-of-configuration reference is a closed-shell count of at least two electrons");
            else
                reference = aim_scf_average_reference_wfn(ctx, ints, sym, &srep, nao, n_closed, S, H, v_nn, n_atoms, atomic_Z,
                                                          atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, is_cartesian, coeffs_are_norm,
                                                          scf_energy_out);
            aim_ints_sym_destroy(sym);
            aim_ints_destroy((aim_ints *)ints);
            free(H); free(V); free(S); free(C_orb);
            aim_wfn_destroy(seed);
            return reference;
        }
        if (target == AIM_SCF_TARGET_FULL_GROUP && (!sym || aim_ints_sym_n_ops(sym) <= 1))
            srep.rohf_target_status = 4;
        /* A closed-shell count whose aufbau cutoff ends inside an isolated non-invertible shell of the group has no
         * determinant of the whole group (aim_scf_open_shell_probe returns 1): refused by name before the search of
         * candidates. When an adjacent valence frontier block matches the hole/particle deficit (returns 2), the search
         * runs first and falls back to status 5 only if no aufbau full-group determinant exists. */
        int open_shell = 0;
        if (target == AIM_SCF_TARGET_FULL_GROUP && n_open == 0 && n_closed > 0 && nelec >= 2 && ints && sym &&
            aim_ints_sym_n_ops(sym) > 1) {
            open_shell = aim_scf_open_shell_probe(ctx, ints, sym, &srep, seed, axial_exact, nao, n_closed, S, H, v_nn);
            if (open_shell == 1) srep.rohf_target_status = 5;
        }
        if (open_shell != 1 && (nelec < 2 || ints)) {
            /* Explore multiple trust radii from the same one-electron guess. Each accepted iterate is an
             * analytic Newton step; the lowest aufbau stationary state is retained. */
            static const double radius[4] = {0.15, 0.45, 1.2, 2.5};
            static const int max_iter[4] = {120, 180, 260, 360};
            double *C_try = (double *)calloc(nn, sizeof(double)); /* zeroed: with a dependent basis only m columns are written */
            for (int attempt = 0; C_try && attempt < 4 && !(converged && (attempt >= 2 || !ints)); ++attempt) {
                double e_try = 0.0;
                aim_scf_quality q_try;
                memset(&q_try, 0, sizeof(q_try));
                if (!aim_geometry_scf_newton(ctx, ints, sym, &srep, nao, n_closed, n_open, S, H,
                                              radius[attempt], max_iter[attempt], C_try, &e_try, 0, NULL, &q_try,
                                              NULL, 0, NULL, seed, axial_exact, 0, NULL, 1.0)) {
                    free(q_try.split_V);
                    continue;
                }
                /* of two converged states the aufbau one, then the lower */
                if (!converged || (q_try.aufbau_ok && !q_best.aufbau_ok) ||
                    (q_try.aufbau_ok == q_best.aufbau_ok && e_try < e_scf - 1e-9)) {
                    e_scf = e_try;
                    memcpy(C_orb, C_try, nn * sizeof(double));
                    free(q_best.split_V);
                    q_best = q_try;
                } else {
                    free(q_try.split_V);
                }
                converged = 1;
            }
            /* A shell that the density splits between occupied and virtual orbitals is flagged. The two symmetric states that it is a
             * broken form of, the shell completed (every member occupied) and the shell emptied, are converged as well, with the
             * levels of the core Hamiltonian occupied whole: if the lower of them is lower than the state the iteration found, it landed in
             * the wrong state and the symmetric one is returned; if it is higher the broken symmetry is the answer. */
            if (target == AIM_SCF_TARGET_LOWEST && converged && ints && n_open == 0 &&
                q_best.n_split > 0 && q_best.split_V && C_try) {
                srep.symmetric_tried = 1;
                srep.e_broken = e_scf + v_nn;
                static const int sign_of[2] = {1, -1};
                static const int sym_attempt[2] = {0, 3};
                double e_any = 0.0, e_ok = 0.0;
                int have_any = 0, have_ok = 0, any_filled = 0;
                int ok_filled = 0;
                int32_t any_unrestricted_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
                int32_t any_constrained_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
                int32_t ok_unrestricted_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
                int32_t ok_constrained_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
                srep.e_sym_filled = srep.e_sym_emptied = 0.0;
                double *C_sym = (double *)calloc(nn, sizeof(double));
                for (int v = 0; C_sym && v < 2; ++v) {
                    aim_scf_force force;
                    force.V = q_best.split_V;
                    force.d = q_best.split_members;
                    force.sign = sign_of[v];
                    for (int k = 0; k < 2; ++k) {
                        const int a = sym_attempt[k];
                        double e_sym = 0.0;
                        aim_scf_quality q_sym;
                        memset(&q_sym, 0, sizeof(q_sym));
                        const int conv_sym = aim_geometry_scf_newton(ctx, ints, sym, &srep, nao, n_closed, n_open, S, H,
                                                                      radius[a], max_iter[a], C_try, &e_sym, 1, &force, &q_sym,
                                                                      NULL, 0, NULL, seed, axial_exact, 0, NULL, 1.0);
                        const int symmetric_density = (q_sym.n_split == 0);
                        free(q_sym.split_V);
                        if (!conv_sym || !symmetric_density) continue;
                        if (sign_of[v] > 0) srep.e_sym_filled = e_sym + v_nn;
                        else srep.e_sym_emptied = e_sym + v_nn;
                        /* a symmetric configuration need not be aufbau (the shell may lie above orbitals that stay empty): its energy
                         * is what is compared, and only an aufbau one can be the state that is returned */
                        if (!have_any || e_sym < e_any) {
                            e_any = e_sym;
                            any_filled = (sign_of[v] > 0);
                            any_unrestricted_stability = q_sym.stability_status;
                            any_constrained_stability = q_sym.constrained_stability_status;
                            have_any = 1;
                        }
                        if (q_sym.aufbau_ok && (!have_ok || e_sym < e_ok)) {
                            e_ok = e_sym;
                            memcpy(C_sym, C_try, nn * sizeof(double));
                            ok_filled = (sign_of[v] > 0);
                            ok_unrestricted_stability = q_sym.stability_status;
                            ok_constrained_stability = q_sym.constrained_stability_status;
                            have_ok = 1;
                        }
                        break;
                    }
                }
                if (have_any) {
                    srep.e_symmetric = e_any + v_nn;
                    srep.symmetric_filled = any_filled;
                    srep.symmetric_unrestricted_stability = any_unrestricted_stability;
                    srep.symmetric_constrained_stability = any_constrained_stability;
                }
                if (have_ok && e_ok < e_scf - 1e-9) {
                    e_scf = e_ok;
                    memcpy(C_orb, C_sym, nn * sizeof(double));
                    srep.symmetric_used = 1;
                    srep.e_symmetric = e_ok + v_nn;
                    srep.symmetric_filled = ok_filled;
                    srep.symmetric_unrestricted_stability = ok_unrestricted_stability;
                    srep.symmetric_constrained_stability = ok_constrained_stability;
                }
                free(C_sym);
            }
            /* A high-spin state is only called full-group when alpha and beta pass the finite full-group projector or
             * the actual continuous axial projector. Keep the ordinary stationary state and its energy as a separate
             * reference; a complete-eigenspace count miss is not a proof that the target state does not exist. */
            if (ints && sym && aim_ints_sym_n_ops(sym) > 1 &&
                ((converged && n_open > 0 && C_try) || target == AIM_SCF_TARGET_FULL_GROUP)) {
                srep.rohf_symmetry_group_kind = axial_exact ? 2 : 1;
                int32_t scf_rank = 0;
                const int32_t rank_rc = aim_scf_retained_rank(nao, S, &scf_rank);
                if (converged) srep.rohf_reference_energy = e_scf + v_nn;
                if (converged && rank_rc == AIM_OK) {
                    const int32_t ref_rc = aim_scf_rohf_density_certificate(
                        seed, sym, axial_exact, nao, scf_rank, S, H, n_closed, n_open, C_orb,
                        &srep.rohf_reference_alpha_defect, &srep.rohf_reference_beta_defect);
                    if (ref_rc == AIM_OK) srep.rohf_reference_symmetry = 1;
                    else if (ref_rc == AIM_ERR_UNSUPPORTED) srep.rohf_reference_symmetry = 0;
                }

                double *C_sym = (double *)calloc(nn, sizeof(double));
                double *C_full = (double *)calloc(nn, sizeof(double));
                double *C_start = NULL;
                double e_full = 0.0, attempt_alpha_defect = NAN, attempt_beta_defect = NAN;
                int have_full = 0, have_pattern = 0, no_pattern = 0;
                aim_scf_quality q_full;
                memset(&q_full, 0, sizeof(q_full));
                q_full.aufbau_ok = 0;
                int32_t pattern = -1;
                aim_error_detail_clear();
                const int32_t start_rc = aim_scf_rohf_full_group_start(
                    seed, sym, axial_exact, nao, S, H, n_closed, n_open, 0, &C_start, &pattern,
                    srep.rohf_target_unit_map, sizeof(srep.rohf_target_unit_map), NULL);
                srep.rohf_target_irrep_start_status = start_rc;
                if (start_rc != AIM_OK && aim_last_error_detail()[0])
                    snprintf(srep.rohf_target_start_detail, sizeof(srep.rohf_target_start_detail), "%.*s",
                             (int)sizeof(srep.rohf_target_start_detail) - 1, aim_last_error_detail());
                if (pattern == 1) have_pattern = 1;
                if (pattern == 0) no_pattern = 1;
                if (start_rc == AIM_OK && C_start && rank_rc == AIM_OK && scf_rank > 0) {
                    double *C_start_cert = (double *)calloc(nn, sizeof(double));
                    if (!C_start_cert) {
                        srep.rohf_target_seed_certificate_status = AIM_ERR_NOMEM;
                    } else {
                        for (int32_t mu = 0; mu < nao; ++mu)
                            memcpy(C_start_cert + (size_t)mu * (size_t)nao,
                                   C_start + (size_t)mu * (size_t)scf_rank,
                                   (size_t)scf_rank * sizeof(double));
                        srep.rohf_target_seed_certificate_status = aim_scf_rohf_density_certificate(
                            seed, sym, axial_exact, nao, scf_rank, S, H, n_closed, n_open, C_start_cert,
                            &srep.rohf_target_seed_alpha_defect, &srep.rohf_target_seed_beta_defect);
                    }
                    free(C_start_cert);
                    if (srep.rohf_target_seed_certificate_status != AIM_OK && !srep.rohf_target_start_detail[0])
                        snprintf(srep.rohf_target_start_detail, sizeof(srep.rohf_target_start_detail),
                                 "raw complete-irrep start covariance status %d (alpha %.6e, beta %.6e)",
                                 (int)srep.rohf_target_seed_certificate_status,
                                 srep.rohf_target_seed_alpha_defect, srep.rohf_target_seed_beta_defect);
                } else {
                    srep.rohf_target_seed_certificate_status =
                        (start_rc != AIM_OK) ? start_rc : (rank_rc != AIM_OK ? rank_rc : AIM_ERR_PRECISION);
                }
                if (start_rc == AIM_OK && C_start && C_sym && C_full && rank_rc == AIM_OK && scf_rank > 0) {
                    static const int sym_attempt[2] = {0, 3};
                    for (int attempt = 0; attempt < 2; ++attempt) {
                        aim_scf_quality q_sym;
                        memset(&q_sym, 0, sizeof(q_sym));
                        aim_scf_solve_report solve_attempt;
                        memset(&solve_attempt, 0, sizeof(solve_attempt));
                        double e_sym = 0.0;
                        const int a = sym_attempt[attempt];
                        const int conv_sym = aim_geometry_scf_newton(
                            ctx, ints, sym, &srep, nao, n_closed, n_open, S, H,
                            radius[a], max_iter[a], C_sym, &e_sym,
                            AIM_SCF_WHOLE_LEVELS_ROHF, NULL, &q_sym, C_start, scf_rank,
                            &solve_attempt, seed, axial_exact, 0, NULL, 1.0);
                        aim_scf_rohf_rank0_attempt_append(&srep, "core0", attempt, radius[a], max_iter[a], &solve_attempt);
                        if (conv_sym) {
                            double da = NAN, db = NAN;
                            const int32_t cert_rc = (rank_rc == AIM_OK)
                                ? aim_scf_rohf_density_certificate(seed, sym, axial_exact, nao, scf_rank, S, H,
                                                                   n_closed, n_open, C_sym, &da, &db)
                                : AIM_ERR_PRECISION;
                            if (isfinite(da) && isfinite(db) &&
                                (!isfinite(attempt_alpha_defect) || fmax(da, db) < fmax(attempt_alpha_defect, attempt_beta_defect))) {
                                attempt_alpha_defect = da;
                                attempt_beta_defect = db;
                            }
                            if (cert_rc == AIM_OK &&
                                (!have_full || (q_sym.aufbau_ok && !q_full.aufbau_ok) ||
                                 (q_sym.aufbau_ok == q_full.aufbau_ok && e_sym < e_full - 1e-9))) {
                                e_full = e_sym;
                                memcpy(C_full, C_sym, nn * sizeof(double));
                                q_full = q_sym;
                                q_full.split_V = NULL;
                                srep.rohf_target_alpha_defect = da;
                                srep.rohf_target_beta_defect = db;
                                srep.rohf_target_constrained_stability = q_sym.constrained_stability_status;
                                have_full = 1;
                            }
                        }
                        free(q_sym.split_V);
                    }
                    if (have_full && !q_full.aufbau_ok) {
                        double *F_effective = (double *)malloc(nn * sizeof(double));
                        double *C_alt = (double *)calloc(nn, sizeof(double));
                        int have_alt = 0;
                        double e_alt = 0.0, da_alt = NAN, db_alt = NAN;
                        aim_scf_quality q_alt;
                        memset(&q_alt, 0, sizeof(q_alt));
                        q_alt.aufbau_ok = 0;
                        int32_t fock_rc = (F_effective && C_alt)
                            ? aim_scf_rohf_effective_fock_ao(ctx, ints, sym, &srep, nao, scf_rank,
                                                             n_closed, n_open, S, H, C_full, F_effective)
                            : AIM_ERR_NOMEM;
                        if (fock_rc != AIM_OK)
                            aim_scf_rohf_trace_append(&srep, -1, fock_rc, fock_rc, fock_rc,
                                                      NAN, NAN, NAN, -1, "fock");
                        for (int32_t reseed_rank = 0;
                             fock_rc == AIM_OK && C_alt && reseed_rank < AIM_SCF_ROHF_MULTIPLET_RESEEDS;
                             ++reseed_rank) {
                            double *C_reseed = NULL;
                            char candidate_map[128] = {0};
                            int32_t reseed_pattern = -1;
                            int32_t reseed_rc = aim_scf_rohf_full_group_start(
                                seed, sym, axial_exact, nao, S, F_effective, n_closed, n_open, reseed_rank,
                                &C_reseed, &reseed_pattern, candidate_map, sizeof(candidate_map), NULL);
                            if (reseed_rc == AIM_ERR_UNSUPPORTED) break;
                            if (reseed_rc != AIM_OK || !C_reseed) {
                                aim_scf_rohf_trace_append(&srep, reseed_rank, reseed_rc, reseed_rc,
                                                          reseed_rc, NAN, NAN, NAN, -1, candidate_map);
                                free(C_reseed);
                                if (reseed_rc == AIM_ERR_NOMEM || reseed_rc == AIM_ERR_RANGE) break;
                                continue;
                            }
                            ++srep.rohf_target_reoccupation_candidates;
                            double *C_reseed_cert = (double *)calloc(nn, sizeof(double));
                            double da_start = NAN, db_start = NAN;
                            if (!C_reseed_cert) reseed_rc = AIM_ERR_NOMEM;
                            else {
                                for (int32_t mu = 0; mu < nao; ++mu)
                                    memcpy(C_reseed_cert + (size_t)mu * (size_t)nao,
                                           C_reseed + (size_t)mu * (size_t)scf_rank,
                                           (size_t)scf_rank * sizeof(double));
                                reseed_rc = aim_scf_rohf_density_certificate(
                                    seed, sym, axial_exact, nao, scf_rank, S, H, n_closed, n_open,
                                    C_reseed_cert, &da_start, &db_start);
                            }
                            free(C_reseed_cert);
                            if (reseed_rc != AIM_OK) {
                                aim_scf_rohf_trace_append(&srep, reseed_rank, AIM_OK, reseed_rc,
                                                          reseed_rc, da_start, db_start, NAN, -1, candidate_map);
                                free(C_reseed);
                                continue;
                            }
                            int have_rank = 0;
                            double e_rank = 0.0, da_rank = NAN, db_rank = NAN;
                            int32_t solve_status = AIM_ERR_CONVERGE;
                            double *C_rank_best = (double *)calloc(nn, sizeof(double));
                            if (!C_rank_best) {
                                aim_scf_rohf_trace_append(&srep, reseed_rank, AIM_OK, AIM_OK,
                                                          AIM_ERR_NOMEM, da_start, db_start, NAN, -1, candidate_map);
                                free(C_reseed);
                                break;
                            }
                            aim_scf_quality q_rank;
                            memset(&q_rank, 0, sizeof(q_rank));
                            q_rank.aufbau_ok = 0;
                            for (int attempt = 0; attempt < 2; ++attempt) {
                                aim_scf_quality q_try;
                                memset(&q_try, 0, sizeof(q_try));
                                aim_scf_solve_report solve_attempt;
                                memset(&solve_attempt, 0, sizeof(solve_attempt));
                                double e_try = 0.0;
                                const int a = sym_attempt[attempt];
                                const int conv_try = aim_geometry_scf_newton(
                                    ctx, ints, sym, &srep, nao, n_closed, n_open, S, H,
                                    radius[a], max_iter[a], C_sym, &e_try,
                                    AIM_SCF_WHOLE_LEVELS_ROHF, NULL, &q_try,
                                    C_reseed, scf_rank, &solve_attempt, seed, axial_exact, 0, NULL, 1.0);
                                if (reseed_rank == 0)
                                    aim_scf_rohf_rank0_attempt_append(
                                        &srep, "eff0", attempt, radius[a], max_iter[a], &solve_attempt);
                                if (conv_try) {
                                    double da = NAN, db = NAN;
                                    const int32_t cert_rc = aim_scf_rohf_density_certificate(
                                        seed, sym, axial_exact, nao, scf_rank, S, H, n_closed, n_open,
                                        C_sym, &da, &db);
                                    if (cert_rc == AIM_OK &&
                                        (!have_rank || (q_try.aufbau_ok && !q_rank.aufbau_ok) ||
                                         (q_try.aufbau_ok == q_rank.aufbau_ok && e_try < e_rank - 1e-9))) {
                                        e_rank = e_try;
                                        memcpy(C_rank_best, C_sym, nn * sizeof(double));
                                        free(q_rank.split_V);
                                        q_rank = q_try;
                                        q_rank.split_V = NULL;
                                        da_rank = da;
                                        db_rank = db;
                                        have_rank = 1;
                                        solve_status = AIM_OK;
                                    }
                                }
                                free(q_try.split_V);
                            }
                            aim_scf_rohf_trace_append(&srep, reseed_rank, AIM_OK, AIM_OK, solve_status,
                                                      have_rank ? da_rank : da_start,
                                                      have_rank ? db_rank : db_start,
                                                      have_rank ? e_rank : NAN,
                                                      have_rank ? q_rank.aufbau_ok : -1, candidate_map);
                            if (have_rank &&
                                (!have_alt || (q_rank.aufbau_ok && !q_alt.aufbau_ok) ||
                                 (q_rank.aufbau_ok == q_alt.aufbau_ok && e_rank < e_alt - 1e-9))) {
                                e_alt = e_rank;
                                memcpy(C_alt, C_rank_best, nn * sizeof(double));
                                da_alt = da_rank;
                                db_alt = db_rank;
                                free(q_alt.split_V);
                                q_alt = q_rank;
                                q_alt.split_V = NULL;
                                have_alt = 1;
                            }
                            free(q_rank.split_V);
                            free(C_rank_best);
                            free(C_reseed);
                        }
                        if (have_alt &&
                            ((!q_full.aufbau_ok && q_alt.aufbau_ok) ||
                             (q_full.aufbau_ok == q_alt.aufbau_ok && e_alt < e_full - 1e-9))) {
                            e_full = e_alt;
                            memcpy(C_full, C_alt, nn * sizeof(double));
                            free(q_full.split_V);
                            q_full = q_alt;
                            q_full.split_V = NULL;
                            srep.rohf_target_alpha_defect = da_alt;
                            srep.rohf_target_beta_defect = db_alt;
                            srep.rohf_target_constrained_stability = q_full.constrained_stability_status;
                        } else {
                            free(q_alt.split_V);
                        }
                        free(F_effective); free(C_alt);
                    }
                }
                if (!have_pattern && no_pattern) srep.rohf_target_status = 1;
                else if (have_full) {
                    srep.rohf_target_status = 3;
                    srep.rohf_target_energy = e_full + v_nn;
                    srep.rohf_target_aufbau_ok = q_full.aufbau_ok;
                    srep.rohf_target_unrestricted_stability = q_full.stability_status;
                    srep.rohf_target_unrestricted_hessian_min = q_full.hessian_min_eigenvalue;
                    srep.rohf_target_unrestricted_negative_modes = q_full.n_negative_modes;
                    srep.rohf_target_constrained_stability = q_full.constrained_stability_status;
                    srep.rohf_target_constrained_hessian_min = q_full.constrained_hessian_min_eigenvalue;
                    if (q_full.aufbau_ok &&
                        (target == AIM_SCF_TARGET_FULL_GROUP ||
                         (q_full.stability_status != AIM_SCF_STABILITY_UNSTABLE &&
                          e_full < e_scf - 1e-9))) {
                        e_scf = e_full;
                        memcpy(C_orb, C_full, nn * sizeof(double));
                        free(q_best.split_V);
                        q_best = q_full;
                        q_best.split_V = NULL;
                        srep.rohf_target_used = 1;
                        converged = 1;
                    }
                } else {
                    /* a tangent above the scratch limit is a refusal of its own, by name and with the size (status 6) */
                    srep.rohf_target_status = (srep.rohf_target_tangent_rotations > 0 &&
                                               srep.rohf_target_last_solver_status == AIM_ERR_RANGE) ? 6 : 2;
                    srep.rohf_target_alpha_defect = attempt_alpha_defect;
                    srep.rohf_target_beta_defect = attempt_beta_defect;
                }
                if (open_shell == 2 && !srep.rohf_target_used && srep.rohf_target_status != 6)
                    srep.rohf_target_status = 5;
                free(C_sym);
                free(C_full);
                free(C_start);
            }
            free(C_try);
            if (converged) aim_error_detail_clear();
            free(q_best.split_V);
            q_best.split_V = NULL;
            /* a state that breaks the continuous axial group is polished and put in its canonical orientation; the full-group
             * state of the target is invariant and is left alone (aim_scf_axial_orientation) */
            if (converged && ints) {
                (void)aim_scf_axial_orientation(ctx, ints, sym, &srep, seed, nao, n_closed, n_open, S, H, electric_field_xyz,
                                                C_orb, &e_scf);
            }
        }
        aim_ints_sym_destroy(sym);
        aim_scf_report_ints(ints, &srep);
        aim_ints_destroy(ints);
    }
    free(H); free(V);
    e_scf += v_nn;
    if (target == AIM_SCF_TARGET_FULL_GROUP && !srep.rohf_target_used) {
        if (srep.rohf_target_status == 1)
            aim_error_detail_set("no nested integer occupation of complete finite/axial irreducible core-H orbital multiplets matches the requested spin counts; no full-group target WFN was returned");
        else if (srep.rohf_target_status == 2)
            aim_error_detail_set(
                "full-group target status 2: irrep=%d %.35s; raw=%d %.1e/%.1e; reorth=%d/%d %.1e/%.1e; "
                "Cayley=%d fail=%d/%d %.1e/%.1e; last=%d %.25s; core-r0 %.55s; effective-r0 %.135s",
                (int)srep.rohf_target_irrep_start_status,
                srep.rohf_target_start_detail,
                (int)srep.rohf_target_seed_certificate_status,
                srep.rohf_target_seed_alpha_defect, srep.rohf_target_seed_beta_defect,
                (int)srep.rohf_target_solver_start_checks, (int)srep.rohf_target_solver_start_failures,
                srep.rohf_target_solver_start_alpha_defect, srep.rohf_target_solver_start_beta_defect,
                (int)srep.rohf_target_cayley_accepted_steps,
                (int)srep.rohf_target_covariance_failure_step, (int)srep.rohf_target_covariance_failure_status,
                srep.rohf_target_covariance_failure_alpha_defect, srep.rohf_target_covariance_failure_beta_defect,
                (int)srep.rohf_target_last_solver_status,
                srep.rohf_target_last_solver_detail,
                srep.rohf_target_core_rank0_attempts,
                srep.rohf_target_rank0_attempts);
        else if (srep.rohf_target_status == 5)
            aim_error_detail_set(
                "full-group target refused, open degenerate shell: the average-of-configuration density of the group puts the "
                "last of the %d closed orbitals inside a shell of %d degenerate orbitals (%.6f Ha; gaps %.3f below, %.3f above) that holds "
                "%d of its %d spin orbitals, so no closed-shell determinant of the whole group is aufbau; the state of the group is "
                "multiconfigurational, GASSCF with that shell active (aim_wfn_run_gasscf_ensemble)",
                (int)n_closed, (int)srep.rohf_target_open_dim, srep.rohf_target_open_energy, srep.rohf_target_open_gap_below,
                srep.rohf_target_open_gap_above, (int)(2 * srep.rohf_target_open_pairs), (int)(2 * srep.rohf_target_open_dim));
        else if (srep.rohf_target_status == 6)
            aim_error_detail_set(
                "full-group target refused, tangent above the scratch limit: the symmetry-preserving orbital tangent of %d rotations "
                "needs %.0f MiB of dense scratch, above the limit of %.0f MiB; no state was returned",
                (int)srep.rohf_target_tangent_rotations, srep.rohf_target_tangent_bytes / 1048576.0,
                (double)AIM_SCF_TANGENT_SCRATCH_BYTES / 1048576.0);
        else if (srep.rohf_target_status == 4)
            aim_error_detail_set(
                "full-group target has no nontrivial verified symmetry object: mode %d, frame status %d, "
                "integral-symmetry status %d, operations found/basis/verified %d/%d/%d, group %s: %.180s",
                (int)srep.mode, (int)srep.rohf_target_group_detection_status,
                (int)srep.rohf_target_symmetry_build_status,
                (int)srep.n_found, (int)srep.n_basis, (int)srep.n_verified,
                srep.label[0] ? srep.label : "C1", srep.note);
        else if (srep.rohf_target_status == 3 && !srep.rohf_target_aufbau_ok)
            aim_error_detail_set(
                "full-group target status 3: certified candidate E=%.12f Ha is not aufbau "
                "(alpha/beta defects %.2e/%.2e, unrestricted stability %d, constrained stability %d); "
                "effective-Fock rank0 attempts %.230s; multiplet candidates %.100s",
                srep.rohf_target_energy, srep.rohf_target_alpha_defect, srep.rohf_target_beta_defect,
                (int)srep.rohf_target_unrestricted_stability, (int)srep.rohf_target_constrained_stability,
                srep.rohf_target_rank0_attempts, srep.rohf_target_reoccupation_trace);
        else if (srep.rohf_target_status == 3)
            aim_error_detail_set(
                "full-group target status 3: certified aufbau candidate E=%.12f Ha was not returned "
                "(used=%d, unrestricted stability %d, constrained stability %d); effective-Fock rank0 attempts %.230s",
                srep.rohf_target_energy, (int)srep.rohf_target_used,
                (int)srep.rohf_target_unrestricted_stability, (int)srep.rohf_target_constrained_stability,
                srep.rohf_target_rank0_attempts);
        else if (srep.rohf_target_status == 0)
            aim_error_detail_set(
                "full-group target status 0 before candidate analysis: one-electron=%d Hamiltonian=%d ready=%d "
                "ERI-handle=%d, mode=%d, frame=%d, integral-symmetry=%d, operations=%d/%d/%d, group=%s; %.80s",
                (int)one_electron_status, (int)hamiltonian_status, integrals_ok, integral_handle_available,
                (int)srep.mode, (int)srep.rohf_target_group_detection_status,
                (int)srep.rohf_target_symmetry_build_status,
                (int)srep.n_found, (int)srep.n_basis, (int)srep.n_verified,
                srep.label[0] ? srep.label : "C1", srep.note);
        else
            aim_error_detail_set("full-group target failed with unrecognized internal status %d; no alternate state was returned",
                                 (int)srep.rohf_target_status);
        aim_wfn_destroy(seed);
        free(S); free(C_orb);
        return NULL;
    }
    if (!converged || !isfinite(e_scf)) {
        aim_wfn_destroy(seed);
        free(S); free(C_orb);
        return NULL;
    }
    srep.aufbau_checked = (nelec >= 2) ? 1 : 0;
    srep.aufbau_ok = q_best.aufbau_ok;
    srep.aufbau_gap = q_best.aufbau_gap;
    srep.n_split = q_best.n_split;
    srep.split_spread = q_best.split_spread;
    srep.split_energy = q_best.split_energy;
    srep.split_members = q_best.split_members;
    srep.split_occupied = q_best.split_occupied;
    if (!q_best.aufbau_ok && !(target == AIM_SCF_TARGET_FULL_GROUP && srep.rohf_target_used)) {
        aim_error_detail_set("native SCF refused a non-aufbau state: an occupied orbital lies %.3e Ha above a virtual one "
                             "(or above the open-shell orbitals) in the effective Fock operator of the converged density", q_best.aufbau_gap);
        aim_wfn_destroy(seed);
        free(S); free(C_orb);
        return NULL;
    }
    if (srep.symmetric_tried) {
        /* "higher by x Ha", "lower by x Ha" or "did not converge" for each of the two symmetric configurations */
        char fill_txt[40], empty_txt[40];
        if (srep.e_sym_filled == 0.0) snprintf(fill_txt, sizeof(fill_txt), "did not converge");
        else snprintf(fill_txt, sizeof(fill_txt), "%s by %.6g Ha", srep.e_sym_filled >= srep.e_broken ? "higher" : "lower",
                      fabs(srep.e_sym_filled - srep.e_broken));
        if (srep.e_sym_emptied == 0.0) snprintf(empty_txt, sizeof(empty_txt), "did not converge");
        else snprintf(empty_txt, sizeof(empty_txt), "%s by %.6g Ha", srep.e_sym_emptied >= srep.e_broken ? "higher" : "lower",
                      fabs(srep.e_sym_emptied - srep.e_broken));
        const int any_lower = (srep.e_symmetric != 0.0 && srep.e_symmetric < srep.e_broken);
        const char *symmetric_unrestricted =
            (srep.symmetric_unrestricted_stability == AIM_SCF_STABILITY_STABLE) ? "stable" :
            (srep.symmetric_unrestricted_stability == AIM_SCF_STABILITY_UNSTABLE) ? "unstable" : "unclassified";
        const char *symmetric_constrained =
            (srep.symmetric_constrained_stability == AIM_SCF_STABILITY_STABLE) ? "stable" :
            (srep.symmetric_constrained_stability == AIM_SCF_STABILITY_UNSTABLE) ? "unstable" : "unclassified";
        if (srep.symmetric_used) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "the first state had a shell of %d degenerate orbitals (core-Hamiltonian energy %.6g Ha) split across occupied and virtual "
                     "orbitals; a symmetric configuration is lower and is the state returned (the shell filled: %s; the shell emptied: %s; "
                     "unrestricted stability %s; symmetry-preserving tangent stability %s)",
                     (int)srep.split_members, srep.split_energy, fill_txt, empty_txt,
                     symmetric_unrestricted, symmetric_constrained);
        } else if (any_lower) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "symmetry-broken solution: the shell of %d degenerate orbitals (core-Hamiltonian energy %.6g Ha) is split across occupied "
                     "and virtual orbitals (%d occupied, occupation spread %.3g); a symmetric configuration is lower but not aufbau, so the "
                     "state returned is not the lowest (the shell filled: %s; the shell emptied: %s; unrestricted stability %s; "
                     "symmetry-preserving tangent stability %s)",
                     (int)srep.split_members, srep.split_energy, (int)srep.split_occupied, srep.split_spread,
                     fill_txt, empty_txt, symmetric_unrestricted, symmetric_constrained);
        } else {
            snprintf(srep.flag, sizeof(srep.flag),
                     "symmetry-broken solution: the shell of %d degenerate orbitals (core-Hamiltonian energy %.6g Ha) is split across occupied "
                     "and virtual orbitals (%d occupied, occupation spread %.3g); the symmetric configurations are not lower (the shell "
                     "filled: %s; the shell emptied: %s; unrestricted stability %s; symmetry-preserving tangent stability %s)%s",
                     (int)srep.split_members, srep.split_energy, (int)srep.split_occupied, srep.split_spread, fill_txt, empty_txt,
                     symmetric_unrestricted, symmetric_constrained,
                     (srep.e_sym_filled != 0.0 && srep.e_sym_emptied != 0.0) ? ": genuine broken symmetry" : "");
        }
        aim_error_detail_set("%s", srep.flag);
    } else if (srep.axial_orbit) {
        /* a state whose density breaks the continuous axial group without splitting the occupations of a degenerate level of
         * the core Hamiltonian (N2 in the compact basis, the triplet O2): said, and not compared */
        snprintf(srep.flag, sizeof(srep.flag),
                 "symmetry-broken solution: the density breaks the continuous axial symmetry of the molecule (a continuous orbit of "
                 "states of equal energy, relative range %.3g of the orientation functional) and %s; its symmetric "
                 "configurations were not compared; the symmetric multiconfigurational state is available through GASSCF",
                 srep.axial_variation, srep.axial_oriented ? "is returned in a canonical orientation"
                                                          : "its orientation about the axis could not be fixed");
        aim_error_detail_set("%s", srep.flag);
    }
    if (srep.rohf_symmetry_group_kind != 0 && (n_open > 0 || target == AIM_SCF_TARGET_FULL_GROUP)) {
        const char *group_kind = (srep.rohf_symmetry_group_kind == 2) ? "continuous axial group" : "finite full group";
        const char *state_kind = (n_open > 0) ? "ROHF" : "closed-shell HF";
        const char *reference = (srep.rohf_reference_symmetry == 1) ? "full-group" :
                                (srep.rohf_reference_symmetry == 0) ? "symmetry-broken" : "unverified";
        const char *unrestricted_stability =
            (srep.rohf_target_unrestricted_stability == AIM_SCF_STABILITY_STABLE) ? "stable" :
            (srep.rohf_target_unrestricted_stability == AIM_SCF_STABILITY_UNSTABLE) ? "unstable" : "unclassified";
        const char *constrained_stability =
            (srep.rohf_target_constrained_stability == AIM_SCF_STABILITY_STABLE) ? "stable" :
            (srep.rohf_target_constrained_stability == AIM_SCF_STABILITY_UNSTABLE) ? "unstable" : "unclassified";
        if (srep.rohf_target_status == 1) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "%s %s reference (E %.9f Ha, alpha/beta defects %.3g/%.3g); no nested integer occupation of complete finite/axial core-H irrep multiplets matched the requested spin counts, so a separate target was not tested and this does not establish that no full-group determinant exists",
                     reference, state_kind, srep.rohf_reference_energy, srep.rohf_reference_alpha_defect,
                     srep.rohf_reference_beta_defect);
        } else if (srep.rohf_target_status == 2) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "%s %s reference (E %.9f Ha, alpha/beta defects %.3g/%.3g); the irreducible-multiplet target was not certified under the %s",
                     reference, state_kind, srep.rohf_reference_energy, srep.rohf_reference_alpha_defect,
                     srep.rohf_reference_beta_defect, group_kind);
        } else if (srep.rohf_target_status == 3 && srep.rohf_target_used &&
                   isfinite(srep.rohf_reference_energy)) {
            /* The symmetric stationary state that was asked for by name, not the lowest state. A closed-shell one whose orbital
             * Hessian has certified negative modes is a saddle of the energy: a lower state exists, and it breaks the symmetry
             * when the tangent of the symmetry-preserving rotations is stable (otherwise the lowering is also within the symmetric
             * states). */
            char saddle[200];
            if (srep.rohf_target_unrestricted_stability == AIM_SCF_STABILITY_UNSTABLE && n_open == 0)
                snprintf(saddle, sizeof(saddle), "a saddle of the energy with %d certified negative orbital-Hessian modes (lowest curvature %.3g Ha)%s",
                         (int)srep.rohf_target_unrestricted_negative_modes, srep.rohf_target_unrestricted_hessian_min,
                         (srep.rohf_target_constrained_stability == AIM_SCF_STABILITY_STABLE)
                             ? ", whose lowering directions break the symmetry" : "");
            else
                snprintf(saddle, sizeof(saddle), "unrestricted stability %s", unrestricted_stability);
            snprintf(srep.flag, sizeof(srep.flag),
                     "full-group %s candidate returned (E %.9f Ha, alpha/beta defects %.3g/%.3g): the symmetric stationary state that was asked for, not the lowest state; the ordinary %s reference was E %.9f Ha; %s; symmetry-preserving tangent stability %s",
                     state_kind, srep.rohf_target_energy, srep.rohf_target_alpha_defect, srep.rohf_target_beta_defect,
                     reference, srep.rohf_reference_energy, saddle, constrained_stability);
        } else if (srep.rohf_target_status == 3 && srep.rohf_target_used) {
            char negative[120];
            negative[0] = '\0';
            if (srep.rohf_target_unrestricted_stability == AIM_SCF_STABILITY_UNSTABLE && n_open == 0)
                snprintf(negative, sizeof(negative), " (%d certified negative orbital-Hessian modes, lowest curvature %.3g Ha)",
                         (int)srep.rohf_target_unrestricted_negative_modes, srep.rohf_target_unrestricted_hessian_min);
            snprintf(srep.flag, sizeof(srep.flag),
                     "full-group %s candidate returned (E %.9f Ha, alpha/beta defects %.3g/%.3g): the symmetric stationary state that was asked for, not the lowest state; ordinary lowest-root attempts did not converge; unrestricted stability %s%s, symmetry-preserving tangent stability %s",
                     state_kind, srep.rohf_target_energy, srep.rohf_target_alpha_defect,
                     srep.rohf_target_beta_defect, unrestricted_stability, negative, constrained_stability);
        } else if (srep.rohf_target_status == 3 &&
                   srep.rohf_target_unrestricted_stability == AIM_SCF_STABILITY_UNSTABLE) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "%s %s reference returned (E %.9f Ha); a full-group stationary candidate at E %.9f Ha has a negative unrestricted orbital-Hessian mode (minimum %.3g Ha); symmetry-preserving tangent stability %s",
                     reference, state_kind, srep.rohf_reference_energy, srep.rohf_target_energy,
                     srep.rohf_target_unrestricted_hessian_min, constrained_stability);
        } else if (srep.rohf_target_status == 3 && !srep.rohf_target_aufbau_ok) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "%s %s reference returned (E %.9f Ha); a full-group stationary candidate at E %.9f Ha was certified but is not aufbau (alpha/beta defects %.3g/%.3g); symmetry-preserving tangent stability %s",
                     reference, state_kind, srep.rohf_reference_energy, srep.rohf_target_energy,
                     srep.rohf_target_alpha_defect, srep.rohf_target_beta_defect, constrained_stability);
        } else if (srep.rohf_target_status == 3) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "%s %s reference returned (E %.9f Ha); the certified full-group candidate is E %.9f Ha (alpha/beta defects %.3g/%.3g); unrestricted stability %s, symmetry-preserving tangent stability %s",
                     reference, state_kind, srep.rohf_reference_energy, srep.rohf_target_energy,
                     srep.rohf_target_alpha_defect, srep.rohf_target_beta_defect,
                     unrestricted_stability, constrained_stability);
        } else if (srep.rohf_reference_symmetry == 1) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "full-group ROHF state returned (E %.9f Ha, alpha/beta defects %.3g/%.3g)",
                     srep.rohf_reference_energy, srep.rohf_reference_alpha_defect,
                     srep.rohf_reference_beta_defect);
        }
        if (srep.flag[0]) aim_error_detail_set("%s", srep.flag);
    }

    double *occ_out = (double *)calloc((size_t)n_occ, sizeof(double));
    double *no_C    = (double *)calloc((size_t)(n_occ * nao), sizeof(double));
    if (!occ_out || !no_C) {
        free(occ_out); free(no_C); free(C_orb);
        free(S);
        aim_wfn_destroy(seed);
        return NULL;
    }
    for (int32_t k = 0; k < n_occ; ++k) {
        occ_out[k] = (k < n_closed) ? 2.0 : 1.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            no_C[k * nao + mu] = C_orb[mu * nao + k];
        }
    }
    aim_wfn *res = aim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs,
        is_cartesian ? 1 : 0, coeffs_are_norm ? 1 : 0, n_occ, occ_out, no_C);
    if (res && nelec >= 2) {
        if (n_open > 0) {
            /* high-spin restricted open shell: every singly occupied orbital is alpha */
            res->no_spin = (uint8_t *)calloc((size_t)n_occ, sizeof(uint8_t));
            for (int32_t k = n_closed; res->no_spin && k < n_occ; ++k) res->no_spin[k] = AIM_SPIN_ALPHA;
        }
        res->pair_unavailable = 1;
        if ((n_open > 0 && !res->no_spin) || aim_wfn_set_rhf_exchange_cumulant(res) != AIM_OK) {
            aim_wfn_destroy(res);
            res = NULL;
        }
    }
    if (res && electric_field_xyz) {
        aim_em_field_spec spec = {0};
        memcpy(spec.efield, electric_field_xyz, sizeof(spec.efield));
        aim_wfn_set_em_field(res, &spec);
    }
    /* a wavefunction that came out of the SCF loop declares how far it was converged; one electron is exact */
    if (res && nelec >= 2) res->scf_conv = AIM_NATIVE_SCF_DENSITY_TOL;
    /* The density norm is the integral of the final represented orbitals
     * against their AO overlap. Occupation counts alone do not establish it. */
    double represented_density_norm = NAN;
    if (res && S && res->nao == nao && nao > 0) {
        represented_density_norm = 0.0;
        for (int32_t p = 0; p < res->n_no; ++p) {
            double orbital_norm = 0.0;
            for (int32_t mu = 0; mu < res->nao; ++mu) {
                const double c_mu = res->no_C[(size_t)p * (size_t)res->nao + (size_t)mu];
                double overlap_c = 0.0;
                for (int32_t nu = 0; nu < res->nao; ++nu) {
                    overlap_c += S[(size_t)mu * (size_t)res->nao + (size_t)nu] *
                                 res->no_C[(size_t)p * (size_t)res->nao + (size_t)nu];
                }
                orbital_norm += c_mu * overlap_c;
            }
            represented_density_norm += res->no_occ[p] * orbital_norm;
        }
        const double norm_scale = fmax(1.0, fabs(res->nelec));
        if (isfinite(represented_density_norm) && represented_density_norm > 0.0 &&
            isfinite(res->nelec) && res->nelec > 0.0 &&
            fabs(represented_density_norm - res->nelec) <= 1e-8 * norm_scale) {
            res->norm_n = represented_density_norm;
            res->norm_nelec = res->nelec;
            res->norm_known = 1;
        }
    }
    if (res && !res->norm_known) {
        aim_error_detail_set("native SCF density norm %.16g disagrees with %.16g declared electrons",
                             represented_density_norm, res->nelec);
        aim_wfn_destroy(res);
        res = NULL;
    }
    if (res) res->scf_sym = srep;
    if (res && scf_energy_out) *scf_energy_out = e_scf;

    aim_wfn_destroy(seed);
    free(S); free(occ_out); free(no_C); free(C_orb);
    return res;
}

/* Compare the occupied alpha and beta projectors in a common AO basis. open_beta selects which spin carries
 * the ROHF open block. The comparison is gauge invariant inside each occupied space and rejects a different
 * stationary root even when its energy is accidentally close. */
static int aim_scf_lowest_root_match(
    int32_t nao, int32_t n_closed, int32_t n_open, int open_beta, const double *S,
    const double *C_reference, const double *C_candidate,
    double energy_reference, double energy_candidate,
    double *energy_delta_out, double *density_defect_out)
{
    if (nao < 1 || n_closed < 0 || n_open < 0 || n_open > nao || n_closed > nao - n_open ||
        (open_beta != 0 && open_beta != 1) ||
        !S || !C_reference || !C_candidate || !energy_delta_out || !density_defect_out ||
        !isfinite(energy_reference) || !isfinite(energy_candidate)) return 0;
    const size_t nn = (size_t)nao * (size_t)nao;
    if (!aim_all_finite(S, nn) || !aim_all_finite(C_reference, nn) || !aim_all_finite(C_candidate, nn)) return 0;
    const int32_t n_alpha = n_closed + (open_beta ? 0 : n_open);
    const int32_t n_beta = n_closed + (open_beta ? n_open : 0);
    const int32_t n_candidate = n_closed + n_open;
    double *SC_candidate = (double *)calloc(nn, sizeof(double));
    if (!SC_candidate) {
        aim_error_detail_set("could not allocate AO overlap work for the lowest-root identity check");
        return 0;
    }
    for (int32_t mu = 0; mu < nao; ++mu)
        for (int32_t q = 0; q < n_candidate; ++q)
            for (int32_t nu = 0; nu < nao; ++nu)
                SC_candidate[(size_t)mu * (size_t)nao + (size_t)q] +=
                    S[(size_t)mu * (size_t)nao + (size_t)nu] *
                    C_candidate[(size_t)nu * (size_t)nao + (size_t)q];
    double subspace_defect = 0.0;
    const int32_t spin_occ[2] = {n_alpha, n_beta};
    for (int spin = 0; spin < 2; ++spin) {
        const int32_t n_spin = spin_occ[spin];
        double overlap_norm2 = 0.0;
        for (int32_t p = 0; p < n_spin; ++p) {
            for (int32_t q = 0; q < n_spin; ++q) {
                double overlap = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    overlap += C_reference[(size_t)mu * (size_t)nao + (size_t)p] *
                               SC_candidate[(size_t)mu * (size_t)nao + (size_t)q];
                }
                overlap_norm2 += overlap * overlap;
            }
        }
        subspace_defect = fmax(subspace_defect,
                               sqrt(fmax(0.0, (double)n_spin - overlap_norm2)));
    }
    *energy_delta_out = energy_candidate - energy_reference;
    *density_defect_out = subspace_defect;
    const int matches = isfinite(*energy_delta_out) && isfinite(*density_defect_out) &&
                        fabs(*energy_delta_out) <= 1e-9 &&
                        *density_defect_out <= 10.0 * AIM_NATIVE_SCF_DENSITY_TOL;
    free(SC_candidate);
    return matches;
}

/* Geometry LOWEST has no incoming state identity to preserve. A candidate is eligible only after
 * the analytic solver's current-Hamiltonian stationarity checks, aufbau validation, and a Hessian
 * check that did not find a negative mode. Large spaces can remain honestly unclassified. */
#define AIM_NATIVE_SCF_ROOT_TIE_TOL 1e-10
static int aim_scf_lowest_candidate_eligible(
    int solver_ok, const aim_scf_solve_report *report, const aim_scf_quality *quality,
    int split_branch_certified)
{
    if (!solver_ok || !report || !quality || report->status != AIM_OK || !report->converged || !report->stationary ||
        !isfinite(report->energy_ha) ||
        !isfinite(report->orbital_gradient_max) || report->orbital_gradient_max > AIM_NATIVE_SCF_GRADIENT_TOL ||
        !quality->aufbau_ok || quality->stability_status == AIM_SCF_STABILITY_UNSTABLE) return 0;
    if (quality->n_split > 0 && !split_branch_certified) return 0;
    return 1;
}

static int aim_scf_lowest_candidate_precedes(
    double energy, int32_t start_id, int32_t stability,
    double best_energy, int32_t best_start_id, int32_t best_stability)
{
    if (!isfinite(energy)) return 0;
    if (!isfinite(best_energy)) return 1;
    if (energy < best_energy - AIM_NATIVE_SCF_ROOT_TIE_TOL) return 1;
    if (energy > best_energy + AIM_NATIVE_SCF_ROOT_TIE_TOL) return 0;
    /* A checked positive Hessian resolves an energy tie more strongly than an unclassified one.
     * Otherwise the core-H start is the stable deterministic label, followed by Fock and legacy. */
    if (stability != best_stability) {
        if (stability == AIM_SCF_STABILITY_STABLE) return 1;
        if (best_stability == AIM_SCF_STABILITY_STABLE) return 0;
    }
    return start_id < best_start_id;
}

/* The symmetric configurations of a split shell: the level V [nao x d] (the core-Hamiltonian orbitals of the most split level)
 * held occupied (the shell completed) and empty (the shell emptied) in a legacy SCF whose occupations are whole degenerate
 * levels, so that every density is invariant under the group. e_filled and e_emptied are the electronic energies of the two
 * configurations (have_filled, have_emptied: the run converged to a symmetric configuration), e_any the lowest of the two, e_ok
 * the lowest that is an aufbau state, whose orbitals are left in C_sym_best (nullable). C_work [nao x nao] is scratch. The
 * comparison depends on the shell and the Hamiltonian, not on the broken state.
 *
 * A converged run is a symmetric configuration of the comparison only when it is one: its density is invariant under the whole
 * group of the integrals (checked on the density itself, aim_ints_sym_select, as the legacy SCF does before it analyses a split;
 * a density can break the group by mixing distinct levels without splitting a degenerate one) and leaves no shell split, and the
 * level is occupied or empty as the run asked, the weight of the level in the occupied space being more than half of its members
 * for the shell completed and less than half for the shell emptied. A run that is not (the occupations of whole levels that contain
 * the level cannot be made with the electrons there are, or the forced pull does not apply: an open shell) is discarded, and the
 * next attempt is made. */
typedef struct aim_scf_symmetric_result {
    int    have_any, any_filled, have_ok, ok_filled, have_filled, have_emptied;
    double e_any, e_ok, e_filled, e_emptied;
} aim_scf_symmetric_result;

/* the weight of the level V [nao x d] in the occupied space of the orbitals C (leading dimension nao, the n_occ occupied first):
 * the sum over the members of the squared norm of their projection, between 0 and d; NAN when it cannot be computed */
static double aim_scf_level_weight(int32_t nao, int32_t n_occ, int32_t d, const double *S, const double *C, const double *V)
{
    if (nao < 1 || n_occ < 1 || d < 1 || !S || !C || !V) return NAN;
    double *SV = (double *)malloc((size_t)nao * (size_t)d * sizeof(double));
    if (!SV) return NAN;
    double w = NAN;
    if (aim_dgemm(0, 0, nao, d, nao, 1.0, S, V, 0.0, SV) == AIM_OK) {
        w = 0.0;
        for (int32_t i = 0; i < n_occ; ++i)
            for (int32_t j = 0; j < d; ++j) {
                double dot = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) dot += C[(size_t)mu * (size_t)nao + (size_t)i] * SV[(size_t)mu * (size_t)d + (size_t)j];
                w += dot * dot;
            }
    }
    free(SV);
    return w;
}

static void aim_scf_symmetric_comparison(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *srep,
    int32_t nao, int32_t n_closed, int32_t n_open, const double *S, const double *H,
    const double *split_V, int32_t split_members, double *C_work, double *C_sym_best,
    aim_scf_symmetric_result *out)
{
    static const double shift[4] = {0.0, 0.0, 0.3, 1.0};
    static const int damped[4] = {1, 0, 1, 1};
    static const int max_iter[4] = {120, 60, 200, 400};
    static const int sign_of[2] = {1, -1};
    static const int sym_attempt[2] = {0, 3};
    const size_t nn = (size_t)nao * (size_t)nao;
    memset(out, 0, sizeof(*out));
    for (int v = 0; v < 2; ++v) {
        aim_scf_force force;
        force.V = split_V;
        force.d = split_members;
        force.sign = sign_of[v];
        for (int k = 0; k < 2; ++k) {
            const int a = sym_attempt[k];
            double e_sym = 0.0;
            aim_scf_quality q_sym;
            memset(&q_sym, 0, sizeof(q_sym));
            ++srep->normal_newton_legacy_attempts;
            const int conv_sym = aim_geometry_scf_legacy(
                ctx, ints, sym, srep, nao, n_closed, n_open, S, H,
                shift[a], damped[a], max_iter[a], C_work, &e_sym, 1, &force, &q_sym, NULL);
            free(q_sym.split_V);
            if (!conv_sym || !isfinite(e_sym)) continue;
            if (q_sym.n_split > 0) continue;       /* a split density is not a symmetric configuration */
            const double w = aim_scf_level_weight(nao, n_closed + n_open, split_members, S, C_work, split_V);
            const double half = 0.5 * (double)split_members;
            if (!isfinite(w) || (sign_of[v] > 0 ? !(w > half) : !(w < half))) continue;   /* the level is not as asked */
            if (sym) {
                /* the density of the run, one spin, against the whole group */
                double *Dc = (double *)malloc(nn * sizeof(double));
                int invariant = 0;
                if (Dc) {
                    const int32_t n_occ_run = n_closed + n_open;
                    for (int32_t mu = 0; mu < nao; ++mu)
                        for (int32_t nu = 0; nu < nao; ++nu) {
                            double d = 0.0;
                            for (int32_t i = 0; i < n_occ_run; ++i)
                                d += C_work[(size_t)mu * (size_t)nao + (size_t)i] * C_work[(size_t)nu * (size_t)nao + (size_t)i];
                            Dc[(size_t)mu * (size_t)nao + (size_t)nu] = d;
                        }
                    uint8_t act_ops[AIM_SYM_MAX_OPS];
                    double dfx = 0.0;
                    const int32_t n_act = aim_ints_sym_select(sym, 1, Dc, AIM_SCF_SPLIT_DENSITY_TOL, act_ops, &dfx);
                    invariant = (n_act >= 0 && n_act >= aim_ints_sym_n_ops(sym));
                }
                free(Dc);
                if (!invariant) continue;
            }
            if (sign_of[v] > 0) { out->e_filled = e_sym; out->have_filled = 1; }
            else { out->e_emptied = e_sym; out->have_emptied = 1; }
            if (!out->have_any || e_sym < out->e_any) {
                out->e_any = e_sym;
                out->any_filled = sign_of[v] > 0;
                out->have_any = 1;
            }
            if (q_sym.aufbau_ok && (!out->have_ok || e_sym < out->e_ok)) {
                out->e_ok = e_sym;
                out->ok_filled = sign_of[v] > 0;
                if (C_sym_best) memcpy(C_sym_best, C_work, nn * sizeof(double));
                out->have_ok = 1;
            }
            break;
        }
    }
}

/* A split shell, the symmetric configurations of its comparison, and the energy of the broken state that the shell belongs to.
 * The comparison belongs to the shell, the level (its core-Hamiltonian energy and its number of members) of the broken state it
 * was made for, whichever member of the orbit of equal states (the rotations about the axis of a linear molecule) that state is; a
 * candidate of the same level is the broken state that was compared, and a candidate of another level has not been compared. All
 * energies are electronic. */
typedef struct aim_scf_shell_comparison {
    int     done;          /* a comparison was made */
    double  level_energy;  /* core-Hamiltonian energy of the compared shell */
    int32_t level_members, level_occupied;
    double  level_spread;
    double  e_source;      /* the energy of the broken state that the comparison was made for */
    aim_scf_symmetric_result sym;
} aim_scf_shell_comparison;
#define AIM_SCF_MAX_COMPARISONS 4

/* the comparison of the shell of the candidate q (the same level); NULL when its shell was not compared */
static const aim_scf_shell_comparison *aim_scf_find_comparison(
    const aim_scf_quality *q, const aim_scf_shell_comparison *cmps, int32_t n_cmp)
{
    if (!q || !cmps) return NULL;
    for (int32_t i = 0; i < n_cmp; ++i) {
        const aim_scf_shell_comparison *c = &cmps[i];
        if (!c->done) continue;
        if (c->level_members > 0 && q->split_members == c->level_members && isfinite(c->level_energy) &&
            fabs(q->split_energy - c->level_energy) <= 1e-9 * fmax(1.0, fabs(c->level_energy))) return c;
    }
    return NULL;
}

/* A state with a split shell (a broken symmetry of a degenerate level of the core Hamiltonian) is returned only after the symmetric
 * configurations of that shell were compared with it: the shell completed and the shell emptied, converged with whole degenerate
 * levels (aim_scf_symmetric_comparison). It is certified when at least one symmetric configuration of the shell converged (a
 * comparison that found none established nothing) and either none is an aufbau state or the energy of the candidate is not above
 * the lowest symmetric aufbau one. The comparison that applies is returned in *cmp_out (NULL when the shell was not compared). */
static int aim_scf_lowest_split_branch_certified(
    const aim_scf_quality *quality, double energy_electronic,
    const aim_scf_shell_comparison *cmps, int32_t n_cmp, const aim_scf_shell_comparison **cmp_out)
{
    if (cmp_out) *cmp_out = NULL;
    if (!quality) return 0;
    if (quality->n_split == 0) return 1;
    const aim_scf_shell_comparison *c = aim_scf_find_comparison(quality, cmps, n_cmp);
    if (cmp_out) *cmp_out = c;
    if (!c || !isfinite(energy_electronic) || !c->sym.have_any) return 0;   /* not compared, or none converged: unresolved */
    if (!c->sym.have_ok) return 1;
    return energy_electronic <= c->sym.e_ok + AIM_NATIVE_SCF_ROOT_TIE_TOL;
}

/* Run the symmetric comparison for the shell of the split state qs (the legacy state, or a Newton state) of electronic energy
 * source_energy and record it in cmp. C_sym [nao x nao] (nullable) receives the orbitals of the lowest symmetric aufbau
 * configuration. The runs report into a copy of the report (their symmetry statistics are not those of the state that is returned),
 * and only the count of their attempts is kept. The report of the state that is returned is written from the comparison that
 * belongs to it (aim_scf_publish_comparison). */
static void aim_scf_compare_shell(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *srep,
    int32_t nao, int32_t n_closed, int32_t n_open, const double *S, const double *H,
    const aim_scf_quality *qs, double source_energy, double *C_work, double *C_sym,
    aim_scf_shell_comparison *cmp)
{
    memset(cmp, 0, sizeof(*cmp));
    aim_scf_sym_report *scratch = (aim_scf_sym_report *)malloc(sizeof(*scratch));
    if (!scratch) return;                       /* not compared: nothing is certified */
    memcpy(scratch, srep, sizeof(*scratch));
    aim_scf_symmetric_comparison(ctx, ints, sym, scratch, nao, n_closed, n_open, S, H, qs->split_V, qs->split_members, C_work, C_sym, &cmp->sym);
    srep->normal_newton_legacy_attempts = scratch->normal_newton_legacy_attempts;
    free(scratch);
    cmp->done = 1;
    cmp->level_energy = qs->split_energy;
    cmp->level_members = qs->split_members;
    cmp->level_occupied = qs->split_occupied;
    cmp->level_spread = qs->split_spread;
    cmp->e_source = source_energy;
}

/* The comparison in the report of the state that is returned: the energies (total) of the two symmetric configurations, the
 * lowest of them, the lowest aufbau one, the shell. e_broken_electronic is the energy of the broken state that is returned (or, with
 * used, of the one that the symmetric configuration replaced); with used the aufbau symmetric configuration is the state. */
static void aim_scf_publish_comparison(
    aim_scf_sym_report *srep, const aim_scf_shell_comparison *cmp, double v_nn, double e_broken_electronic, int used)
{
    const aim_scf_symmetric_result *res = &cmp->sym;
    srep->symmetric_tried = 1;
    srep->symmetric_used = used ? 1 : 0;
    srep->e_broken = e_broken_electronic + v_nn;
    srep->e_sym_filled = res->have_filled ? res->e_filled + v_nn : 0.0;
    srep->e_sym_emptied = res->have_emptied ? res->e_emptied + v_nn : 0.0;
    srep->e_symmetric = res->have_any ? res->e_any + v_nn : 0.0;
    srep->symmetric_filled = res->have_any ? (res->any_filled ? 1 : 0) : 0;
    if (used && res->have_ok) {           /* the configuration that is the state: its energy and its occupation */
        srep->e_symmetric = res->e_ok + v_nn;
        srep->symmetric_filled = res->ok_filled ? 1 : 0;
    }
    srep->symmetric_aufbau_found = res->have_ok ? 1 : 0;
    srep->e_symmetric_aufbau = res->have_ok ? res->e_ok + v_nn : NAN;
    srep->compared_shell_members = cmp->level_members;
    srep->compared_shell_occupied = cmp->level_occupied;
    srep->compared_shell_energy = cmp->level_energy;
    srep->compared_shell_spread = cmp->level_spread;
}

/* no comparison belongs to the state that is returned */
static void aim_scf_clear_comparison(aim_scf_sym_report *srep)
{
    srep->symmetric_tried = 0;
    srep->symmetric_used = 0;
    srep->e_broken = 0.0;
    srep->e_sym_filled = srep->e_sym_emptied = 0.0;
    srep->e_symmetric = 0.0;
    srep->symmetric_filled = 0;
    srep->symmetric_aufbau_found = 0;
    srep->e_symmetric_aufbau = NAN;
    srep->compared_shell_members = srep->compared_shell_occupied = 0;
    srep->compared_shell_energy = srep->compared_shell_spread = 0.0;
}

/* The two layouts of an orbital matrix in this file. The solver aim_geometry_scf_newton writes its orbitals C_out with the
 * leading dimension nao (row mu holds the nao columns of AO mu; the first m columns are the retained ones, occupied first)
 * and reads a start C_initial as a PACKED [nao x n_initial] matrix, whose leading dimension is n_initial. Handing a C_out
 * back as a start reads it with the wrong stride whenever n_initial < nao, a scrambled determinant (the legacy-orbital restart
 * of the LOWEST route did, and a symmetry-broken closed shell never matched its own branch again). This copies the first
 * n_cols columns of a nao-stride matrix into a packed [nao x n_cols] one. */
static void aim_scf_pack_start(int32_t nao, int32_t n_cols, const double *C_stride_nao, double *C_packed)
{
    for (int32_t mu = 0; mu < nao; ++mu)
        memcpy(C_packed + (size_t)mu * (size_t)n_cols, C_stride_nao + (size_t)mu * (size_t)nao,
               (size_t)n_cols * sizeof(double));
}

/* The gap, in the core Hamiltonian, between the last occupied and the first empty orbital of a closed shell of n_closed doubly
 * occupied orbitals, the orbitals being those of the canonical orthogonalization that the solvers use. A gap within
 * AIM_SCF_DEGENERACY_TOL is a degenerate or nearly degenerate set that the aufbau cutoff splits (benzene: 9e-15 Ha apart, the
 * n-alkanes: 1e-6 Ha). INFINITY when the shell has no empty orbital. */
static int32_t aim_scf_core_cutoff_gap(int32_t nao, int32_t n_closed, const double *S, const double *H, double *gap_out)
{
    if (!gap_out) return AIM_ERR_ARG;
    *gap_out = INFINITY;
    if (nao < 1 || n_closed < 1 || !S || !H) return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n = (size_t)nao, nn = n * n;
    double *Us = (double *)calloc(nn, sizeof(double));
    double *X = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *B = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *se = (double *)calloc(n, sizeof(double));
    double *ev = (double *)calloc(n, sizeof(double));
    int32_t rc = (Us && X && T && B && V && se && ev) ? AIM_OK : AIM_ERR_NOMEM;
    int32_t m = 0;
    if (rc == AIM_OK) rc = aim_dsyev(nao, S, se, Us);
    if (rc == AIM_OK) {
        const double s_max = (se[nao - 1] > 0.0) ? se[nao - 1] : 1.0;
        for (int32_t i = 0; i < nao; ++i) m += se[i] > 1e-9 * s_max;
        for (int32_t i = 0, k = 0; i < nao; ++i) {
            if (!(se[i] > 1e-9 * s_max)) continue;
            for (int32_t mu = 0; mu < nao; ++mu)
                X[(size_t)mu * (size_t)m + (size_t)k] = Us[(size_t)mu * n + (size_t)i] / sqrt(se[i]);
            ++k;
        }
    }
    if (rc == AIM_OK && n_closed < m) {
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, H, X, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, X, T, 0.0, B);
        if (rc == AIM_OK) rc = aim_dsyev(m, B, ev, V);
        if (rc == AIM_OK) *gap_out = ev[n_closed] - ev[n_closed - 1];
    }
    free(Us); free(X); free(T); free(B); free(V); free(se); free(ev);
    return rc;
}

/* Is the closed-shell density of the first n_closed orbitals of C (an orbital matrix with the leading dimension nao, as the legacy
 * iteration returns it) invariant under every operation of the group of the integrals, to the tolerance with which the Fock builds
 * select the operations they use (AIM_SCF_SYM_DENSITY_TOL)? Only then are the builds that start from it in the whole group. */
static int aim_scf_closed_density_invariant(int32_t nao, int32_t n_closed, const double *C, const aim_ints_sym *sym)
{
    if (!C || !sym || nao < 1 || n_closed < 1 || n_closed > nao) return 0;
    const size_t n = (size_t)nao, nn = n * n;
    double *rows = (double *)malloc((size_t)n_closed * n * sizeof(double));
    double *D = (double *)calloc(nn, sizeof(double));
    int whole = 0;
    if (rows && D) {
        for (int32_t k = 0; k < n_closed; ++k)
            for (int32_t mu = 0; mu < nao; ++mu) rows[(size_t)k * n + (size_t)mu] = C[(size_t)mu * n + (size_t)k];
        if (aim_dgemm(1, 0, nao, nao, n_closed, 1.0, rows, rows, 0.0, D) == AIM_OK) {
            uint8_t act[AIM_SYM_MAX_OPS];
            double defect = 0.0;
            whole = aim_ints_sym_select(sym, 1, D, AIM_SCF_SYM_DENSITY_TOL, act, &defect) == aim_ints_sym_n_ops(sym);
        }
    }
    free(rows);
    free(D);
    return whole;
}

/* The group of the density of the closed shell that the solver returns, against the group of the integrals (the nuclear frame, the
 * field, the basis, S and the core Hamiltonian: aim_ints_sym). A determinant whose density is invariant under fewer of its
 * operations than the integrals have breaks the symmetry of the molecule: the lowest closed-shell determinant of the compact basis
 * does that for the rectangle of [4]annulene, with no shell of the core Hamiltonian split and no continuous group, and the flag
 * that says so is made from this. An operation is kept when the relative defect of the AO density under it is within the tolerance
 * of the builds, or within what the residual of the iteration leaves undetermined: a state that stopped at the orbital gradient g
 * cannot tell an asymmetry below g over the smallest gap of the estimate of the rotation (AIM_SCF_GAP_MIN), the rule that
 * aim_scf_axial_orientation applies to the continuous group. The group is broken when an operation is lost by a margin of
 * AIM_SCF_DENSITY_GROUP_MARGIN over that tolerance: a build in C1 leaves the symmetric density as symmetric as the iteration has
 * converged it, and an asymmetry of that size is not a broken symmetry. The defect of every operation is reported, so that the
 * verdict can be seen. label names the group of the integrals. */
#define AIM_SCF_DENSITY_GROUP_MARGIN 1e3

void aim_scf_density_group(const aim_ints_sym *sym, aim_scf_sym_report *srep, const char *label, int32_t nao, int32_t n_closed,
                           const double *C)
{
    srep->density_group_checked = srep->density_group_ops = srep->density_group_total = srep->density_group_broken = 0;
    srep->density_group_defect = srep->density_group_lost = srep->density_group_tol = 0.0;
    srep->density_group_label[0] = '\0';
    if (!C || !sym || nao < 1 || n_closed < 1 || n_closed > nao) return;
    const int32_t n_ops = aim_ints_sym_n_ops(sym);
    if (n_ops <= 1) return;
    const size_t n = (size_t)nao, nn = n * n;
    double *rows = (double *)malloc((size_t)n_closed * n * sizeof(double));
    double *D = (double *)calloc(nn, sizeof(double));
    if (rows && D) {
        for (int32_t k = 0; k < n_closed; ++k)
            for (int32_t mu = 0; mu < nao; ++mu) rows[(size_t)k * n + (size_t)mu] = C[(size_t)mu * n + (size_t)k];
        if (aim_dgemm(1, 0, nao, nao, n_closed, 1.0, rows, rows, 0.0, D) == AIM_OK) {
            double tol = AIM_SCF_SYM_DENSITY_TOL;
            if (isfinite(srep->normal_newton_gradient_max)) tol = fmax(tol, srep->normal_newton_gradient_max / AIM_SCF_GAP_MIN);
            uint8_t act[AIM_SYM_MAX_OPS], act_margin[AIM_SYM_MAX_OPS];
            double kept = 0.0, worst = 0.0, unused = 0.0;
            const int32_t n_kept = aim_ints_sym_select(sym, 1, D, tol, act, &kept);
            const int32_t n_margin = aim_ints_sym_select(sym, 1, D, AIM_SCF_DENSITY_GROUP_MARGIN * tol, act_margin, &unused);
            /* with no tolerance every operation is kept and the largest defect of the group is that of the one that is lost */
            if (n_kept >= 1 && n_margin >= 1 && aim_ints_sym_select(sym, 1, D, INFINITY, act, &worst) >= 1) {
                srep->density_group_checked = 1;
                srep->density_group_ops = n_kept;
                srep->density_group_total = n_ops;
                srep->density_group_broken = n_kept < n_ops && n_margin < n_ops;
                srep->density_group_defect = kept;
                srep->density_group_lost = worst;
                srep->density_group_tol = tol;
                snprintf(srep->density_group_label, sizeof(srep->density_group_label), "%s", label && label[0] ? label : "C1");
            }
        }
    }
    free(rows);
    free(D);
}

/* Build a deterministic Roothaan effective-Fock start from the core-Hamiltonian determinant, then return
 * its canonical occupied eigenspace for an independent analytic Newton solve. The integrals and Hamiltonian
 * remain the actual problem; the effective Fock is used only to prepare the initial orbitals.
 * C_core is a solver output (leading dimension nao). C_fock is returned PACKED, [nao x m] with the leading dimension m of the
 * retained overlap rank, which is the layout that the solver reads for a start (aim_scf_pack_start); with nao columns kept
 * (a basis without linear dependence) the two layouts are one. */
static int32_t aim_scf_effective_fock_start(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *rep,
    int32_t nao, int32_t n_closed, int32_t n_open, const double *S, const double *H,
    const double *C_core, double *C_fock, int32_t *m_out)
{
    if (m_out) *m_out = 0;
    if (!ctx || !ints || !rep || nao < 1 || n_closed < 0 || n_open < 0 || !S || !H ||
        !C_core || !C_fock || !m_out) return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *Se = (double *)malloc(nn * sizeof(double));
    double *Us = (double *)calloc(nn, sizeof(double));
    double *X = (double *)calloc(nn, sizeof(double));
    double *Fao = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *Fmo = (double *)calloc(nn, sizeof(double));
    double *evals = (double *)calloc((size_t)nao, sizeof(double));
    double *U = (double *)calloc(nn, sizeof(double));
    double *Ctmp = (double *)calloc(nn, sizeof(double));
    int32_t rc = (Se && Us && X && Fao && T && Fmo && evals && U && Ctmp) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        memcpy(Se, S, nn * sizeof(double));
        rc = aim_dsyev(nao, Se, evals, Us);
    }
    int32_t m = 0;
    if (rc == AIM_OK) {
        const double s_max = (evals[nao - 1] > 0.0) ? evals[nao - 1] : 1.0;
        for (int32_t i = 0; i < nao; ++i) m += evals[i] > 1e-9 * s_max;
        if (m < n_closed + n_open) rc = AIM_ERR_RANGE;
        for (int32_t i = 0, k = 0; rc == AIM_OK && i < nao; ++i) {
            if (!(evals[i] > 1e-9 * s_max)) continue;
            for (int32_t mu = 0; mu < nao; ++mu)
                X[(size_t)mu * (size_t)m + (size_t)k] =
                    Us[(size_t)mu * (size_t)nao + (size_t)i] / sqrt(evals[i]);
            ++k;
        }
    }
    if (rc == AIM_OK)
        rc = aim_scf_rohf_effective_fock_ao(ctx, ints, sym, rep, nao, m, n_closed, n_open,
                                             S, H, C_core, Fao);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, nao, 1.0, Fao, X, 0.0, T);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, X, T, 0.0, Fmo);
    if (rc == AIM_OK) rc = aim_dsyev(m, Fmo, evals, U);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, Ctmp);
    if (rc == AIM_OK) {
        memset(C_fock, 0, nn * sizeof(double));
        memcpy(C_fock, Ctmp, (size_t)nao * (size_t)m * sizeof(double));
        *m_out = m;
    }
    free(Se); free(Us); free(X); free(Fao); free(T); free(Fmo); free(evals); free(U); free(Ctmp);
    return rc;
}

/* ---- the orientation of a state with a continuous orbit ---------------------------------------------------------------------
 * The nuclei of a linear molecule (and a field along its axis) have the continuous axial group. A state that breaks it, as the
 * lowest RHF state of HF, CO, HCO+ and N2 does in the compact basis (the density is distorted into a transverse multipole), is one
 * of a continuous orbit of states of equal energy, the rotations about the axis, and the rotation is a null mode of the orbital
 * Hessian: where on the orbit an SCF stops is decided by its start and by rounding, so that two runs of the one molecule
 * (translated, with and without symmetry) return different density matrices of the same state. The state is returned polished
 * (a hundred-thousandth of the declared convergence) and in a canonical orientation, which depends on the state alone: of the rotations
 * about the axis, the one for which the occupied space overlaps most with a fixed reference vector r of the AO basis,
 * f(phi) = sum_i n_i (r . T(phi) c_i)^2, with T(phi) the action of the rotation on the AO coefficients (aim_sym_axial_ao_matrix).
 * The functional is a trigonometric polynomial of the angle (the representation of a shell of angular momentum l has the
 * harmonics up to l); it is sampled at AIM_SCF_AXIAL_SAMPLES angles, interpolated exactly, and its maximum is refined by Newton.
 * A state whose range of f is not above AIM_SCF_AXIAL_ROUNDOFF of its size is cylindrical to rounding and is left as it is. Every
 * other state is polished first, whether it is a broken symmetry or a cylindrical state that the SCF stopped short of its solution:
 * the Newton iterates of a linear molecule leave the symmetric manifold on their way (the active group of the Fock builds of C2H2
 * in cc-pVDZ falls from four operations to the identity at the eleventh iteration, where the aufbau order is inverted) and return
 * to it only as fast as they converge, so that a state that meets the criteria of the declared convergence (orbital gradient 1e-7,
 * density rotation 1e-8) is cylindrical to a few 1e-9 (C2H2: the range of f 4e-9, the density 5e-9 under the operations of D2h and the
 * quarter turn, the ellipticity of the bond 4e-10) and not to rounding; the polish, a hundred-thousandth of the declared convergence, takes
 * the one Newton step that squares that error (the range of f 2e-13, the density 5e-14, the ellipticity 1e-14). The polish is a
 * tighter convergence, not a symmetrization: no component of the state is projected or averaged, and the state it returns is a
 * stationary state of the same root (aufbau, the energy within the resolution of the root ties, the occupied space that of the
 * state). The range of the polished state then decides whether the state is a broken symmetry: it is
 * not flagged and not oriented when it is not above what the residual of the SCF leaves undetermined (a state that stopped at the
 * orbital gradient g cannot tell an asymmetry below g over the smallest gap of the estimate of the rotation, AIM_SCF_GAP_MIN,
 * and not below 1e-9), as the cylindrical minimum of N2 in cc-pVDZ is not. A molecule that is not linear to rounding, a field
 * across the axis, or a basis whose rotations the AO action does not close on is left alone: nothing is rotated that has not been
 * verified, the rotation conserves the overlap and the Hamiltonian to 1e-8, and the reported angle is that applied. */
#define AIM_SCF_AXIAL_SAMPLES 64
/* The range of the orientation functional, relative to its size, above which a state is not cylindrical to rounding. The functional
 * has its own noise, 5e-14 to 4e-13 for the states of CO, HCN, CO2, N2 and C2H2 in cc-pVDZ whose densities are cylindrical to 3e-15
 * to 7e-14; the range of the same states at the end of the declared convergence is 2e-10 to 4e-9, with densities cylindrical to
 * 2e-10 to 6e-9 (C2H2 5e-9, N2 3e-10, CO2 1e-12). The density of a state is cylindrical to 1 to 3 times the range of f, so that a
 * state under this floor has a density defect, under the quarter turn and the operations of D2h, of 3e-13 at the most. */
#define AIM_SCF_AXIAL_ROUNDOFF 1e-13

static int32_t aim_scf_axial_orientation(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *srep, const aim_wfn *basis,
    int32_t nao, int32_t n_closed, int32_t n_open, const double *S, const double *H,
    const double *electric_field_xyz, double *C_orb, double *e_scf)
{
    if (!ctx || !ints || !srep || !basis || !S || !H || !C_orb || !e_scf || nao < 2 || n_closed + n_open < 1) return AIM_OK;
    const int32_t n_atoms = basis->n_atoms;
    if (n_atoms < 2 || !basis->atom_xyz || basis->nao != nao) return AIM_OK;
    const size_t nn = (size_t)nao * (size_t)nao;
    const int32_t n_occ = n_closed + n_open;
    /* the line of the nuclei, to rounding of the coordinates */
    const double *xyz = basis->atom_xyz;
    double scale = 1.0, longest = 0.0, axis[3] = {0.0, 0.0, 0.0};
    for (int32_t i = 0; i < 3 * n_atoms; ++i) scale = fmax(scale, fabs(xyz[i]));
    const double tol = 128.0 * DBL_EPSILON * scale;
    for (int32_t i = 1; i < n_atoms; ++i) {
        double d[3] = {xyz[3 * i] - xyz[0], xyz[3 * i + 1] - xyz[1], xyz[3 * i + 2] - xyz[2]};
        const double len = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        if (len > longest) { longest = len; for (int k = 0; k < 3; ++k) axis[k] = d[k] / len; }
    }
    if (!(longest > 4.0 * tol)) return AIM_OK;
    for (int32_t i = 0; i < n_atoms; ++i) {
        double d[3] = {xyz[3 * i] - xyz[0], xyz[3 * i + 1] - xyz[1], xyz[3 * i + 2] - xyz[2]};
        const double along = d[0] * axis[0] + d[1] * axis[1] + d[2] * axis[2];
        for (int k = 0; k < 3; ++k) d[k] -= along * axis[k];
        if (sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) > tol) return AIM_OK;
    }
    if (electric_field_xyz) {
        double f[3] = {electric_field_xyz[0], electric_field_xyz[1], electric_field_xyz[2]};
        const double along = f[0] * axis[0] + f[1] * axis[1] + f[2] * axis[2];
        double perp2 = 0.0;
        for (int k = 0; k < 3; ++k) { f[k] -= along * axis[k]; perp2 += f[k] * f[k]; }
        if (sqrt(perp2) > 1e-14 * fmax(1.0, fabs(along))) return AIM_OK;
    }
    /* T(phi) has the harmonics cos(m phi) and sin(m phi) up to the angular momentum l_max of the basis (every atom is on the axis, so
     * that the rotation maps a shell into itself), r . T(phi) c is linear in it and the functional is its square, so that it has the
     * harmonics up to 2 l_max; the sampling resolves 31 of them: a basis of angular momentum above 15 is left alone */
    {
        int32_t lmax = 0;
        if (!basis->ao_term_off || !basis->terms) return AIM_OK;
        for (int32_t it = 0; it < basis->ao_term_off[nao]; ++it) {
            const int32_t l = basis->terms[it].exp_xyz[0] + basis->terms[it].exp_xyz[1] + basis->terms[it].exp_xyz[2];
            if (l > lmax) lmax = l;
        }
        if (2 * lmax > AIM_SCF_AXIAL_SAMPLES / 2 - 1) return AIM_OK;
    }
    const double pivot[3] = {xyz[0], xyz[1], xyz[2]};
    /* the rotation by one sample step, and its action on the AO coefficients, verified to conserve S and H */
    double *T = (double *)calloc(nn, sizeof(double));
    double *W = (double *)calloc(nn, sizeof(double));
    double *X = (double *)calloc(nn, sizeof(double));
    double *v = (double *)calloc((size_t)nao, sizeof(double));
    double *r = (double *)calloc((size_t)nao, sizeof(double));
    double *f = (double *)calloc((size_t)AIM_SCF_AXIAL_SAMPLES, sizeof(double));
    int32_t rc = (T && W && X && v && r && f) ? AIM_OK : AIM_ERR_NOMEM;
    double *C_pol = NULL, *C_seed = NULL, *C_rot = NULL;
    aim_scf_sym_report *scratch = NULL;   /* the report of the exploratory solves: the report of the state is not theirs to change */
    int polished = 0;
    double variation = 0.0, angle = 0.0;
    int oriented = 0;
    const double two_pi = 2.0 * AIM_PI;
    /* R(axis, phi) by Rodrigues' formula */
#define AIM_AXIAL_ROT(phi_, R_) do { \
        const double c_ = cos(phi_), s_ = sin(phi_), o_ = 1.0 - c_; \
        (R_)[0] = c_ + axis[0] * axis[0] * o_;           (R_)[1] = axis[0] * axis[1] * o_ - axis[2] * s_; (R_)[2] = axis[0] * axis[2] * o_ + axis[1] * s_; \
        (R_)[3] = axis[1] * axis[0] * o_ + axis[2] * s_; (R_)[4] = c_ + axis[1] * axis[1] * o_;           (R_)[5] = axis[1] * axis[2] * o_ - axis[0] * s_; \
        (R_)[6] = axis[2] * axis[0] * o_ - axis[1] * s_; (R_)[7] = axis[2] * axis[1] * o_ + axis[0] * s_; (R_)[8] = c_ + axis[2] * axis[2] * o_; \
    } while (0)
    if (rc == AIM_OK) {
        double R[9], closure = 0.0;
        AIM_AXIAL_ROT(two_pi / (double)AIM_SCF_AXIAL_SAMPLES, R);
        if (aim_sym_axial_ao_matrix(basis, R, pivot, NULL, tol, T, &closure) != AIM_OK) goto done; /* not representable: left alone */
        /* T^T S T = S and T^T H T = H */
        for (int pass = 0; pass < 2; ++pass) {
            const double *A = pass ? H : S;
            double amax = 1.0, defect = 0.0;
            if (aim_dgemm(0, 0, nao, nao, nao, 1.0, A, T, 0.0, W) != AIM_OK ||
                aim_dgemm(1, 0, nao, nao, nao, 1.0, T, W, 0.0, X) != AIM_OK) { rc = AIM_ERR_PRECISION; goto done; }
            for (size_t i = 0; i < nn; ++i) { amax = fmax(amax, fabs(A[i])); defect = fmax(defect, fabs(X[i] - A[i])); }
            if (!(defect <= 1e-8 * amax)) goto done;
        }
    }
    if (rc != AIM_OK) goto done;
    for (int32_t mu = 0; mu < nao; ++mu) r[mu] = sin(0.731 * (double)(mu + 1)) + 0.5 * cos(0.417 * (double)(mu + 1));
    /* the orientation functional at the sample angles, v_k = T_k^T r with T_k = T_1^k */
#define AIM_AXIAL_SAMPLE(Cmat_) do { \
        memcpy(v, r, (size_t)nao * sizeof(double)); \
        for (int32_t k_ = 0; k_ < AIM_SCF_AXIAL_SAMPLES; ++k_) { \
            double fk_ = 0.0; \
            for (int32_t i_ = 0; i_ < n_occ; ++i_) { \
                double dot_ = 0.0; \
                for (int32_t mu_ = 0; mu_ < nao; ++mu_) dot_ += v[mu_] * (Cmat_)[(size_t)mu_ * (size_t)nao + (size_t)i_]; \
                fk_ += ((i_ < n_closed) ? 2.0 : 1.0) * dot_ * dot_; \
            } \
            f[k_] = fk_; \
            for (int32_t nu_ = 0; nu_ < nao; ++nu_) { \
                double a_ = 0.0; \
                for (int32_t mu_ = 0; mu_ < nao; ++mu_) a_ += T[(size_t)mu_ * (size_t)nao + (size_t)nu_] * v[mu_]; \
                W[nu_] = a_; \
            } \
            memcpy(v, W, (size_t)nao * sizeof(double)); \
        } \
    } while (0)
    if (rc == AIM_OK) {
        AIM_AXIAL_SAMPLE(C_orb);
        double fmin_ = f[0], fmax_ = f[0];
        for (int32_t k = 1; k < AIM_SCF_AXIAL_SAMPLES; ++k) { fmin_ = fmin(fmin_, f[k]); fmax_ = fmax(fmax_, f[k]); }
        variation = (fmax_ - fmin_) / fmax(1.0, fabs(fmax_));
        srep->axial_variation = variation;
        /* the range below which the density is not called a broken symmetry: 1e-9 of its size, or what the residual of the SCF leaves
         * undetermined (N2 in cc-pVDZ, whose cylindrical state is its minimum, stops at a gradient of 1e-9 and has a range of 1.4e-9;
         * the broken states of the compact basis have 0.2 and more). It decides the flag, after the polish, and not the polish. */
        double invariant = 1e-9;
        if (isfinite(srep->normal_newton_gradient_max)) invariant = fmax(invariant, srep->normal_newton_gradient_max / AIM_SCF_GAP_MIN);
        if (!(variation > AIM_SCF_AXIAL_ROUNDOFF)) goto done; /* cylindrical to rounding: nothing to polish or to orient */
        srep->axial_orbit = 1;                   /* provisional: the polished state decides below whether the density breaks the axial group */
        /* the state is polished before it is oriented, so that the orientation is that of the state and not of its error; a cylindrical
         * state that the SCF left short of its solution is made cylindrical to rounding by the same polish */
        C_pol = (double *)calloc(nn, sizeof(double));
        C_seed = (double *)malloc((size_t)nao * (size_t)n_occ * sizeof(double));
        C_rot = (double *)calloc(nn, sizeof(double));
        scratch = (aim_scf_sym_report *)malloc(sizeof(*scratch));
        if (!C_pol || !C_seed || !C_rot || !scratch) { rc = AIM_ERR_NOMEM; goto done; }
        aim_scf_pack_start(nao, n_occ, C_orb, C_seed);
        {
            aim_scf_quality q_pol;
            memset(&q_pol, 0, sizeof(q_pol));
            q_pol.aufbau_ok = 1;
            aim_scf_solve_report rep_pol;
            memset(&rep_pol, 0, sizeof(rep_pol));
            double e_pol = 0.0;
            memcpy(scratch, srep, sizeof(*scratch));
            /* in C1 (no group): the builds with the group are exact for a density that the group leaves invariant and wrong to the first
             * order of its defect, and a state that is polished is one whose defect is above rounding. The energies that the test of a
             * step compares then carry that error, the steps are rejected (N2 in cc-pVDZ: sixteen rejected steps and a radius of 1e-10 at
             * a gradient of 3e-10, a defect of 3e-11 left), where the explicit build takes the Newton step and leaves 3e-14.
             * A tolerance scale of 1e-5 (gradient_tol = 1e-12, below the 1e-12 density-symmetry defect threshold) ensures an incoming
             * state that stopped near g = 1e-11 with a 5e-12 density defect (N2 cc-pVDZ on Accelerate) still takes its Newton step
             * rather than exiting at iteration 0 under 1e-10. */
            if (aim_geometry_scf_newton(ctx, ints, NULL, scratch, nao, n_closed, n_open, S, H, 0.35, 400, C_pol, &e_pol, 0, NULL, &q_pol,
                                        C_seed, n_occ, &rep_pol, basis, 0, 0, NULL, 1e-5)) {
                /* the polish replaces the state only when it is the same root: aufbau, stationary, the energy within the
                 * resolution of the root ties and the occupied space that of the state (aim_scf_lowest_root_match) */
                double de_pol = NAN, defect_pol = NAN;
                if (q_pol.aufbau_ok && rep_pol.stationary && isfinite(e_pol) && fabs(e_pol - *e_scf) <= AIM_NATIVE_SCF_ROOT_TIE_TOL &&
                    aim_scf_lowest_root_match(nao, n_closed, n_open, 0, S, C_orb, C_pol, *e_scf, e_pol, &de_pol, &defect_pol)) {
                    memcpy(C_orb, C_pol, nn * sizeof(double));
                    *e_scf = e_pol;
                    polished = 1;
                }
            }
            free(q_pol.split_V);
        }
        AIM_AXIAL_SAMPLE(C_orb);
        /* The range of the state that is returned decides: the polished state is nearer to the cylindrical one, and a state that is
         * invariant after the polish is not a broken symmetry: it is not flagged and not oriented. */
        {
            double fmin2_ = f[0], fmax2_ = f[0];
            for (int32_t k = 1; k < AIM_SCF_AXIAL_SAMPLES; ++k) { fmin2_ = fmin(fmin2_, f[k]); fmax2_ = fmax(fmax2_, f[k]); }
            variation = (fmax2_ - fmin2_) / fmax(1.0, fabs(fmax2_));
            srep->axial_variation = variation;
            if (!(variation > invariant)) {
                srep->axial_orbit = 0;
                goto done;
            }
        }
        /* the exact trigonometric interpolant and its maximum */
        enum { NH = AIM_SCF_AXIAL_SAMPLES / 2 - 1, NG = 4096 };
        double a0 = 0.0, a[NH + 1], b[NH + 1];
        for (int32_t k = 0; k < AIM_SCF_AXIAL_SAMPLES; ++k) a0 += f[k] / (double)AIM_SCF_AXIAL_SAMPLES;
        for (int32_t mh = 1; mh <= NH; ++mh) {
            double ca = 0.0, sb = 0.0;
            for (int32_t k = 0; k < AIM_SCF_AXIAL_SAMPLES; ++k) {
                const double ph = two_pi * (double)((int64_t)mh * k % AIM_SCF_AXIAL_SAMPLES) / (double)AIM_SCF_AXIAL_SAMPLES;
                ca += f[k] * cos(ph);
                sb += f[k] * sin(ph);
            }
            a[mh] = 2.0 * ca / (double)AIM_SCF_AXIAL_SAMPLES;
            b[mh] = 2.0 * sb / (double)AIM_SCF_AXIAL_SAMPLES;
        }
#define AIM_AXIAL_F(phi_, val_, d1_, d2_) do { \
            double fv_ = a0, f1_ = 0.0, f2_ = 0.0; \
            for (int32_t mh_ = 1; mh_ <= NH; ++mh_) { \
                const double c_ = cos(mh_ * (phi_)), s_ = sin(mh_ * (phi_)); \
                fv_ += a[mh_] * c_ + b[mh_] * s_; \
                f1_ += mh_ * (-a[mh_] * s_ + b[mh_] * c_); \
                f2_ -= (double)mh_ * mh_ * (a[mh_] * c_ + b[mh_] * s_); \
            } \
            (val_) = fv_; (d1_) = f1_; (d2_) = f2_; \
        } while (0)
        /* every local maximum of the grid is refined, and the highest refined maximum is taken; a tie to 1e-12 (the states of a
         * symmetric orbit repeat the maximum) keeps the first angle of the turn */
        double fgrid[NG], best = 0.0, phi_best = 0.0;
        int have_best = 0;
        for (int32_t g = 0; g < NG; ++g) {
            double fv, d1, d2;
            AIM_AXIAL_F(two_pi * (double)g / (double)NG, fv, d1, d2);
            (void)d1; (void)d2;
            fgrid[g] = fv;
        }
        for (int32_t g = 0; g < NG; ++g) {
            const double fm = fgrid[(g + NG - 1) % NG], fp = fgrid[(g + 1) % NG];
            if (!(fgrid[g] >= fm && fgrid[g] > fp)) continue;
            double ph = two_pi * (double)g / (double)NG;
            for (int it = 0; it < 12; ++it) {
                double fv, d1, d2;
                AIM_AXIAL_F(ph, fv, d1, d2);
                (void)fv;
                if (!(d2 < 0.0)) break;
                const double step = -d1 / d2;
                if (!isfinite(step) || fabs(step) > two_pi / (double)NG) break;
                ph += step;
                if (fabs(step) < 1e-15) break;
            }
            double fv, d1, d2;
            AIM_AXIAL_F(ph, fv, d1, d2);
            (void)d1; (void)d2;
            if (!have_best || fv > best + 1e-12 * fmax(1.0, fabs(best))) { best = fv; phi_best = ph; have_best = 1; }
        }
        if (!have_best) goto done;
        angle = fmod(fmod(phi_best, two_pi) + two_pi, two_pi);
        /* the state at that angle: C <- T(phi) C, verified to be finite and orthonormal in the metric S, and then to be a stationary
         * state of the same energy and root (the polish solver, one Fock build, asked to converge from it): a rotation that
         * is not verified is not applied */
        double R[9], closure = 0.0;
        AIM_AXIAL_ROT(angle, R);
        double *Tphi = (double *)calloc(nn, sizeof(double));
        if (!Tphi) { rc = AIM_ERR_NOMEM; goto done; }
        int32_t arc = aim_sym_axial_ao_matrix(basis, R, pivot, NULL, tol, Tphi, &closure);
        if (arc == AIM_OK) arc = aim_dgemm(0, 0, nao, nao, nao, 1.0, Tphi, C_orb, 0.0, C_rot);
        if (arc == AIM_OK) arc = aim_dgemm(0, 0, nao, nao, nao, 1.0, S, C_rot, 0.0, W);
        free(Tphi);
        if (arc == AIM_OK) {
            int ok_rot = 1;
            double defect = 0.0;
            for (size_t i = 0; i < nn && ok_rot; ++i) if (!isfinite(C_rot[i]) || !isfinite(W[i])) ok_rot = 0;
            for (int32_t p = 0; p < n_occ && ok_rot; ++p)
                for (int32_t q = 0; q < n_occ && ok_rot; ++q) {
                    double dot = 0.0;
                    for (int32_t mu = 0; mu < nao; ++mu) dot += C_rot[(size_t)mu * (size_t)nao + (size_t)p] * W[(size_t)mu * (size_t)nao + (size_t)q];
                    const double d = fabs(dot - ((p == q) ? 1.0 : 0.0));
                    if (!isfinite(d)) ok_rot = 0;
                    defect = fmax(defect, d);
                }
            if (ok_rot && defect <= 1e-9) {
                aim_scf_pack_start(nao, n_occ, C_rot, C_seed);
                aim_scf_quality q_ver;
                memset(&q_ver, 0, sizeof(q_ver));
                q_ver.aufbau_ok = 1;
                aim_scf_solve_report rep_ver;
                memset(&rep_ver, 0, sizeof(rep_ver));
                double e_ver = 0.0, de_ver = NAN, defect_ver = NAN;
                memcpy(scratch, srep, sizeof(*scratch));
                if (aim_geometry_scf_newton(ctx, ints, sym, scratch, nao, n_closed, n_open, S, H, 0.35, 400, C_pol, &e_ver, 0, NULL, &q_ver,
                                            C_seed, n_occ, &rep_ver, basis, 0, 0, NULL, 1e-3) &&
                    q_ver.aufbau_ok && rep_ver.stationary && isfinite(e_ver) && fabs(e_ver - *e_scf) <= AIM_NATIVE_SCF_ROOT_TIE_TOL &&
                    aim_scf_lowest_root_match(nao, n_closed, n_open, 0, S, C_rot, C_pol, *e_scf, e_ver, &de_ver, &defect_ver)) {
                    memcpy(C_orb, C_pol, nn * sizeof(double));
                    *e_scf = e_ver;
                    oriented = 1;
                }
                free(q_ver.split_V);
            }
        }
    }
done:
    if (polished) srep->axial_polished = 1;
    if (oriented) {
        srep->axial_oriented = 1;
        srep->axial_angle = angle;
    }
    free(T); free(W); free(X); free(v); free(r); free(f); free(C_pol); free(C_seed); free(C_rot); free(scratch);
#undef AIM_AXIAL_ROT
#undef AIM_AXIAL_SAMPLE
#undef AIM_AXIAL_F
    return (rc == AIM_ERR_NOMEM) ? rc : AIM_OK;
}

aim_wfn *aim_wfn_scf_shells_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_sh,
    const int32_t *sh_a,
    const int32_t *sh_l,
    const int32_t *sh_n,
    const double *exps,
    const double *cfs,
    int32_t is_cartesian,
    int32_t coeffs_are_norm,
    int32_t net_charge,
    int32_t multiplicity,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    if (!atomic_Z || !atom_xyz || n_atoms < 1 || n_atoms > AIM_MAX_SQUARE / 7 || multiplicity < 0 ||
        n_sh < 1 || !sh_a || !sh_l || !sh_n || !exps || !cfs ||
        !aim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        (electric_field_xyz && !aim_all_finite(electric_field_xyz, 3))) return NULL;
    double electrons = -(double)net_charge;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (!(atomic_Z[a] > 0.0 && atomic_Z[a] <= INT32_MAX)) return NULL;
        electrons += atomic_Z[a];
    }
    double integer_electrons = round(electrons);
    if (integer_electrons < 1 || integer_electrons > INT32_MAX || fabs(electrons - integer_electrons) > 1e-9) return NULL;
    int32_t nelec = (int32_t)integer_electrons;
    int32_t mult = (multiplicity >= 1) ? multiplicity : ((nelec & 1) ? 2 : 1);
    int32_t n_open = mult - 1;
    if (n_open < 0 || n_open > nelec || ((nelec - n_open) & 1) != 0) {
        return NULL;
    }
    int32_t n_closed = (nelec - n_open) / 2;
    int32_t n_occ = n_closed + n_open;

    int64_t nao64 = 0;
    for (int32_t s = 0; s < n_sh; ++s) {
        if (sh_a[s] < 0 || sh_a[s] >= n_atoms || sh_n[s] <= 0) return NULL;
        int32_t ncomp = aim_shell_ncomp(sh_l[s], is_cartesian ? 1 : 0);
        if (ncomp <= 0) return NULL;
        nao64 += ncomp;
        if (nao64 > AIM_MAX_SQUARE) return NULL;
    }
    int32_t nao = (int32_t)nao64;

    double dummy_occ[1] = {1.0};
    double *dummy_C = (double *)calloc((size_t)nao, sizeof(double));
    if (!dummy_C) return NULL;
    dummy_C[0] = 1.0;
    aim_wfn *seed = aim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs,
        is_cartesian ? 1 : 0, coeffs_are_norm ? 1 : 0, 1, dummy_occ, dummy_C);
    free(dummy_C);
    if (!seed || n_occ > nao) {
        aim_wfn_destroy(seed);
        return NULL;
    }

    size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *H = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *C_orb = (double *)calloc(nn, sizeof(double));

    double v_nn = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            double dx = atom_xyz[3*a+0] - atom_xyz[3*b+0];
            double dy = atom_xyz[3*a+1] - atom_xyz[3*b+1];
            double dz = atom_xyz[3*a+2] - atom_xyz[3*b+2];
            double r = sqrt(dx*dx + dy*dy + dz*dz);
            if (r == 0.0) {
                v_nn = INFINITY;
                break;
            }
            v_nn += atomic_Z[a] * atomic_Z[b] / r;
        }
    }

    double e_scf = 0.0;
    int converged = 0;
    aim_scf_quality q_best;
    memset(&q_best, 0, sizeof(q_best));
    q_best.aufbau_ok = 1;
    aim_error_detail_clear();
    int integrals_ok = isfinite(v_nn) && S && H && V && C_orb && aim_md_int1e(seed, S, H, V) == AIM_OK;
    int32_t nn_i = (int32_t)nn;
    if (integrals_ok) {
        integrals_ok = aim_daxpy(nn_i, 1.0, V, H) == AIM_OK;
    }
    if (integrals_ok && electric_field_xyz) {
        /* -mu.E gives +E.r for an electron and -Z E.R for a fixed nucleus. */
        double *r = (double *)calloc(nn, 3 * sizeof(double));
        integrals_ok = r && aim_md_int1e_multipole(seed, NULL, 1, r, NULL) == AIM_OK;
        if (integrals_ok) {
            for (int axis = 0; axis < 3; ++axis) {
                double field = electric_field_xyz[axis];
                if (aim_daxpy(nn_i, field, r + (size_t)axis * nn, H) != AIM_OK) {
                    integrals_ok = 0;
                    break;
                }
                for (int32_t a = 0; a < n_atoms; ++a) v_nn -= field * atomic_Z[a] * atom_xyz[3*a + axis];
            }
        }
        free(r);
    }
    aim_scf_sym_report srep;
    memset(&srep, 0, sizeof(srep));
    srep.block_check = -1;
    srep.mode = aim_sym_mode(ctx);
    snprintf(srep.label, sizeof(srep.label), "%s", "C1");
    srep.normal_newton_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
    srep.normal_newton_status = AIM_ERR_CONVERGE;
    srep.normal_newton_hessian_min = NAN;
    srep.normal_newton_gradient_max = NAN;
    srep.normal_newton_overlap_defect = NAN;
    srep.normal_newton_hvp_error = NAN;
    srep.normal_newton_core_status = AIM_ERR_CONVERGE;
    srep.normal_newton_fock_status = AIM_ERR_CONVERGE;
    srep.normal_newton_core_aufbau = -1;
    srep.normal_newton_fock_aufbau = -1;
    srep.normal_newton_core_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
    srep.normal_newton_fock_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
    srep.normal_newton_core_energy = NAN;
    srep.normal_newton_fock_energy = NAN;
    srep.normal_newton_core_gradient = NAN;
    srep.normal_newton_fock_gradient = NAN;
    srep.normal_newton_core_hessian_min = NAN;
    srep.normal_newton_fock_hessian_min = NAN;
    srep.normal_newton_core_aufbau_gap = NAN;
    srep.normal_newton_fock_aufbau_gap = NAN;
    srep.normal_newton_core_overlap_defect = NAN;
    srep.normal_newton_fock_overlap_defect = NAN;
    srep.normal_newton_core_hvp_error = NAN;
    srep.normal_newton_fock_hvp_error = NAN;
    srep.e_symmetric_aufbau = NAN;
    srep.normal_newton_root_energy_delta = NAN;
    srep.normal_newton_root_density_defect = NAN;
    int normal_newton_ok = 0;
    if (integrals_ok) {
        aim_ints *ints = (nelec >= 2) ? aim_ints_create(seed) : NULL;
        /* The point group of the integrals: the nuclear frame and the field (the engine of the symmetry state), then the
         * basis, S and the core Hamiltonian, which must be invariant, so that the Fock builds below evaluate one shell
         * quartet per orbit (aim_ints_sym.c). --symmetry report and off, and --c1, build in C1. */
        aim_ints_sym *sym = NULL;
        int linear_molecule = 0; /* the nuclei are collinear: the group has the continuous axial group, whose states have their own route */
        if (ints && srep.mode == AIM_SYM_MODE_AUTO) {
            aim_sym_tols tols;
            aim_sym_group grp;
            if (aim_sym_tolerances(ctx, AIM_NATIVE_SCF_DENSITY_TOL, &tols) == AIM_OK &&
                aim_sym_detect_atoms(atomic_Z, NULL, electric_field_xyz, NULL, n_atoms, atom_xyz, tols.geom_tol,
                                     tols.field_tol, &grp) == AIM_OK) {
                linear_molecule = grp.is_linear || grp.is_axial_exact;
                if (aim_ints_sym_create(ints, &grp, atom_xyz, S, H, 1e-10, &sym, &srep) != AIM_OK) {
                    aim_ints_sym_destroy(sym);
                    sym = NULL;
                }
                aim_sym_group_free(&grp);
            }
        }
        if (nelec < 2) {
            /* The one-electron problem is a linear eigenproblem: the analytic Newton route's initial
             * diagonalization is exact and there is no nonlinear DIIS stage to run. */
            aim_scf_solve_report newton_report;
            aim_scf_quality newton_quality;
            memset(&newton_quality, 0, sizeof(newton_quality));
            newton_quality.aufbau_gap = NAN;
            newton_quality.hessian_min_eigenvalue = NAN;
            newton_quality.stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
            newton_report.status = AIM_ERR_CONVERGE;
            double e_newton = 0.0;
            ++srep.normal_newton_core_attempts;
            if (aim_geometry_scf_newton(ctx, NULL, sym, &srep, nao, n_closed, n_open, S, H,
                                        0.35, 400, C_orb, &e_newton, 0, NULL, &newton_quality,
                                        NULL, 0, &newton_report, seed, 0, 0, NULL, 1.0)) {
                srep.normal_newton_selected_start = 1;
                e_scf = e_newton;
                q_best = newton_quality;
                srep.normal_newton_route = 1;
                srep.normal_newton_stability = newton_quality.stability_status;
                srep.normal_newton_hessian_min = newton_quality.hessian_min_eigenvalue;
                srep.normal_newton_gradient_max = newton_report.orbital_gradient_max;
                srep.normal_newton_status = newton_report.status;
                srep.normal_newton_overlap_defect = newton_report.overlap_defect;
                srep.normal_newton_hvp_error = newton_report.hvp_linearity_error;
                srep.normal_newton_symmetry_ops = newton_report.symmetry_ops_used;
                snprintf(srep.normal_newton_symmetry_group, sizeof(srep.normal_newton_symmetry_group),
                         "%s", newton_report.symmetry_group);
                snprintf(srep.normal_newton_detail, sizeof(srep.normal_newton_detail), "%s", newton_report.detail);
                converged = normal_newton_ok = 1;
            } else {
                free(newton_quality.split_V);
            }
            srep.normal_newton_core_status = newton_report.status;
            srep.normal_newton_core_stationary = newton_report.stationary;
            srep.normal_newton_core_aufbau = newton_quality.aufbau_ok;
            srep.normal_newton_core_stability = newton_quality.stability_status;
            srep.normal_newton_core_split = newton_quality.n_split;
            srep.normal_newton_core_energy = isfinite(e_newton) ? e_newton + v_nn : NAN;
            srep.normal_newton_core_gradient = newton_report.orbital_gradient_max;
            srep.normal_newton_core_hessian_min = newton_quality.hessian_min_eigenvalue;
            srep.normal_newton_core_aufbau_gap = newton_quality.aufbau_gap;
            srep.normal_newton_core_overlap_defect = newton_report.overlap_defect;
            srep.normal_newton_core_hvp_error = newton_report.hvp_linearity_error;
            srep.normal_newton_core_symmetry_ops = (srep.n_used > 0) ? srep.n_used : 1;
            snprintf(srep.normal_newton_core_symmetry_group, sizeof(srep.normal_newton_core_symmetry_group),
                     "%s", srep.label);
            snprintf(srep.normal_newton_core_detail, sizeof(srep.normal_newton_core_detail), "%s", newton_report.detail);
            free(q_best.split_V);
            q_best.split_V = NULL;
        } else if (ints) {
            /* Two independently prepared analytic starts are compared before any legacy search. The
             * core-H start is the geometry guess; the second start diagonalizes the exact ROHF effective
             * Fock built from that core density, then solves the unchanged Hamiltonian with Newton. */
            double *C_core = (double *)calloc(nn, sizeof(double));
            double *C_fock_start = (double *)calloc(nn, sizeof(double));
            double *C_fock = (double *)calloc(nn, sizeof(double));
            aim_scf_quality q_core, q_fock;
            memset(&q_core, 0, sizeof(q_core));
            memset(&q_fock, 0, sizeof(q_fock));
            q_core.aufbau_gap = q_fock.aufbau_gap = NAN;
            q_core.hessian_min_eigenvalue = q_fock.hessian_min_eigenvalue = NAN;
            q_core.stability_status = q_fock.stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
            double e_core = NAN, e_fock = NAN;
            double g_core = NAN, g_fock = NAN;
            aim_scf_solve_report core_report, fock_report;
            memset(&core_report, 0, sizeof(core_report));
            memset(&fock_report, 0, sizeof(fock_report));
            core_report.status = fock_report.status = AIM_ERR_CONVERGE;
            int have_core = 0, have_fock = 0, direct_root = 0;
            int32_t m_fock = 0;
            int root_reason = 0;
            double start_energy_delta = NAN, start_density_defect = NAN;
            if (n_open > 0) root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_OPEN_SHELL;
            if (!C_core || !C_fock_start || !C_fock)
                root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_START_FAILED;

            if (C_core && C_fock_start && C_fock) {
                /* A closed shell whose core-Hamiltonian cutoff splits a degenerate or nearly degenerate set of orbitals (benzene: a
                 * pair 9e-15 Ha apart; the n-alkanes: 1e-6 Ha) has no determinant of the core-H occupation that the group of the
                 * integrals leaves invariant, and an iteration of orbital rotations cannot change the number of occupied orbitals
                 * of an irrep without leaving the invariant densities: from the core-H determinant its Fock builds are in a subgroup
                 * or in C1 until the state is near, and the Newton route costs twenty times the legacy iteration for them. The first
                 * start is then the orbitals of the legacy iteration that shares the electrons of such a set while the orbitals move
                 * (aim_geometry_scf_legacy), every Fock build of which is in the whole group, and Newton solves from them: the same
                 * state, certified the same way. It is used when that iteration converges to an aufbau state whose density is
                 * invariant under the whole group (checked on the density, aim_scf_closed_density_invariant); a symmetry-broken
                 * shell or no convergence leaves the core-H determinant as the start. */
                int whole_set_done = 0;
                if (n_open == 0 && n_closed > 0 && sym && aim_ints_sym_n_ops(sym) > 1 && !linear_molecule) {
                    double cutoff_gap = INFINITY;
                    int32_t m_ret = 0;
                    if (aim_scf_core_cutoff_gap(nao, n_closed, S, H, &cutoff_gap) == AIM_OK &&
                        cutoff_gap <= AIM_SCF_DEGENERACY_TOL &&
                        aim_scf_retained_rank(nao, S, &m_ret) == AIM_OK && m_ret >= n_closed) {
                        double *C_leg = (double *)calloc(nn, sizeof(double));
                        double *C_seed = (double *)malloc((size_t)nao * (size_t)m_ret * sizeof(double));
                        aim_scf_quality q_leg;
                        memset(&q_leg, 0, sizeof(q_leg));
                        q_leg.aufbau_gap = NAN;
                        q_leg.hessian_min_eigenvalue = NAN;
                        q_leg.stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
                        double e_leg = 0.0;
                        if (C_leg && C_seed) {
                            ++srep.normal_newton_legacy_attempts;
                            if (aim_geometry_scf_legacy(ctx, ints, sym, &srep, nao, n_closed, n_open, S, H, 0.0, 1, 120,
                                                        C_leg, &e_leg, 0, NULL, &q_leg, NULL) &&
                                q_leg.aufbau_ok && aim_scf_closed_density_invariant(nao, n_closed, C_leg, sym)) {
                                aim_scf_pack_start(nao, m_ret, C_leg, C_seed);
                                ++srep.normal_newton_core_attempts;
                                have_core = aim_geometry_scf_newton(
                                    ctx, ints, sym, &srep, nao, n_closed, n_open, S, H, 0.35, 400,
                                    C_core, &e_core, 0, NULL, &q_core, C_seed, m_ret, &core_report, seed, 0, 0, NULL, 1.0);
                                if (have_core) {
                                    whole_set_done = 1;
                                    srep.normal_newton_whole_set_start = 1;
                                } else {
                                    free(q_core.split_V);
                                    memset(&q_core, 0, sizeof(q_core));
                                    q_core.aufbau_gap = NAN;
                                    q_core.hessian_min_eigenvalue = NAN;
                                    q_core.stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
                                    memset(&core_report, 0, sizeof(core_report));
                                    core_report.status = AIM_ERR_CONVERGE;
                                }
                            }
                        }
                        free(q_leg.split_V);
                        free(C_seed);
                        free(C_leg);
                    }
                }
                if (!whole_set_done) {
                    ++srep.normal_newton_core_attempts;
                    have_core = aim_geometry_scf_newton(
                        ctx, ints, sym, &srep, nao, n_closed, n_open, S, H, 0.35, 400,
                        C_core, &e_core, 0, NULL, &q_core, NULL, 0, &core_report, seed, 0, 0, NULL, 1.0);
                }
                srep.normal_newton_core_status = core_report.status;
                srep.normal_newton_core_stationary = core_report.stationary;
                srep.normal_newton_core_aufbau = q_core.aufbau_ok;
                srep.normal_newton_core_stability = q_core.stability_status;
                srep.normal_newton_core_split = q_core.n_split;
                srep.normal_newton_core_energy = have_core ? e_core + v_nn : NAN;
                srep.normal_newton_core_gradient = core_report.orbital_gradient_max;
                srep.normal_newton_core_hessian_min = q_core.hessian_min_eigenvalue;
                srep.normal_newton_core_aufbau_gap = q_core.aufbau_gap;
                srep.normal_newton_core_overlap_defect = core_report.overlap_defect;
                srep.normal_newton_core_hvp_error = core_report.hvp_linearity_error;
                srep.normal_newton_core_symmetry_ops = (srep.n_used > 0) ? srep.n_used : 1;
                snprintf(srep.normal_newton_core_symmetry_group, sizeof(srep.normal_newton_core_symmetry_group),
                         "%s", srep.label);
                snprintf(srep.normal_newton_core_detail, sizeof(srep.normal_newton_core_detail), "%s", core_report.detail);
                srep.normal_newton_core_iterations += core_report.iterations;
                if (have_core) g_core = core_report.orbital_gradient_max;
                if (!have_core) root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_START_FAILED;
                if (have_core && q_core.aufbau_ok) {
                    ++srep.normal_newton_fock_attempts;
                    int32_t start_status = aim_scf_effective_fock_start(
                        ctx, ints, sym, &srep, nao, n_closed, n_open, S, H, C_core,
                        C_fock_start, &m_fock);
                    if (start_status == AIM_OK && m_fock >= n_closed + n_open) {
                        have_fock = aim_geometry_scf_newton(
                            ctx, ints, sym, &srep, nao, n_closed, n_open, S, H, 0.35, 400,
                            C_fock, &e_fock, 0, NULL, &q_fock, C_fock_start, m_fock,
                            &fock_report, seed, 0, 0, NULL, 1.0);
                        srep.normal_newton_fock_status = fock_report.status;
                        srep.normal_newton_fock_stationary = fock_report.stationary;
                        srep.normal_newton_fock_aufbau = q_fock.aufbau_ok;
                        srep.normal_newton_fock_stability = q_fock.stability_status;
                        srep.normal_newton_fock_split = q_fock.n_split;
                        srep.normal_newton_fock_energy = have_fock ? e_fock + v_nn : NAN;
                        srep.normal_newton_fock_gradient = fock_report.orbital_gradient_max;
                        srep.normal_newton_fock_hessian_min = q_fock.hessian_min_eigenvalue;
                        srep.normal_newton_fock_aufbau_gap = q_fock.aufbau_gap;
                        srep.normal_newton_fock_overlap_defect = fock_report.overlap_defect;
                        srep.normal_newton_fock_hvp_error = fock_report.hvp_linearity_error;
                        srep.normal_newton_fock_symmetry_ops = (srep.n_used > 0) ? srep.n_used : 1;
                        snprintf(srep.normal_newton_fock_symmetry_group, sizeof(srep.normal_newton_fock_symmetry_group),
                                 "%s", srep.label);
                        snprintf(srep.normal_newton_fock_detail, sizeof(srep.normal_newton_fock_detail), "%s", fock_report.detail);
                        srep.normal_newton_fock_iterations += fock_report.iterations;
                        if (have_fock) g_fock = fock_report.orbital_gradient_max;
                    } else {
                        srep.normal_newton_fock_status = (start_status != AIM_OK) ? start_status : AIM_ERR_RANGE;
                        snprintf(srep.normal_newton_fock_detail, sizeof(srep.normal_newton_fock_detail),
                                 "effective-Fock start unavailable (status %d, retained rank %d)",
                                 (int)start_status, (int)m_fock);
                    }
                }
                if (!have_fock) root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_START_FAILED;
            }
            if (have_core && !q_core.aufbau_ok) root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_NONAUFBAU;
            if (have_fock && !q_fock.aufbau_ok) root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_NONAUFBAU;
            if (have_core && (q_core.stability_status != AIM_SCF_STABILITY_STABLE || q_core.n_split > 0)) {
                if (q_core.stability_status == AIM_SCF_STABILITY_UNSTABLE)
                    root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_UNSTABLE;
                else if (q_core.stability_status == AIM_SCF_STABILITY_UNCLASSIFIED)
                    root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_UNCLASSIFIED;
                if (q_core.n_split > 0) root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_SPLIT_SHELL;
            }
            if (have_fock && (q_fock.stability_status != AIM_SCF_STABILITY_STABLE || q_fock.n_split > 0)) {
                if (q_fock.stability_status == AIM_SCF_STABILITY_UNSTABLE)
                    root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_UNSTABLE;
                else if (q_fock.stability_status == AIM_SCF_STABILITY_UNCLASSIFIED)
                    root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_UNCLASSIFIED;
                if (q_fock.n_split > 0) root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_SPLIT_SHELL;
            }
            if (have_core && have_fock && q_core.aufbau_ok && q_fock.aufbau_ok &&
                !aim_scf_lowest_root_match(nao, n_closed, n_open, 0, S, C_core, C_fock,
                                            e_core, e_fock, &start_energy_delta, &start_density_defect))
                root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_COMPETING_ROOT;
            if (have_core && q_core.aufbau_ok && n_open == 0 && n_closed < nao && q_core.aufbau_gap > -1e-3)
                root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_SMALL_GAP;
            if (have_fock && q_fock.aufbau_ok && n_open == 0 && n_closed < nao && q_fock.aufbau_gap > -1e-3)
                root_reason |= AIM_SCF_NORMAL_ROOT_SEARCH_SMALL_GAP;
            srep.normal_newton_root_search_reason = root_reason;
            srep.normal_newton_root_energy_delta = start_energy_delta;
            srep.normal_newton_root_density_defect = start_density_defect;

            const int core_candidate = aim_scf_lowest_candidate_eligible(have_core, &core_report, &q_core, 0);
            const int fock_candidate = aim_scf_lowest_candidate_eligible(have_fock, &fock_report, &q_fock, 0);
            if (core_candidate && fock_candidate) {
                const int choose_core = !aim_scf_lowest_candidate_precedes(
                    e_fock, 2, q_fock.stability_status, e_core, 1, q_core.stability_status);
                direct_root = 1;
                if (choose_core) {
                    memcpy(C_orb, C_core, nn * sizeof(double));
                    e_scf = e_core;
                    q_best = q_core;
                    q_core.split_V = NULL;
                    srep.normal_newton_selected_start = 1;
                } else {
                    memcpy(C_orb, C_fock, nn * sizeof(double));
                    e_scf = e_fock;
                    q_best = q_fock;
                    q_fock.split_V = NULL;
                    srep.normal_newton_selected_start = 2;
                }
                converged = normal_newton_ok = 1;
                srep.normal_newton_route = 1;
                srep.normal_newton_stability = q_best.stability_status;
                srep.normal_newton_hessian_min = q_best.hessian_min_eigenvalue;
                srep.normal_newton_gradient_max = choose_core ? g_core : g_fock;
                const aim_scf_solve_report *selected_report = choose_core ? &core_report : &fock_report;
                srep.normal_newton_status = selected_report->status;
                srep.normal_newton_overlap_defect = selected_report->overlap_defect;
                srep.normal_newton_hvp_error = selected_report->hvp_linearity_error;
                srep.normal_newton_symmetry_ops = choose_core ? srep.normal_newton_core_symmetry_ops :
                                                                  srep.normal_newton_fock_symmetry_ops;
                snprintf(srep.normal_newton_symmetry_group, sizeof(srep.normal_newton_symmetry_group), "%s",
                         choose_core ? srep.normal_newton_core_symmetry_group : srep.normal_newton_fock_symmetry_group);
                snprintf(srep.normal_newton_detail, sizeof(srep.normal_newton_detail), "%s", selected_report->detail);
                srep.normal_newton_root_energy_delta = e_fock - e_core;
            }

            double *C_try = NULL;
            if (!direct_root) {
                /* Legacy multistart is a diagnostic/root-selection initializer only when Newton starts
                 * disagree or expose an occupation, stability, near-degeneracy, or convergence ambiguity. */
                static const double shift[4] = {0.0, 0.0, 0.3, 1.0};
                static const int damped[4] = {1, 0, 1, 1};
                static const int max_iter[4] = {120, 60, 200, 400};
                C_try = (double *)calloc(nn, sizeof(double));
                for (int attempt = 0; C_try && attempt < 4 && !(converged && (attempt >= 2 || !ints)); ++attempt) {
                    double e_try = 0.0;
                    aim_scf_quality q_try;
                    memset(&q_try, 0, sizeof(q_try));
                    ++srep.normal_newton_legacy_attempts;
                    if (!aim_geometry_scf_legacy(ctx, ints, sym, &srep, nao, n_closed, n_open, S, H,
                                                  shift[attempt], damped[attempt], max_iter[attempt], C_try,
                                                  &e_try, 0, NULL, &q_try, NULL)) {
                        free(q_try.split_V);
                        continue;
                    }
                    if (!converged || (q_try.aufbau_ok && !q_best.aufbau_ok) ||
                        (q_try.aufbau_ok == q_best.aufbau_ok && e_try < e_scf - AIM_NATIVE_SCF_ROOT_TIE_TOL)) {
                        e_scf = e_try;
                        memcpy(C_orb, C_try, nn * sizeof(double));
                        free(q_best.split_V);
                        q_best = q_try;
                    } else {
                        free(q_try.split_V);
                    }
                    converged = 1;
                }
                /* The symmetric comparison is made for the shell of the lowest split state that the searches found: the legacy
                 * state when it is split, or a split state of the Newton starts (HF in the compact basis, and CO and HCO+,
                 * whose legacy search ends on the cylindrical saddle above the symmetry-broken minimum that Newton finds). It
                 * says whether the symmetric configurations of that shell are lower, and certifies the broken states of the
                 * same shell, whichever member of their orbit of equal states they are. Every other candidate with a split
                 * shell of its own (one that only the restart from the legacy orbitals finds, for one) is compared below. */
                aim_scf_shell_comparison cmps[AIM_SCF_MAX_COMPARISONS];
                int32_t n_cmp = 0;
                int symmetric_replaced = 0;       /* the symmetric aufbau configuration of cmps[0] replaced the legacy state */
                memset(cmps, 0, sizeof(cmps));
                if (n_open == 0 && C_try) {
                    int source = 0;               /* 1 legacy, 2 core-Hamiltonian Newton, 3 effective-Fock Newton */
                    double source_energy = INFINITY;
                    if (converged && q_best.n_split > 0 && q_best.split_V) { source = 1; source_energy = e_scf; }
                    if (q_core.n_split > 0 && q_core.split_V && aim_scf_lowest_candidate_eligible(have_core, &core_report, &q_core, 1) &&
                        e_core < source_energy - AIM_NATIVE_SCF_ROOT_TIE_TOL) { source = 2; source_energy = e_core; }
                    if (q_fock.n_split > 0 && q_fock.split_V && aim_scf_lowest_candidate_eligible(have_fock, &fock_report, &q_fock, 1) &&
                        e_fock < source_energy - AIM_NATIVE_SCF_ROOT_TIE_TOL) { source = 3; source_energy = e_fock; }
                    if (source != 0) {
                        const aim_scf_quality *qs = (source == 1) ? &q_best : (source == 2) ? &q_core : &q_fock;
                        double *C_sym = (double *)calloc(nn, sizeof(double));
                        aim_scf_compare_shell(ctx, ints, sym, &srep, nao, n_closed, n_open, S, H, qs, source_energy,
                                              C_try, C_sym, &cmps[0]);
                        n_cmp = 1;
                        /* a symmetric aufbau configuration below both the broken state and the legacy state is the lowest of
                         * the three: it replaces the legacy state, which Newton then polishes */
                        if (C_sym && cmps[0].sym.have_ok && cmps[0].sym.e_ok < source_energy - AIM_NATIVE_SCF_ROOT_TIE_TOL &&
                            (!converged || cmps[0].sym.e_ok < e_scf - AIM_NATIVE_SCF_ROOT_TIE_TOL)) {
                            e_scf = cmps[0].sym.e_ok;
                            memcpy(C_orb, C_sym, nn * sizeof(double));
                            converged = 1;
                            symmetric_replaced = 1;
                        }
                        free(C_sym);
                    }
                }

                double root_energy_delta = NAN, root_density_defect = NAN;
                const double legacy_energy = e_scf;
                int legacy_matches_start = 0;
                if (converged && core_candidate && aim_scf_lowest_root_match(
                        nao, n_closed, n_open, 0, S, C_orb, C_core, legacy_energy, e_core,
                        &root_energy_delta, &root_density_defect)) {
                    legacy_matches_start = 1;
                } else if (converged && fock_candidate && aim_scf_lowest_root_match(
                               nao, n_closed, n_open, 0, S, C_orb, C_fock, legacy_energy, e_fock,
                               &root_energy_delta, &root_density_defect)) {
                    legacy_matches_start = 1;
                }

                aim_scf_solve_report restart_report;
                aim_scf_quality restart_quality;
                memset(&restart_report, 0, sizeof(restart_report));
                memset(&restart_quality, 0, sizeof(restart_quality));
                restart_report.status = AIM_ERR_CONVERGE;
                restart_quality.aufbau_gap = NAN;
                restart_quality.hessian_min_eigenvalue = NAN;
                restart_quality.stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
                double e_restart = NAN;
                int restart_ok = 0;
                double *C_restart = NULL;
                if (converged && !legacy_matches_start) {
                    C_restart = (double *)calloc(nn, sizeof(double));
                    /* The solver reads its start as a packed [nao x n_seed] matrix and the legacy orbitals C_orb have the
                     * leading dimension nao of every orbital matrix here: the occupied columns are repacked. Handed over as
                     * they were they were read with the wrong stride, a scrambled determinant (electronic energy +14 Ha for
                     * HF) from which Newton took about nineteen steps to some other stationary state; for a symmetry-broken
                     * closed shell, whose states form a continuous orbit under the rotations about the axis, that was
                     * another member of the orbit that never matched the legacy branch, so that no candidate was certified
                     * and the state was refused (HF and OH- in the compact basis). */
                    const int32_t n_seed = n_closed + n_open;
                    double *C_seed = (double *)malloc((size_t)nao * (size_t)n_seed * sizeof(double));
                    if (C_restart && C_seed) {
                        aim_scf_pack_start(nao, n_seed, C_orb, C_seed);
                        /* The legacy result is only an additional starting determinant. Newton's
                         * stationary result is ranked with the other certified geometry candidates;
                         * normal LOWEST has no explicit state identity to preserve. */
                        restart_ok = aim_geometry_scf_newton(
                            ctx, ints, sym, &srep, nao, n_closed, n_open, S, H,
                            0.35, 400, C_restart, &e_restart, 0, NULL, &restart_quality,
                            C_seed, n_seed, &restart_report, seed, 0, 0, NULL, 1.0);
                        srep.normal_newton_refinement_iterations = restart_report.iterations;
                    }
                    free(C_seed);
                }
                /* how far each candidate is from the legacy state, for the report of the root search (a split candidate is
                 * identified by the comparison of its own shell, not by this) */
                if (converged && restart_ok) {
                    (void)aim_scf_lowest_root_match(
                        nao, n_closed, n_open, 0, S, C_orb, C_restart, legacy_energy, e_restart,
                        &root_energy_delta, &root_density_defect);
                }
                if (converged && have_core && q_core.n_split > 0)
                    (void)aim_scf_lowest_root_match(
                        nao, n_closed, n_open, 0, S, C_orb, C_core, legacy_energy, e_core,
                        &root_energy_delta, &root_density_defect);
                if (converged && have_fock && q_fock.n_split > 0)
                    (void)aim_scf_lowest_root_match(
                        nao, n_closed, n_open, 0, S, C_orb, C_fock, legacy_energy, e_fock,
                        &root_energy_delta, &root_density_defect);
                /* every other candidate with a split shell that the comparison above did not cover (the restart from the legacy
                 * orbitals can find a shell of its own, and so can the other Newton start) is compared as well: the shell of a
                 * candidate that was not compared certifies nothing. A symmetric configuration of such a shell that is lower is
                 * not refined: its broken candidates are not returned, and the state is refused when no other candidate is. */
                if (n_open == 0 && C_try) {
                    const aim_scf_quality *cq[3] = {&q_core, &q_fock, &restart_quality};
                    const double ce[3] = {e_core, e_fock, e_restart};
                    const int celigible[3] = {
                        aim_scf_lowest_candidate_eligible(have_core, &core_report, &q_core, 1),
                        aim_scf_lowest_candidate_eligible(have_fock, &fock_report, &q_fock, 1),
                        aim_scf_lowest_candidate_eligible(restart_ok, &restart_report, &restart_quality, 1)};
                    for (int c = 0; c < 3; ++c) {
                        if (!celigible[c] || cq[c]->n_split == 0 || !cq[c]->split_V) continue;
                        if (aim_scf_find_comparison(cq[c], cmps, n_cmp) || n_cmp >= AIM_SCF_MAX_COMPARISONS) continue;
                        aim_scf_compare_shell(ctx, ints, sym, &srep, nao, n_closed, n_open, S, H, cq[c], ce[c], C_try, NULL,
                                              &cmps[n_cmp]);
                        ++n_cmp;
                    }
                }
                const aim_scf_shell_comparison *core_cmp = NULL, *fock_cmp = NULL, *restart_cmp = NULL;
                const int core_split_ok = aim_scf_lowest_split_branch_certified(&q_core, e_core, cmps, n_cmp, &core_cmp);
                const int fock_split_ok = aim_scf_lowest_split_branch_certified(&q_fock, e_fock, cmps, n_cmp, &fock_cmp);
                const int core_eligible = aim_scf_lowest_candidate_eligible(have_core, &core_report, &q_core, core_split_ok);
                const int fock_eligible = aim_scf_lowest_candidate_eligible(have_fock, &fock_report, &q_fock, fock_split_ok);
                const int restart_split_ok = aim_scf_lowest_split_branch_certified(&restart_quality, e_restart, cmps, n_cmp, &restart_cmp);
                const int restart_eligible = aim_scf_lowest_candidate_eligible(
                    restart_ok, &restart_report, &restart_quality, restart_split_ok);

                int32_t selected_start = 0;
                double selected_energy = NAN;
                double selected_gradient = NAN;
                int32_t selected_stability = AIM_SCF_STABILITY_UNCLASSIFIED;
                if (core_eligible) {
                    selected_start = 1;
                    selected_energy = e_core;
                    selected_gradient = g_core;
                    selected_stability = q_core.stability_status;
                }
                if (fock_eligible && aim_scf_lowest_candidate_precedes(
                        e_fock, 2, q_fock.stability_status, selected_energy, selected_start, selected_stability)) {
                    selected_start = 2;
                    selected_energy = e_fock;
                    selected_gradient = g_fock;
                    selected_stability = q_fock.stability_status;
                }
                if (restart_eligible && aim_scf_lowest_candidate_precedes(
                        e_restart, 3, restart_quality.stability_status, selected_energy, selected_start, selected_stability)) {
                    selected_start = 3;
                    selected_energy = e_restart;
                    selected_gradient = restart_report.orbital_gradient_max;
                    selected_stability = restart_quality.stability_status;
                }

                /* A symmetric aufbau configuration of a compared shell that is below the state selected, and that was not refined
                 * into a candidate, shows that the state is not the lowest found: the comparison of the first split state is the
                 * exception when its configuration replaced the legacy state, which the restart then polished. */
                int32_t lower_symmetric = -1;
                if (selected_start != 0) {
                    for (int32_t i = 0; i < n_cmp && lower_symmetric < 0; ++i) {
                        if (i == 0 && symmetric_replaced) continue;
                        if (cmps[i].sym.have_ok && cmps[i].sym.e_ok < selected_energy - AIM_NATIVE_SCF_ROOT_TIE_TOL)
                            lower_symmetric = i;
                    }
                    if (lower_symmetric >= 0) selected_start = 0;
                }

                if (selected_start != 0) {
                    if (selected_start == 1) {
                        memcpy(C_orb, C_core, nn * sizeof(double));
                        free(q_best.split_V);
                        q_best = q_core;
                        q_core.split_V = NULL;
                        srep.normal_newton_status = core_report.status;
                        srep.normal_newton_overlap_defect = core_report.overlap_defect;
                        srep.normal_newton_hvp_error = core_report.hvp_linearity_error;
                        srep.normal_newton_symmetry_ops = srep.normal_newton_core_symmetry_ops;
                        snprintf(srep.normal_newton_symmetry_group, sizeof(srep.normal_newton_symmetry_group),
                                 "%s", srep.normal_newton_core_symmetry_group);
                        snprintf(srep.normal_newton_detail, sizeof(srep.normal_newton_detail), "%s", core_report.detail);
                    } else if (selected_start == 2) {
                        memcpy(C_orb, C_fock, nn * sizeof(double));
                        free(q_best.split_V);
                        q_best = q_fock;
                        q_fock.split_V = NULL;
                        srep.normal_newton_status = fock_report.status;
                        srep.normal_newton_overlap_defect = fock_report.overlap_defect;
                        srep.normal_newton_hvp_error = fock_report.hvp_linearity_error;
                        srep.normal_newton_symmetry_ops = srep.normal_newton_fock_symmetry_ops;
                        snprintf(srep.normal_newton_symmetry_group, sizeof(srep.normal_newton_symmetry_group),
                                 "%s", srep.normal_newton_fock_symmetry_group);
                        snprintf(srep.normal_newton_detail, sizeof(srep.normal_newton_detail), "%s", fock_report.detail);
                    } else {
                        memcpy(C_orb, C_restart, nn * sizeof(double));
                        free(q_best.split_V);
                        q_best = restart_quality;
                        restart_quality.split_V = NULL;
                        srep.normal_newton_status = restart_report.status;
                        srep.normal_newton_overlap_defect = restart_report.overlap_defect;
                        srep.normal_newton_hvp_error = restart_report.hvp_linearity_error;
                        srep.normal_newton_symmetry_ops = (srep.n_used > 0) ? srep.n_used : 1;
                        snprintf(srep.normal_newton_symmetry_group, sizeof(srep.normal_newton_symmetry_group), "%s", srep.label);
                        snprintf(srep.normal_newton_detail, sizeof(srep.normal_newton_detail), "%s", restart_report.detail);
                    }
                    e_scf = selected_energy;
                    converged = normal_newton_ok = 1;
                    srep.normal_newton_selected_start = selected_start;
                    srep.normal_newton_route = (selected_start == 3) ? 3 : (legacy_matches_start ? 2 : 1);
                    srep.normal_newton_stability = q_best.stability_status;
                    srep.normal_newton_hessian_min = q_best.hessian_min_eigenvalue;
                    srep.normal_newton_gradient_max = selected_gradient;
                    srep.normal_newton_root_energy_delta = root_energy_delta;
                    srep.normal_newton_root_density_defect = root_density_defect;
                    /* The comparison in the report is that of the state that is returned: of the broken state when it is split
                     * (its shell was compared, whichever member of the orbit of equal states it is), of the symmetric configuration
                     * when that replaced the legacy state and is what the solver ended on (a saddle that was escaped to a split
                     * state was not returned), and none otherwise. */
                    const aim_scf_shell_comparison *used_cmp = (selected_start == 1) ? core_cmp : (selected_start == 2) ? fock_cmp : restart_cmp;
                    if (q_best.n_split > 0 && used_cmp) {
                        aim_scf_publish_comparison(&srep, used_cmp, v_nn, e_scf, 0);
                    } else if (q_best.n_split == 0 && symmetric_replaced && n_cmp > 0 && cmps[0].sym.have_ok &&
                               fabs(e_scf - cmps[0].sym.e_ok) <= 1e-8) {
                        aim_scf_publish_comparison(&srep, &cmps[0], v_nn, cmps[0].e_source, 1);
                    } else {
                        aim_scf_clear_comparison(&srep);
                    }
                } else {
                    /* The reason, in words, before the numbers: a state that is stationary, aufbau and free of a certified negative
                     * mode, but whose broken symmetry was not compared with the symmetric configurations of its shell, is the lowest
                     * one found and is not returned. */
                    char why[400];
                    why[0] = '\0';
                    if (lower_symmetric >= 0) {
                        snprintf(why, sizeof(why),
                                 "broken symmetry not certified: a symmetric configuration of a split shell (E %.9f Ha, %d members) is "
                                 "lower than the state found (E %.9f Ha) and is not refined; not returned; the symmetric "
                                 "multiconfigurational state is available through GASSCF. ",
                                 cmps[lower_symmetric].sym.e_ok + v_nn, (int)cmps[lower_symmetric].level_members, selected_energy + v_nn);
                    }
                    const int broken_core = have_core && core_report.status == AIM_OK && q_core.n_split > 0 &&
                                            aim_scf_lowest_candidate_eligible(have_core, &core_report, &q_core, 1);
                    const int broken_fock = have_fock && fock_report.status == AIM_OK && q_fock.n_split > 0 &&
                                            aim_scf_lowest_candidate_eligible(have_fock, &fock_report, &q_fock, 1);
                    const int broken_restart = restart_ok && restart_report.status == AIM_OK && restart_quality.n_split > 0 &&
                                               aim_scf_lowest_candidate_eligible(restart_ok, &restart_report, &restart_quality, 1);
                    if (lower_symmetric < 0 && (broken_core || broken_fock || broken_restart)) {
                        /* the lowest of the broken candidates: the state that the refusal is about, with the comparison of its own shell */
                        double e_b = INFINITY;
                        int32_t n_b = 0;
                        const aim_scf_shell_comparison *cb = NULL;
                        if (broken_core && e_core + v_nn < e_b) { e_b = e_core + v_nn; n_b = q_core.n_split; cb = core_cmp; }
                        if (broken_fock && e_fock + v_nn < e_b) { e_b = e_fock + v_nn; n_b = q_fock.n_split; cb = fock_cmp; }
                        if (broken_restart && e_restart + v_nn < e_b) { e_b = e_restart + v_nn; n_b = restart_quality.n_split; cb = restart_cmp; }
                        const char *what = (n_open > 0)
                            ? "the comparison with the symmetric configurations of a split shell exists for a closed shell only"
                            : !cb ? "the symmetric configurations of its shell were not compared"
                            : !cb->sym.have_any ? "no symmetric configuration of its shell converged, so that none was compared"
                            : (cb->sym.have_ok && cb->sym.e_ok + v_nn < e_b - AIM_NATIVE_SCF_ROOT_TIE_TOL)
                                ? "a symmetric configuration of its shell is lower"
                                : "its symmetric configurations could not be compared";
                        snprintf(why, sizeof(why),
                                 "broken symmetry not certified (E %.9f Ha, %d split shells): %s; not returned; the symmetric "
                                 "multiconfigurational state is available through GASSCF. ", e_b, (int)n_b, what);
                    }
                    aim_error_detail_set(
                        "%sLOWEST no eligible Newton (legacy=%d): core rc%d it%d g%.1e E%.9f A%d gap%.1e H%d/%+.1e split%d sym%s/%d ov%.1e lin%.1e (%.24s); Fock rc%d it%d g%.1e E%.9f A%d gap%.1e H%d/%+.1e split%d sym%s/%d ov%.1e lin%.1e (%.24s); restart rc%d it%d g%.1e A%d H%d/%+.1e split%d (%.24s)",
                        why,
                        (int)converged,
                        (int)core_report.status, (int)core_report.iterations, core_report.orbital_gradient_max,
                        e_core + v_nn, (int)q_core.aufbau_ok, q_core.aufbau_gap,
                        (int)q_core.stability_status, q_core.hessian_min_eigenvalue, (int)q_core.n_split,
                        srep.normal_newton_core_symmetry_group, (int)srep.normal_newton_core_symmetry_ops,
                        core_report.overlap_defect, core_report.hvp_linearity_error, core_report.detail,
                        (int)fock_report.status, (int)fock_report.iterations, fock_report.orbital_gradient_max,
                        e_fock + v_nn, (int)q_fock.aufbau_ok, q_fock.aufbau_gap,
                        (int)q_fock.stability_status, q_fock.hessian_min_eigenvalue, (int)q_fock.n_split,
                        srep.normal_newton_fock_symmetry_group, (int)srep.normal_newton_fock_symmetry_ops,
                        fock_report.overlap_defect, fock_report.hvp_linearity_error, fock_report.detail,
                        (int)restart_report.status, (int)restart_report.iterations,
                        restart_report.orbital_gradient_max, (int)restart_quality.aufbau_ok,
                        (int)restart_quality.stability_status, restart_quality.hessian_min_eigenvalue,
                        (int)restart_quality.n_split, restart_report.detail);
                }
                free(C_restart);
                free(restart_quality.split_V);
            }
            /* A state that breaks the continuous axial group of a linear molecule is polished and put in its canonical orientation
             * (aim_scf_axial_orientation); the other states are left as they are. */
            if (converged && normal_newton_ok) {
                if (aim_scf_axial_orientation(ctx, ints, sym, &srep, seed, nao, n_closed, n_open, S, H, electric_field_xyz,
                                              C_orb, &e_scf) == AIM_ERR_NOMEM) normal_newton_ok = 0;
            }
            /* A closed shell whose density has lower symmetry than the integrals is a broken symmetry, said whether or not a shell of
             * the core Hamiltonian is split, whether or not the group is continuous and whatever the symmetry mode of the run: with
             * --symmetry off or report the builds are in C1 and there is no group yet, which is built here for the comparison only
             * (into a report of its own: the report of the run is that of its builds). */
            if (converged && normal_newton_ok && n_open == 0 && ints && !srep.symmetric_tried && !srep.axial_orbit) {
                const aim_ints_sym *group = sym;
                aim_ints_sym *own = NULL;
                aim_scf_sym_report own_report;
                memset(&own_report, 0, sizeof(own_report));
                own_report.block_check = -1;
                snprintf(own_report.label, sizeof(own_report.label), "%s", "C1");
                if (!group) {
                    aim_sym_tols tols;
                    aim_sym_group grp;
                    if (aim_sym_tolerances(ctx, AIM_NATIVE_SCF_DENSITY_TOL, &tols) == AIM_OK &&
                        aim_sym_detect_atoms(atomic_Z, NULL, electric_field_xyz, NULL, n_atoms, atom_xyz, tols.geom_tol,
                                             tols.field_tol, &grp) == AIM_OK) {
                        if (aim_ints_sym_create(ints, &grp, atom_xyz, S, H, 1e-10, &own, &own_report) == AIM_OK) group = own;
                        else { aim_ints_sym_destroy(own); own = NULL; }
                        aim_sym_group_free(&grp);
                    }
                }
                aim_scf_density_group(group, &srep, sym ? srep.label : own_report.label, nao, n_closed, C_orb);
                aim_ints_sym_destroy(own);
            }
            free(q_core.split_V);
            free(q_fock.split_V);
            free(C_core);
            free(C_fock_start);
            free(C_fock);
            free(C_try);
            free(q_best.split_V);
            q_best.split_V = NULL;
        }
        aim_ints_sym_destroy(sym);
        aim_scf_report_ints(ints, &srep);
        aim_ints_destroy(ints);
    }
    free(H); free(V);
    e_scf += v_nn;
    if (!converged || !normal_newton_ok || !isfinite(e_scf)) {
        if (converged && !normal_newton_ok && !aim_last_error_detail()[0])
            aim_error_detail_set("normal lowest-root state could not be certified by analytic Newton; no DIIS result was returned");
        aim_wfn_destroy(seed);
        free(S); free(C_orb);
        return NULL;
    }
    srep.aufbau_checked = (nelec >= 2) ? 1 : 0;
    srep.aufbau_ok = q_best.aufbau_ok;
    srep.aufbau_gap = q_best.aufbau_gap;
    srep.n_split = q_best.n_split;
    srep.split_spread = q_best.split_spread;
    srep.split_energy = q_best.split_energy;
    srep.split_members = q_best.split_members;
    srep.split_occupied = q_best.split_occupied;
    if (!q_best.aufbau_ok) {
        aim_error_detail_set("native SCF refused a non-aufbau state: an occupied orbital lies %.3e Ha above a virtual one "
                             "(or above the open-shell orbitals) in the effective Fock operator of the converged density", q_best.aufbau_gap);
        aim_wfn_destroy(seed);
        free(S); free(C_orb);
        return NULL;
    }
    /* A failed exploratory start can leave a thread-local solver detail behind even when a different
     * independently certified Newton candidate is the returned LOWEST state. */
    aim_error_detail_clear();
    if (srep.symmetric_tried) {
        /* the shell that was compared (a symmetric configuration that was returned has no split shell of its own) */
        const int32_t sh_members = srep.compared_shell_members > 0 ? srep.compared_shell_members : srep.split_members;
        const int32_t sh_occupied = srep.compared_shell_members > 0 ? srep.compared_shell_occupied : srep.split_occupied;
        const double sh_energy = srep.compared_shell_members > 0 ? srep.compared_shell_energy : srep.split_energy;
        const double sh_spread = srep.compared_shell_members > 0 ? srep.compared_shell_spread : srep.split_spread;
        /* "higher by x Ha", "lower by x Ha" or "did not converge" for each of the two symmetric configurations */
        char fill_txt[40], empty_txt[40];
        if (srep.e_sym_filled == 0.0) snprintf(fill_txt, sizeof(fill_txt), "did not converge");
        else snprintf(fill_txt, sizeof(fill_txt), "%s by %.6g Ha", srep.e_sym_filled >= srep.e_broken ? "higher" : "lower",
                      fabs(srep.e_sym_filled - srep.e_broken));
        if (srep.e_sym_emptied == 0.0) snprintf(empty_txt, sizeof(empty_txt), "did not converge");
        else snprintf(empty_txt, sizeof(empty_txt), "%s by %.6g Ha", srep.e_sym_emptied >= srep.e_broken ? "higher" : "lower",
                      fabs(srep.e_sym_emptied - srep.e_broken));
        const int any_lower = (srep.e_symmetric != 0.0 && srep.e_symmetric < srep.e_broken);
        if (srep.symmetric_used) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "the first state had a shell of %d degenerate orbitals (core-Hamiltonian energy %.6g Ha) split across occupied and virtual "
                     "orbitals; a symmetric configuration is lower and is the state returned (the shell filled: %s; the shell emptied: %s)",
                     (int)sh_members, sh_energy, fill_txt, empty_txt);
        } else if (any_lower) {
            snprintf(srep.flag, sizeof(srep.flag),
                     "symmetry-broken solution: the shell of %d degenerate orbitals (core-Hamiltonian energy %.6g Ha) is split across occupied "
                     "and virtual orbitals (%d occupied, occupation spread %.3g); a symmetric configuration is lower but not aufbau, so the "
                     "state returned is not the lowest (the shell filled: %s; the shell emptied: %s); the symmetric multiconfigurational "
                     "state is available through GASSCF",
                     (int)sh_members, sh_energy, (int)sh_occupied, sh_spread, fill_txt, empty_txt);
        } else {
            snprintf(srep.flag, sizeof(srep.flag),
                     "symmetry-broken solution: the shell of %d degenerate orbitals (core-Hamiltonian energy %.6g Ha) is split across occupied "
                     "and virtual orbitals (%d occupied, occupation spread %.3g); the symmetric configurations are not lower (the shell "
                     "filled: %s; the shell emptied: %s)%s; the symmetric multiconfigurational state is available through GASSCF",
                     (int)sh_members, sh_energy, (int)sh_occupied, sh_spread, fill_txt, empty_txt,
                     (srep.e_sym_filled != 0.0 && srep.e_sym_emptied != 0.0) ? ": genuine broken symmetry" : "");
        }
        aim_error_detail_set("%s", srep.flag);
    } else if (srep.axial_orbit) {
        /* a state whose density breaks the continuous axial group without splitting the occupations of a degenerate level of
         * the core Hamiltonian (N2 in the compact basis, the triplet O2): said, and not compared */
        snprintf(srep.flag, sizeof(srep.flag),
                 "symmetry-broken solution: the density breaks the continuous axial symmetry of the molecule (a continuous orbit of "
                 "states of equal energy, relative range %.3g of the orientation functional) and %s; its symmetric "
                 "configurations were not compared; the symmetric multiconfigurational state is available through GASSCF",
                 srep.axial_variation, srep.axial_oriented ? "is returned in a canonical orientation"
                                                          : "its orientation about the axis could not be fixed");
        aim_error_detail_set("%s", srep.flag);
    } else if (srep.density_group_broken) {
        /* the density of a closed shell that is invariant under a proper subgroup of the group of the integrals (the rectangle of
         * [4]annulene in the compact basis: 4 of the 8 operations of D2h), with no split shell and no continuous group: said, and
         * not compared with the symmetric configuration of the group */
        const char *stability = (srep.normal_newton_stability == AIM_SCF_STABILITY_STABLE) ? "stable" :
                                (srep.normal_newton_stability == AIM_SCF_STABILITY_UNSTABLE) ? "unstable" : "not classified";
        snprintf(srep.flag, sizeof(srep.flag),
                 "symmetry-broken solution: the density of the closed shell has lower symmetry than the nuclear frame: it is invariant "
                 "under %d of the %d operations of the group of the integrals (%s), the largest relative defect of the operations that "
                 "it keeps being %.2g and that of the group %.2g against the tolerance %.2g; its symmetric configuration was not "
                 "compared (orbital-Hessian stability of the state: %s); the symmetric multiconfigurational state is available through "
                 "GASSCF",
                 (int)srep.density_group_ops, (int)srep.density_group_total, srep.density_group_label, srep.density_group_defect,
                 srep.density_group_lost, srep.density_group_tol, stability);
        aim_error_detail_set("%s", srep.flag);
    }

    double *occ_out = (double *)calloc((size_t)n_occ, sizeof(double));
    double *no_C    = (double *)calloc((size_t)(n_occ * nao), sizeof(double));
    if (!occ_out || !no_C) {
        free(occ_out); free(no_C); free(C_orb);
        free(S);
        aim_wfn_destroy(seed);
        return NULL;
    }
    for (int32_t k = 0; k < n_occ; ++k) {
        occ_out[k] = (k < n_closed) ? 2.0 : 1.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            no_C[k * nao + mu] = C_orb[mu * nao + k];
        }
    }
    aim_wfn *res = aim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs,
        is_cartesian ? 1 : 0, coeffs_are_norm ? 1 : 0, n_occ, occ_out, no_C);
    if (res && nelec >= 2) {
        if (n_open > 0) {
            /* high-spin restricted open shell: every singly occupied orbital is alpha */
            res->no_spin = (uint8_t *)calloc((size_t)n_occ, sizeof(uint8_t));
            for (int32_t k = n_closed; res->no_spin && k < n_occ; ++k) res->no_spin[k] = AIM_SPIN_ALPHA;
        }
        res->pair_unavailable = 1;
        if ((n_open > 0 && !res->no_spin) || aim_wfn_set_rhf_exchange_cumulant(res) != AIM_OK) {
            aim_wfn_destroy(res);
            res = NULL;
        }
    }
    if (res && electric_field_xyz) {
        aim_em_field_spec spec = {0};
        memcpy(spec.efield, electric_field_xyz, sizeof(spec.efield));
        aim_wfn_set_em_field(res, &spec);
    }
    /* a wavefunction that came out of the SCF loop declares how far it was converged; one electron is exact */
    if (res && nelec >= 2) res->scf_conv = AIM_NATIVE_SCF_DENSITY_TOL;
    /* The density norm is the integral of the final represented orbitals
     * against their AO overlap. Occupation counts alone do not establish it. */
    double represented_density_norm = NAN;
    if (res && S && res->nao == nao && nao > 0) {
        represented_density_norm = 0.0;
        for (int32_t p = 0; p < res->n_no; ++p) {
            double orbital_norm = 0.0;
            for (int32_t mu = 0; mu < res->nao; ++mu) {
                const double c_mu = res->no_C[(size_t)p * (size_t)res->nao + (size_t)mu];
                double overlap_c = 0.0;
                for (int32_t nu = 0; nu < res->nao; ++nu) {
                    overlap_c += S[(size_t)mu * (size_t)res->nao + (size_t)nu] *
                                 res->no_C[(size_t)p * (size_t)res->nao + (size_t)nu];
                }
                orbital_norm += c_mu * overlap_c;
            }
            represented_density_norm += res->no_occ[p] * orbital_norm;
        }
        const double norm_scale = fmax(1.0, fabs(res->nelec));
        if (isfinite(represented_density_norm) && represented_density_norm > 0.0 &&
            isfinite(res->nelec) && res->nelec > 0.0 &&
            fabs(represented_density_norm - res->nelec) <= 1e-8 * norm_scale) {
            res->norm_n = represented_density_norm;
            res->norm_nelec = res->nelec;
            res->norm_known = 1;
        }
    }
    if (res && !res->norm_known) {
        aim_error_detail_set("native SCF density norm %.16g disagrees with %.16g declared electrons",
                             represented_density_norm, res->nelec);
        aim_wfn_destroy(res);
        res = NULL;
    }
    if (res) res->scf_sym = srep;
    if (res && scf_energy_out) *scf_energy_out = e_scf;

    aim_wfn_destroy(seed);
    free(S); free(occ_out); free(no_C); free(C_orb);
    return res;
}
const char *aim_wfn_scf_flag(const aim_wfn *wfn)
{
    return wfn ? wfn->scf_sym.flag : "";
}

/* The compact built-in basis with the SCF target of the caller: LOWEST is aim_wfn_from_geometry_field, FULL_GROUP the stationary
 * determinant that keeps the whole certified group (the cylindrical state of a linear molecule), which is a saddle above the
 * symmetry-broken minimum where the lowest RHF state of the basis breaks the symmetry. The fixtures that exercise a partition or a
 * response on a symmetric density ask for it by name (aim_corpus_build_wfn). */
aim_wfn *aim_wfn_from_geometry_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    if (!atomic_Z || !atom_xyz || n_atoms < 1 || n_atoms > AIM_MAX_SQUARE / 7 || multiplicity < 0 ||
        !aim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        (electric_field_xyz && !aim_all_finite(electric_field_xyz, 3))) return NULL;
    double electrons = -(double)net_charge;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (!(atomic_Z[a] > 0.0 && atomic_Z[a] <= INT32_MAX)) return NULL;
        electrons += atomic_Z[a];
    }
    double integer_electrons = round(electrons);
    if (integer_electrons < 1 || integer_electrons > INT32_MAX || fabs(electrons - integer_electrons) > 1e-9) return NULL;

    /* Build compact Jensen-style tight-nucleus Spherical-Harmonic GTO basis per atom */
    int32_t max_sh = 16 * n_atoms;
    int32_t *sh_a = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_l = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_n = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    double  *exps = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    double  *cfs  = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    if (!sh_a || !sh_l || !sh_n || !exps || !cfs) {
        free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }

    int32_t n_sh = 0, ip = 0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        double z = atomic_Z[a];
        if (z <= 2.5) {
            /* H, He: tight Fermi-contact contracted core + 3 split valence s + 1p polarization */
            double z2 = z * z;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 3;
            exps[ip] = 260.0 * z2; cfs[ip++] = 0.0062;
            exps[ip] =  39.0 * z2; cfs[ip++] = 0.0460;
            exps[ip] =   8.8 * z2; cfs[ip++] = 0.2200;
            ++n_sh;
            const double val_s[3] = {2.10 * z2, 0.58 * z2, 0.165 * z2};
            for (int k = 0; k < 3; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = val_s[k]; cfs[ip++] = 1.0;
                ++n_sh;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
            exps[ip] = 0.85 * z2; cfs[ip++] = 1.0;
            ++n_sh;
        } else if (z <= 10.5) {
            /* Z in 3..10 (Li..Ne): tight 1s core + 2s/2p split valence + Spherical 5d polarization */
            double z2 = z * z;
            double zeff = (z > 2.0) ? (0.35 * (z - 2.0) + 0.65) : 1.0;
            double zv2 = zeff * zeff;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 4;
            exps[ip] = 180.0 * z2; cfs[ip++] = 0.0045;
            exps[ip] =  27.0 * z2; cfs[ip++] = 0.0340;
            exps[ip] =   5.8 * z2; cfs[ip++] = 0.1850;
            exps[ip] =   1.4 * z2; cfs[ip++] = 0.5600;
            ++n_sh;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
            exps[ip] = 0.45 * z2; cfs[ip++] = 1.0;
            ++n_sh;

            const double vs2[2] = {0.52 * zv2, 0.14 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = vs2[k]; cfs[ip++] = 1.0;
                ++n_sh;
            }
            const double vp2[2] = {1.15 * zv2, 0.26 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
                exps[ip] = vp2[k]; cfs[ip++] = 1.0;
                ++n_sh;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 2; sh_n[n_sh] = 1;
            exps[ip] = 0.55 * zv2; cfs[ip++] = 1.0;
            ++n_sh;
        } else {
            /* Z > 10.5 (Na..Ar+): tight 1s/2s/2p core + inner/split 3s/3p valence + Spherical 3d */
            double z2 = z * z;
            double zc = z - 3.85;
            double z2c = zc * zc;
            double zeff3 = 0.21 * (z - 10.0) + 0.59;
            double zv3 = zeff3 * zeff3;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 4;
            exps[ip] = 180.0 * z2; cfs[ip++] = 0.0045;
            exps[ip] =  27.0 * z2; cfs[ip++] = 0.0340;
            exps[ip] =   5.8 * z2; cfs[ip++] = 0.1850;
            exps[ip] =   1.4 * z2; cfs[ip++] = 0.5600;
            ++n_sh;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
            exps[ip] = 0.42 * z2; cfs[ip++] = 1.0;
            ++n_sh;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 3;
            exps[ip] = 0.220 * z2c; cfs[ip++] = 0.1600;
            exps[ip] = 0.078 * z2c; cfs[ip++] = 0.5200;
            exps[ip] = 0.028 * z2c; cfs[ip++] = 0.4400;
            ++n_sh;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
            exps[ip] = 0.0105 * z2c; cfs[ip++] = 1.0;
            ++n_sh;

            const double vs3[2] = {0.12 * zv3, 0.040 * zv3};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = vs3[k]; cfs[ip++] = 1.0;
                ++n_sh;
            }

            sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 4;
            exps[ip] = 0.680 * z2c; cfs[ip++] = 0.0320;
            exps[ip] = 0.220 * z2c; cfs[ip++] = 0.1450;
            exps[ip] = 0.078 * z2c; cfs[ip++] = 0.4200;
            exps[ip] = 0.028 * z2c; cfs[ip++] = 0.5400;
            ++n_sh;

            sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
            exps[ip] = 0.0105 * z2c; cfs[ip++] = 1.0;
            ++n_sh;

            const double vp3[2] = {0.14 * zv3, 0.042 * zv3};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
                exps[ip] = vp3[k]; cfs[ip++] = 1.0;
                ++n_sh;
            }

            sh_a[n_sh] = a; sh_l[n_sh] = 2; sh_n[n_sh] = 1;
            exps[ip] = 0.22 * zv3; cfs[ip++] = 1.0;
            ++n_sh;
        }
    }

    aim_wfn *res = (target == AIM_SCF_TARGET_LOWEST)
        ? aim_wfn_scf_shells_field(
              ctx, n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs,
              0, 1, net_charge, multiplicity, electric_field_xyz, scf_energy_out)
        : aim_wfn_scf_shells_target_field(
              ctx, n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs,
              0, 1, net_charge, multiplicity, target, electric_field_xyz, scf_energy_out);
    free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
    return res;
}

aim_wfn *aim_wfn_from_geometry_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_target_field(
        ctx, n_atoms, atomic_Z, atom_xyz, net_charge, multiplicity, AIM_SCF_TARGET_LOWEST, electric_field_xyz, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_field(
        ctx, n_atoms, atomic_Z, atom_xyz, net_charge, multiplicity, NULL, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_target_field(
        ctx, n_atoms, atomic_Z, atom_xyz, net_charge, multiplicity, target, NULL, scf_energy_out);
}

/* The shells entry with the target as a plain integer: the public entry below passes the two public targets, the internal
 * average-of-configuration reference passes AIM_SCF_TARGET_AVERAGE_INTERNAL. */
aim_wfn *aim_wfn_from_geometry_shells_target_impl(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    int32_t target,
    const aim_wfn_basis_shells *basis,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    if (!basis || n_atoms < 1 || n_atoms > AIM_MAX_SQUARE / 7 || !atomic_Z || !atom_xyz ||
        (target != AIM_SCF_TARGET_LOWEST && target != AIM_SCF_TARGET_FULL_GROUP && target != AIM_SCF_TARGET_AVERAGE_INTERNAL) ||
        (electric_field_xyz && !aim_all_finite(electric_field_xyz, 3))) {
        aim_error_detail_set("native geometry HF requires a supported SCF target, geometry and nonempty explicit Gaussian shell basis");
        return NULL;
    }
    if (basis->n_shells < 1 || basis->n_primitives < 1 || basis->n_shells > AIM_MAX_SQUARE ||
        basis->n_primitives > AIM_MAX_SQUARE ||
        (size_t)basis->n_shells > SIZE_MAX / sizeof(int32_t) ||
        (size_t)basis->n_primitives > SIZE_MAX / sizeof(double)) {
        aim_error_detail_set("explicit Gaussian shell basis has invalid or unsupported dimensions");
        return NULL;
    }

    /* Reuse the basis-archive validator before spending time in the SCF.
     * This also checks group identity and every primitive exponent/value. */
    aim_wfn *basis_probe = (aim_wfn *)calloc(1, sizeof(*basis_probe));
    if (!basis_probe) {
        aim_error_detail_set("could not allocate explicit Gaussian basis validation storage");
        return NULL;
    }
    basis_probe->n_atoms = n_atoms;
    int32_t basis_status = aim_wfn_set_basis_shells(basis_probe, basis);
    aim_wfn_destroy(basis_probe);
    if (basis_status != AIM_OK) {
        aim_error_detail_set("explicit Gaussian shell basis failed validation (status %d)", (int)basis_status);
        return NULL;
    }

    int32_t cart, normalized, nao;
    basis_status = aim_wfn_basis_constructor_convention(basis, &cart, &normalized, &nao);
    if (basis_status != AIM_OK) {
        aim_error_detail_set("explicit Gaussian basis has unsupported d-or-higher angular or primitive-normalization conventions (status %d)", (int)basis_status);
        return NULL;
    }

    int32_t *shell_nprim = (int32_t *)malloc((size_t)basis->n_shells * sizeof(*shell_nprim));
    if (!shell_nprim) {
        aim_error_detail_set("could not allocate explicit Gaussian shell dimensions");
        return NULL;
    }
    for (int32_t s = 0; s < basis->n_shells; ++s)
        shell_nprim[s] = basis->primitive_offsets[s + 1] - basis->primitive_offsets[s];

    double energy_ha = 0.0;
    aim_wfn *result = NULL;
    if (target == AIM_SCF_TARGET_LOWEST) {
        result = aim_wfn_scf_shells_field(
            ctx, n_atoms, atomic_Z, atom_xyz, basis->n_shells, basis->center_index, basis->angular_momentum,
            shell_nprim, basis->exponents, basis->contraction_coefficients, cart, normalized, net_charge,
            multiplicity, electric_field_xyz, &energy_ha);
    } else {
        result = aim_wfn_scf_shells_target_field(
            ctx, n_atoms, atomic_Z, atom_xyz, basis->n_shells, basis->center_index, basis->angular_momentum,
            shell_nprim, basis->exponents, basis->contraction_coefficients, cart, normalized, net_charge,
            multiplicity, (aim_scf_state_target)target, electric_field_xyz, &energy_ha);
    }
    free(shell_nprim);
    if (!result) return NULL;
    if (result->nao != nao) {
        aim_error_detail_set("native HF completed with a mismatched Gaussian basis dimension");
        aim_wfn_destroy(result);
        return NULL;
    }

    basis_status = aim_wfn_set_basis_shells(result, basis);
    if (basis_status != AIM_OK) {
        aim_error_detail_set("native HF completed but could not retain its exact Gaussian shell archive (status %d)",
                             (int)basis_status);
        aim_wfn_destroy(result);
        return NULL;
    }

    double electron_count = -(double)net_charge;
    for (int32_t a = 0; a < n_atoms; ++a) electron_count += atomic_Z[a];
    const int32_t resolved_mult = multiplicity > 0 ? multiplicity :
                                  ((((int32_t)llround(electron_count)) & 1) ? 2 : 1);
    (void)snprintf(result->model, sizeof(result->model), "%s",
                   target == AIM_SCF_TARGET_AVERAGE_INTERNAL ? "RHF-AOC" : (resolved_mult > 1 ? "ROHF" : "RHF"));
    if (scf_energy_out) *scf_energy_out = energy_ha;
    return result;
}

aim_wfn *aim_wfn_from_geometry_shells_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const aim_wfn_basis_shells *basis,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    if (target != AIM_SCF_TARGET_LOWEST && target != AIM_SCF_TARGET_FULL_GROUP) {
        aim_error_detail_set("native geometry HF requires a supported SCF target, geometry and nonempty explicit Gaussian shell basis");
        return NULL;
    }
    return aim_wfn_from_geometry_shells_target_impl(ctx, n_atoms, atomic_Z, atom_xyz, net_charge, multiplicity,
                                                    (int32_t)target, basis, electric_field_xyz, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_shells_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_wfn_basis_shells *basis,
    const double electric_field_xyz[3],
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_shells_target_field(
        ctx, n_atoms, atomic_Z, atom_xyz, net_charge, multiplicity,
        AIM_SCF_TARGET_LOWEST, basis, electric_field_xyz, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_shells_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const aim_wfn_basis_shells *basis,
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_shells_target_field(
        ctx, n_atoms, atomic_Z, atom_xyz, net_charge, multiplicity,
        target, basis, NULL, scf_energy_out);
}

aim_wfn *aim_wfn_from_geometry_shells(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_wfn_basis_shells *basis,
    double *scf_energy_out)
{
    return aim_wfn_from_geometry_shells_field(
        ctx, n_atoms, atomic_Z, atom_xyz, net_charge, multiplicity, basis, NULL, scf_energy_out);
}

static int32_t aim_scf_copy_seed_basis(const aim_wfn *seed, int32_t n_closed, int32_t n_occ,
                                       int open_beta, const double *C_occ, aim_wfn **out)
{
    if (!seed || !out || !C_occ || seed->nao < 1 || seed->n_atoms < 1 || !seed->ao_term_off || !seed->terms ||
        !seed->atomic_Z || !seed->atom_xyz || n_occ < 1) return AIM_ERR_ARG;
    *out = NULL;
    const int32_t nt = seed->ao_term_off[seed->nao];
    if (nt < 1 || seed->ao_term_off[0] != 0) return AIM_ERR_ARG;
    aim_wfn *res = (aim_wfn *)calloc(1, sizeof(*res));
    if (!res) return AIM_ERR_NOMEM;
    res->nao = seed->nao;
    res->n_atoms = seed->n_atoms;
    res->cart = seed->cart;
    res->n_no = n_occ;
    res->wfx_state = seed->wfx_state;
    res->wfx_density_kind = seed->wfx_density_kind;
    res->wfx_identity = seed->wfx_identity;
    res->wfx_is_spinor = 0;
    memcpy(res->model, seed->model, sizeof(res->model));
    memcpy(res->hamiltonian, seed->hamiltonian, sizeof(res->hamiltonian));
    res->atomic_Z = (double *)malloc((size_t)res->n_atoms * sizeof(double));
    res->atom_xyz = (double *)malloc((size_t)3 * (size_t)res->n_atoms * sizeof(double));
    res->ao_term_off = (int32_t *)malloc(((size_t)res->nao + 1u) * sizeof(int32_t));
    res->terms = (aim_prim_term *)malloc((size_t)nt * sizeof(aim_prim_term));
    res->no_occ = (double *)calloc((size_t)n_occ, sizeof(double));
    res->no_C = (double *)calloc((size_t)n_occ * (size_t)res->nao, sizeof(double));
    res->dm1_ao = (double *)calloc((size_t)res->nao * (size_t)res->nao, sizeof(double));
    if (!res->atomic_Z || !res->atom_xyz || !res->ao_term_off || !res->terms || !res->no_occ || !res->no_C || !res->dm1_ao) {
        aim_wfn_destroy(res);
        return AIM_ERR_NOMEM;
    }
    memcpy(res->atomic_Z, seed->atomic_Z, (size_t)res->n_atoms * sizeof(double));
    memcpy(res->atom_xyz, seed->atom_xyz, (size_t)3 * (size_t)res->n_atoms * sizeof(double));
    memcpy(res->ao_term_off, seed->ao_term_off, ((size_t)res->nao + 1u) * sizeof(int32_t));
    memcpy(res->terms, seed->terms, (size_t)nt * sizeof(aim_prim_term));
    memcpy(res->no_C, C_occ, (size_t)n_occ * (size_t)res->nao * sizeof(double));
    if (n_closed < 0 || n_closed > n_occ) { aim_wfn_destroy(res); return AIM_ERR_ARG; }
    res->ext_efield[0] = seed->ext_efield[0];
    res->ext_efield[1] = seed->ext_efield[1];
    res->ext_efield[2] = seed->ext_efield[2];
    res->has_ext_field_frame = seed->has_ext_field_frame;
    memcpy(res->em_gauge_origin, seed->em_gauge_origin, sizeof(res->em_gauge_origin));
    res->em_has_gauge_origin = seed->em_has_gauge_origin;
    res->em_frame_index = seed->em_frame_index;
    res->c_light = seed->c_light;
    res->pair_unavailable = 1;
    if (seed->nuclear_zeta) {
        res->nuclear_zeta = (double *)malloc((size_t)res->n_atoms * sizeof(double));
        if (!res->nuclear_zeta) { aim_wfn_destroy(res); return AIM_ERR_NOMEM; }
        memcpy(res->nuclear_zeta, seed->nuclear_zeta, (size_t)res->n_atoms * sizeof(double));
    }
    if (seed->center_role) {
        res->center_role = (uint8_t *)malloc((size_t)res->n_atoms * sizeof(uint8_t));
        if (!res->center_role) { aim_wfn_destroy(res); return AIM_ERR_NOMEM; }
        memcpy(res->center_role, seed->center_role, (size_t)res->n_atoms * sizeof(uint8_t));
    }
    if (seed->n_basis_shells > 0) {
        aim_wfn_basis_shells view;
        int32_t rc = aim_wfn_get_basis_shells(seed, &view);
        if (rc == AIM_OK) rc = aim_wfn_set_basis_shells(res, &view);
        if (rc != AIM_OK) { aim_wfn_destroy(res); return rc; }
    }
    for (int32_t i = 0; i < n_occ; ++i) {
        res->no_occ[i] = (i < n_closed) ? 2.0 : 1.0;
        res->nelec += res->no_occ[i];
        for (int32_t mu = 0; mu < res->nao; ++mu) {
            const double c_mu = res->no_C[(size_t)i * (size_t)res->nao + (size_t)mu];
            for (int32_t nu = 0; nu < res->nao; ++nu)
                res->dm1_ao[(size_t)mu * (size_t)res->nao + (size_t)nu] +=
                    res->no_occ[i] * c_mu * res->no_C[(size_t)i * (size_t)res->nao + (size_t)nu];
        }
    }
    if (n_occ > 0) {
        res->no_spin = (uint8_t *)calloc((size_t)n_occ, sizeof(uint8_t));
        if (!res->no_spin) { aim_wfn_destroy(res); return AIM_ERR_NOMEM; }
        int32_t n_closed_from_occ = 0;
        while (n_closed_from_occ < n_occ && res->no_occ[n_closed_from_occ] == 2.0) ++n_closed_from_occ;
        for (int32_t i = n_closed_from_occ; i < n_occ; ++i)
            res->no_spin[i] = open_beta ? AIM_SPIN_BETA : AIM_SPIN_ALPHA;
    }
    int32_t rc = aim_wfn_set_rhf_exchange_cumulant(res);
    if (rc != AIM_OK) { aim_wfn_destroy(res); return rc; }
    *out = res;
    return AIM_OK;
}

static int32_t aim_scf_seed_nuclear_energy(const aim_wfn *seed, const double efield[3], double *energy_out)
{
    if (!seed || !energy_out || !seed->atomic_Z || !seed->atom_xyz || seed->n_atoms < 1) return AIM_ERR_ARG;
    double energy = 0.0;
    for (int32_t a = 0; a < seed->n_atoms; ++a) {
        const double za = seed->atomic_Z[a];
        const double zeta_a = aim_wfn_nuclear_zeta(seed, a);
        if (!isfinite(za) || za < 0.0 || !isfinite(zeta_a) || zeta_a < 0.0) return AIM_ERR_ARG;
        for (int32_t b = a + 1; b < seed->n_atoms; ++b) {
            const double zb = seed->atomic_Z[b];
            const double zeta_b = aim_wfn_nuclear_zeta(seed, b);
            if (!isfinite(zb) || zb < 0.0 || !isfinite(zeta_b) || zeta_b < 0.0) return AIM_ERR_ARG;
            const double dx = seed->atom_xyz[3 * (size_t)a] - seed->atom_xyz[3 * (size_t)b];
            const double dy = seed->atom_xyz[3 * (size_t)a + 1u] - seed->atom_xyz[3 * (size_t)b + 1u];
            const double dz = seed->atom_xyz[3 * (size_t)a + 2u] - seed->atom_xyz[3 * (size_t)b + 2u];
            const double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(za > 0.0) || !(zb > 0.0)) continue;
            if (zeta_a == 0.0 && zeta_b == 0.0) {
                if (!(r > 0.0)) return AIM_ERR_RANGE;
                energy += za * zb / r;
            } else {
                const double zeta = (zeta_a == 0.0) ? zeta_b : ((zeta_b == 0.0) ? zeta_a :
                                     (zeta_a * zeta_b / (zeta_a + zeta_b)));
                const double pair = (r > 0.0) ? erf(sqrt(zeta) * r) / r : 2.0 * sqrt(zeta / AIM_PI);
                energy += za * zb * pair;
            }
        }
        if (efield) energy -= za * (efield[0] * seed->atom_xyz[3 * (size_t)a] +
                                     efield[1] * seed->atom_xyz[3 * (size_t)a + 1u] +
                                     efield[2] * seed->atom_xyz[3 * (size_t)a + 2u]);
    }
    if (!isfinite(energy)) return AIM_ERR_PRECISION;
    *energy_out = energy;
    return AIM_OK;
}

static aim_wfn *aim_wfn_run_scf_core(
    aim_ctx *ctx, const aim_wfn *seed, int32_t multiplicity, const aim_ints_provider *provider,
    int use_provider, aim_scf_solve_report *report)
{
    if (report) {
        memset(report, 0, sizeof(*report));
        report->status = AIM_ERR_ARG;
        report->hessian_min_eigenvalue = NAN;
        report->hessian_symmetry_error = NAN;
        report->hvp_linearity_error = NAN;
        report->seed_overlap_defect = NAN;
        report->stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
    }
    aim_error_detail_clear();
    /* Native determinants carry exact exchange modes. One-electron seeds may also carry the exact self-cancellation
     * mode. Rebuild those from the trial orbitals; other cumulants do not certify a determinant seed. */
    const int non_determinant_modes = seed && seed->n_xc_modes > 0 &&
        !(seed->xc_tier == AIM_XC_HF_EXCHANGE && seed->xc_is_det_exchange) &&
        !(seed->xc_tier == AIM_XC_NONE && seed->nelec <= 1.0 + 1e-6);
    if (seed && seed->rdm_archive) {
        (void)aim_error_detail_set("native RHF/ROHF refinement refuses an attached state/RDM archive because the reoptimized "
                                   "determinant does not yet carry a freshly bound archive");
        if (report) {
            report->status = AIM_ERR_UNSUPPORTED;
            snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1,
                     aim_last_error_detail());
        }
        return NULL;
    }
    if (!seed || multiplicity < 0 || seed->nao < 1 || seed->n_atoms < 1 || seed->n_no < 1 ||
        !seed->no_occ || !seed->no_C || !seed->ao_term_off || !seed->terms || seed->wfx_is_spinor ||
        seed->mo_C_im || seed->n_edf > 0 || seed->no_exchange || non_determinant_modes ||
        seed->nuclear_vel || seed->em_has_vec_potential || seed->em_london_giao ||
        seed->em_has_gauge_origin || seed->has_ext_field_frame || seed->n_freq1 > 0 || seed->n_freq2 > 0 ||
        seed->em_n_pulse_modes > 0 || seed->em_time_au != 0.0 || seed->em_time_step_index != 0 ||
        seed->ext_bfield[0] != 0.0 || seed->ext_bfield[1] != 0.0 || seed->ext_bfield[2] != 0.0) {
        (void)aim_error_detail_set("native RHF/ROHF refinement requires a real, supported scalar determinant in a Gaussian basis with no EDF, magnetic/vector potential, external-field frame, or time-dependent response data");
        if (report) { report->status = AIM_ERR_UNSUPPORTED; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    char operator_reason[128];
    if (!aim_wfn_one_electron_operator_evaluated(seed, operator_reason, sizeof(operator_reason))) {
        (void)aim_error_detail_set("native RHF/ROHF refinement refuses a declared one-electron operator it does not evaluate (%s)",
                                   operator_reason[0] ? operator_reason : "unsupported_operator");
        if (report) { report->status = AIM_ERR_UNSUPPORTED; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    if (!aim_coords_ok(seed->atom_xyz, (size_t)3 * (size_t)seed->n_atoms) ||
        !aim_all_finite(seed->atomic_Z, (size_t)seed->n_atoms) || !aim_all_finite(seed->no_occ, (size_t)seed->n_no) ||
        !aim_all_finite(seed->no_C, (size_t)seed->n_no * (size_t)seed->nao) ||
        !aim_all_finite(seed->ext_efield, 3)) {
        (void)aim_error_detail_set("the incoming HF seed contains invalid geometry, occupations, orbitals, or field values");
        if (report) { report->status = AIM_ERR_ARG; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    if (use_provider && !provider) {
        (void)aim_error_detail_set("an explicit integral provider is required for provider-aware RHF/ROHF refinement");
        if (report) { report->status = AIM_ERR_ARG; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }

    int32_t n_closed = 0, n_open = 0;
    double nelec = 0.0;
    uint8_t single_spin = AIM_SPIN_ANY;
    int spin_conflict = 0;
    for (int32_t i = 0; i < seed->n_no; ++i) {
        const double occ = seed->no_occ[i];
        if (fabs(occ - 2.0) <= 1e-6) { ++n_closed; nelec += 2.0; }
        else if (fabs(occ - 1.0) <= 1e-6) {
            ++n_open;
            nelec += 1.0;
            const uint8_t spin = seed->no_spin ? seed->no_spin[i] : AIM_SPIN_ANY;
            if (spin != AIM_SPIN_ANY && spin != AIM_SPIN_ALPHA && spin != AIM_SPIN_BETA) spin_conflict = 1;
            if (spin != AIM_SPIN_ANY) {
                if (single_spin == AIM_SPIN_ANY) single_spin = spin;
                else if (single_spin != spin) spin_conflict = 1;
            }
        } else if (fabs(occ) <= 1e-6) {
            continue;
        } else {
            (void)aim_error_detail_set("native RHF/ROHF refinement requires integer closed-shell or singly occupied seed orbitals");
            if (report) { report->status = AIM_ERR_UNSUPPORTED; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
            return NULL;
        }
    }
    if (spin_conflict || (n_open > 0 && n_open + 1 > AIM_MAX_SQUARE)) {
        (void)aim_error_detail_set("native ROHF refinement supports a single high-spin open-shell block; the imported spin labels are incompatible");
        if (report) { report->status = AIM_ERR_UNSUPPORTED; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    const int32_t target_mult = (multiplicity == 0) ? (n_open + 1) : multiplicity;
    if (target_mult < 1 || target_mult - 1 != n_open) {
        (void)aim_error_detail_set("requested multiplicity %d does not match the imported integer occupation pattern", (int)target_mult);
        if (report) { report->status = AIM_ERR_ARG; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    if (n_closed + n_open > seed->nao || nelec < 1.0 || fabs(nelec - round(nelec)) > 1e-9) {
        (void)aim_error_detail_set("the imported determinant has an invalid electron count for its AO basis");
        if (report) { report->status = AIM_ERR_ARG; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    if (!isfinite(seed->nelec) || fabs(seed->nelec - nelec) > 1e-6) {
        (void)aim_error_detail_set("the imported electron count disagrees with its integer orbital occupations");
        if (report) { report->status = AIM_ERR_ARG; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    aim_wfn provider_view;
    const aim_wfn *handle_seed = seed;
    if (seed->nuclear_zeta) {
        for (int32_t a = 0; a < seed->n_atoms; ++a) {
            const double zeta = aim_wfn_nuclear_zeta(seed, a);
            if (!isfinite(zeta) || zeta < 0.0) {
                (void)aim_error_detail_set("the incoming nuclear Gaussian exponents are invalid");
                if (report) { report->status = AIM_ERR_ARG; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
                return NULL;
            }
            if (use_provider && zeta > 0.0) {
                (void)aim_error_detail_set("the selected integral-provider ABI supports point nuclei only");
                if (report) { report->status = AIM_ERR_UNSUPPORTED; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
                return NULL;
            }
        }
        if (use_provider) {
            provider_view = *seed;
            provider_view.nuclear_zeta = NULL; /* an explicit all-zero list is exactly the point-nucleus model */
            handle_seed = &provider_view;
        }
    }

    const int32_t n_occ = n_closed + n_open;
    double *C_initial = (double *)calloc((size_t)seed->nao * (size_t)n_occ, sizeof(double));
    double *S = (double *)calloc((size_t)seed->nao * (size_t)seed->nao, sizeof(double));
    double *H = (double *)calloc((size_t)seed->nao * (size_t)seed->nao, sizeof(double));
    double *V = (double *)calloc((size_t)seed->nao * (size_t)seed->nao, sizeof(double));
    double *dip = NULL;
    double *ov = (double *)calloc((size_t)n_occ * (size_t)n_occ, sizeof(double));
    double *SC = (double *)calloc((size_t)seed->nao * (size_t)n_occ, sizeof(double));
    if (!C_initial || !S || !H || !V || !ov || !SC) {
        free(C_initial); free(S); free(H); free(V); free(ov); free(SC);
        (void)aim_error_detail_set("not enough memory to recompute the incoming seed Hamiltonian");
        if (report) { report->status = AIM_ERR_NOMEM; snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail()); }
        return NULL;
    }
    int32_t k = 0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t i = 0; i < seed->n_no; ++i) {
            const double occ = seed->no_occ[i];
            const int closed = fabs(occ - 2.0) <= 1e-6;
            const int single = fabs(occ - 1.0) <= 1e-6;
            if ((pass == 0 && !closed) || (pass == 1 && !single)) continue;
            for (int32_t mu = 0; mu < seed->nao; ++mu)
                C_initial[(size_t)mu * (size_t)n_occ + (size_t)k] = seed->no_C[(size_t)i * (size_t)seed->nao + (size_t)mu];
            ++k;
        }
    }
    int32_t rc = AIM_OK;
    aim_ints *ints = use_provider ? aim_ints_create_with_provider(handle_seed, provider, &rc)
                                  : ((nelec >= 2.0) ? aim_ints_create(seed) : NULL);
    if (use_provider && !ints && rc == AIM_OK) rc = AIM_ERR_UNSUPPORTED;
    if (!use_provider && nelec >= 2.0 && !ints) rc = AIM_ERR_NOMEM;
    if (use_provider && !ints) {
        (void)aim_error_detail_set("the explicit provider could not construct an integral handle for the incoming basis (status %d)", (int)rc);
        goto seed_fail;
    }
    if (!use_provider && nelec >= 2.0 && !ints) {
        (void)aim_error_detail_set("the native integral engine could not construct a handle for the incoming basis");
        goto seed_fail;
    }
    if (ints) rc = aim_ints_int1e(ints, S, H, V);
    else rc = aim_md_int1e(seed, S, H, V);
    if (rc == AIM_OK) rc = aim_daxpy((int32_t)((size_t)seed->nao * (size_t)seed->nao), 1.0, V, H);
    if (rc == AIM_OK && (seed->ext_efield[0] != 0.0 || seed->ext_efield[1] != 0.0 || seed->ext_efield[2] != 0.0)) {
        dip = (double *)calloc((size_t)3 * (size_t)seed->nao * (size_t)seed->nao, sizeof(double));
        if (!dip) rc = AIM_ERR_NOMEM;
        else rc = aim_md_int1e_multipole(seed, NULL, 1, dip, NULL);
        if (rc == AIM_OK) {
            const int32_t nn_i = (int32_t)((size_t)seed->nao * (size_t)seed->nao);
            for (int axis = 0; axis < 3 && rc == AIM_OK; ++axis)
                rc = aim_daxpy(nn_i, seed->ext_efield[axis], dip + (size_t)axis * (size_t)nn_i, H);
        }
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, seed->nao, n_occ, seed->nao, 1.0, S, C_initial, 0.0, SC);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, n_occ, n_occ, seed->nao, 1.0, C_initial, SC, 0.0, ov);
    if (rc != AIM_OK) goto seed_fail;
    double seed_defect = 0.0;
    for (int32_t i = 0; i < n_occ; ++i)
        for (int32_t j = 0; j < n_occ; ++j)
            seed_defect = fmax(seed_defect, fabs(ov[(size_t)i * (size_t)n_occ + (size_t)j] - ((i == j) ? 1.0 : 0.0)));
    if (report) report->seed_overlap_defect = seed_defect;
    if (seed_defect > 1e-6) {
        rc = AIM_ERR_PRECISION;
        (void)aim_error_detail_set("incoming occupied orbitals are not S-orthonormal (maximum overlap defect %.3e)", seed_defect);
        goto seed_fail;
    }

    aim_scf_sym_report sym_report;
    memset(&sym_report, 0, sizeof(sym_report));
    sym_report.block_check = -1;
    sym_report.rohf_reference_symmetry = -1;
    sym_report.rohf_reference_energy = NAN;
    sym_report.rohf_reference_alpha_defect = sym_report.rohf_reference_beta_defect = NAN;
    sym_report.rohf_target_alpha_defect = sym_report.rohf_target_beta_defect = NAN;
    sym_report.rohf_target_unrestricted_hessian_min = NAN;
    sym_report.rohf_target_constrained_hessian_min = NAN;
    sym_report.mode = aim_sym_mode(ctx);
    snprintf(sym_report.label, sizeof(sym_report.label), "%s", "C1");
    aim_ints_sym *sym = NULL;
    if (ints && sym_report.mode == AIM_SYM_MODE_AUTO) {
        aim_sym_tols tols;
        aim_sym_group group;
        if (aim_sym_tolerances(ctx, AIM_NATIVE_SCF_DENSITY_TOL, &tols) == AIM_OK &&
            aim_sym_detect_atoms(seed->atomic_Z, NULL, seed->ext_efield, NULL, seed->n_atoms, seed->atom_xyz,
                                 tols.geom_tol, tols.field_tol, &group) == AIM_OK) {
            if (aim_ints_sym_create(ints, &group, seed->atom_xyz, S, H, 1e-10, &sym, &sym_report) != AIM_OK) {
                aim_ints_sym_destroy(sym);
                sym = NULL;
            }
            aim_sym_group_free(&group);
        }
    }
    const size_t nn = (size_t)seed->nao * (size_t)seed->nao;
    double *C_out = (double *)calloc(nn, sizeof(double));
    double e_electronic = 0.0;
    aim_scf_quality quality;
    memset(&quality, 0, sizeof(quality));
    quality.aufbau_ok = 1;
    aim_scf_solve_report local_report;
    aim_scf_solve_report *use_report = report ? report : &local_report;
    const aim_ints *solver_ints = (nelec >= 2.0) ? ints : NULL;
    int seed_initially_stationary = 0;
    if (!C_out) rc = AIM_ERR_NOMEM;
    else if (rc == AIM_OK && !aim_geometry_scf_newton(ctx, solver_ints, sym, &sym_report, seed->nao, n_closed, n_open,
                                                       S, H, 0.35, 400, C_out, &e_electronic, 0, NULL, &quality,
                                                       C_initial, n_occ, use_report, seed, 0, 1,
                                                       &seed_initially_stationary, 1.0))
        rc = use_report->status;
    else if (rc == AIM_OK) rc = AIM_OK;
    /* The Newton driver initializes its own report. Preserve the overlap
     * diagnostic measured from the incoming occupied orbitals. */
    if (report) report->seed_overlap_defect = seed_defect;
    double v_nn = 0.0;
    if (rc == AIM_OK) rc = aim_scf_seed_nuclear_energy(seed, seed->ext_efield, &v_nn);
    if (rc == AIM_OK && seed_initially_stationary) {
        double seed_e_electronic = 0.0;
        if (ints) {
            aim_scf_sym_report seed_energy_report;
            memset(&seed_energy_report, 0, sizeof(seed_energy_report));
            seed_energy_report.block_check = -1;
            seed_energy_report.mode = sym_report.mode;
            (void)snprintf(seed_energy_report.label, sizeof(seed_energy_report.label), "%s", sym_report.label);
            /* in C1: the energy that the solver returns is that of its density with the explicit integrals, and the identity of the
             * root is decided by comparing the two; a reduced build is wrong to the first order of the invariance defect of a seed
             * that the group leaves invariant to 1e-9 only (a few 1e-10 Ha, and the 1e-9 Ha of the comparison is the limit) */
            rc = aim_scf_trial_energy(ctx, ints, NULL, &seed_energy_report,
                                      seed->nao, n_occ, n_closed, n_open, H, C_initial,
                                      &seed_e_electronic, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
        } else {
            for (int32_t mu = 0; mu < seed->nao; ++mu)
                for (int32_t nu = 0; nu < seed->nao; ++nu)
                    seed_e_electronic += C_initial[(size_t)mu * (size_t)n_occ] *
                                         H[(size_t)mu * (size_t)seed->nao + (size_t)nu] *
                                         C_initial[(size_t)nu * (size_t)n_occ];
        }
        double *seed_full = rc == AIM_OK ? (double *)calloc((size_t)seed->nao * (size_t)seed->nao,
                                                             sizeof(*seed_full)) : NULL;
        if (rc == AIM_OK && !seed_full) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            for (int32_t mu = 0; mu < seed->nao; ++mu)
                for (int32_t p = 0; p < n_occ; ++p)
                    seed_full[(size_t)mu * (size_t)seed->nao + (size_t)p] =
                        C_initial[(size_t)mu * (size_t)n_occ + (size_t)p];
            double energy_delta = NAN, projector_defect = NAN;
            const int root_matches = aim_scf_lowest_root_match(
                seed->nao, n_closed, n_open, single_spin == AIM_SPIN_BETA, S, seed_full, C_out,
                seed_e_electronic + v_nn, e_electronic + v_nn, &energy_delta, &projector_defect);
            if (!root_matches) {
                rc = AIM_ERR_CONVERGE;
                (void)aim_error_detail_set(
                    "stationary imported HF seed root identity changed (energy delta %+.3e Ha, "
                    "spin-resolved occupied-projector defect %.3e)", energy_delta, projector_defect);
            }
        }
        free(seed_full);
        if (rc != AIM_OK) {
            use_report->status = rc;
            if (!use_report->detail[0])
                (void)snprintf(use_report->detail, sizeof(use_report->detail), "%.*s",
                               (int)sizeof(use_report->detail) - 1, aim_last_error_detail());
        }
    }
    if (rc == AIM_OK && !quality.aufbau_ok) {
        rc = AIM_ERR_CONVERGE;
        (void)aim_error_detail_set("native HF refinement reached a stationary non-aufbau determinant with an occupied ROHF block above a lower unoccupied block");
    }
    aim_wfn *res = NULL;
    if (rc == AIM_OK) {
        double *C_occ = (double *)calloc((size_t)n_occ * (size_t)seed->nao, sizeof(double));
        if (!C_occ) rc = AIM_ERR_NOMEM;
        else {
            for (int32_t i = 0; i < n_occ; ++i)
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    C_occ[(size_t)i * (size_t)seed->nao + (size_t)mu] = C_out[(size_t)mu * (size_t)seed->nao + (size_t)i];
            rc = aim_scf_copy_seed_basis(seed, n_closed, n_occ, single_spin == AIM_SPIN_BETA, C_occ, &res);
            free(C_occ);
        }
    }
    if (rc == AIM_OK && res) {
        res->scf_conv = AIM_NATIVE_SCF_DENSITY_TOL;
        res->scf_sym = sym_report;
        res->scf_sym.aufbau_checked = 1;
        res->scf_sym.aufbau_ok = quality.aufbau_ok;
        res->scf_sym.aufbau_gap = quality.aufbau_gap;
        double density_norm = 0.0;
        for (int32_t i = 0; i < n_occ; ++i) {
            double orbital_norm = 0.0;
            for (int32_t mu = 0; mu < seed->nao; ++mu)
                for (int32_t nu = 0; nu < seed->nao; ++nu)
                    orbital_norm += res->no_C[(size_t)i * (size_t)seed->nao + (size_t)mu] *
                                    S[(size_t)mu * (size_t)seed->nao + (size_t)nu] *
                                    res->no_C[(size_t)i * (size_t)seed->nao + (size_t)nu];
            density_norm += res->no_occ[i] * orbital_norm;
        }
        if (isfinite(density_norm) && fabs(density_norm - res->nelec) <= 1e-8 * fmax(1.0, res->nelec)) {
            res->norm_n = density_norm;
            res->norm_nelec = res->nelec;
            res->norm_known = 1;
        }
        use_report->energy_ha = e_electronic + v_nn;
        use_report->symmetry_ops_used = (sym_report.n_used > 0) ? sym_report.n_used : 1;
        use_report->symmetry_builds = sym_report.n_builds;
        use_report->symmetry_builds_reduced = sym_report.n_builds_reduced;
        use_report->symmetry_builds_full = sym_report.n_builds_full;
        use_report->symmetry_quartets_computed = sym_report.quartets_computed;
        use_report->symmetry_quartets_equivalent = sym_report.quartets_equivalent;
        snprintf(use_report->symmetry_group, sizeof(use_report->symmetry_group), "%s", sym_report.label);
        snprintf(use_report->integral_provider, sizeof(use_report->integral_provider), "%s",
                 ints ? aim_ints_provider_name(ints) : "internal");
        if (report) report->status = AIM_OK;
    }
    if (rc != AIM_OK && res) { aim_wfn_destroy(res); res = NULL; }
    if (report && rc != AIM_OK) {
        report->status = rc;
        if (!aim_last_error_detail()[0])
            (void)aim_error_detail_set("native RHF/ROHF seed refinement failed while evaluating the current Hamiltonian (status %d)", (int)rc);
        if (!report->detail[0]) snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail());
    }
    free(quality.split_V);   /* the split analysis of the refinement, allocated by the solver when a shell is split */
    free(C_out); free(C_initial); free(S); free(H); free(V); free(dip); free(ov); free(SC);
    aim_ints_sym_destroy(sym);
    aim_ints_destroy(ints);
    return res;

seed_fail:
    if (!aim_last_error_detail()[0])
        (void)aim_error_detail_set("native RHF/ROHF seed refinement failed while recomputing the seed metric or Hamiltonian (status %d)", (int)rc);
    if (report) {
        report->status = rc;
        snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail());
    }
    free(C_initial); free(S); free(H); free(V); free(dip); free(ov); free(SC);
    aim_ints_destroy(ints);
    return NULL;
}

static int aim_scf_seed_has_non_determinant_modes(const aim_wfn *seed)
{
    return seed && seed->n_xc_modes > 0 &&
           !(seed->xc_tier == AIM_XC_HF_EXCHANGE && seed->xc_is_det_exchange) &&
           !(seed->xc_tier == AIM_XC_NONE && seed->nelec <= 1.0 + 1e-6);
}

static int aim_scf_seed_has_unsupported_scalar_metadata(const aim_wfn *seed)
{
    return seed && (seed->wfx_is_spinor || seed->mo_C_im || seed->n_edf > 0 || seed->no_exchange ||
                    seed->nuclear_vel || seed->em_has_vec_potential || seed->em_london_giao ||
                    seed->em_has_gauge_origin || seed->has_ext_field_frame || seed->n_freq1 > 0 ||
                    seed->n_freq2 > 0 || seed->em_n_pulse_modes > 0 || seed->em_time_au != 0.0 ||
                    seed->em_time_step_index != 0 || seed->ext_bfield[0] != 0.0 ||
                    seed->ext_bfield[1] != 0.0 || seed->ext_bfield[2] != 0.0);
}

static void aim_scf_seed_archive_refusal_report(aim_scf_solve_report *report, int32_t status)
{
    if (!report) return;
    memset(report, 0, sizeof(*report));
    report->status = status;
    report->hessian_min_eigenvalue = NAN;
    report->hessian_symmetry_error = NAN;
    report->hvp_linearity_error = NAN;
    report->seed_overlap_defect = NAN;
    report->stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
    snprintf(report->detail, sizeof(report->detail), "%.*s", (int)sizeof(report->detail) - 1, aim_last_error_detail());
}

static aim_wfn *aim_wfn_run_scf_entry(aim_ctx *ctx, const aim_wfn *seed, int32_t multiplicity,
                                      const aim_ints_provider *provider, int use_provider,
                                      aim_scf_solve_report *report)
{
    if (!ctx || !seed || (use_provider && !provider) || seed->rdm_archive ||
        aim_scf_seed_has_non_determinant_modes(seed) || aim_scf_seed_has_unsupported_scalar_metadata(seed))
        return aim_wfn_run_scf_core(ctx, seed, multiplicity, provider, use_provider, report);

    aim_error_detail_clear();
    aim_wfn *owned_seed = NULL;
    const aim_wfn *basis_seed = seed;
    int32_t rc = aim_rsp_recontract_wfx_basis_ext(seed, 1, &owned_seed, &basis_seed);
    if (rc != AIM_OK) {
        const int field_or_response_metadata = seed->has_ext_field_frame || seed->em_has_gauge_origin ||
            seed->n_freq1 > 0 || seed->n_freq2 > 0 || seed->em_n_pulse_modes > 0 ||
            seed->em_has_vec_potential || seed->em_london_giao || seed->ext_efield[0] != 0.0 ||
            seed->ext_efield[1] != 0.0 || seed->ext_efield[2] != 0.0 ||
            seed->ext_bfield[0] != 0.0 || seed->ext_bfield[1] != 0.0 || seed->ext_bfield[2] != 0.0;
        const char *reason = seed->wfx_basis_archive_missing
            ? "the raw-primitive WFX seed is missing its contracted-basis archive"
            : field_or_response_metadata
                ? "the archived raw-primitive basis cannot be re-contracted without losing field or response metadata"
                : "the raw-primitive WFX seed has an unsupported or inconsistent contracted-basis archive";
        (void)aim_error_detail_set("native RHF/ROHF refinement refused: %s (status %d)", reason, (int)rc);
        aim_scf_seed_archive_refusal_report(report, rc);
        return NULL;
    }

    aim_wfn *result = aim_wfn_run_scf_core(ctx, basis_seed, multiplicity, provider, use_provider, report);
    aim_wfn_destroy(owned_seed);
    return result;
}

aim_wfn *aim_wfn_run_scf(aim_ctx *ctx, const aim_wfn *seed_wfn, int32_t multiplicity,
                         aim_scf_solve_report *report_out)
{
    return aim_wfn_run_scf_entry(ctx, seed_wfn, multiplicity, NULL, 0, report_out);
}

aim_wfn *aim_wfn_run_scf_with_provider(aim_ctx *ctx, const aim_wfn *seed_wfn, int32_t multiplicity,
                                       const aim_ints_provider *provider, aim_scf_solve_report *report_out)
{
    return aim_wfn_run_scf_entry(ctx, seed_wfn, multiplicity, provider, 1, report_out);
}

static void aim_scf_uhf_report_init(aim_uhf_solve_report *report)
{
    if (!report) return;
    memset(report, 0, sizeof(*report));
    report->scf.status = AIM_ERR_ARG;
    report->scf.stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
    report->scf.hessian_min_eigenvalue = NAN;
    report->scf.hessian_symmetry_error = NAN;
    report->scf.hvp_linearity_error = NAN;
    report->scf.seed_overlap_defect = NAN;
    report->alpha_orbital_gradient_max = NAN;
    report->beta_orbital_gradient_max = NAN;
    report->alpha_overlap_defect = NAN;
    report->beta_overlap_defect = NAN;
    report->alpha_seed_overlap_defect = NAN;
    report->beta_seed_overlap_defect = NAN;
    report->alpha_aufbau_gap = NAN;
    report->beta_aufbau_gap = NAN;
}

static int32_t aim_scf_uhf_seed_channels(
    const aim_wfn *seed, int32_t n_alpha, int32_t n_beta,
    double *C_alpha, double *C_beta)
{
    if (!seed || n_alpha < 0 || n_beta < 0 || (n_alpha > 0 && !C_alpha) || (n_beta > 0 && !C_beta) ||
        !seed->no_occ || !seed->no_C || seed->n_no < 1 || seed->nao < 1)
        return AIM_ERR_ARG;
    int32_t n_double = 0, n_single_alpha = 0, n_single_beta = 0, n_single_unknown = 0;
    double represented = 0.0;
    for (int32_t i = 0; i < seed->n_no; ++i) {
        const double occ = seed->no_occ[i];
        const uint8_t spin = seed->no_spin ? seed->no_spin[i] : AIM_SPIN_ANY;
        if (!isfinite(occ) || (spin != AIM_SPIN_ANY && spin != AIM_SPIN_ALPHA && spin != AIM_SPIN_BETA))
            return AIM_ERR_ARG;
        if (fabs(occ) <= AIM_OCC_TOL) continue;
        if (fabs(occ - 2.0) <= AIM_OCC_TOL) {
            if (spin != AIM_SPIN_ANY) return AIM_ERR_UNSUPPORTED;
            ++n_double;
            represented += 2.0;
        } else if (fabs(occ - 1.0) <= AIM_OCC_TOL) {
            if (spin == AIM_SPIN_ALPHA) ++n_single_alpha;
            else if (spin == AIM_SPIN_BETA) ++n_single_beta;
            else ++n_single_unknown;
            represented += 1.0;
        } else {
            return AIM_ERR_UNSUPPORTED;
        }
    }
    if (!isfinite(seed->nelec) || fabs(represented - seed->nelec) > 1e-6 ||
        (int64_t)n_alpha + (int64_t)n_beta != (int64_t)llround(represented) ||
        n_alpha > seed->nao || n_beta > seed->nao) return AIM_ERR_ARG;
    const int32_t alpha_remaining = n_alpha - n_double - n_single_alpha;
    const int32_t beta_remaining = n_beta - n_double - n_single_beta;
    if (alpha_remaining < 0 || beta_remaining < 0 ||
        (int64_t)alpha_remaining + (int64_t)beta_remaining != (int64_t)n_single_unknown || n_single_unknown > 1 ||
        (n_single_unknown == 1 && alpha_remaining != 1 && beta_remaining != 1))
        return AIM_ERR_UNSUPPORTED;

    int32_t ia = 0, ib = 0;
    for (int32_t i = 0; i < seed->n_no; ++i) {
        const double occ = seed->no_occ[i];
        if (fabs(occ - 2.0) <= AIM_OCC_TOL) {
            for (int32_t mu = 0; mu < seed->nao; ++mu) {
                C_alpha[(size_t)mu * (size_t)n_alpha + (size_t)ia] =
                    seed->no_C[(size_t)i * (size_t)seed->nao + (size_t)mu];
                C_beta[(size_t)mu * (size_t)n_beta + (size_t)ib] =
                    seed->no_C[(size_t)i * (size_t)seed->nao + (size_t)mu];
            }
            ++ia; ++ib;
        } else if (fabs(occ - 1.0) <= AIM_OCC_TOL) {
            uint8_t spin = seed->no_spin ? seed->no_spin[i] : AIM_SPIN_ANY;
            if (spin == AIM_SPIN_ANY) spin = (alpha_remaining == 1) ? AIM_SPIN_ALPHA : AIM_SPIN_BETA;
            if (spin == AIM_SPIN_ALPHA) {
                if (ia >= n_alpha) return AIM_ERR_ARG;
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    C_alpha[(size_t)mu * (size_t)n_alpha + (size_t)ia] =
                        seed->no_C[(size_t)i * (size_t)seed->nao + (size_t)mu];
                ++ia;
            } else {
                if (ib >= n_beta) return AIM_ERR_ARG;
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    C_beta[(size_t)mu * (size_t)n_beta + (size_t)ib] =
                        seed->no_C[(size_t)i * (size_t)seed->nao + (size_t)mu];
                ++ib;
            }
        }
    }
    return (ia == n_alpha && ib == n_beta) ? AIM_OK : AIM_ERR_ARG;
}

static int32_t aim_scf_uhf_metric_defect(
    int32_t nao, int32_t nocc, int32_t ld_C, const double *S, const double *C, double *defect_out)
{
    if (!defect_out || nao < 1 || nocc < 0 || ld_C < nocc || !S || (nocc > 0 && !C)) return AIM_ERR_ARG;
    *defect_out = 0.0;
    if (nocc == 0) return AIM_OK;
    if ((size_t)nao > SIZE_MAX / (size_t)nocc || (size_t)nocc > SIZE_MAX / (size_t)nocc) return AIM_ERR_RANGE;
    const size_t nsc = (size_t)nao * (size_t)nocc;
    const size_t nocc2 = (size_t)nocc * (size_t)nocc;
    if (nsc > SIZE_MAX / 2u || 2u * nsc > SIZE_MAX - nocc2 ||
        2u * nsc + nocc2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *work = (double *)calloc(2u * nsc + nocc2, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *packed_C = work;
    double *SC = packed_C + nsc;
    double *overlap = SC + nsc;
    for (int32_t mu = 0; mu < nao; ++mu)
        for (int32_t p = 0; p < nocc; ++p)
            packed_C[(size_t)mu * (size_t)nocc + (size_t)p] = C[(size_t)mu * (size_t)ld_C + (size_t)p];
    int32_t rc = aim_dgemm(0, 0, nao, nocc, nao, 1.0, S, packed_C, 0.0, SC);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nocc, nocc, nao, 1.0, packed_C, SC, 0.0, overlap);
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < nocc; ++p)
            for (int32_t q = 0; q < nocc; ++q)
                *defect_out = fmax(*defect_out, fabs(overlap[(size_t)p * (size_t)nocc + (size_t)q] - (p == q ? 1.0 : 0.0)));
    }
    free(work);
    return rc;
}

static int32_t aim_scf_uhf_make_frame(
    int32_t nao, int32_t m, int32_t nocc, const double *S, const double *X,
    const double *Cseed, double *U)
{
    if (nao < 1 || m < 1 || nocc < 0 || nocc > m || !S || !X || !U || (nocc > 0 && !Cseed))
        return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao || (size_t)m > SIZE_MAX / (size_t)m ||
        (size_t)nao > SIZE_MAX / (size_t)m ||
        (size_t)nao > SIZE_MAX / (size_t)(nocc > 0 ? nocc : 1)) return AIM_ERR_RANGE;
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nsc = (size_t)nao * (size_t)(nocc > 0 ? nocc : 1);
    const size_t msc = (size_t)m * (size_t)(nocc > 0 ? nocc : 1);
    if (nsc > SIZE_MAX - msc || nsc + msc > SIZE_MAX - (size_t)nao) return AIM_ERR_RANGE;
    double *work = (double *)calloc(nsc + msc + (size_t)nao, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *SC = work;
    double *projected = SC + nsc;
    double *candidate = projected + msc;
    memset(U, 0, mm * sizeof(double));
    int32_t rc = AIM_OK;
    if (nocc > 0) {
        rc = aim_dgemm(0, 0, nao, nocc, nao, 1.0, S, Cseed, 0.0, SC);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, nocc, nao, 1.0, X, SC, 0.0, projected);
        for (int32_t j = 0; rc == AIM_OK && j < nocc; ++j) {
            for (int32_t r = 0; r < m; ++r) candidate[r] = projected[(size_t)r * (size_t)nocc + (size_t)j];
            for (int32_t k = 0; k < j; ++k) {
                double dot = 0.0;
                for (int32_t r = 0; r < m; ++r) dot += U[(size_t)r * (size_t)m + (size_t)k] * candidate[r];
                for (int32_t r = 0; r < m; ++r) candidate[r] -= dot * U[(size_t)r * (size_t)m + (size_t)k];
            }
            double norm2 = 0.0;
            for (int32_t r = 0; r < m; ++r) norm2 += candidate[r] * candidate[r];
            if (!(norm2 > 1e-16) || !isfinite(norm2)) { rc = AIM_ERR_PRECISION; break; }
            const double scale = 1.0 / sqrt(norm2);
            for (int32_t r = 0; r < m; ++r) U[(size_t)r * (size_t)m + (size_t)j] = candidate[r] * scale;
        }
    }
    if (rc == AIM_OK) rc = aim_scf_complete_orthonormal(m, nocc, U, candidate);
    free(work);
    return rc;
}

static int32_t aim_scf_uhf_evaluate(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *symrep,
    int32_t nao, int32_t m, int32_t n_alpha, int32_t n_beta,
    const double *H, const double *C_alpha, const double *C_beta,
    double *D, double *J, double *K, double *F_alpha, double *F_beta,
    double *energy_out, double *abs_terms_out)
{
    if (!ctx || !symrep || !H || !C_alpha || !C_beta || !D || !J || !K || !F_alpha || !F_beta ||
        !energy_out || nao < 1 || m < 1 || n_alpha < 0 || n_beta < 0 || n_alpha > m || n_beta > m)
        return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    if (nn > SIZE_MAX / (2u * sizeof(double)) || nn > INT32_MAX ||
        (size_t)nao > SIZE_MAX / (size_t)m) return AIM_ERR_RANGE;
    memset(D, 0, 2u * nn * sizeof(double));
    memset(J, 0, 2u * nn * sizeof(double));
    memset(K, 0, 2u * nn * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            double da = 0.0, db = 0.0;
            for (int32_t p = 0; p < n_alpha; ++p)
                da += C_alpha[(size_t)mu * (size_t)m + (size_t)p] * C_alpha[(size_t)nu * (size_t)m + (size_t)p];
            for (int32_t p = 0; p < n_beta; ++p)
                db += C_beta[(size_t)mu * (size_t)m + (size_t)p] * C_beta[(size_t)nu * (size_t)m + (size_t)p];
            D[(size_t)mu * (size_t)nao + (size_t)nu] = da;
            D[nn + (size_t)mu * (size_t)nao + (size_t)nu] = db;
        }
    }
    if (rc == AIM_OK && ints)
        rc = aim_scf_build_jk(ctx, ints, sym, symrep, 2, nn, D, 0.0, J, K, NULL, NULL, NULL);
    if (rc != AIM_OK) return rc;
    for (size_t u = 0; u < nn; ++u) {
        F_alpha[u] = H[u] + J[u] + J[nn + u] - K[u];
        F_beta[u] = H[u] + J[u] + J[nn + u] - K[nn + u];
    }
    double one_a = 0.0, one_b = 0.0, f_a = 0.0, f_b = 0.0;
    rc = aim_ddot((int32_t)nn, D, H, &one_a);
    if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, D + nn, H, &one_b);
    if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, D, F_alpha, &f_a);
    if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, D + nn, F_beta, &f_b);
    if (rc != AIM_OK) return rc;
    *energy_out = 0.5 * (one_a + f_a + one_b + f_b);
    if (!isfinite(*energy_out)) return AIM_ERR_PRECISION;
    if (abs_terms_out) *abs_terms_out = aim_scf_hf_energy_contraction_abs_terms(2, nn, D, H, F_alpha, F_beta);
    return AIM_OK;
}

static int32_t aim_scf_uhf_energy_delta(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, const double *Dbase, const double *Dtrial,
    const double *F_alpha, const double *F_beta, double *delta_energy_out)
{
    if (!ctx || !Dbase || !Dtrial || !F_alpha || !F_beta || !delta_energy_out || nao < 1)
        return AIM_ERR_ARG;
    if ((size_t)nao > SIZE_MAX / (size_t)nao) return AIM_ERR_RANGE;
    const size_t nn = (size_t)nao * (size_t)nao;
    if (nn > SIZE_MAX / (6u * sizeof(double)) || nn > INT32_MAX) return AIM_ERR_RANGE;
    double *work = (double *)calloc(6u * nn, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *delta = work;
    double *J = delta + 2u * nn;
    double *K = J + 2u * nn;
    for (size_t u = 0; u < 2u * nn; ++u) delta[u] = Dtrial[u] - Dbase[u];
    int32_t rc = AIM_OK;
    if (ints) rc = aim_ints_jk(ctx, ints, 2, delta, 0.0, J, K, NULL);
    if (rc == AIM_OK) {
        double linear_a = 0.0, linear_b = 0.0, quadratic = 0.0;
        rc = aim_ddot((int32_t)nn, delta, F_alpha, &linear_a);
        if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, delta + nn, F_beta, &linear_b);
        if (rc == AIM_OK && ints) {
            double tr_dtot_j = 0.0, tr_da_ka = 0.0, tr_db_kb = 0.0;
            for (size_t u = 0; u < nn; ++u) {
                tr_dtot_j += (delta[u] + delta[nn + u]) * (J[u] + J[nn + u]);
                tr_da_ka += delta[u] * K[u];
                tr_db_kb += delta[nn + u] * K[nn + u];
            }
            quadratic = 0.5 * (tr_dtot_j - tr_da_ka - tr_db_kb);
        }
        *delta_energy_out = linear_a + linear_b + quadratic;
        if (!isfinite(*delta_energy_out)) rc = AIM_ERR_PRECISION;
    }
    free(work);
    return rc;
}

typedef struct aim_scf_uhf_newton_state {
    aim_ctx *ctx;
    const aim_ints *ints;
    int32_t nao, m, n_alpha, n_beta, nrot;
    const double *C_alpha, *C_beta, *F_alpha_mo, *F_beta_mo;
    const int32_t *pair_spin, *pair_p, *pair_q;
    const double *coordinate_scale;
} aim_scf_uhf_newton_state;

static int32_t aim_scf_uhf_hvp_callback(void *user, int32_t n, const double *v, double *Hv)
{
    aim_scf_uhf_newton_state *state = (aim_scf_uhf_newton_state *)user;
    if (!state || n != state->nrot || !state->coordinate_scale) return AIM_ERR_ARG;
    double *physical = (double *)calloc((size_t)n, sizeof(double));
    double *product = (double *)calloc((size_t)n, sizeof(double));
    if (!physical || !product) { free(physical); free(product); return AIM_ERR_NOMEM; }
    for (int32_t k = 0; k < n; ++k) physical[k] = v[k] / state->coordinate_scale[k];
    int32_t rc = aim_scf_uhf_hessian_apply(state->ctx, state->ints, state->nao, state->m,
                                           state->n_alpha, state->n_beta,
                                           state->C_alpha, state->C_beta,
                                           state->F_alpha_mo, state->F_beta_mo,
                                           state->pair_spin, state->pair_p, state->pair_q,
                                           state->nrot, physical, product);
    if (rc == AIM_OK)
        for (int32_t k = 0; k < n; ++k) Hv[k] = product[k] / state->coordinate_scale[k];
    free(physical); free(product);
    return rc;
}

static int32_t aim_scf_uhf_hvp_linearity(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t m, int32_t n_alpha, int32_t n_beta,
    const double *C_alpha, const double *C_beta, const double *F_alpha_mo, const double *F_beta_mo,
    const int32_t *pair_spin, const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    double *relative_error_out)
{
    if (!relative_error_out || nrot < 1) return AIM_ERR_ARG;
    double *work = (double *)calloc(6u * (size_t)nrot, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *a = work, *b = a + nrot, *sum = b + nrot, *Ha = sum + nrot, *Hb = Ha + nrot, *Hsum = Hb + nrot;
    for (int32_t k = 0; k < nrot; ++k) {
        const double t = (double)(k + 1);
        a[k] = sin(0.731 * t);
        b[k] = cos(0.417 * t);
        sum[k] = a[k] + 2.0 * b[k];
    }
    int32_t rc = aim_scf_uhf_hessian_apply(ctx, ints, nao, m, n_alpha, n_beta, C_alpha, C_beta,
                                            F_alpha_mo, F_beta_mo, pair_spin, pair_p, pair_q, nrot, a, Ha);
    if (rc == AIM_OK) rc = aim_scf_uhf_hessian_apply(ctx, ints, nao, m, n_alpha, n_beta, C_alpha, C_beta,
                                                      F_alpha_mo, F_beta_mo, pair_spin, pair_p, pair_q, nrot, b, Hb);
    if (rc == AIM_OK) rc = aim_scf_uhf_hessian_apply(ctx, ints, nao, m, n_alpha, n_beta, C_alpha, C_beta,
                                                      F_alpha_mo, F_beta_mo, pair_spin, pair_p, pair_q, nrot, sum, Hsum);
    if (rc == AIM_OK) {
        double residual2 = 0.0, scale2 = 0.0;
        for (int32_t k = 0; k < nrot; ++k) {
            const double expected = Ha[k] + 2.0 * Hb[k];
            const double d = Hsum[k] - expected;
            residual2 += d * d;
            scale2 += Hsum[k] * Hsum[k] + expected * expected;
        }
        *relative_error_out = sqrt(residual2) / fmax(1.0, sqrt(scale2));
        if (!isfinite(*relative_error_out) || *relative_error_out > 1e-10) rc = AIM_ERR_PRECISION;
    }
    free(work);
    return rc;
}

static int32_t aim_scf_uhf_hessian_stability(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t m, int32_t n_alpha, int32_t n_beta,
    const double *C_alpha, const double *C_beta, const double *F_alpha_mo, const double *F_beta_mo,
    const int32_t *pair_spin, const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    int32_t *status_out, double *minimum_out, double *symmetry_error_out, double *negative_vector_out)
{
    if (!status_out || !minimum_out || !symmetry_error_out || nrot < 1) return AIM_ERR_ARG;
    *status_out = AIM_SCF_STABILITY_UNCLASSIFIED;
    *minimum_out = NAN;
    *symmetry_error_out = NAN;
    if (nrot > 64) return AIM_OK;
    const size_t n2 = (size_t)nrot * (size_t)nrot;
    double *H = (double *)calloc(n2, sizeof(double));
    double *V = (double *)calloc(n2, sizeof(double));
    double *evals = (double *)calloc((size_t)nrot, sizeof(double));
    double *unit = (double *)calloc((size_t)nrot, sizeof(double));
    double *product = (double *)calloc((size_t)nrot, sizeof(double));
    if (!H || !V || !evals || !unit || !product) {
        free(H); free(V); free(evals); free(unit); free(product);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t j = 0; j < nrot && rc == AIM_OK; ++j) {
        memset(unit, 0, (size_t)nrot * sizeof(double));
        unit[j] = 1.0;
        rc = aim_scf_uhf_hessian_apply(ctx, ints, nao, m, n_alpha, n_beta,
                                       C_alpha, C_beta, F_alpha_mo, F_beta_mo,
                                       pair_spin, pair_p, pair_q, nrot, unit, product);
        if (rc == AIM_OK)
            for (int32_t i = 0; i < nrot; ++i) H[(size_t)i * (size_t)nrot + (size_t)j] = product[i];
    }
    double scale = 1.0, asym = 0.0;
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nrot; ++i)
            for (int32_t j = 0; j < nrot; ++j) {
                scale = fmax(scale, fabs(H[(size_t)i * (size_t)nrot + (size_t)j]));
                asym = fmax(asym, fabs(H[(size_t)i * (size_t)nrot + (size_t)j] -
                                       H[(size_t)j * (size_t)nrot + (size_t)i]));
            }
        *symmetry_error_out = asym / scale;
        if (asym > 1e-7 * scale) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < nrot; ++i)
            for (int32_t j = i + 1; j < nrot; ++j) {
                const double avg = 0.5 * (H[(size_t)i * (size_t)nrot + (size_t)j] + H[(size_t)j * (size_t)nrot + (size_t)i]);
                H[(size_t)i * (size_t)nrot + (size_t)j] = avg;
                H[(size_t)j * (size_t)nrot + (size_t)i] = avg;
            }
        rc = aim_dsyev(nrot, H, evals, V);
    }
    if (rc == AIM_OK) {
        const double tol = 1e-8 * fmax(1.0, fabs(evals[nrot - 1]));
        if (evals[0] > tol) {
            *status_out = AIM_SCF_STABILITY_STABLE;
            *minimum_out = evals[0];
        } else if (evals[0] < -tol) {
            *status_out = AIM_SCF_STABILITY_UNSTABLE;
            *minimum_out = evals[0];
            if (negative_vector_out)
                for (int32_t i = 0; i < nrot; ++i) negative_vector_out[i] = V[(size_t)i * (size_t)nrot];
        }
    }
    free(H); free(V); free(evals); free(unit); free(product);
    return rc;
}

static int32_t aim_scf_uhf_check_aufbau(
    int32_t m, int32_t n_alpha, int32_t n_beta, const double *F_alpha_mo, const double *F_beta_mo,
    int32_t *alpha_ok_out, int32_t *beta_ok_out, double *alpha_gap_out, double *beta_gap_out)
{
    if (m < 1 || n_alpha < 0 || n_beta < 0 || n_alpha > m || n_beta > m || !F_alpha_mo || !F_beta_mo ||
        !alpha_ok_out || !beta_ok_out || !alpha_gap_out || !beta_gap_out) return AIM_ERR_ARG;
    const int32_t counts[2] = {n_alpha, n_beta};
    const double *F[2] = {F_alpha_mo, F_beta_mo};
    int32_t *ok[2] = {alpha_ok_out, beta_ok_out};
    double *gap[2] = {alpha_gap_out, beta_gap_out};
    for (int spin = 0; spin < 2; ++spin) {
        *ok[spin] = 1;
        *gap[spin] = -INFINITY;
        if (counts[spin] == 0 || counts[spin] == m) continue;
        double occupied_lo = NAN, occupied_hi = NAN, virtual_lo = NAN, virtual_hi = NAN;
        int32_t rc = aim_scf_block_extrema(m, F[spin], 0, counts[spin], &occupied_lo, &occupied_hi);
        if (rc == AIM_OK)
            rc = aim_scf_block_extrema(m, F[spin], counts[spin], m - counts[spin], &virtual_lo, &virtual_hi);
        if (rc != AIM_OK) return rc;
        if (!isfinite(occupied_hi) || !isfinite(virtual_lo)) return AIM_ERR_PRECISION;
        *gap[spin] = occupied_hi - virtual_lo;
        *ok[spin] = !(*gap[spin] > AIM_SCF_AUFBAU_TOL);
    }
    return AIM_OK;
}

static int32_t aim_scf_copy_seed_basis_uhf(
    const aim_wfn *seed, int32_t n_alpha, int32_t n_beta, const double *C_alpha,
    const double *C_beta, aim_wfn **out)
{
    if (!seed || !out || !C_alpha || !C_beta || seed->nao < 1 || seed->n_atoms < 1 ||
        !seed->ao_term_off || !seed->terms || !seed->atomic_Z || !seed->atom_xyz ||
        n_alpha < 0 || n_beta < 0 || (int64_t)n_alpha + (int64_t)n_beta < 1 ||
        (int64_t)n_alpha + (int64_t)n_beta > INT32_MAX) return AIM_ERR_ARG;
    *out = NULL;
    const int32_t nocc = n_alpha + n_beta;
    const int32_t nt = seed->ao_term_off[seed->nao];
    if (nt < 1 || seed->ao_term_off[0] != 0) return AIM_ERR_ARG;
    aim_wfn *res = (aim_wfn *)calloc(1, sizeof(*res));
    if (!res) return AIM_ERR_NOMEM;
    res->nao = seed->nao;
    res->n_atoms = seed->n_atoms;
    res->cart = seed->cart;
    res->n_no = nocc;
    /* This is a newly optimized determinant, not the selected state whose
     * orbitals may have supplied the initial guess. State-specific seeds are
     * refused before this copy; the new determinant has no WFX-local ordinal. */
    res->wfx_state = 0;
    res->wfx_density_kind = AIM_WFX_DEFAULT_ORBITALS;
    res->wfx_identity.state_id = -1;
    res->wfx_identity.native_root = -1;
    res->wfx_identity.native_root_index_base = -1;
    res->wfx_is_spinor = 0;
    memcpy(res->model, seed->model, sizeof(res->model));
    (void)snprintf(res->model, sizeof(res->model), "%s", "UHF");
    memcpy(res->hamiltonian, seed->hamiltonian, sizeof(res->hamiltonian));
    res->atomic_Z = (double *)malloc((size_t)res->n_atoms * sizeof(double));
    res->atom_xyz = (double *)malloc(3u * (size_t)res->n_atoms * sizeof(double));
    res->ao_term_off = (int32_t *)malloc(((size_t)res->nao + 1u) * sizeof(int32_t));
    res->terms = (aim_prim_term *)malloc((size_t)nt * sizeof(aim_prim_term));
    res->no_occ = (double *)calloc((size_t)nocc, sizeof(double));
    res->no_C = (double *)calloc((size_t)nocc * (size_t)res->nao, sizeof(double));
    res->no_spin = (uint8_t *)calloc((size_t)nocc, sizeof(uint8_t));
    res->dm1_ao = (double *)calloc((size_t)res->nao * (size_t)res->nao, sizeof(double));
    if (!res->atomic_Z || !res->atom_xyz || !res->ao_term_off || !res->terms || !res->no_occ ||
        !res->no_C || !res->no_spin || !res->dm1_ao) {
        aim_wfn_destroy(res);
        return AIM_ERR_NOMEM;
    }
    memcpy(res->atomic_Z, seed->atomic_Z, (size_t)res->n_atoms * sizeof(double));
    memcpy(res->atom_xyz, seed->atom_xyz, 3u * (size_t)res->n_atoms * sizeof(double));
    memcpy(res->ao_term_off, seed->ao_term_off, ((size_t)res->nao + 1u) * sizeof(int32_t));
    memcpy(res->terms, seed->terms, (size_t)nt * sizeof(aim_prim_term));
    memcpy(res->ext_efield, seed->ext_efield, sizeof(res->ext_efield));
    memcpy(res->ext_bfield, seed->ext_bfield, sizeof(res->ext_bfield));
    res->has_ext_field_frame = seed->has_ext_field_frame;
    memcpy(res->em_gauge_origin, seed->em_gauge_origin, sizeof(res->em_gauge_origin));
    res->em_has_gauge_origin = seed->em_has_gauge_origin;
    res->em_frame_index = seed->em_frame_index;
    res->c_light = seed->c_light;
    res->pair_unavailable = 1;
    if (seed->nuclear_zeta) {
        res->nuclear_zeta = (double *)malloc((size_t)res->n_atoms * sizeof(double));
        if (!res->nuclear_zeta) { aim_wfn_destroy(res); return AIM_ERR_NOMEM; }
        memcpy(res->nuclear_zeta, seed->nuclear_zeta, (size_t)res->n_atoms * sizeof(double));
    }
    if (seed->center_role) {
        res->center_role = (uint8_t *)malloc((size_t)res->n_atoms * sizeof(uint8_t));
        if (!res->center_role) { aim_wfn_destroy(res); return AIM_ERR_NOMEM; }
        memcpy(res->center_role, seed->center_role, (size_t)res->n_atoms * sizeof(uint8_t));
    }
    if (seed->n_basis_shells > 0) {
        aim_wfn_basis_shells basis;
        int32_t rc = aim_wfn_get_basis_shells(seed, &basis);
        if (rc == AIM_OK) rc = aim_wfn_set_basis_shells(res, &basis);
        if (rc != AIM_OK) { aim_wfn_destroy(res); return rc; }
    }
    int32_t k = 0;
    for (int32_t p = 0; p < n_alpha; ++p, ++k) {
        res->no_occ[k] = 1.0;
        res->no_spin[k] = AIM_SPIN_ALPHA;
        for (int32_t mu = 0; mu < res->nao; ++mu)
            res->no_C[(size_t)k * (size_t)res->nao + (size_t)mu] = C_alpha[(size_t)mu * (size_t)res->nao + (size_t)p];
    }
    for (int32_t p = 0; p < n_beta; ++p, ++k) {
        res->no_occ[k] = 1.0;
        res->no_spin[k] = AIM_SPIN_BETA;
        for (int32_t mu = 0; mu < res->nao; ++mu)
            res->no_C[(size_t)k * (size_t)res->nao + (size_t)mu] = C_beta[(size_t)mu * (size_t)res->nao + (size_t)p];
    }
    res->nelec = (double)nocc;
    for (int32_t p = 0; p < nocc; ++p) {
        const double *orbital = res->no_C + (size_t)p * (size_t)res->nao;
        for (int32_t mu = 0; mu < res->nao; ++mu)
            for (int32_t nu = 0; nu < res->nao; ++nu)
                res->dm1_ao[(size_t)mu * (size_t)res->nao + (size_t)nu] +=
                    orbital[mu] * orbital[nu];
    }
    const int32_t rc = aim_wfn_set_rhf_exchange_cumulant(res);
    if (rc != AIM_OK) { aim_wfn_destroy(res); return rc; }
    *out = res;
    return AIM_OK;
}

static double aim_scf_uhf_projector_defect(
    int32_t nao, int32_t nocc, const double *C_seed, const double *C_result)
{
    if (nao < 1 || nocc < 0 || (nocc > 0 && (!C_seed || !C_result))) return INFINITY;
    double defect = 0.0;
    for (int32_t mu = 0; mu < nao; ++mu)
        for (int32_t nu = 0; nu < nao; ++nu) {
            double a = 0.0, b = 0.0;
            for (int32_t p = 0; p < nocc; ++p) {
                a += C_seed[(size_t)mu * (size_t)nocc + (size_t)p] * C_seed[(size_t)nu * (size_t)nocc + (size_t)p];
                b += C_result[(size_t)mu * (size_t)nao + (size_t)p] * C_result[(size_t)nu * (size_t)nao + (size_t)p];
            }
            defect = fmax(defect, fabs(a - b));
        }
    return defect;
}

static int32_t aim_scf_uhf_newton(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *symrep,
    int32_t nao, int32_t n_alpha, int32_t n_beta, const double *S, const double *H,
    const double *C_alpha_seed, const double *C_beta_seed, int preserve_seed_identity,
    double *C_alpha_out, double *C_beta_out, int32_t *m_out, double *energy_out,
    int *initial_stationary_out, aim_uhf_solve_report *report);

static aim_wfn *aim_wfn_run_uhf_core(
    aim_ctx *ctx, const aim_wfn *seed, int32_t n_alpha, int32_t n_beta, int preserve_seed_identity,
    aim_uhf_solve_report *report)
{
    aim_scf_uhf_report_init(report);
    if (!ctx || !seed || n_alpha < 0 || n_beta < 0 || seed->nao < 1 || seed->n_atoms < 1 ||
        seed->n_no < 1 || !seed->no_occ || !seed->no_C || !seed->ao_term_off || !seed->terms ||
        seed->wfx_is_spinor || seed->mo_C_im || seed->n_edf > 0 || seed->no_exchange ||
        seed->nuclear_vel || seed->em_has_vec_potential || seed->em_london_giao ||
        seed->em_has_gauge_origin || seed->has_ext_field_frame || seed->n_freq1 > 0 || seed->n_freq2 > 0 ||
        seed->em_n_pulse_modes > 0 || seed->em_time_au != 0.0 || seed->em_time_step_index != 0 ||
        seed->ext_bfield[0] != 0.0 || seed->ext_bfield[1] != 0.0 || seed->ext_bfield[2] != 0.0 ||
        aim_scf_seed_has_non_determinant_modes(seed) || aim_scf_seed_has_unsupported_scalar_metadata(seed)) {
        (void)aim_error_detail_set("native UHF requires a supported real scalar determinant seed in a Gaussian basis without EDF, magnetic/vector, or time-dependent response data");
        if (report) { report->scf.status = AIM_ERR_UNSUPPORTED; (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail()); }
        return NULL;
    }
    if (seed->rdm_archive) {
        (void)aim_error_detail_set("native UHF refinement refuses an attached state/RDM archive until a freshly bound archive can be emitted for the reoptimized spin orbitals");
        if (report) { report->scf.status = AIM_ERR_UNSUPPORTED; (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail()); }
        return NULL;
    }
    if (seed->wfx_state != 0 || seed->wfx_density_kind != AIM_WFX_DEFAULT_ORBITALS ||
        seed->wfx_identity.identity_record_present) {
        (void)aim_error_detail_set("native UHF refinement refuses a state-specific WFX seed because the new optimized determinant cannot retain the source state's WFX ordinal and identity");
        if (report) {
            report->scf.status = AIM_ERR_UNSUPPORTED;
            (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail());
        }
        return NULL;
    }
    char operator_reason[128];
    if (!aim_wfn_one_electron_operator_evaluated(seed, operator_reason, sizeof(operator_reason))) {
        (void)aim_error_detail_set("native UHF refuses a declared one-electron operator it does not evaluate (%s)",
                                   operator_reason[0] ? operator_reason : "unsupported_operator");
        if (report) { report->scf.status = AIM_ERR_UNSUPPORTED; (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail()); }
        return NULL;
    }
    if (!seed->atomic_Z || !seed->atom_xyz || !aim_coords_ok(seed->atom_xyz, 3u * (size_t)seed->n_atoms) ||
        !aim_all_finite(seed->atomic_Z, (size_t)seed->n_atoms) ||
        !aim_all_finite(seed->no_occ, (size_t)seed->n_no) ||
        !aim_all_finite(seed->no_C, (size_t)seed->n_no * (size_t)seed->nao) ||
        !aim_all_finite(seed->ext_efield, 3) || !isfinite(seed->nelec) ||
        (int64_t)n_alpha + (int64_t)n_beta != (int64_t)llround(seed->nelec) ||
        fabs(seed->nelec - round(seed->nelec)) > 1e-9 || n_alpha > seed->nao || n_beta > seed->nao) {
        (void)aim_error_detail_set("requested UHF spin populations do not match the finite integer electron count and AO basis");
        if (report) { report->scf.status = AIM_ERR_ARG; (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail()); }
        return NULL;
    }
    if (report) { report->n_alpha = n_alpha; report->n_beta = n_beta; }
    if ((size_t)seed->nao > SIZE_MAX / (size_t)seed->nao) {
        if (report) report->scf.status = AIM_ERR_RANGE;
        return NULL;
    }
    const size_t nao2 = (size_t)seed->nao * (size_t)seed->nao;
    if (nao2 > SIZE_MAX / (10u * sizeof(double)) || nao2 > INT32_MAX) {
        if (report) report->scf.status = AIM_ERR_RANGE;
        return NULL;
    }
    double *C_alpha_seed = n_alpha > 0 ? (double *)calloc((size_t)seed->nao * (size_t)n_alpha, sizeof(double)) : NULL;
    double *C_beta_seed = n_beta > 0 ? (double *)calloc((size_t)seed->nao * (size_t)n_beta, sizeof(double)) : NULL;
    double *S = (double *)calloc(nao2, sizeof(double));
    double *H = (double *)calloc(nao2, sizeof(double));
    double *V = (double *)calloc(nao2, sizeof(double));
    if ((n_alpha > 0 && !C_alpha_seed) || (n_beta > 0 && !C_beta_seed) || !S || !H || !V) {
        free(C_alpha_seed); free(C_beta_seed); free(S); free(H); free(V);
        (void)aim_error_detail_set("not enough memory to prepare native UHF seed and integrals");
        if (report) { report->scf.status = AIM_ERR_NOMEM; (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail()); }
        return NULL;
    }
    int32_t rc = aim_scf_uhf_seed_channels(seed, n_alpha, n_beta, C_alpha_seed, C_beta_seed);
    if (rc != AIM_OK) {
        (void)aim_error_detail_set("the incoming determinant cannot be mapped to the requested alpha/beta occupations (status %d)", (int)rc);
        goto uhf_core_fail;
    }
    aim_ints *ints = ((double)n_alpha + (double)n_beta >= 2.0) ? aim_ints_create(seed) : NULL;
    if (((double)n_alpha + (double)n_beta >= 2.0) && !ints) {
        rc = AIM_ERR_NOMEM;
        (void)aim_error_detail_set("native UHF could not construct Gaussian two-electron integrals for the seed basis");
        goto uhf_core_fail;
    }
    rc = ints ? aim_ints_int1e(ints, S, H, V) : aim_md_int1e(seed, S, H, V);
    if (rc == AIM_OK) rc = aim_daxpy((int32_t)nao2, 1.0, V, H);
    if (rc == AIM_OK && (seed->ext_efield[0] != 0.0 || seed->ext_efield[1] != 0.0 || seed->ext_efield[2] != 0.0)) {
        double *dip = (double *)calloc(3u * nao2, sizeof(double));
        if (!dip) rc = AIM_ERR_NOMEM;
        else {
            rc = aim_md_int1e_multipole(seed, NULL, 1, dip, NULL);
            for (int axis = 0; rc == AIM_OK && axis < 3; ++axis)
                rc = aim_daxpy((int32_t)nao2, seed->ext_efield[axis], dip + (size_t)axis * nao2, H);
            free(dip);
        }
    }
    if (rc != AIM_OK) {
        (void)aim_error_detail_set("native UHF failed while recomputing one-electron integrals (status %d)", (int)rc);
        aim_ints_destroy(ints);
        goto uhf_core_fail;
    }
    aim_scf_sym_report symrep;
    memset(&symrep, 0, sizeof(symrep));
    symrep.block_check = -1;
    symrep.rohf_reference_symmetry = -1;
    symrep.rohf_reference_energy = NAN;
    symrep.rohf_reference_alpha_defect = NAN;
    symrep.rohf_reference_beta_defect = NAN;
    symrep.rohf_target_alpha_defect = NAN;
    symrep.rohf_target_beta_defect = NAN;
    symrep.rohf_target_unrestricted_hessian_min = NAN;
    symrep.rohf_target_constrained_hessian_min = NAN;
    symrep.mode = aim_sym_mode(ctx);
    (void)snprintf(symrep.label, sizeof(symrep.label), "%s", "C1");
    aim_ints_sym *sym = NULL;
    if (ints && symrep.mode == AIM_SYM_MODE_AUTO) {
        aim_sym_tols tols;
        aim_sym_group group;
        if (aim_sym_tolerances(ctx, AIM_NATIVE_SCF_DENSITY_TOL, &tols) == AIM_OK &&
            aim_sym_detect_atoms(seed->atomic_Z, NULL, seed->ext_efield, NULL, seed->n_atoms,
                                 seed->atom_xyz, tols.geom_tol, tols.field_tol, &group) == AIM_OK) {
            if (aim_ints_sym_create(ints, &group, seed->atom_xyz, S, H, 1e-10, &sym, &symrep) != AIM_OK) {
                aim_ints_sym_destroy(sym);
                sym = NULL;
                (void)snprintf(symrep.label, sizeof(symrep.label), "%s", "C1");
            }
            aim_sym_group_free(&group);
        }
    }
    double *C_alpha_out = (double *)calloc(nao2, sizeof(double));
    double *C_beta_out = (double *)calloc(nao2, sizeof(double));
    int32_t m = 0;
    double e_electronic = NAN;
    int initial_stationary = 0;
    if (!C_alpha_out || !C_beta_out) rc = AIM_ERR_NOMEM;
    else rc = aim_scf_uhf_newton(ctx, ints, sym, &symrep, seed->nao, n_alpha, n_beta, S, H,
                                 C_alpha_seed, C_beta_seed, preserve_seed_identity, C_alpha_out, C_beta_out,
                                 &m, &e_electronic, &initial_stationary, report);
    if (rc == AIM_OK && preserve_seed_identity && initial_stationary) {
        const int32_t frame_m = m;
        const size_t nmo = (size_t)seed->nao * (size_t)frame_m;
        double *seed_alpha_full = (double *)calloc(nmo, sizeof(double));
        double *seed_beta_full = (double *)calloc(nmo, sizeof(double));
        double *result_alpha_full = (double *)calloc(nmo, sizeof(double));
        double *result_beta_full = (double *)calloc(nmo, sizeof(double));
        double *D_seed = (double *)calloc(2u * nao2, sizeof(double));
        double *J_seed = (double *)calloc(2u * nao2, sizeof(double));
        double *K_seed = (double *)calloc(2u * nao2, sizeof(double));
        double *Fas = (double *)calloc(nao2, sizeof(double));
        double *Fbs = (double *)calloc(nao2, sizeof(double));
        double *D_result = (double *)calloc(2u * nao2, sizeof(double));
        double *J_result = (double *)calloc(2u * nao2, sizeof(double));
        double *K_result = (double *)calloc(2u * nao2, sizeof(double));
        double *Far = (double *)calloc(nao2, sizeof(double));
        double *Fbr = (double *)calloc(nao2, sizeof(double));
        if (!seed_alpha_full || !seed_beta_full || !result_alpha_full || !result_beta_full || !D_seed || !J_seed ||
            !K_seed || !Fas || !Fbs || !D_result || !J_result || !K_result || !Far || !Fbr) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            for (int32_t mu = 0; mu < seed->nao; ++mu) {
                for (int32_t p = 0; p < n_alpha; ++p) seed_alpha_full[(size_t)mu * (size_t)frame_m + (size_t)p] = C_alpha_seed[(size_t)mu * (size_t)n_alpha + (size_t)p];
                for (int32_t p = 0; p < n_beta; ++p) seed_beta_full[(size_t)mu * (size_t)frame_m + (size_t)p] = C_beta_seed[(size_t)mu * (size_t)n_beta + (size_t)p];
                for (int32_t p = 0; p < n_alpha; ++p) result_alpha_full[(size_t)mu * (size_t)frame_m + (size_t)p] = C_alpha_out[(size_t)mu * (size_t)seed->nao + (size_t)p];
                for (int32_t p = 0; p < n_beta; ++p) result_beta_full[(size_t)mu * (size_t)frame_m + (size_t)p] = C_beta_out[(size_t)mu * (size_t)seed->nao + (size_t)p];
            }
            double seed_e = NAN, result_e = NAN;
            rc = aim_scf_uhf_evaluate(ctx, ints, sym, &symrep, seed->nao, frame_m, n_alpha, n_beta, H,
                                      seed_alpha_full, seed_beta_full, D_seed, J_seed, K_seed, Fas, Fbs, &seed_e, NULL);
            if (rc == AIM_OK)
                rc = aim_scf_uhf_evaluate(ctx, ints, sym, &symrep, seed->nao, frame_m, n_alpha, n_beta, H,
                                          result_alpha_full, result_beta_full, D_result, J_result, K_result, Far, Fbr,
                                          &result_e, NULL);
            if (rc == AIM_OK) {
                const double da = aim_scf_uhf_projector_defect(seed->nao, n_alpha, C_alpha_seed, C_alpha_out);
                const double db = aim_scf_uhf_projector_defect(seed->nao, n_beta, C_beta_seed, C_beta_out);
                if (fabs(result_e - seed_e) > 1e-8 || da > 1e-6 || db > 1e-6) {
                    rc = AIM_ERR_CONVERGE;
                    (void)aim_error_detail_set("stationary UHF seed root identity changed (energy delta %+.3e Ha, alpha/beta projector defects %.3e/%.3e)",
                                               result_e - seed_e, da, db);
                }
            }
        }
        free(seed_alpha_full); free(seed_beta_full); free(result_alpha_full); free(result_beta_full);
        free(D_seed); free(J_seed); free(K_seed); free(Fas); free(Fbs);
        free(D_result); free(J_result); free(K_result); free(Far); free(Fbr);
    }
    double v_nn = 0.0;
    if (rc == AIM_OK) rc = aim_scf_seed_nuclear_energy(seed, seed->ext_efield, &v_nn);
    aim_wfn *result = NULL;
    if (rc == AIM_OK)
        rc = aim_scf_copy_seed_basis_uhf(seed, n_alpha, n_beta, C_alpha_out, C_beta_out, &result);
    if (rc == AIM_OK && result) {
        result->scf_conv = AIM_NATIVE_SCF_DENSITY_TOL;
        result->scf_sym = symrep;
        double norm = 0.0;
        for (int32_t mu = 0; mu < seed->nao; ++mu)
            for (int32_t nu = 0; nu < seed->nao; ++nu)
                norm += result->dm1_ao[(size_t)mu * (size_t)seed->nao + (size_t)nu] *
                        S[(size_t)nu * (size_t)seed->nao + (size_t)mu];
        if (!isfinite(norm) || fabs(norm - result->nelec) > 1e-8 * fmax(1.0, result->nelec)) {
            rc = AIM_ERR_PRECISION;
            (void)aim_error_detail_set("native UHF density norm %.16g disagrees with %.16g declared electrons", norm, result->nelec);
        } else {
            result->norm_n = norm;
            result->norm_nelec = result->nelec;
            result->norm_known = 1;
            if (report) {
                report->scf.energy_ha = e_electronic + v_nn;
                report->scf.symmetry_ops_used = symrep.n_used > 0 ? symrep.n_used : 1;
                report->scf.symmetry_builds = symrep.n_builds;
                report->scf.symmetry_builds_reduced = symrep.n_builds_reduced;
                report->scf.symmetry_builds_full = symrep.n_builds_full;
                report->scf.symmetry_quartets_computed = symrep.quartets_computed;
                report->scf.symmetry_quartets_equivalent = symrep.quartets_equivalent;
                (void)snprintf(report->scf.symmetry_group, sizeof(report->scf.symmetry_group), "%s", symrep.label);
                (void)snprintf(report->scf.integral_provider, sizeof(report->scf.integral_provider), "%s",
                               ints ? aim_ints_provider_name(ints) : "internal");
            }
        }
    }
    if (rc != AIM_OK && result) { aim_wfn_destroy(result); result = NULL; }
    if (rc != AIM_OK && report) {
        report->scf.status = rc;
        if (!aim_last_error_detail()[0]) (void)aim_error_detail_set("native UHF refinement failed while evaluating the seed Hamiltonian (status %d)", (int)rc);
        if (!report->scf.detail[0]) (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail());
    }
    free(C_alpha_out); free(C_beta_out); free(C_alpha_seed); free(C_beta_seed); free(S); free(H); free(V);
    aim_ints_sym_destroy(sym);
    aim_ints_destroy(ints);
    return result;

uhf_core_fail:
    if (report) {
        report->scf.status = rc;
        (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail());
    }
    free(C_alpha_seed); free(C_beta_seed); free(S); free(H); free(V);
    return NULL;
}

static aim_wfn *aim_wfn_run_uhf_entry(
    aim_ctx *ctx, const aim_wfn *seed, int32_t n_alpha, int32_t n_beta, aim_uhf_solve_report *report)
{
    if (!ctx || !seed) {
        aim_scf_uhf_report_init(report);
        if (report) report->scf.status = AIM_ERR_ARG;
        (void)aim_error_detail_set("native UHF requires an AIM context and an immutable seed wavefunction");
        return NULL;
    }
    aim_error_detail_clear();
    aim_wfn *owned_seed = NULL;
    const aim_wfn *basis_seed = seed;
    const int32_t rc = aim_rsp_recontract_wfx_basis_ext(seed, 1, &owned_seed, &basis_seed);
    if (rc != AIM_OK) {
        const int field_or_response_metadata = seed->has_ext_field_frame || seed->em_has_gauge_origin ||
            seed->n_freq1 > 0 || seed->n_freq2 > 0 || seed->em_n_pulse_modes > 0 ||
            seed->em_has_vec_potential || seed->em_london_giao || seed->ext_efield[0] != 0.0 ||
            seed->ext_efield[1] != 0.0 || seed->ext_efield[2] != 0.0 ||
            seed->ext_bfield[0] != 0.0 || seed->ext_bfield[1] != 0.0 || seed->ext_bfield[2] != 0.0;
        const char *reason = seed->wfx_basis_archive_missing
            ? "the raw-primitive WFX seed is missing its contracted-basis archive"
            : field_or_response_metadata
                ? "the archived raw-primitive basis cannot be re-contracted without losing field or response metadata"
                : "the raw-primitive WFX seed has an unsupported or inconsistent contracted-basis archive";
        (void)aim_error_detail_set("native UHF refinement refused: %s (status %d)", reason, (int)rc);
        aim_scf_uhf_report_init(report);
        if (report) { report->scf.status = rc; (void)snprintf(report->scf.detail, sizeof(report->scf.detail), "%.199s", aim_last_error_detail()); }
        return NULL;
    }
    aim_wfn *result = aim_wfn_run_uhf_core(ctx, basis_seed, n_alpha, n_beta, 1, report);
    aim_wfn_destroy(owned_seed);
    return result;
}

aim_wfn *aim_wfn_run_uhf(aim_ctx *ctx, const aim_wfn *seed_wfn, int32_t n_alpha, int32_t n_beta,
                         aim_uhf_solve_report *report_out)
{
    return aim_wfn_run_uhf_entry(ctx, seed_wfn, n_alpha, n_beta, report_out);
}

aim_wfn *aim_wfn_from_geometry_uhf(
    aim_ctx *ctx, int32_t n_atoms, const double *nuclear_charges, const double *atom_xyz,
    int32_t net_charge, int32_t n_alpha, int32_t n_beta, double *scf_energy_out,
    aim_uhf_solve_report *report_out)
{
    aim_uhf_solve_report local_report;
    aim_uhf_solve_report *use_report = report_out ? report_out : &local_report;
    aim_scf_uhf_report_init(use_report);
    if (!ctx || !nuclear_charges || !atom_xyz || n_atoms < 1 || n_atoms > AIM_MAX_SQUARE / 7 ||
        n_alpha < 0 || n_beta < 0 || !aim_coords_ok(atom_xyz, 3u * (size_t)n_atoms)) {
        (void)aim_error_detail_set("native UHF geometry input has invalid counts, coordinates, or context");
        use_report->scf.status = AIM_ERR_ARG;
        (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
        return NULL;
    }
    double electrons = -(double)net_charge;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (!(nuclear_charges[a] > 0.0 && nuclear_charges[a] <= INT32_MAX) || !isfinite(nuclear_charges[a])) {
            (void)aim_error_detail_set("native UHF geometry has an invalid nuclear charge");
            use_report->scf.status = AIM_ERR_ARG;
            (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
            return NULL;
        }
        electrons += nuclear_charges[a];
    }
    if (!isfinite(electrons) || fabs(electrons - round(electrons)) > 1e-9 ||
        electrons < 1.0 || electrons > INT32_MAX ||
        (int64_t)n_alpha + (int64_t)n_beta != (int64_t)llround(electrons)) {
        (void)aim_error_detail_set("native UHF geometry spin populations do not add to its integer electron count");
        use_report->scf.status = AIM_ERR_ARG;
        (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
        return NULL;
    }
    const int64_t spin_difference = llabs((int64_t)n_alpha - (int64_t)n_beta);
    if (spin_difference >= INT32_MAX) {
        use_report->scf.status = AIM_ERR_RANGE;
        return NULL;
    }
    const int32_t multiplicity = (int32_t)spin_difference + 1;
    aim_wfn *seed = aim_wfn_from_geometry(ctx, n_atoms, nuclear_charges, atom_xyz,
                                          net_charge, multiplicity, NULL);
    if (!seed) {
        use_report->scf.status = AIM_ERR_CONVERGE;
        (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
        return NULL;
    }
    if (seed->n_no < 1 || !seed->no_occ) {
        aim_wfn_destroy(seed);
        use_report->scf.status = AIM_ERR_PRECISION;
        (void)aim_error_detail_set("native UHF geometry constructor returned no restricted occupation seed");
        (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
        return NULL;
    }
    int32_t n_double = 0, n_single = 0;
    for (int32_t i = 0; i < seed->n_no; ++i) {
        if (!isfinite(seed->no_occ[i])) {
            aim_wfn_destroy(seed);
            use_report->scf.status = AIM_ERR_PRECISION;
            (void)aim_error_detail_set("native UHF geometry constructor returned a non-finite restricted occupation");
            (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
            return NULL;
        }
        if (fabs(seed->no_occ[i] - 2.0) <= AIM_OCC_TOL) ++n_double;
        else if (fabs(seed->no_occ[i] - 1.0) <= AIM_OCC_TOL) ++n_single;
        else if (fabs(seed->no_occ[i]) > AIM_OCC_TOL) {
            aim_wfn_destroy(seed);
            use_report->scf.status = AIM_ERR_UNSUPPORTED;
            (void)aim_error_detail_set("native UHF geometry seed contains a non-integer restricted occupation");
            (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
            return NULL;
        }
    }
    int32_t alpha_single = n_alpha - n_double;
    int32_t beta_single = n_beta - n_double;
    if (alpha_single < 0 || beta_single < 0 || alpha_single + beta_single != n_single) {
        aim_wfn_destroy(seed);
        use_report->scf.status = AIM_ERR_ARG;
        (void)aim_error_detail_set("native UHF geometry seed open-shell count does not match the requested alpha/beta populations");
        (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
        return NULL;
    }
    if (n_single > 0 && !seed->no_spin) {
        seed->no_spin = (uint8_t *)calloc((size_t)seed->n_no, sizeof(uint8_t));
        if (!seed->no_spin) {
            aim_wfn_destroy(seed);
            use_report->scf.status = AIM_ERR_NOMEM;
            (void)aim_error_detail_set("could not label the open-shell geometry seed for native UHF");
            (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
            return NULL;
        }
    }
    for (int32_t i = 0; i < seed->n_no && n_single > 0; ++i) {
        if (fabs(seed->no_occ[i] - 1.0) > AIM_OCC_TOL) continue;
        if (alpha_single > 0) {
            seed->no_spin[i] = AIM_SPIN_ALPHA;
            --alpha_single;
        } else if (beta_single > 0) {
            seed->no_spin[i] = AIM_SPIN_BETA;
            --beta_single;
        } else {
            aim_wfn_destroy(seed);
            use_report->scf.status = AIM_ERR_PRECISION;
            (void)aim_error_detail_set("native UHF geometry seed could not assign every open orbital to its requested spin sector");
            (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
            return NULL;
        }
        --n_single;
    }
    if (n_single != 0 || alpha_single != 0 || beta_single != 0) {
        aim_wfn_destroy(seed);
        use_report->scf.status = AIM_ERR_PRECISION;
        (void)aim_error_detail_set("native UHF geometry seed left requested spin labels unassigned");
        (void)snprintf(use_report->scf.detail, sizeof(use_report->scf.detail), "%.199s", aim_last_error_detail());
        return NULL;
    }
    aim_wfn *result = aim_wfn_run_uhf_core(ctx, seed, n_alpha, n_beta, 0, use_report);
    aim_wfn_destroy(seed);
    if (result && scf_energy_out) *scf_energy_out = use_report->scf.energy_ha;
    return result;
}

static int32_t aim_scf_uhf_newton(
    aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, aim_scf_sym_report *symrep,
    int32_t nao, int32_t n_alpha, int32_t n_beta, const double *S, const double *H,
    const double *C_alpha_seed, const double *C_beta_seed, int preserve_seed_identity,
    double *C_alpha_out, double *C_beta_out, int32_t *m_out, double *energy_out, int *initial_stationary_out,
    aim_uhf_solve_report *report)
{
    if (!ctx || !symrep || !S || !H || !C_alpha_out || !C_beta_out || !m_out || !energy_out ||
        (n_alpha > 0 && !C_alpha_seed) || (n_beta > 0 && !C_beta_seed) || nao < 1 ||
        n_alpha < 0 || n_beta < 0 || n_alpha > nao || n_beta > nao) return AIM_ERR_ARG;
    if (initial_stationary_out) *initial_stationary_out = 0;
    if (report) {
        report->scf.status = AIM_ERR_ARG;
        report->scf.stability_status = AIM_SCF_STABILITY_UNCLASSIFIED;
        report->scf.hessian_min_eigenvalue = NAN;
        report->scf.hessian_symmetry_error = NAN;
        report->scf.hvp_linearity_error = NAN;
        report->n_alpha = n_alpha;
        report->n_beta = n_beta;
    }
    aim_error_detail_clear();
    if ((size_t)nao > SIZE_MAX / (size_t)nao) return AIM_ERR_RANGE;
    const size_t nao2 = (size_t)nao * (size_t)nao;
    if (nao2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *Us = (double *)calloc(nao2, sizeof(double));
    double *X = (double *)calloc(nao2, sizeof(double));
    double *evals = (double *)calloc((size_t)nao, sizeof(double));
    double *sevals = (double *)calloc((size_t)nao, sizeof(double));
    double *U_alpha = NULL, *U_beta = NULL, *U_alpha_trial = NULL, *U_beta_trial = NULL;
    double *C_alpha = NULL, *C_beta = NULL, *C_alpha_trial = NULL, *C_beta_trial = NULL;
    double *D = NULL, *J = NULL, *K = NULL, *D_trial = NULL, *J_trial = NULL, *K_trial = NULL;
    double *F_alpha = NULL, *F_beta = NULL, *F_alpha_trial = NULL, *F_beta_trial = NULL;
    double *F_alpha_mo = NULL, *F_beta_mo = NULL, *T = NULL;
    int32_t *pair_spin = NULL, *pair_p = NULL, *pair_q = NULL;
    int32_t *pair_alpha_p = NULL, *pair_alpha_q = NULL, *pair_beta_p = NULL, *pair_beta_q = NULL;
    double *gradient = NULL, *step = NULL, *scale = NULL, *negative = NULL;
    double *step_alpha = NULL, *step_beta = NULL;
    int32_t rc = AIM_OK;
    const char *stage = "overlap eigensolve";
    int done = 0;
    int initial_stationary = 0;
    double radius = 0.35;
    double last_gmax = NAN, last_energy = NAN, last_trial = NAN, last_ratio = NAN;
    double last_delta = NAN, last_predicted = NAN, last_step_norm = NAN;
    int32_t last_trust_status = AIM_ERR_ARG;
    int32_t nrot_alpha = 0, nrot_beta = 0, nrot = 0, m = 0;
    const int32_t nocc_max = (n_alpha > n_beta) ? n_alpha : n_beta;

    rc = aim_dsyev(nao, S, sevals, Us);
    if (rc != AIM_OK) { stage = "overlap eigensolve"; goto uhf_out; }
    const double smax = (sevals[nao - 1] > 0.0) ? sevals[nao - 1] : 1.0;
    for (int32_t i = 0; i < nao; ++i) m += (sevals[i] > 1e-9 * smax);
    if (m < nocc_max || (size_t)m * (size_t)m > INT32_MAX) { rc = AIM_ERR_RANGE; stage = "retained overlap rank"; goto uhf_out; }
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nm = (size_t)nao * (size_t)m;
    for (int32_t i = 0, k = 0; i < nao; ++i) {
        if (!(sevals[i] > 1e-9 * smax)) continue;
        for (int32_t mu = 0; mu < nao; ++mu)
            X[(size_t)mu * (size_t)m + (size_t)k] = Us[(size_t)mu * (size_t)nao + (size_t)i] / sqrt(sevals[i]);
        ++k;
    }
    U_alpha = (double *)calloc(mm, sizeof(double));
    U_beta = (double *)calloc(mm, sizeof(double));
    U_alpha_trial = (double *)calloc(mm, sizeof(double));
    U_beta_trial = (double *)calloc(mm, sizeof(double));
    C_alpha = (double *)calloc(nm, sizeof(double));
    C_beta = (double *)calloc(nm, sizeof(double));
    C_alpha_trial = (double *)calloc(nm, sizeof(double));
    C_beta_trial = (double *)calloc(nm, sizeof(double));
    T = (double *)calloc(nm, sizeof(double));
    F_alpha_mo = (double *)calloc(mm, sizeof(double));
    F_beta_mo = (double *)calloc(mm, sizeof(double));
    if (!U_alpha || !U_beta || !U_alpha_trial || !U_beta_trial || !C_alpha || !C_beta ||
        !C_alpha_trial || !C_beta_trial || !T || !F_alpha_mo || !F_beta_mo) {
        rc = AIM_ERR_NOMEM; stage = "UHF orbital-frame allocation"; goto uhf_out;
    }
    double alpha_seed_defect = 0.0, beta_seed_defect = 0.0;
    rc = aim_scf_uhf_metric_defect(nao, n_alpha, n_alpha, S, C_alpha_seed, &alpha_seed_defect);
    if (rc == AIM_OK) rc = aim_scf_uhf_metric_defect(nao, n_beta, n_beta, S, C_beta_seed, &beta_seed_defect);
    if (rc != AIM_OK || alpha_seed_defect > 1e-6 || beta_seed_defect > 1e-6) {
        if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
        stage = "spin-resolved seed metric";
        (void)aim_error_detail_set("incoming UHF seed spin frames are not S-orthonormal (alpha %.3e, beta %.3e)",
                                   alpha_seed_defect, beta_seed_defect);
        goto uhf_out;
    }
    if (report) {
        report->alpha_seed_overlap_defect = alpha_seed_defect;
        report->beta_seed_overlap_defect = beta_seed_defect;
        report->scf.seed_overlap_defect = fmax(alpha_seed_defect, beta_seed_defect);
    }
    stage = "alpha seed-frame projection";
    rc = aim_scf_uhf_make_frame(nao, m, n_alpha, S, X, C_alpha_seed, U_alpha);
    if (rc == AIM_OK) {
        stage = "beta seed-frame projection";
        rc = aim_scf_uhf_make_frame(nao, m, n_beta, S, X, C_beta_seed, U_beta);
    }
    if (rc != AIM_OK) goto uhf_out;

    const int64_t nra64 = (int64_t)n_alpha * (int64_t)(m - n_alpha);
    const int64_t nrb64 = (int64_t)n_beta * (int64_t)(m - n_beta);
    if (nra64 > INT32_MAX || nrb64 > INT32_MAX || nra64 + nrb64 > INT32_MAX) {
        rc = AIM_ERR_RANGE; stage = "UHF rotation-space dimensions"; goto uhf_out;
    }
    nrot_alpha = (int32_t)nra64;
    nrot_beta = (int32_t)nrb64;
    nrot = nrot_alpha + nrot_beta;
    if (report) {
        report->n_alpha_rotations = nrot_alpha;
        report->n_beta_rotations = nrot_beta;
        report->scf.n_rotations = nrot;
    }
    if (nrot > 0) {
        pair_spin = (int32_t *)calloc((size_t)nrot, sizeof(int32_t));
        pair_p = (int32_t *)calloc((size_t)nrot, sizeof(int32_t));
        pair_q = (int32_t *)calloc((size_t)nrot, sizeof(int32_t));
        gradient = (double *)calloc((size_t)nrot, sizeof(double));
        step = (double *)calloc((size_t)nrot, sizeof(double));
        scale = (double *)calloc((size_t)nrot, sizeof(double));
        negative = (double *)calloc((size_t)nrot, sizeof(double));
        if (!pair_spin || !pair_p || !pair_q || !gradient || !step || !scale || !negative) {
            rc = AIM_ERR_NOMEM; stage = "UHF tangent allocation"; goto uhf_out;
        }
        if (nrot_alpha > 0) {
            pair_alpha_p = (int32_t *)calloc((size_t)nrot_alpha, sizeof(int32_t));
            pair_alpha_q = (int32_t *)calloc((size_t)nrot_alpha, sizeof(int32_t));
            step_alpha = (double *)calloc((size_t)nrot_alpha, sizeof(double));
            if (!pair_alpha_p || !pair_alpha_q || !step_alpha) { rc = AIM_ERR_NOMEM; stage = "alpha tangent allocation"; goto uhf_out; }
        }
        if (nrot_beta > 0) {
            pair_beta_p = (int32_t *)calloc((size_t)nrot_beta, sizeof(int32_t));
            pair_beta_q = (int32_t *)calloc((size_t)nrot_beta, sizeof(int32_t));
            step_beta = (double *)calloc((size_t)nrot_beta, sizeof(double));
            if (!pair_beta_p || !pair_beta_q || !step_beta) { rc = AIM_ERR_NOMEM; stage = "beta tangent allocation"; goto uhf_out; }
        }
        int32_t k = 0;
        for (int32_t p = 0; p < n_alpha; ++p)
            for (int32_t q = n_alpha; q < m; ++q) {
                pair_spin[k] = 0; pair_p[k] = p; pair_q[k] = q;
                pair_alpha_p[k] = p; pair_alpha_q[k] = q; ++k;
            }
        k = 0;
        for (int32_t p = 0; p < n_beta; ++p)
            for (int32_t q = n_beta; q < m; ++q) {
                pair_spin[nrot_alpha + k] = 1;
                pair_p[nrot_alpha + k] = p; pair_q[nrot_alpha + k] = q;
                pair_beta_p[k] = p; pair_beta_q[k] = q; ++k;
            }
    }

    D = (double *)calloc(2u * nao2, sizeof(double));
    J = (double *)calloc(2u * nao2, sizeof(double));
    K = (double *)calloc(2u * nao2, sizeof(double));
    D_trial = (double *)calloc(2u * nao2, sizeof(double));
    J_trial = (double *)calloc(2u * nao2, sizeof(double));
    K_trial = (double *)calloc(2u * nao2, sizeof(double));
    F_alpha = (double *)calloc(nao2, sizeof(double));
    F_beta = (double *)calloc(nao2, sizeof(double));
    F_alpha_trial = (double *)calloc(nao2, sizeof(double));
    F_beta_trial = (double *)calloc(nao2, sizeof(double));
    if (!D || !J || !K || !D_trial || !J_trial || !K_trial || !F_alpha || !F_beta ||
        !F_alpha_trial || !F_beta_trial) { rc = AIM_ERR_NOMEM; stage = "UHF Fock allocation"; goto uhf_out; }

    for (int32_t iter = 0; iter < 400; ++iter) {
        stage = "alpha AO orbital transform";
        rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U_alpha, 0.0, C_alpha);
        if (rc == AIM_OK) {
            stage = "beta AO orbital transform";
            rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U_beta, 0.0, C_beta);
        }
        if (rc != AIM_OK) goto uhf_out;
        stage = "spin-resolved density and Fock build";
        double energy = 0.0, energy_abs_terms = NAN;
        rc = aim_scf_uhf_evaluate(ctx, ints, sym, symrep, nao, m, n_alpha, n_beta, H,
                                  C_alpha, C_beta, D, J, K, F_alpha, F_beta, &energy, &energy_abs_terms);
        if (rc != AIM_OK) goto uhf_out;
        stage = "alpha MO Fock transform";
        rc = aim_dgemm(0, 0, nao, m, nao, 1.0, F_alpha, C_alpha, 0.0, T);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C_alpha, T, 0.0, F_alpha_mo);
        if (rc == AIM_OK) {
            stage = "beta MO Fock transform";
            rc = aim_dgemm(0, 0, nao, m, nao, 1.0, F_beta, C_beta, 0.0, T);
        }
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, nao, 1.0, C_beta, T, 0.0, F_beta_mo);
        if (rc != AIM_OK) goto uhf_out;
        double alpha_gradient_max = 0.0, beta_gradient_max = 0.0;
        for (int32_t k = 0; k < nrot; ++k) {
            const int32_t spin = pair_spin[k], p = pair_p[k], q = pair_q[k];
            const double *F = (spin == 0) ? F_alpha_mo : F_beta_mo;
            const double gp = -2.0 * F[(size_t)p * (size_t)m + (size_t)q];
            const double diagonal = 2.0 * (F[(size_t)q * (size_t)m + (size_t)q] - F[(size_t)p * (size_t)m + (size_t)p]);
            const double sc = sqrt(fmax(fabs(diagonal), 0.05));
            if (!isfinite(gp) || !isfinite(sc)) { rc = AIM_ERR_PRECISION; stage = "UHF orbital gradient"; goto uhf_out; }
            gradient[k] = gp / sc;
            scale[k] = sc;
            if (spin == 0) alpha_gradient_max = fmax(alpha_gradient_max, fabs(gp));
            else beta_gradient_max = fmax(beta_gradient_max, fabs(gp));
        }
        const double gmax = fmax(alpha_gradient_max, beta_gradient_max);
        double alpha_defect = 0.0, beta_defect = 0.0;
        rc = aim_scf_uhf_metric_defect(nao, n_alpha, m, S, C_alpha, &alpha_defect);
        if (rc == AIM_OK) rc = aim_scf_uhf_metric_defect(nao, n_beta, m, S, C_beta, &beta_defect);
        if (rc != AIM_OK) { stage = "spin metric check"; goto uhf_out; }
        if (report) {
            report->alpha_orbital_gradient_max = alpha_gradient_max;
            report->beta_orbital_gradient_max = beta_gradient_max;
            report->alpha_overlap_defect = alpha_defect;
            report->beta_overlap_defect = beta_defect;
            report->scf.orbital_gradient_max = gmax;
            report->scf.overlap_defect = fmax(alpha_defect, beta_defect);
            report->scf.energy_ha = energy;
            report->scf.iterations = iter;
        }
        last_gmax = gmax;
        last_energy = energy;
        if (iter == 0) {
            initial_stationary = gmax <= AIM_NATIVE_SCF_GRADIENT_TOL;
            if (initial_stationary_out) *initial_stationary_out = initial_stationary;
        }
        if (gmax <= AIM_NATIVE_SCF_GRADIENT_TOL) {
            if (alpha_defect > 1e-9 || beta_defect > 1e-9) {
                rc = AIM_ERR_PRECISION; stage = "converged spin metric validation"; goto uhf_out;
            }
            int32_t stability = AIM_SCF_STABILITY_STABLE;
            double hmin = NAN, hsymmetric = NAN, linearity = 0.0;
            if (nrot > 0) {
                stage = "UHF HVP linearity check";
                rc = aim_scf_uhf_hvp_linearity(ctx, ints, nao, m, n_alpha, n_beta,
                                                C_alpha, C_beta, F_alpha_mo, F_beta_mo,
                                                pair_spin, pair_p, pair_q, nrot, &linearity);
                if (rc != AIM_OK) goto uhf_out;
                stage = "full joint UHF Hessian inertia";
                rc = aim_scf_uhf_hessian_stability(ctx, ints, nao, m, n_alpha, n_beta,
                                                    C_alpha, C_beta, F_alpha_mo, F_beta_mo,
                                                    pair_spin, pair_p, pair_q, nrot,
                                                    &stability, &hmin, &hsymmetric, negative);
                if (rc != AIM_OK) goto uhf_out;
            }
            int32_t alpha_aufbau = 0, beta_aufbau = 0;
            double alpha_gap = NAN, beta_gap = NAN;
            rc = aim_scf_uhf_check_aufbau(m, n_alpha, n_beta, F_alpha_mo, F_beta_mo,
                                           &alpha_aufbau, &beta_aufbau, &alpha_gap, &beta_gap);
            if (rc != AIM_OK) { stage = "spin Aufbau check"; goto uhf_out; }
            if (report) {
                report->alpha_aufbau_ok = alpha_aufbau;
                report->beta_aufbau_ok = beta_aufbau;
                report->alpha_aufbau_gap = alpha_gap;
                report->beta_aufbau_gap = beta_gap;
                report->scf.stability_status = stability;
                report->scf.hessian_min_eigenvalue = hmin;
                report->scf.hessian_symmetry_error = hsymmetric;
                report->scf.hvp_linearity_error = linearity;
                report->scf.converged = 1;
                report->scf.stationary = 1;
            }
            if (!alpha_aufbau || !beta_aufbau) {
                rc = AIM_ERR_CONVERGE;
                stage = "spin Aufbau validation";
                (void)aim_error_detail_set("stationary UHF determinant is not Aufbau in the alpha and/or beta Fock operator (gaps %.3e, %.3e Ha)",
                                           alpha_gap, beta_gap);
                goto uhf_out;
            }
            if (preserve_seed_identity && iter == 0 && initial_stationary && stability == AIM_SCF_STABILITY_UNSTABLE) {
                rc = AIM_ERR_CONVERGE;
                stage = "stationary seed stability";
                (void)aim_error_detail_set("imported UHF seed is stationary but has a negative mode in the full joint alpha/beta orbital Hessian; root-preserving refinement refused the instability escape");
                goto uhf_out;
            }
            if (stability == AIM_SCF_STABILITY_UNSTABLE && (!preserve_seed_identity || !initial_stationary)) {
                if (report) ++report->scf.iterations;
                for (int32_t k = 0; k < nrot; ++k) {
                    if (pair_spin[k] == 0) step_alpha[k] = 0.05 * negative[k];
                    else step_beta[k - nrot_alpha] = 0.05 * negative[k];
                }
                rc = AIM_OK;
                if (nrot_alpha > 0)
                    rc = aim_scf_apply_cayley_step(m, nrot_alpha, pair_alpha_p, pair_alpha_q,
                                                    step_alpha, U_alpha, U_alpha_trial, NULL);
                else memcpy(U_alpha_trial, U_alpha, mm * sizeof(double));
                if (rc == AIM_OK && nrot_beta > 0)
                    rc = aim_scf_apply_cayley_step(m, nrot_beta, pair_beta_p, pair_beta_q,
                                                    step_beta, U_beta, U_beta_trial, NULL);
                else if (rc == AIM_OK) memcpy(U_beta_trial, U_beta, mm * sizeof(double));
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U_alpha_trial, 0.0, C_alpha_trial);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U_beta_trial, 0.0, C_beta_trial);
                if (rc != AIM_OK) { stage = "UHF instability escape chart"; goto uhf_out; }
                double escape_energy = 0.0, escape_abs = NAN;
                rc = aim_scf_uhf_evaluate(ctx, ints, sym, symrep, nao, m, n_alpha, n_beta, H,
                                          C_alpha_trial, C_beta_trial, D_trial, J_trial, K_trial,
                                          F_alpha_trial, F_beta_trial, &escape_energy, &escape_abs);
                double delta = NAN;
                if (rc == AIM_OK) rc = aim_scf_uhf_energy_delta(ctx, ints, nao, D, D_trial,
                                                                 F_alpha, F_beta, &delta);
                if (rc != AIM_OK) { stage = "UHF instability escape energy"; goto uhf_out; }
                if (delta < -64.0 * DBL_EPSILON * fmax(1.0, fabs(energy))) {
                    memcpy(U_alpha, U_alpha_trial, mm * sizeof(double));
                    memcpy(U_beta, U_beta_trial, mm * sizeof(double));
                    radius = fmax(radius, 0.15);
                    continue;
                }
                rc = AIM_ERR_CONVERGE;
                stage = "UHF instability escape resolution";
                (void)aim_error_detail_set("the full joint UHF Hessian has a negative mode but its analytic Cayley escape did not lower the energy beyond roundoff");
                goto uhf_out;
            }
            for (int32_t mu = 0; mu < nao; ++mu) {
                for (int32_t p = 0; p < m; ++p) {
                    C_alpha_out[(size_t)mu * (size_t)nao + (size_t)p] = C_alpha[(size_t)mu * (size_t)m + (size_t)p];
                    C_beta_out[(size_t)mu * (size_t)nao + (size_t)p] = C_beta[(size_t)mu * (size_t)m + (size_t)p];
                }
            }
            *m_out = m;
            double energy_final = energy;
            if (sym && ints && aim_ints_sym_n_ops(sym) > 1) {
                /* a build with a subgroup is wrong to the first order of the invariance defect of a density that the group leaves
                 * invariant to 1e-9 only: the energy that the state returns is that of its density with the explicit integrals */
                rc = aim_scf_uhf_evaluate(ctx, ints, NULL, symrep, nao, m, n_alpha, n_beta, H,
                                          C_alpha, C_beta, D_trial, J_trial, K_trial,
                                          F_alpha_trial, F_beta_trial, &energy_final, NULL);
                if (rc != AIM_OK) { stage = "UHF exact energy"; goto uhf_out; }
            }
            *energy_out = energy_final;
            done = 1;
            if (report) {
                report->scf.status = AIM_OK;
                report->scf.converged = 1;
                report->scf.stationary = 1;
                report->scf.energy_ha = energy_final;
            }
            rc = AIM_OK;
            goto uhf_out;
        }

        aim_scf_uhf_newton_state state;
        memset(&state, 0, sizeof(state));
        state.ctx = ctx; state.ints = ints; state.nao = nao; state.m = m;
        state.n_alpha = n_alpha; state.n_beta = n_beta; state.nrot = nrot;
        state.C_alpha = C_alpha; state.C_beta = C_beta;
        state.F_alpha_mo = F_alpha_mo; state.F_beta_mo = F_beta_mo;
        state.pair_spin = pair_spin; state.pair_p = pair_p; state.pair_q = pair_q;
        state.coordinate_scale = scale;
        aim_newton_trust_options options = {radius, 1e-13, 1e-12, (nrot < 80) ? nrot : 80};
        aim_newton_trust_report trust;
        memset(&trust, 0, sizeof(trust));
        if (report) ++report->scf.iterations;
        stage = "joint UHF Newton trust step";
        const int32_t trust_rc = aim_newton_trust_step(nrot, gradient, aim_scf_uhf_hvp_callback,
                                                        NULL, &state, &options, step, &trust);
        last_trust_status = trust_rc;
        last_step_norm = trust.step_norm;
        last_predicted = trust.predicted_reduction;
        if ((trust_rc != AIM_OK && !(trust_rc == AIM_ERR_CONVERGE && trust.iteration_limited)) ||
            trust.stationary_candidate || !(trust.predicted_reduction > 0.0)) {
            rc = (trust_rc != AIM_OK && !(trust_rc == AIM_ERR_CONVERGE && trust.iteration_limited))
                ? trust_rc : AIM_ERR_PRECISION;
            goto uhf_out;
        }
        if (nrot_alpha > 0) memset(step_alpha, 0, (size_t)nrot_alpha * sizeof(double));
        if (nrot_beta > 0) memset(step_beta, 0, (size_t)nrot_beta * sizeof(double));
        for (int32_t k = 0; k < nrot; ++k) {
            const double physical = step[k] / scale[k];
            if (pair_spin[k] == 0) step_alpha[k] = physical;
            else step_beta[k - nrot_alpha] = physical;
        }
        stage = "alpha UHF Cayley update";
        if (nrot_alpha > 0)
            rc = aim_scf_apply_cayley_step(m, nrot_alpha, pair_alpha_p, pair_alpha_q,
                                            step_alpha, U_alpha, U_alpha_trial, NULL);
        else memcpy(U_alpha_trial, U_alpha, mm * sizeof(double));
        if (rc == AIM_OK && nrot_beta > 0) {
            stage = "beta UHF Cayley update";
            rc = aim_scf_apply_cayley_step(m, nrot_beta, pair_beta_p, pair_beta_q,
                                            step_beta, U_beta, U_beta_trial, NULL);
        } else if (rc == AIM_OK) memcpy(U_beta_trial, U_beta, mm * sizeof(double));
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U_alpha_trial, 0.0, C_alpha_trial);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, m, m, 1.0, X, U_beta_trial, 0.0, C_beta_trial);
        if (rc != AIM_OK) goto uhf_out;
        stage = "UHF trial Fock and energy";
        double trial_energy = 0.0, trial_abs_terms = NAN;
        rc = aim_scf_uhf_evaluate(ctx, ints, sym, symrep, nao, m, n_alpha, n_beta, H,
                                  C_alpha_trial, C_beta_trial, D_trial, J_trial, K_trial,
                                  F_alpha_trial, F_beta_trial, &trial_energy, &trial_abs_terms);
        if (rc != AIM_OK) goto uhf_out;
        double delta = NAN;
        stage = "UHF exact chart energy change";
        rc = aim_scf_uhf_energy_delta(ctx, ints, nao, D, D_trial, F_alpha, F_beta, &delta);
        if (rc != AIM_OK) goto uhf_out;
        const double direct_reduction = energy - trial_energy;
        const double ratio = -delta / trust.predicted_reduction;
        const double bound = aim_scf_hf_energy_dot_roundoff(nao2, energy_abs_terms, energy) +
                             aim_scf_hf_energy_dot_roundoff(nao2, trial_abs_terms, trial_energy);
        const double disagreement = fabs(direct_reduction + delta);
        const int sign_conflict = (direct_reduction > 0.0 && delta > 0.0) || (direct_reduction < 0.0 && delta < 0.0);
        const int resolved_conflict = sign_conflict && disagreement > bound;
        const int accept = ratio > 0.1 && delta < 0.0 && !resolved_conflict;
        last_trial = trial_energy;
        last_delta = delta;
        last_ratio = ratio;
        if (!isfinite(ratio) || !isfinite(bound) || !isfinite(disagreement)) {
            rc = AIM_ERR_PRECISION; stage = "UHF trust ratio"; goto uhf_out;
        }
        if (accept) {
            if (ratio < 0.25) radius *= 0.25;
            else if (ratio > 0.75 && trust.boundary_hit) radius = fmin(2.0 * radius, 4.0);
            memcpy(U_alpha, U_alpha_trial, mm * sizeof(double));
            memcpy(U_beta, U_beta_trial, mm * sizeof(double));
        } else {
            radius *= 0.25;
            if (radius < 1e-10) {
                rc = AIM_ERR_PRECISION; stage = "UHF trust radius floor"; goto uhf_out;
            }
        }
        if (!(radius > 0.0) || !isfinite(radius)) { rc = AIM_ERR_PRECISION; stage = "UHF trust radius"; goto uhf_out; }
    }
    if (!done && rc == AIM_OK) { rc = AIM_ERR_CONVERGE; stage = "UHF outer iteration limit"; }

uhf_out:
    if (!done && rc != AIM_OK && !aim_last_error_detail()[0])
        (void)aim_error_detail_set("native analytic UHF Newton solver failed during %s (status %d)", stage, (int)rc);
    if (report && !done) {
        report->scf.status = (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
        if (!report->scf.detail[0])
            (void)snprintf(report->scf.detail, sizeof(report->scf.detail),
                           "stage=%.22s rc=%d g=%.2e E=%.8f Et=%.8f delta=%+.3e ratio=%.2e radius=%.2e trust=%d step=%.2e pred=%.2e",
                           stage, (int)report->scf.status, last_gmax, last_energy, last_trial,
                           last_delta, last_ratio, radius, (int)last_trust_status, last_step_norm, last_predicted);
    }
    if (done && report) report->scf.status = AIM_OK;
    free(Us); free(X); free(evals); free(sevals);
    free(U_alpha); free(U_beta); free(U_alpha_trial); free(U_beta_trial);
    free(C_alpha); free(C_beta); free(C_alpha_trial); free(C_beta_trial);
    free(D); free(J); free(K); free(D_trial); free(J_trial); free(K_trial);
    free(F_alpha); free(F_beta); free(F_alpha_trial); free(F_beta_trial);
    free(F_alpha_mo); free(F_beta_mo); free(T);
    free(pair_spin); free(pair_p); free(pair_q);
    free(pair_alpha_p); free(pair_alpha_q); free(pair_beta_p); free(pair_beta_q);
    free(gradient); free(step); free(scale); free(negative); free(step_alpha); free(step_beta);
    return done ? AIM_OK : ((rc == AIM_OK) ? AIM_ERR_CONVERGE : rc);
}


