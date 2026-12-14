/*
 * aim_wfx_write.c — Raw Primitive Unfolding, Wide-WFN / WFX-3.0 Writers & Auto-SCF Geometry Builder
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"

/* Unfold contracted/spherical AOs into unnormalized Keith Cartesian primitives for Wide-WFN / WFX-3.0 export */
AIM_INTERNAL int32_t aim_unfold_raw_primitives_ex(
    const aim_wfn *wfn,
    int32_t **ctr_out,
    int32_t **typ_out,
    int32_t **lxyz_out,
    double **exp_out,
    double **mo_prim_out,
    double **mo_prim_im_out)
{
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    int32_t *ctr = (int32_t *)calloc((size_t)n_terms, sizeof(int32_t));
    int32_t *typ = (int32_t *)calloc((size_t)n_terms, sizeof(int32_t));
    int32_t *lxyz = (int32_t *)calloc((size_t)(3 * n_terms), sizeof(int32_t));
    double  *exps = (double *)calloc((size_t)n_terms, sizeof(double));
    if (!ctr || !typ || !lxyz || !exps) {
        free(ctr); free(typ); free(lxyz); free(exps);
        return -1;
    }

    int32_t n_raw = 0;
    for (int32_t it = 0; it < n_terms; ++it) {
        const aim_prim_term *t = &wfn->terms[it];
        int32_t a_match = 0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double dx = t->center[0] - wfn->atom_xyz[3 * a + 0];
            double dy = t->center[1] - wfn->atom_xyz[3 * a + 1];
            double dz = t->center[2] - wfn->atom_xyz[3 * a + 2];
            if (dx * dx + dy * dy + dz * dz < 1e-18) { a_match = a; break; }
        }
        int32_t ktype = aim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
        int32_t found = -1;
        for (int32_t r = 0; r < n_raw; ++r) {
            if (ctr[r] == a_match && typ[r] == ktype &&
                fabs(exps[r] - t->alpha) <= 1e-12 * (1.0 + t->alpha)) {
                found = r;
                break;
            }
        }
        if (found < 0) {
            ctr[n_raw] = a_match;
            typ[n_raw] = ktype;
            lxyz[3 * n_raw + 0] = t->exp_xyz[0];
            lxyz[3 * n_raw + 1] = t->exp_xyz[1];
            lxyz[3 * n_raw + 2] = t->exp_xyz[2];
            exps[n_raw] = t->alpha;
            ++n_raw;
        }
    }

    double *mo_p = (double *)calloc((size_t)(wfn->n_no * n_raw), sizeof(double));
    double *mo_p_im = (mo_prim_im_out && wfn->mo_C_im)
        ? (double *)calloc((size_t)(wfn->n_no * n_raw), sizeof(double))
        : NULL;
    if (!mo_p || (mo_prim_im_out && wfn->mo_C_im && !mo_p_im)) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p); free(mo_p_im);
        return -1;
    }
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *t = &wfn->terms[it];
            int32_t a_match = 0;
            for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                double dx = t->center[0] - wfn->atom_xyz[3 * a + 0];
                double dy = t->center[1] - wfn->atom_xyz[3 * a + 1];
                double dz = t->center[2] - wfn->atom_xyz[3 * a + 2];
                if (dx * dx + dy * dy + dz * dz < 1e-18) { a_match = a; break; }
            }
            int32_t ktype = aim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
            int32_t r_idx = 0;
            for (int32_t r = 0; r < n_raw; ++r) {
                if (ctr[r] == a_match && typ[r] == ktype &&
                    fabs(exps[r] - t->alpha) <= 1e-12 * (1.0 + t->alpha)) {
                    r_idx = r;
                    break;
                }
            }
            for (int32_t im = 0; im < wfn->n_no; ++im) {
                mo_p[(size_t)im * n_raw + r_idx] += wfn->no_C[(size_t)im * wfn->nao + mu] * t->weight;
                if (mo_p_im) {
                    mo_p_im[(size_t)im * n_raw + r_idx] += wfn->mo_C_im[(size_t)im * wfn->nao + mu] * t->weight;
                }
            }
        }
    }

    *ctr_out = ctr;
    *typ_out = typ;
    *lxyz_out = lxyz;
    *exp_out = exps;
    *mo_prim_out = mo_p;
    if (mo_prim_im_out) *mo_prim_im_out = mo_p_im;
    return n_raw;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_wfx_unfold_raw_primitives_internal(
    const aim_wfn *wfn, int32_t **ctr_out, int32_t **typ_out, int32_t **lxyz_out,
    double **exp_out, double **mo_prim_re_out, double **mo_prim_im_out)
{
    return aim_unfold_raw_primitives_ex(wfn, ctr_out, typ_out, lxyz_out, exp_out, mo_prim_re_out, mo_prim_im_out);
}
#endif

static int32_t aim_unfold_raw_primitives(
    const aim_wfn *wfn,
    int32_t **ctr_out,
    int32_t **typ_out,
    int32_t **lxyz_out,
    double **exp_out,
    double **mo_prim_out)
{
    return aim_unfold_raw_primitives_ex(wfn, ctr_out, typ_out, lxyz_out, exp_out, mo_prim_out, NULL);
}

/* The files hold orbitals and occupations only. A reader must not derive an exchange number from them if this
 * handle has none, or has a pair density they cannot carry. */
static int aim_pair_density_is_lost(const aim_wfn *wfn)
{
    return wfn->nelec > 1.0 + 1e-10 &&
           (wfn->pair_unavailable || wfn->no_exchange || wfn->xc_tier == AIM_XC_EXACT_2RDM ||
            wfn->xc_tier == AIM_XC_LOWRANK_MODES || (wfn->xc_tier == AIM_XC_NONE && wfn->n_xc_modes > 0));
}

int32_t aim_wfn_write_wide_wfn(const aim_wfn *wfn, const char *path)
{
    if (!wfn || !path) return AIM_ERR_ARG;
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL;
    int32_t n_raw = aim_unfold_raw_primitives(wfn, &ctr, &typ, &lxyz, &exps, &mo_p);
    if (n_raw <= 0) return AIM_ERR_NOMEM;

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
        return AIM_ERR_IO;
    }
    fprintf(fp, "WIDE WFN — AIM Free-Form Arbitrary-Width Wavefunction\n");
    fprintf(fp, "GAUSSIAN %d MOL ORBITALS %d PRIMITIVES %d NUCLEI\n", wfn->n_no, n_raw, wfn->n_atoms);
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        fprintf(fp, "  ATOM %d (CENTRE %d) %.16e %.16e %.16e CHARGE = %.10f\n",
                a + 1, a + 1,
                wfn->atom_xyz[3 * a + 0], wfn->atom_xyz[3 * a + 1], wfn->atom_xyz[3 * a + 2],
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
    fclose(fp);
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
    return AIM_OK;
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

static void aim_wfx_write_freq_section(
    FILE *fp, const char *sec_name, const char *blk_name, int is_2rdm, int32_t count, const void *blocks_vp)
{
    if (count <= 0 || !blocks_vp) return;
    const aim_freq_rdm_block *blocks = (const aim_freq_rdm_block *)blocks_vp;
    fprintf(fp, "<%s>\n", sec_name);
    for (int32_t b = 0; b < count; ++b) {
        const aim_freq_rdm_block *blk = &blocks[b];
        size_t d = (size_t)blk->dim;
        size_t n_elems = is_2rdm ? (d * d * d * d) : (d * d);
        fprintf(fp, "<%s>\n %s %.15e %.15e %d %d\n <Real Part>\n",
                blk_name, blk->label[0] ? blk->label : "RESP", blk->omega_au, blk->damping_au,
                blk->is_4c ? 1 : 0, blk->dim);
        for (size_t k = 0; k < n_elems; ++k) {
            fprintf(fp, " %.15e%s", blk->re ? blk->re[k] : 0.0, (k % 5 == 4 || k == n_elems - 1) ? "\n" : "");
        }
        fprintf(fp, " </Real Part>\n");
        if (blk->im) {
            int has_nz = 0;
            for (size_t k = 0; k < n_elems; ++k) {
                if (blk->im[k] != 0.0) { has_nz = 1; break; }
            }
            if (has_nz) {
                fprintf(fp, " <Imag Part>\n");
                for (size_t k = 0; k < n_elems; ++k) {
                    fprintf(fp, " %.15e%s", blk->im[k], (k % 5 == 4 || k == n_elems - 1) ? "\n" : "");
                }
                fprintf(fp, " </Imag Part>\n");
            }
        }
        fprintf(fp, "</%s>\n", blk_name);
    }
    fprintf(fp, "</%s>\n", sec_name);
}

static void aim_wfx_write_em_and_meta(FILE *fp, const aim_wfn *wfn)
{
    int any_eb = 0;
    for (int k = 0; k < 3; ++k) {
        if (wfn->ext_efield[k] != 0.0 || wfn->ext_bfield[k] != 0.0) any_eb = 1;
    }
    if (wfn->has_ext_field_frame || any_eb) {
        fprintf(fp, "<External Electromagnetic Fields>\n %.15e %.15e %.15e\n %.15e %.15e %.15e\n</External Electromagnetic Fields>\n",
                wfn->ext_efield[0], wfn->ext_efield[1], wfn->ext_efield[2],
                wfn->ext_bfield[0], wfn->ext_bfield[1], wfn->ext_bfield[2]);
    }
    if (wfn->em_has_gauge_origin) {
        fprintf(fp, "<Field Gauge Origin>\n %.15e %.15e %.15e\n</Field Gauge Origin>\n",
                wfn->em_gauge_origin[0], wfn->em_gauge_origin[1], wfn->em_gauge_origin[2]);
    }
    if (wfn->em_has_vec_potential) {
        fprintf(fp, "<External Vector Potential>\n %.15e %.15e %.15e\n</External Vector Potential>\n",
                wfn->em_vec_potential[0], wfn->em_vec_potential[1], wfn->em_vec_potential[2]);
    }
    if (wfn->em_london_giao) {
        fprintf(fp, "<London GIAO Flag>\n %d\n</London GIAO Flag>\n", wfn->em_london_giao ? 1 : 0);
    }
    if (wfn->has_ext_field_frame || wfn->em_time_au != 0.0 || wfn->em_time_step_index != 0) {
        fprintf(fp, "<Time Units>\n AU\n</Time Units>\n<Time Step Index>\n %d\n</Time Step Index>\n<Time>\n %.17e\n</Time>\n",
                wfn->em_time_step_index, wfn->em_time_au);
    }
    if (wfn->nuclear_vel) {
        fprintf(fp, "<Nuclear Velocities>\n");
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            fprintf(fp, " %.15e %.15e %.15e\n",
                    wfn->nuclear_vel[3 * a + 0], wfn->nuclear_vel[3 * a + 1], wfn->nuclear_vel[3 * a + 2]);
        }
        fprintf(fp, "</Nuclear Velocities>\n");
    }
    if (wfn->em_n_pulse_modes > 0 && wfn->em_pulse_modes) {
        fprintf(fp, "<Frequency Dependent Electromagnetic Fields>\n %d\n", wfn->em_n_pulse_modes);
        for (int32_t m = 0; m < wfn->em_n_pulse_modes; ++m) {
            const aim_em_pulse_mode *pm = &wfn->em_pulse_modes[m];
            fprintf(fp, "<EM Mode>\n %s %.15e %.15e %.15e %.15e %.15e\n",
                    aim_em_env_name(pm->envelope),
                    pm->omega_au, pm->damping_au, pm->t0_au, pm->duration_au, pm->phase_rad);
            fprintf(fp, " %.15e %.15e %.15e %.15e %.15e %.15e\n",
                    pm->e_re[0], pm->e_re[1], pm->e_re[2], pm->e_im[0], pm->e_im[1], pm->e_im[2]);
            fprintf(fp, " %.15e %.15e %.15e %.15e %.15e %.15e\n",
                    pm->b_re[0], pm->b_re[1], pm->b_re[2], pm->b_im[0], pm->b_im[1], pm->b_im[2]);
            fprintf(fp, " %.15e %.15e %.15e %.15e %.15e %.15e\n</EM Mode>\n",
                    pm->a_re[0], pm->a_re[1], pm->a_re[2], pm->a_im[0], pm->a_im[1], pm->a_im[2]);
        }
        fprintf(fp, "</Frequency Dependent Electromagnetic Fields>\n");
    }
    aim_wfx_write_freq_section(fp, "Frequency Response 1-RDMs", "FRDM1 Block", 0, wfn->n_freq1, wfn->freq1_blocks);
    aim_wfx_write_freq_section(fp, "Frequency Response 2-RDMs", "FRDM2 Block", 1, wfn->n_freq2, wfn->freq2_blocks);
}

int32_t aim_wfn_write_wfx3(const aim_wfn *wfn, const char *path)
{
    if (!wfn || !path) return AIM_ERR_ARG;
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL, *mo_p_im = NULL;
    int32_t n_raw = aim_unfold_raw_primitives_ex(wfn, &ctr, &typ, &lxyz, &exps, &mo_p, &mo_p_im);
    if (n_raw <= 0) return AIM_ERR_NOMEM;

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p); free(mo_p_im);
        return AIM_ERR_IO;
    }
    double z_tot = 0.0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) z_tot += wfn->atomic_Z[a];

    fprintf(fp, "<Title>\n AIM-WFX-3.0 Wavefunction\n</Title>\n");
    fprintf(fp, "<Keywords>\n GTO\n</Keywords>\n");
    fprintf(fp, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", wfn->n_atoms);
    fprintf(fp, "<Number of Primitives>\n %d\n</Number of Primitives>\n", n_raw);
    fprintf(fp, "<Number of Occupied Molecular Orbitals>\n %d\n</Number of Occupied Molecular Orbitals>\n", wfn->n_no);
    fprintf(fp, "<Net Charge>\n %.15e\n</Net Charge>\n", z_tot - wfn->nelec);
    if (fabs(wfn->nelec) < 1e9 && fabs(wfn->nelec - floor(wfn->nelec + 0.5)) <= 1e-6) {
        fprintf(fp, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)(wfn->nelec + 0.5));
    } else {
        fprintf(fp, "<Number of Electrons>\n %.12f\n</Number of Electrons>\n", wfn->nelec);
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
        fprintf(fp, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", n_alpha);
        fprintf(fp, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", n_beta);
        fprintf(fp, "<Molecular Orbital Spin Types>\n");
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            fprintf(fp, " %s\n", wfn->no_spin[im] == AIM_SPIN_ALPHA  ? "Alpha"
                                  : wfn->no_spin[im] == AIM_SPIN_BETA ? "Beta"
                                                                        : "Alpha and Beta");
        }
        fprintf(fp, "</Molecular Orbital Spin Types>\n");
    }
    fprintf(fp, "<Nuclear Charges>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) fprintf(fp, " %.15e\n", wfn->atomic_Z[a]);
    fprintf(fp, "</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        fprintf(fp, " %.15e %.15e %.15e\n",
                wfn->atom_xyz[3 * a + 0], wfn->atom_xyz[3 * a + 1], wfn->atom_xyz[3 * a + 2]);
    }
    fprintf(fp, "</Nuclear Cartesian Coordinates>\n<Primitive Centers>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d%s", ctr[i] + 1, (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Centers>\n<Primitive Types>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d%s", typ[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Types>\n<Primitive Exponents>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %.15e%s", exps[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Exponents>\n<Molecular Orbital Occupation Numbers>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) fprintf(fp, " %.15e\n", wfn->no_occ[im]);
    fprintf(fp, "</Molecular Orbital Occupation Numbers>\n<Molecular Orbital Primitive Coefficients>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) {
        fprintf(fp, "<MO Number>\n %d\n</MO Number>\n", im + 1);
        for (int32_t ip = 0; ip < n_raw; ++ip) {
            fprintf(fp, " %.15e%s", mo_p[(size_t)im * n_raw + ip], (ip % 5 == 4 || ip == n_raw - 1) ? "\n" : "");
        }
    }
    fprintf(fp, "</Molecular Orbital Primitive Coefficients>\n");
    if (mo_p_im) {
        fprintf(fp, "<Molecular Orbital Primitive Coefficients Imag>\n");
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            fprintf(fp, "<MO Number>\n %d\n</MO Number>\n", im + 1);
            for (int32_t ip = 0; ip < n_raw; ++ip) {
                fprintf(fp, " %.15e%s", mo_p_im[(size_t)im * n_raw + ip], (ip % 5 == 4 || ip == n_raw - 1) ? "\n" : "");
            }
        }
        fprintf(fp, "</Molecular Orbital Primitive Coefficients Imag>\n");
    }
    fprintf(fp, "<AIM Extended WFX Version>\n AIM-WFX-3.0  libaim\n</AIM Extended WFX Version>\n");
    fprintf(fp, "<Primitive Exponents Lx Ly Lz>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d %d %d\n", lxyz[3 * i + 0], lxyz[3 * i + 1], lxyz[3 * i + 2]);
    }
    fprintf(fp, "</Primitive Exponents Lx Ly Lz>\n");
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        fprintf(fp, "<Number of EDF Primitives>\n %d\n</Number of EDF Primitives>\n", wfn->n_edf);
        fprintf(fp, "<EDF Primitive Centers>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t best_a = 0;
            double best_d2 = 1e300;
            for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                double dx = wfn->edf_terms[i].center[0] - wfn->atom_xyz[3 * a + 0];
                double dy = wfn->edf_terms[i].center[1] - wfn->atom_xyz[3 * a + 1];
                double dz = wfn->edf_terms[i].center[2] - wfn->atom_xyz[3 * a + 2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < best_d2) { best_d2 = d2; best_a = a; }
            }
            fprintf(fp, " %d%s", best_a + 1, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Centers>\n<EDF Primitive Types>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t kt = aim_lxyz_to_keith_type(
                wfn->edf_terms[i].exp_xyz[0], wfn->edf_terms[i].exp_xyz[1], wfn->edf_terms[i].exp_xyz[2]);
            if (kt <= 0) kt = 1;
            fprintf(fp, " %d%s", kt, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Types>\n<EDF Primitive Exponents>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            fprintf(fp, " %.15e%s", wfn->edf_terms[i].alpha, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Exponents>\n<EDF Primitive Coefficients>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            fprintf(fp, " %.15e%s", wfn->edf_terms[i].coeff, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Coefficients>\n");
        fprintf(fp, "<EDF Primitive Exponents Lx Ly Lz>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            fprintf(fp, " %d %d %d\n",
                    wfn->edf_terms[i].exp_xyz[0], wfn->edf_terms[i].exp_xyz[1], wfn->edf_terms[i].exp_xyz[2]);
        }
        fprintf(fp, "</EDF Primitive Exponents Lx Ly Lz>\n");
    }
    aim_wfx_write_em_and_meta(fp, wfn);
    if (aim_pair_density_is_lost(wfn)) {
        fprintf(fp, "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n");
    }
    fprintf(fp, "<End of WFX File>\n");
    fclose(fp);
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p); free(mo_p_im);
    return AIM_OK;
}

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
    if (n_prims > AIM_MAX_SQUARE || n_mo > AIM_MAX_SQUARE) { /* the square matrices over them are indexed in 32 bits */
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
        /* Report |Tr(D_AO S_prim) - nelec| for multi-channel 2c/4c spinor expansions */
        double *S = (double *)calloc((size_t)n_prims * (size_t)n_prims, sizeof(double));
        if (S && aim_md_int1e(wfn, S, NULL, NULL) == AIM_OK) {
            double tr = 0.0;
            for (size_t k = 0; k < (size_t)n_prims * (size_t)n_prims; ++k) {
                tr += wfn->dm1_ao[k] * S[k];
            }
            *ortho_err_out = fabs(tr - wfn->nelec);
        }
        free(S);
    }
    return wfn;
}

/* -------------------------------------------------------------------------
 * Restricted (open-shell) Hartree-Fock for the geometry-only constructor
 * ------------------------------------------------------------------------- */

#define QCAVE_DIIS 8

/* Gaussian elimination with partial pivoting; returns 0 for a numerically singular system */
static int qcave_solve(int n, double *A, double *b)
{
    for (int k = 0; k < n; ++k) {
        int piv = k;
        for (int i = k + 1; i < n; ++i) {
            if (fabs(A[i * n + k]) > fabs(A[piv * n + k])) piv = i;
        }
        if (!(fabs(A[piv * n + k]) > 1e-14)) return 0;
        for (int j = 0; j < n; ++j) {
            double t = A[k * n + j]; A[k * n + j] = A[piv * n + j]; A[piv * n + j] = t;
        }
        double t = b[k]; b[k] = b[piv]; b[piv] = t;
        for (int i = k + 1; i < n; ++i) {
            double f = A[i * n + k] / A[k * n + k];
            for (int j = k; j < n; ++j) A[i * n + j] -= f * A[k * n + j];
            b[i] -= f * b[k];
        }
    }
    for (int k = n - 1; k >= 0; --k) {
        for (int j = k + 1; j < n; ++j) b[k] -= A[k * n + j] * b[j];
        b[k] /= A[k * n + k];
    }
    return 1;
}

/* out = op(A) B op(C) for square m x m matrices */
static void qcave_triple(int m, int ta, const double *A, const double *B, int tc, const double *C, double *tmp,
                         double *out)
{
    aim_dgemm(0, tc, m, m, m, 1.0, B, C, 0.0, tmp);
    aim_dgemm(ta, 0, m, m, m, 1.0, A, tmp, 0.0, out);
}

/* RHF / ROHF (Roothaan effective Fock operator) with direct J and K and DIIS. ints may be NULL for one electron.
 * C_out[nao * nao]: orbitals in columns, occupied first. e_out: electronic energy. Returns 1 only if the orbital
 * gradient fell below 1e-7 and the energy change below 1e-10. */
static int aim_geometry_scf(
    aim_ctx *ctx,
    const aim_ints *ints,
    int32_t nao,
    int32_t n_closed,
    int32_t n_open,
    const double *S,
    const double *H,
    double level_shift,
    int damped_start,
    int max_iter,
    double *C_out,
    double *e_out)
{
    size_t n = (size_t)nao, nn = n * n;
    int32_t n_occ = n_closed + n_open, n_dm = (n_open > 0) ? 2 : 1;
    double *work = (double *)calloc((size_t)(20 + 2 * QCAVE_DIIS) * nn + 2 * n, sizeof(double));
    if (!work) return 0;
    double *Us = work, *X = Us + nn, *U = X + nn, *C = U + nn, *D = C + nn, *J = D + 2 * nn, *K = J + 2 * nn;
    double *Fa = K + 2 * nn, *Fb = Fa + nn, *fa = Fb + nn, *fb = fa + nn, *Feff = fb + nn, *G = Feff + nn;
    double *T1 = G + nn, *T2 = T1 + nn, *Fx = T2 + nn, *hist_F = Fx + nn, *hist_e = hist_F + QCAVE_DIIS * nn;
    double *Fdamp = hist_e + QCAVE_DIIS * nn, *ev = Fdamp + nn, *s_ev = ev + n;
    int done = 0;

    /* canonical orthogonalisation, dropping eigenvalues below 1e-9 of the largest (Principle 6) */
    aim_dsyev(nao, S, s_ev, Us);
    double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    int m = 0;
    for (int32_t i = 0; i < nao; ++i) m += (s_ev[i] > 1e-9 * s_max);
    if (m < n_occ) goto out;
    for (int32_t i = 0, k = 0; i < nao; ++i) {
        if (!(s_ev[i] > 1e-9 * s_max)) continue;
        for (int32_t mu = 0; mu < nao; ++mu) X[(size_t)mu * m + k] = Us[(size_t)mu * n + i] / sqrt(s_ev[i]);
        ++k;
    }
    /* core-Hamiltonian guess */
    aim_dgemm(0, 0, nao, m, nao, 1.0, H, X, 0.0, T1);
    aim_dgemm(1, 0, m, m, nao, 1.0, X, T1, 0.0, Fx);
    aim_dsyev(m, Fx, ev, U);
    aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
    if (!ints) {
        *e_out = ev[0];
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int k = 0; k < m; ++k) C_out[(size_t)mu * n + k] = C[(size_t)mu * m + k];
        }
        done = 1;
        goto out;
    }

    double e_prev = 0.0;
    int n_hist = 0, next = 0;
    for (int iter = 0; iter < max_iter; ++iter) {
        aim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
        for (size_t mu = 0; mu < n; ++mu) {
            for (size_t nu = 0; nu < n; ++nu) {
                double dc = 0.0, dop = 0.0;
                for (int32_t k = 0; k < n_closed; ++k) dc += C[mu * m + k] * C[nu * m + k];
                for (int32_t k = n_closed; k < n_occ; ++k) dop += C[mu * m + k] * C[nu * m + k];
                D[mu * n + nu] = dc + dop;                       /* alpha */
                if (n_dm == 2) D[nn + mu * n + nu] = dc;         /* beta */
            }
        }
        if (aim_ints_jk(ctx, ints, n_dm, D, AIM_INTS_TAU_DEFAULT, J, K, NULL) != AIM_OK) goto out;
        const double *Db = (n_dm == 2) ? D + nn : D;
        double e = 0.0;
        for (size_t k = 0; k < nn; ++k) {
            double j_tot = (n_dm == 2) ? J[k] + J[nn + k] : 2.0 * J[k];
            Fa[k] = H[k] + j_tot - K[k];
            Fb[k] = H[k] + j_tot - ((n_dm == 2) ? K[nn + k] : K[k]);
            e += 0.5 * (D[k] * (H[k] + Fa[k]) + Db[k] * (H[k] + Fb[k]));
        }
        aim_dgemm(0, 0, nao, m, nao, 1.0, Fa, C, 0.0, T1);
        aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fa);
        aim_dgemm(0, 0, nao, m, nao, 1.0, Fb, C, 0.0, T1);
        aim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fb);
        double g_max = 0.0;
        for (int a = 0; a < m; ++a) {
            int ca = (a < n_closed) ? 0 : ((a < n_occ) ? 1 : 2);
            for (int b = 0; b < m; ++b) {
                int cb = (b < n_closed) ? 0 : ((b < n_occ) ? 1 : 2);
                double avg = 0.5 * (fa[a * m + b] + fb[a * m + b]);
                double v = avg;
                if (ca + cb == 1) v = fb[a * m + b];        /* closed-open */
                else if (ca + cb == 3) v = fa[a * m + b];   /* open-virtual */
                Feff[a * m + b] = v;
                G[a * m + b] = (ca == cb) ? 0.0 : ((ca < cb) ? v : -v);
                if (ca != cb) g_max = fmax(g_max, fabs(v));
            }
        }
        if (iter > 0 && g_max < 1e-7 && fabs(e - e_prev) < 1e-10) {
            *e_out = e;
            for (int32_t mu = 0; mu < nao; ++mu) {
                for (int k = 0; k < m; ++k) C_out[(size_t)mu * n + k] = C[(size_t)mu * m + k];
            }
            done = 1;
            goto out;
        }
        e_prev = e;
        qcave_triple(m, 0, U, Feff, 1, U, T1, Fx);
        if (damped_start && g_max > 0.1 && iter < 40 && n_hist == 0) {
            /* average with the previous operator until the gradient is small enough for extrapolation */
            if (iter > 0) {
                for (size_t k = 0; k < (size_t)m * m; ++k) Fx[k] = 0.7 * Fx[k] + 0.3 * Fdamp[k];
            }
            memcpy(Fdamp, Fx, (size_t)m * m * sizeof(double));
            memcpy(T2, Fx, (size_t)m * m * sizeof(double));
            aim_dsyev(m, T2, ev, U);
            continue;
        }
        /* DIIS in the orthonormal basis X */
        memcpy(hist_F + (size_t)next * nn, Fx, (size_t)m * m * sizeof(double));
        qcave_triple(m, 0, U, G, 1, U, T1, hist_e + (size_t)next * nn);
        next = (next + 1) % QCAVE_DIIS;
        if (n_hist < QCAVE_DIIS) ++n_hist;
        int last = (next + QCAVE_DIIS - 1) % QCAVE_DIIS;
        memcpy(Fx, hist_F + (size_t)last * nn, (size_t)m * m * sizeof(double));
        for (int used = n_hist; used >= 2; --used) {
            double B[(QCAVE_DIIS + 1) * (QCAVE_DIIS + 1)], rhs[QCAVE_DIIS + 1];
            int dim = used + 1, slot[QCAVE_DIIS];
            for (int i = 0; i < used; ++i) slot[i] = (next + QCAVE_DIIS - 1 - i) % QCAVE_DIIS;
            double scale = 0.0;
            for (int i = 0; i < used; ++i) {
                for (int j = 0; j < used; ++j) {
                    double v = 0.0;
                    for (size_t k = 0; k < (size_t)m * m; ++k) {
                        v += hist_e[(size_t)slot[i] * nn + k] * hist_e[(size_t)slot[j] * nn + k];
                    }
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
                for (size_t k = 0; k < (size_t)m * m; ++k) Fx[k] += rhs[i] * hist_F[(size_t)slot[i] * nn + k];
            }
            break;
        }
        if (level_shift > 0.0) {
            for (int a = 0; a < m; ++a) {
                for (int b = 0; b < m; ++b) {
                    double v = 0.0;
                    for (int k = n_closed; k < m; ++k) v += ((k < n_occ) ? 0.5 : 1.0) * U[a * m + k] * U[b * m + k];
                    Fx[a * m + b] += level_shift * v;
                }
            }
        }
        memcpy(T2, Fx, (size_t)m * m * sizeof(double));
        aim_dsyev(m, T2, ev, U);
    }
out:
    free(work);
    return done;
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
    if (n_atoms < 1 || !atomic_Z || !atom_xyz) return NULL;
    int32_t z_sum = 0;
    for (int32_t a = 0; a < n_atoms; ++a) z_sum += (int32_t)llround(atomic_Z[a]);
    int32_t nelec = z_sum - net_charge;
    if (nelec < 1) return NULL;
    int32_t mult = (multiplicity >= 1) ? multiplicity : ((nelec & 1) ? 2 : 1);
    int32_t n_open = mult - 1;
    if (n_open < 0 || n_open > nelec || ((nelec - n_open) & 1) != 0) {
        n_open = (nelec & 1);
    }
    int32_t n_closed = (nelec - n_open) / 2;
    int32_t n_occ = n_closed + n_open;

    /* Build compact Jensen-style tight-nucleus Spherical-Harmonic GTO basis per atom */
    int32_t max_sh = 12 * n_atoms;
    int32_t *sh_a = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_l = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_n = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    double  *exps = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    double  *cfs  = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    if (!sh_a || !sh_l || !sh_n || !exps || !cfs) {
        free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }

    int32_t n_sh = 0, ip = 0, nao = 0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        double z = atomic_Z[a];
        if (z <= 2.5) {
            /* H, He: tight Fermi-contact contracted core + 3 split valence s + 1p polarization */
            double z2 = z * z;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 3;
            exps[ip] = 260.0 * z2; cfs[ip++] = 0.0062;
            exps[ip] =  39.0 * z2; cfs[ip++] = 0.0460;
            exps[ip] =   8.8 * z2; cfs[ip++] = 0.2200;
            ++n_sh; nao += 1;
            const double val_s[3] = {2.10 * z2, 0.58 * z2, 0.165 * z2};
            for (int k = 0; k < 3; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = val_s[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 1;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
            exps[ip] = 0.85 * z2; cfs[ip++] = 1.0;
            ++n_sh; nao += 3;
        } else {
            /* Z >= 3 (Li..): tight 1s core + 2s/2p split valence + Spherical 5d polarization */
            double z2 = z * z;
            double zeff = (z > 2.0) ? (0.35 * (z - 2.0) + 0.65) : 1.0;
            double zv2 = zeff * zeff;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 4;
            exps[ip] = 180.0 * z2; cfs[ip++] = 0.0045;
            exps[ip] =  27.0 * z2; cfs[ip++] = 0.0340;
            exps[ip] =   5.8 * z2; cfs[ip++] = 0.1850;
            exps[ip] =   1.4 * z2; cfs[ip++] = 0.5600;
            ++n_sh; nao += 1;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
            exps[ip] = 0.45 * z2; cfs[ip++] = 1.0;
            ++n_sh; nao += 1;

            const double vs2[2] = {0.52 * zv2, 0.14 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = vs2[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 1;
            }
            const double vp2[2] = {1.15 * zv2, 0.26 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
                exps[ip] = vp2[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 3;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 2; sh_n[n_sh] = 1;
            exps[ip] = 0.55 * zv2; cfs[ip++] = 1.0;
            ++n_sh; nao += 5;
        }
    }

    double dummy_occ[1] = {1.0};
    double *dummy_C = (double *)calloc((size_t)nao, sizeof(double));
    dummy_C[0] = 1.0;
    aim_wfn *seed = aim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 1, dummy_occ, dummy_C);
    free(dummy_C);
    if (!seed || n_occ > nao) {
        aim_wfn_destroy(seed);
        free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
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
            if (r > 1e-12) v_nn += atomic_Z[a] * atomic_Z[b] / r;
        }
    }

    double e_scf = 0.0;
    int converged = 0;
    if (S && H && V && C_orb && aim_md_int1e(seed, S, H, V) == AIM_OK) {
        for (size_t k = 0; k < nn; ++k) H[k] += V[k];
        aim_ints *ints = (nelec >= 2) ? aim_ints_create(seed) : NULL;
        if (nelec < 2 || ints) {
            /* Hartree-Fock has several stationary points: DIIS is started both from damped iterations and
             * directly, and the lowest converged energy is kept; level shifts only if neither converges */
            static const double shift[4] = {0.0, 0.0, 0.3, 1.0};
            static const int damped[4] = {1, 0, 1, 1};
            static const int max_iter[4] = {120, 60, 200, 400};
            double *C_try = (double *)malloc(nn * sizeof(double));
            for (int attempt = 0; C_try && attempt < 4 && !(converged && (attempt >= 2 || !ints)); ++attempt) {
                double e_try = 0.0;
                if (!aim_geometry_scf(ctx, ints, nao, n_closed, n_open, S, H, shift[attempt], damped[attempt],
                                       max_iter[attempt], C_try, &e_try)) {
                    continue;
                }
                if (!converged || e_try < e_scf - 1e-9) {
                    e_scf = e_try;
                    memcpy(C_orb, C_try, nn * sizeof(double));
                }
                converged = 1;
            }
            free(C_try);
        }
        aim_ints_destroy(ints);
    }
    free(S); free(H); free(V);
    if (!converged) {
        aim_wfn_destroy(seed);
        free(C_orb); free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }
    e_scf += v_nn;

    double *occ_out = (double *)calloc((size_t)n_occ, sizeof(double));
    double *no_C    = (double *)calloc((size_t)(n_occ * nao), sizeof(double));
    for (int32_t k = 0; k < n_occ; ++k) {
        occ_out[k] = (k < n_closed) ? 2.0 : 1.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            no_C[k * nao + mu] = C_orb[mu * nao + k];
        }
    }
    aim_wfn *res = aim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, 0, 1, n_occ, occ_out, no_C);
    if (res && nelec >= 2) {
        if (n_open > 0) {
            /* high-spin restricted open shell: every singly occupied orbital is alpha */
            res->no_spin = (uint8_t *)calloc((size_t)n_occ, sizeof(uint8_t));
            for (int32_t k = n_closed; res->no_spin && k < n_occ; ++k) res->no_spin[k] = AIM_SPIN_ALPHA;
        }
        res->pair_unavailable = 1;
        if (n_open > 0 && !res->no_spin) aim_wfn_mark_pair_unavailable(res);
        else (void)aim_wfn_set_rhf_exchange_cumulant(res);
    }
    if (scf_energy_out) *scf_energy_out = e_scf;

    aim_wfn_destroy(seed);
    free(occ_out); free(no_C); free(C_orb);
    free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
    return res;
}


