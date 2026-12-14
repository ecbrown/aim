/*
 * aim_wfn_core.c — Solid Harmonics (s..i), GTO / Raw-Primitive Constructors & Cumulant States
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* -------------------------------------------------------------------------
 * 3. General Solid-Harmonic / Cartesian Polynomial Builder (l = 0..6, s..i)
 * ------------------------------------------------------------------------- */

typedef struct aim_sh_poly {
    int32_t n_terms;
    double  c[28];
    int32_t lx[28];
    int32_t ly[28];
    int32_t lz[28];
} aim_sh_poly;

static double aim_fact_int(int n)
{
    double f = 1.0;
    for (int k = 2; k <= n; ++k) f *= (double)k;
    return f;
}

static double aim_binom_int(int n, int k)
{
    if (k < 0 || k > n) return 0.0;
    return aim_fact_int(n) / (aim_fact_int(k) * aim_fact_int(n - k));
}

/* Exact unit-self-overlap Maxwell-Hobson / Schlegel-Frisch real solid harmonics for l = 0..6 */
static int aim_build_shell_polys(int32_t l, int32_t cart, aim_sh_poly *out_polys)
{
    double df_l = aim_dfact_odd(2 * l - 1);
    if (cart == 1) {
        int idx = 0;
        for (int ix = l; ix >= 0; --ix) {
            for (int iy = l - ix; iy >= 0; --iy) {
                int iz = l - ix - iy;
                double denom = aim_dfact_odd(2 * ix - 1)
                             * aim_dfact_odd(2 * iy - 1)
                             * aim_dfact_odd(2 * iz - 1);
                out_polys[idx].n_terms = 1;
                out_polys[idx].c[0] = sqrt(df_l / denom);
                out_polys[idx].lx[0] = ix;
                out_polys[idx].ly[0] = iy;
                out_polys[idx].lz[0] = iz;
                ++idx;
            }
        }
        return idx;
    }

    if (l == 1) {
        /* Standard QC / PySCF p-shell order: (x, y, z) */
        out_polys[0] = (aim_sh_poly){1, {1.0}, {1}, {0}, {0}};
        out_polys[1] = (aim_sh_poly){1, {1.0}, {0}, {1}, {0}};
        out_polys[2] = (aim_sh_poly){1, {1.0}, {0}, {0}, {1}};
        return 3;
    }

    /* General m = -l .. +l real solid harmonics normalized analytically by Gaussian self-overlap */
    int n_out = 0;
    for (int m = -l; m <= l; ++m) {
        int ma = (m < 0) ? -m : m;
        aim_sh_poly poly;
        memset(&poly, 0, sizeof(poly));

        for (int k = 0; k <= (l - ma) / 2; ++k) {
            int z_pow0 = l - ma - 2 * k;
            double c_leg = (((k & 1) != 0) ? -1.0 : 1.0)
                         * aim_fact_int(2 * l - 2 * k)
                         / (pow(2.0, (double)l) * aim_fact_int(k)
                            * aim_fact_int(l - k) * aim_fact_int(z_pow0));
            /* Expand r^(2k) = (x^2 + y^2 + z^2)^k */
            for (int a = 0; a <= k; ++a) {
                for (int b = 0; b <= k - a; ++b) {
                    int c = k - a - b;
                    double c_r2 = aim_fact_int(k)
                                / (aim_fact_int(a) * aim_fact_int(b) * aim_fact_int(c));
                    /* Expand Re/Im of (x + i y)^ma */
                    for (int q = (m < 0 ? 1 : 0); q <= ma; q += 2) {
                        int half_q = (m < 0) ? ((q - 1) / 2) : (q / 2);
                        double sgn_q = ((half_q & 1) != 0) ? -1.0 : 1.0;
                        double coeff = c_leg * c_r2 * sgn_q * aim_binom_int(ma, q);
                        int ex = 2 * a + (ma - q);
                        int ey = 2 * b + q;
                        int ez = 2 * c + z_pow0;
                        int found = -1;
                        for (int it = 0; it < poly.n_terms; ++it) {
                            if (poly.lx[it] == ex && poly.ly[it] == ey && poly.lz[it] == ez) {
                                found = it;
                                break;
                            }
                        }
                        if (found >= 0) {
                            poly.c[found] += coeff;
                        } else if (poly.n_terms < 28) {
                            int id = poly.n_terms++;
                            poly.c[id] = coeff;
                            poly.lx[id] = ex;
                            poly.ly[id] = ey;
                            poly.lz[id] = ez;
                        }
                    }
                }
            }
        }

        /* Compact nonzero terms and normalize to unit primitive self-overlap */
        aim_sh_poly clean;
        memset(&clean, 0, sizeof(clean));
        for (int it = 0; it < poly.n_terms; ++it) {
            if (fabs(poly.c[it]) > 1e-15) {
                int id = clean.n_terms++;
                clean.c[id] = poly.c[it];
                clean.lx[id] = poly.lx[it];
                clean.ly[id] = poly.ly[it];
                clean.lz[id] = poly.lz[it];
            }
        }
        double norm2 = 0.0;
        for (int i = 0; i < clean.n_terms; ++i) {
            for (int j = 0; j < clean.n_terms; ++j) {
                int sx = clean.lx[i] + clean.lx[j];
                int sy = clean.ly[i] + clean.ly[j];
                int sz = clean.lz[i] + clean.lz[j];
                if (((sx & 1) == 0) && ((sy & 1) == 0) && ((sz & 1) == 0)) {
                    norm2 += clean.c[i] * clean.c[j]
                           * (aim_dfact_odd(sx - 1) * aim_dfact_odd(sy - 1) * aim_dfact_odd(sz - 1))
                           / df_l;
                }
            }
        }
        double inv_norm = (norm2 > 0.0) ? (1.0 / sqrt(norm2)) : 1.0;
        for (int i = 0; i < clean.n_terms; ++i) {
            clean.c[i] *= inv_norm;
        }
        out_polys[n_out++] = clean;
    }
    return n_out;
}

AIM_INTERNAL int32_t aim_wfn_rebuild_hermite(aim_wfn *wfn)
{
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    wfn->hcenters = NULL;
    wfn->herm_coeffs = NULL;
    wfn->n_hcenters = 0;

    int32_t n_tot_modes = 1 + wfn->n_xc_modes;
    int32_t nao = wfn->nao;
    /* the constructors and setters refuse density on functions above the bound; this keeps the tables in range */
    if (wfn->dm1_ao && aim_matrix_above_density_l(wfn, wfn->dm1_ao)) return AIM_ERR_UNSUPPORTED;
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        if (aim_matrix_above_density_l(wfn, wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao)) {
            return AIM_ERR_UNSUPPORTED;
        }
    }
    int32_t cap = 64;
    aim_hermite_ctr *ctrs = (aim_hermite_ctr *)calloc((size_t)cap, sizeof(aim_hermite_ctr));
    if (!ctrs) return AIM_ERR_NOMEM;
    int32_t n_ctrs = 0;

    int32_t n_terms_all = wfn->ao_term_off[nao];
    for (int32_t ia = 0; ia < n_terms_all; ++ia) {
        const aim_prim_term *ta = &wfn->terms[ia];
        int la_tot = ta->exp_xyz[0] + ta->exp_xyz[1] + ta->exp_xyz[2];
        if (la_tot > AIM_MAX_ANGULAR_MOMENTUM) continue; /* carries no density: only the integral engine sees it */
        for (int32_t ib = ia; ib < n_terms_all; ++ib) {
            const aim_prim_term *tb = &wfn->terms[ib];
            if (tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2] > AIM_MAX_ANGULAR_MOMENTUM) continue;
            double p = ta->alpha + tb->alpha;
            double mu = (ta->alpha * tb->alpha) / p;
            double dx = ta->center[0] - tb->center[0];
            double dy = ta->center[1] - tb->center[1];
            double dz = ta->center[2] - tb->center[2];
            double kab = exp(-mu * (dx * dx + dy * dy + dz * dz));
            if (kab < 1e-16) continue;
            double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
            double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
            double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;
            int l_pair = la_tot + tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2];

            int32_t found = -1;
            for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                if (fabs(ctrs[ic].p - p) <= 1e-10 * (1.0 + p) &&
                    fabs(ctrs[ic].P[0] - Px) <= 1e-11 &&
                    fabs(ctrs[ic].P[1] - Py) <= 1e-11 &&
                    fabs(ctrs[ic].P[2] - Pz) <= 1e-11) {
                    found = ic;
                    break;
                }
            }
            if (found >= 0) {
                if (l_pair > ctrs[found].L_max) ctrs[found].L_max = l_pair;
            } else {
                if (n_ctrs == cap) {
                    cap *= 2;
                    aim_hermite_ctr *nc = (aim_hermite_ctr *)realloc(ctrs, (size_t)cap * sizeof(aim_hermite_ctr));
                    if (!nc) { free(ctrs); return AIM_ERR_NOMEM; }
                    ctrs = nc;
                }
                ctrs[n_ctrs].P[0] = Px;
                ctrs[n_ctrs].P[1] = Py;
                ctrs[n_ctrs].P[2] = Pz;
                ctrs[n_ctrs].p = p;
                ctrs[n_ctrs].L_max = l_pair;
                ++n_ctrs;
            }
        }
    }

    aim_int total_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        int Lc = ctrs[ic].L_max;
        ctrs[ic].n_tuv = ((Lc + 1) * (Lc + 2) * (Lc + 3)) / 6;
        ctrs[ic].coeff_off = total_tuv * (aim_int)n_tot_modes;
        total_tuv += ctrs[ic].n_tuv;
    }

    double *hcoeffs = (double *)calloc((size_t)(total_tuv * (aim_int)n_tot_modes + 1), sizeof(double));
    double *mvals = (double *)calloc((size_t)n_tot_modes, sizeof(double));
    if (!hcoeffs || !mvals) {
        free(ctrs); free(hcoeffs); free(mvals);
        return AIM_ERR_NOMEM;
    }

    double Ex[7][7][14], Ey[7][7][14], Ez[7][7][14];
    for (int32_t mu_ao = 0; mu_ao < nao; ++mu_ao) {
        for (int32_t nu_ao = mu_ao; nu_ao < nao; ++nu_ao) {
            double sym = (mu_ao == nu_ao) ? 1.0 : 2.0;
            mvals[0] = sym * 0.5 * (wfn->dm1_ao[mu_ao * nao + nu_ao] + wfn->dm1_ao[nu_ao * nao + mu_ao]);
            int any_nz = (fabs(mvals[0]) > 1e-16);
            for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)(nao * nao);
                mvals[1 + im] = sym * 0.5 * (M[mu_ao * nao + nu_ao] + M[nu_ao * nao + mu_ao]);
                if (fabs(mvals[1 + im]) > 1e-16) any_nz = 1;
            }
            if (!any_nz) continue;

            for (int32_t ia = wfn->ao_term_off[mu_ao]; ia < wfn->ao_term_off[mu_ao + 1]; ++ia) {
                const aim_prim_term *ta = &wfn->terms[ia];
                for (int32_t ib = wfn->ao_term_off[nu_ao]; ib < wfn->ao_term_off[nu_ao + 1]; ++ib) {
                    const aim_prim_term *tb = &wfn->terms[ib];
                    double p = ta->alpha + tb->alpha;
                    double mu_red = (ta->alpha * tb->alpha) / p;
                    double dx = ta->center[0] - tb->center[0];
                    double dy = ta->center[1] - tb->center[1];
                    double dz = ta->center[2] - tb->center[2];
                    double kab = exp(-mu_red * (dx * dx + dy * dy + dz * dz));
                    if (kab < 1e-16) continue;
                    double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
                    double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
                    double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;

                    int32_t ic_match = -1;
                    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                        if (fabs(ctrs[ic].p - p) <= 1e-10 * (1.0 + p) &&
                            fabs(ctrs[ic].P[0] - Px) <= 1e-11 &&
                            fabs(ctrs[ic].P[1] - Py) <= 1e-11 &&
                            fabs(ctrs[ic].P[2] - Pz) <= 1e-11) {
                            ic_match = ic;
                            break;
                        }
                    }
                    if (ic_match < 0) continue;

                    int lxa = ta->exp_xyz[0], lya = ta->exp_xyz[1], lza = ta->exp_xyz[2];
                    int lxb = tb->exp_xyz[0], lyb = tb->exp_xyz[1], lzb = tb->exp_xyz[2];
                    if (lxa + lya + lza > AIM_MAX_ANGULAR_MOMENTUM || lxb + lyb + lzb > AIM_MAX_ANGULAR_MOMENTUM) {
                        continue;
                    }
                    aim_md_1d_gen(lxa, lxb, p, Px - ta->center[0], Px - tb->center[0], 1.0, Ex);
                    aim_md_1d_gen(lya, lyb, p, Py - ta->center[1], Py - tb->center[1], 1.0, Ey);
                    aim_md_1d_gen(lza, lzb, p, Pz - ta->center[2], Pz - tb->center[2], kab, Ez);

                    double w_ab = ta->weight * tb->weight;
                    double *dst_base = hcoeffs + ctrs[ic_match].coeff_off;
                    for (int t = 0; t <= lxa + lxb; ++t) {
                        double vx = Ex[lxa][lxb][t];
                        if (vx == 0.0) continue;
                        for (int u = 0; u <= lya + lyb; ++u) {
                            double vxy = vx * Ey[lya][lyb][u];
                            if (vxy == 0.0) continue;
                            for (int v = 0; v <= lza + lzb; ++v) {
                                double prod = w_ab * vxy * Ez[lza][lzb][v];
                                if (prod == 0.0) continue;
                                int id0 = aim_tuv_idx(t, u, v);
                                double *row = dst_base + (aim_int)id0 * n_tot_modes;
                                for (int32_t im = 0; im < n_tot_modes; ++im) {
                                    row[im] += mvals[im] * prod;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    free(mvals);

    /* Prune empty Hermite centers and trim each L_max to its actual populated shell. */
    int32_t dst_ctr = 0;
    aim_int kept_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        const double *hc = hcoeffs + ctrs[ic].coeff_off;
        int best_L = -1;
        for (int L = ctrs[ic].L_max; L >= 0; --L) {
            int i0 = (L * (L + 1) * (L + 2)) / 6;
            int i1 = ((L + 1) * (L + 2) * (L + 3)) / 6;
            int nz = 0;
            for (int id0 = i0; id0 < i1 && !nz; ++id0) {
                const double *row = hc + (aim_int)id0 * n_tot_modes;
                for (int32_t im = 0; im < n_tot_modes; ++im) {
                    if (fabs(row[im]) > 1e-18) { nz = 1; break; }
                }
            }
            if (nz) { best_L = L; break; }
        }
        if (best_L < 0) continue;
        int32_t ntuv = ((best_L + 1) * (best_L + 2) * (best_L + 3)) / 6;
        aim_int new_off = kept_tuv * (aim_int)n_tot_modes;
        if (new_off != ctrs[ic].coeff_off) {
            memmove(hcoeffs + new_off, hc, (size_t)ntuv * (size_t)n_tot_modes * sizeof(double));
        }
        ctrs[dst_ctr] = ctrs[ic];
        ctrs[dst_ctr].L_max = best_L;
        ctrs[dst_ctr].n_tuv = ntuv;
        ctrs[dst_ctr].coeff_off = new_off;
        kept_tuv += ntuv;
        ++dst_ctr;
    }
    if (dst_ctr > 0 && dst_ctr < n_ctrs) {
        aim_hermite_ctr *shrunk = (aim_hermite_ctr *)realloc(ctrs, (size_t)dst_ctr * sizeof(aim_hermite_ctr));
        if (shrunk) ctrs = shrunk;
    }
    if (kept_tuv < total_tuv) {
        double *hc_shrunk = (double *)realloc(hcoeffs, (size_t)(kept_tuv * (aim_int)n_tot_modes + 1) * sizeof(double));
        if (hc_shrunk) hcoeffs = hc_shrunk;
    }

    wfn->n_hcenters = dst_ctr;
    wfn->hcenters = ctrs;
    wfn->herm_coeffs = hcoeffs;
    wfn->herm_dirty = 0;
    aim_wfn_detect_mirror_planes(wfn);
    return AIM_OK;
}

aim_wfn *aim_wfn_create_gto(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_shells,
    const int32_t *shell_atom,
    const int32_t *shell_l,
    const int32_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int32_t cart,
    int32_t coeffs_are_norm,
    int32_t n_no,
    const double *no_occ,
    const double *no_C)
{
    if (n_atoms <= 0 || !atomic_Z || !atom_xyz || n_shells <= 0 || !shell_atom ||
        !shell_l || !shell_nprim || !prim_exponents || !prim_coeffs ||
        (cart != 0 && cart != 1) || n_no <= 0 || !no_occ || !no_C) {
        return NULL;
    }
    if (n_no > AIM_MAX_SQUARE) return NULL; /* the matrices over orbitals and AOs are indexed in 32 bits */
    if (!aim_all_finite(atomic_Z, (size_t)n_atoms) || !aim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        !aim_all_finite(no_occ, (size_t)n_no)) {
        return NULL;
    }

    int32_t nao = 0;
    int32_t total_terms = 0;
    size_t n_prim_all = 0;
    aim_sh_poly polys[28];
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        if (l < 0 || l > AIM_MAX_ANGULAR_MOMENTUM || np <= 0 ||
            shell_atom[is] < 0 || shell_atom[is] >= n_atoms) {
            return NULL;
        }
        int nc = aim_build_shell_polys(l, cart, polys);
        nao += nc;
        if (nao > AIM_MAX_SQUARE) return NULL;
        int64_t shell_terms = 0;
        for (int k = 0; k < nc; ++k) {
            shell_terms += (int64_t)np * polys[k].n_terms;
        }
        if (shell_terms > INT32_MAX - (int64_t)total_terms) return NULL;
        total_terms += (int32_t)shell_terms;
        if (!aim_alphas_ok(prim_exponents + n_prim_all, (size_t)np) ||
            !aim_all_finite(prim_coeffs + n_prim_all, (size_t)np)) {
            return NULL;
        }
        n_prim_all += (size_t)np;
    }
    if (!aim_all_finite(no_C, (size_t)n_no * (size_t)nao)) return NULL;

    aim_wfn *wfn = (aim_wfn *)calloc(1, sizeof(aim_wfn));
    if (!wfn) return NULL;
    wfn->n_atoms = n_atoms;
    wfn->cart = cart;
    wfn->nao = nao;
    wfn->n_no = n_no;
    wfn->c_light = AIM_C_AU;
    wfn->atomic_Z = (double *)malloc((size_t)n_atoms * sizeof(double));
    wfn->atom_xyz = (double *)malloc((size_t)(n_atoms * 3) * sizeof(double));
    wfn->ao_term_off = (int32_t *)malloc((size_t)(nao + 1) * sizeof(int32_t));
    wfn->terms = (aim_prim_term *)malloc((size_t)total_terms * sizeof(aim_prim_term));
    wfn->no_occ = (double *)malloc((size_t)n_no * sizeof(double));
    wfn->no_C = (double *)malloc((size_t)(n_no * nao) * sizeof(double));
    wfn->dm1_ao = (double *)calloc((size_t)(nao * nao), sizeof(double));

    if (!wfn->atomic_Z || !wfn->atom_xyz || !wfn->ao_term_off || !wfn->terms ||
        !wfn->no_occ || !wfn->no_C || !wfn->dm1_ao) {
        aim_wfn_destroy(wfn);
        return NULL;
    }

    memcpy(wfn->atomic_Z, atomic_Z, (size_t)n_atoms * sizeof(double));
    memcpy(wfn->atom_xyz, atom_xyz, (size_t)(n_atoms * 3) * sizeof(double));
    memcpy(wfn->no_occ, no_occ, (size_t)n_no * sizeof(double));
    memcpy(wfn->no_C, no_C, (size_t)(n_no * nao) * sizeof(double));

    double nelec = 0.0;
    for (int32_t i = 0; i < n_no; ++i) nelec += no_occ[i];
    wfn->nelec = nelec;

    int32_t ao_cur = 0, term_cur = 0, prim_cur = 0;
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t a_idx = shell_atom[is];
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        int nc = aim_build_shell_polys(l, cart, polys);
        double df_l = aim_dfact_odd(2 * l - 1);

        for (int k = 0; k < nc; ++k) {
            wfn->ao_term_off[ao_cur] = term_cur;
            for (int32_t ip = 0; ip < np; ++ip) {
                double al = prim_exponents[prim_cur + ip];
                double cf = prim_coeffs[prim_cur + ip];
                double rad_norm = coeffs_are_norm
                    ? pow(2.0 * al / AIM_PI, 0.75) * sqrt(pow(4.0 * al, (double)l) / df_l)
                    : 1.0;
                for (int it = 0; it < polys[k].n_terms; ++it) {
                    aim_prim_term *trm = &wfn->terms[term_cur++];
                    trm->center[0] = atom_xyz[3 * a_idx + 0];
                    trm->center[1] = atom_xyz[3 * a_idx + 1];
                    trm->center[2] = atom_xyz[3 * a_idx + 2];
                    trm->alpha = al;
                    trm->weight = cf * rad_norm * polys[k].c[it];
                    trm->exp_xyz[0] = polys[k].lx[it];
                    trm->exp_xyz[1] = polys[k].ly[it];
                    trm->exp_xyz[2] = polys[k].lz[it];
                }
            }
            ++ao_cur;
        }
        prim_cur += np;
    }
    wfn->ao_term_off[nao] = term_cur;

    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            double s = 0.0;
            for (int32_t i = 0; i < n_no; ++i) {
                s += no_occ[i] * no_C[i * nao + mu] * no_C[i * nao + nu];
            }
            wfn->dm1_ao[mu * nao + nu] = s;
        }
    }

    if (fabs(nelec - 1.0) < 1e-12) {
        aim_wfn_set_1e_exact_cumulant(wfn);
    } else {
        aim_wfn_rebuild_hermite(wfn);
    }
    return wfn;
}

static void aim_wfn_clear_det_exchange(aim_wfn *wfn)
{
    if (!wfn) return;
    free(wfn->xc_det_mode_a);
    free(wfn->xc_det_mode_b);
    free(wfn->xc_r1_vecs);
    free(wfn->xc_r1_mode_a);
    free(wfn->xc_r1_mode_b);
    wfn->xc_det_mode_a = NULL;
    wfn->xc_det_mode_b = NULL;
    wfn->xc_is_det_exchange = 0;
    wfn->n_xc_r1_vecs = 0;
    wfn->xc_r1_vecs = NULL;
    wfn->xc_r1_mode_a = NULL;
    wfn->xc_r1_mode_b = NULL;
}

int32_t aim_wfn_set_cumulant_modes(
    aim_wfn *wfn, int32_t n_modes, const double *mode_lambdas, const double *mode_ao_mats)
{
    if (!wfn || n_modes < 0 || (n_modes > 0 && (!mode_lambdas || !mode_ao_mats))) {
        return AIM_ERR_ARG;
    }
    if (n_modes > 0 && (!aim_all_finite(mode_lambdas, (size_t)n_modes) ||
                        !aim_all_finite(mode_ao_mats, (size_t)n_modes * (size_t)wfn->nao * (size_t)wfn->nao))) {
        return AIM_ERR_ARG;
    }
    for (int32_t im = 0; im < n_modes; ++im) { /* refused before anything changes */
        if (aim_matrix_above_density_l(wfn, mode_ao_mats + (size_t)im * (size_t)wfn->nao * (size_t)wfn->nao)) {
            return AIM_ERR_UNSUPPORTED;
        }
    }
    aim_wfn_clear_det_exchange(wfn);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->n_xc_modes = n_modes;
    if (n_modes > 0) {
        size_t n2 = (size_t)wfn->nao * (size_t)wfn->nao;
        wfn->xc_lambdas = (double *)malloc((size_t)n_modes * sizeof(double));
        wfn->xc_ao_mats = (double *)malloc((size_t)n_modes * n2 * sizeof(double));
        if (!wfn->xc_lambdas || !wfn->xc_ao_mats) {
            wfn->n_xc_modes = 0;
            aim_wfn_mark_pair_unavailable(wfn);
            return AIM_ERR_NOMEM;
        }
        memcpy(wfn->xc_lambdas, mode_lambdas, (size_t)n_modes * sizeof(double));
        memcpy(wfn->xc_ao_mats, mode_ao_mats, (size_t)n_modes * n2 * sizeof(double));
    }
    int32_t rc = aim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = (rc != AIM_OK);
    return rc;
}

AIM_INTERNAL void aim_wfn_mark_pair_unavailable(aim_wfn *wfn)
{
    aim_wfn_clear_det_exchange(wfn);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->n_xc_modes = 0;
    wfn->xc_tier = AIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    (void)aim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = 1;
}

/* A setter that cannot deliver leaves a handle with an exact 2-RDM as it was, and any other one unavailable */
static int32_t aim_setter_failed(aim_wfn *wfn, int32_t rc)
{
    if (!(wfn->xc_tier == AIM_XC_EXACT_2RDM && !wfn->pair_unavailable)) aim_wfn_mark_pair_unavailable(wfn);
    return rc;
}

/* Alpha and beta occupations of orbital i in the determinant: returns 0 if the occupation is not that of one */
static int aim_det_spin_occ(const aim_wfn *wfn, int32_t i, int *na, int *nb)
{
    double occ = wfn->no_occ[i];
    int spin = wfn->no_spin ? wfn->no_spin[i] : AIM_SPIN_ANY;
    *na = 0;
    *nb = 0;
    if (fabs(occ) <= AIM_OCC_TOL) return 1;
    if (fabs(occ - 2.0) <= AIM_OCC_TOL && spin == AIM_SPIN_ANY) {
        *na = *nb = 1;
        return 1;
    }
    if (fabs(occ - 1.0) <= AIM_OCC_TOL) {
        if (spin == AIM_SPIN_BETA) *nb = 1;
        else *na = 1;
        return 1;
    }
    return 0;
}

int32_t aim_wfn_set_1e_exact_cumulant(aim_wfn *wfn)
{
    if (!wfn) return AIM_ERR_ARG;
    if (!(wfn->nelec <= 1.0 + 1e-6)) return AIM_ERR_UNSUPPORTED; /* it would cancel all electron repulsion */
    wfn->xc_tier = AIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    double lam = -1.0;
    return aim_wfn_set_cumulant_modes(wfn, 1, &lam, wfn->dm1_ao);
}

int32_t aim_wfn_set_rhf_exchange_cumulant(aim_wfn *wfn)
{
    if (!wfn) return AIM_ERR_ARG;
    if (wfn->no_exchange) return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
    /* a determinant needs integer occupations and known relative spins of its singly occupied orbitals */
    int32_t n_occ = 0, n_single_any = 0, n_labelled = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        if (!aim_det_spin_occ(wfn, i, &na, &nb)) {
            return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
        }
        if (na + nb == 0) continue;
        ++n_occ;
        if (wfn->no_spin && wfn->no_spin[i] != AIM_SPIN_ANY) ++n_labelled;
        else if (na + nb == 1) ++n_single_any;
    }
    if (n_single_any > 1 || (n_single_any == 1 && n_labelled > 0)) {
        return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
    }
    if (n_occ <= 0) {
        wfn->xc_tier = AIM_XC_HF_EXCHANGE;
        wfn->xc_trunc_residual = 0.0;
        return aim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }
    size_t max_modes = wfn->mo_C_im ? ((size_t)n_occ * (size_t)n_occ) : ((size_t)n_occ * ((size_t)n_occ + 1) / 2);
    size_t nao = (size_t)wfn->nao;
    double *lams = (double *)calloc(max_modes, sizeof(double));
    double *mats = (double *)calloc(max_modes * nao * nao, sizeof(double));
    int32_t *occ_ids = (int32_t *)malloc((size_t)n_occ * sizeof(int32_t));
    int32_t *mode_a = (int32_t *)malloc(max_modes * sizeof(int32_t));
    int32_t *mode_b = (int32_t *)malloc(max_modes * sizeof(int32_t));
    if (!lams || !mats || !occ_ids || !mode_a || !mode_b) {
        free(lams); free(mats); free(occ_ids); free(mode_a); free(mode_b);
        return aim_setter_failed(wfn, AIM_ERR_NOMEM);
    }
    int32_t k = 0, m_idx = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        aim_det_spin_occ(wfn, i, &na, &nb);
        if (na + nb > 0) occ_ids[k++] = i;
    }
    for (int32_t a = 0; a < n_occ; ++a) {
        int32_t ia = occ_ids[a];
        int na_a, nb_a;
        aim_det_spin_occ(wfn, ia, &na_a, &nb_a);
        for (int32_t b = a; b < n_occ; ++b) {
            int32_t ib = occ_ids[b];
            int na_b, nb_b;
            aim_det_spin_occ(wfn, ib, &na_b, &nb_b);
            int shared = na_a * na_b + nb_a * nb_b; /* spin channels holding both orbitals */
            if (shared == 0) continue;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            const double *cr_a = wfn->no_C + (size_t)ia * nao;
            const double *cr_b = wfn->no_C + (size_t)ib * nao;
            const double *ci_a = wfn->mo_C_im ? wfn->mo_C_im + (size_t)ia * nao : NULL;
            const double *ci_b = wfn->mo_C_im ? wfn->mo_C_im + (size_t)ib * nao : NULL;
            mode_a[m_idx] = ia;
            mode_b[m_idx] = ib;
            lams[m_idx] = -(double)shared;
            double *M = mats + (size_t)m_idx * nao * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    double v = cr_a[mu] * cr_b[nu] + cr_b[mu] * cr_a[nu];
                    if (ci_a && ci_b) v += ci_a[mu] * ci_b[nu] + ci_b[mu] * ci_a[nu];
                    M[mu * nao + nu] = 0.5 * fac * v;
                }
            }
            ++m_idx;
            if (ci_a && ci_b && a < b) {
                mode_a[m_idx] = -1;
                mode_b[m_idx] = -1;
                lams[m_idx] = -(double)shared;
                double *Mim = mats + (size_t)m_idx * nao * nao;
                for (size_t mu = 0; mu < nao; ++mu) {
                    for (size_t nu = 0; nu < nao; ++nu) {
                        Mim[mu * nao + nu] = 0.5 * fac * (
                            cr_a[mu] * ci_b[nu] + ci_b[mu] * cr_a[nu] -
                            ci_a[mu] * cr_b[nu] - cr_b[mu] * ci_a[nu]);
                    }
                }
                ++m_idx;
            }
        }
    }
    free(occ_ids);
    wfn->xc_tier = AIM_XC_HF_EXCHANGE;
    wfn->xc_trunc_residual = 0.0;
    int32_t rc = aim_wfn_set_cumulant_modes(wfn, m_idx, lams, mats);
    if (rc == AIM_OK && m_idx > 0) {
        wfn->xc_is_det_exchange = 1;
        wfn->xc_det_mode_a = mode_a;
        wfn->xc_det_mode_b = mode_b;
    } else {
        free(mode_a);
        free(mode_b);
        if (rc != AIM_OK) aim_wfn_mark_pair_unavailable(wfn);
    }
    free(lams);
    free(mats);
    return rc;
}

/* Finite matrices, usable indices, a 2-RDM trace of N_act (N_act - 1) (or half) and the electron count of the handle */
static int32_t aim_check_active_2rdm(const aim_wfn *wfn, int32_t n_inact, const int32_t *inact_mo_idx,
                                       int32_t n_act, const int32_t *act_mo_idx, int has_ref,
                                       const double *rdm1_act, const double *rdm2_act_chem)
{
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (p < 0 || (!has_ref && p >= wfn->n_no)) return AIM_ERR_RANGE;
    }
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    double n_e = 0.0, tr2 = 0.0;
    for (size_t k = 0; k < na * na; ++k) {
        if (!isfinite(rdm1_act[k])) return AIM_ERR_UNSUPPORTED;
    }
    for (size_t k = 0; k < n4; ++k) {
        if (!isfinite(rdm2_act_chem[k])) return AIM_ERR_UNSUPPORTED;
    }
    for (size_t u = 0; u < na; ++u) {
        n_e += rdm1_act[u * na + u];
        for (size_t x = 0; x < na; ++x) tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
    }
    if (n_act > 0) {
        double target = n_e * (n_e - 1.0), tol = AIM_RDM2_TRACE_TOL * fmax(1.0, fabs(target));
        if (!(fabs(tr2 - target) <= tol || fabs(2.0 * tr2 - target) <= tol)) return AIM_ERR_UNSUPPORTED;
    }
    if (!(fabs(2.0 * (double)n_inact + n_e - wfn->nelec) <= AIM_NELEC_TOL)) return AIM_ERR_UNSUPPORTED;
    return AIM_OK;
}

int32_t aim_wfn_set_active_2rdm(
    aim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem)
{
    if (!wfn || n_inact < 0 || n_act < 0 || (n_act > 0 && (!rdm1_act || !rdm2_act_chem))) {
        return AIM_ERR_ARG;
    }
    int32_t bad = aim_check_active_2rdm(wfn, n_inact, inact_mo_idx, n_act, act_mo_idx, ref_mo_C != NULL,
                                          rdm1_act, rdm2_act_chem);
    if (bad != AIM_OK) return aim_setter_failed(wfn, bad);
    const double *C_mo = ref_mo_C ? ref_mo_C : wfn->no_C;
    size_t nao = (size_t)wfn->nao;
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (!aim_all_finite(C_mo + (size_t)p * nao, nao) || aim_vector_above_density_l(wfn, C_mo + (size_t)p * nao)) {
            return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
        }
    }
    wfn->xc_tier = AIM_XC_EXACT_2RDM;
    wfn->xc_trunc_residual = 0.0;

    /* Also refresh wfn->dm1_ao from inactive (occ = 2) + rdm1_act so 1-RDM & 2-RDM use identical orbitals */
    memset(wfn->dm1_ao, 0, nao * nao * sizeof(double));
    double ne_tot = 2.0 * (double)n_inact;
    for (int32_t ii = 0; ii < n_inact; ++ii) {
        int32_t p = inact_mo_idx ? inact_mo_idx[ii] : ii;
        const double *cp = C_mo + (size_t)p * nao;
        for (size_t mu = 0; mu < nao; ++mu) {
            for (size_t nu = 0; nu < nao; ++nu) {
                wfn->dm1_ao[mu * nao + nu] += 2.0 * cp[mu] * cp[nu];
            }
        }
    }
    double n_act_e = 0.0;
    for (int32_t u = 0; u < n_act; ++u) {
        n_act_e += rdm1_act[u * n_act + u];
        int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
        const double *cu = C_mo + (size_t)pu * nao;
        for (int32_t v = 0; v < n_act; ++v) {
            double duv = 0.5 * (rdm1_act[u * n_act + v] + rdm1_act[v * n_act + u]);
            if (fabs(duv) < 1e-15) continue;
            int32_t pv = act_mo_idx ? act_mo_idx[v] : (n_inact + v);
            const double *cv = C_mo + (size_t)pv * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    wfn->dm1_ao[mu * nao + nu] += duv * cu[mu] * cv[nu];
                }
            }
        }
    }
    wfn->nelec = ne_tot + n_act_e;

    /* chemist 2-RDM normalization: sum_{u,x} P2[u,u,x,x] is N_act (N_act - 1), or half of it (PV scaling) */
    double p2_scale = 1.0;
    if (n_act > 0) {
        double tr2 = 0.0, target = n_act_e * (n_act_e - 1.0);
        size_t na = (size_t)n_act;
        for (size_t u = 0; u < na; ++u) {
            for (size_t x = 0; x < na; ++x) {
                tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
            }
        }
        if (fabs(tr2 - target) > fabs(2.0 * tr2 - target)) p2_scale = 2.0;
    }

    int32_t n_ii = (n_inact * (n_inact + 1)) / 2;
    int32_t n_ia = n_inact * n_act;
    int32_t n_ap = (n_act * (n_act + 1)) / 2;
    int32_t max_modes = n_ii + n_ia + n_ap;
    if (max_modes <= 0) {
        return aim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }

    int32_t max_r1_vecs = n_inact + ((n_inact > 0 && n_act > 0) ? n_act : 0);
    double *lams = (double *)calloc((size_t)max_modes, sizeof(double));
    double *mats = (double *)calloc((size_t)max_modes * nao * nao, sizeof(double));
    double *r1_vecs = max_r1_vecs > 0 ? (double *)calloc((size_t)max_r1_vecs * nao, sizeof(double)) : NULL;
    int32_t *r1_a = (int32_t *)malloc((size_t)max_modes * sizeof(int32_t));
    int32_t *r1_b = (int32_t *)malloc((size_t)max_modes * sizeof(int32_t));
    if (!lams || !mats || (max_r1_vecs > 0 && !r1_vecs) || !r1_a || !r1_b) {
        free(lams); free(mats); free(r1_vecs); free(r1_a); free(r1_b);
        aim_wfn_mark_pair_unavailable(wfn);
        return AIM_ERR_NOMEM;
    }
    for (int32_t m = 0; m < max_modes; ++m) {
        r1_a[m] = -1;
        r1_b[m] = -1;
    }
    for (int32_t a = 0; a < n_inact; ++a) {
        int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
        memcpy(r1_vecs + (size_t)a * nao, C_mo + (size_t)pa * nao, nao * sizeof(double));
    }
    int32_t n_r1 = n_inact;
    int32_t m_cur = 0;
    int32_t part_rc = AIM_OK; /* a missing block of modes is a failure, not a smaller cumulant */

    /* 1. Closed-shell inactive-inactive exchange modes: lambda = -2.0 */
    for (int32_t a = 0; a < n_inact; ++a) {
        int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
        const double *ca = C_mo + (size_t)pa * nao;
        for (int32_t b = a; b < n_inact; ++b) {
            int32_t pb = inact_mo_idx ? inact_mo_idx[b] : b;
            const double *cb = C_mo + (size_t)pb * nao;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            lams[m_cur] = -2.0;
            r1_a[m_cur] = a;
            r1_b[m_cur] = b;
            double *M = mats + (size_t)m_cur * nao * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    M[mu * nao + nu] = 0.5 * fac * (ca[mu] * cb[nu] + cb[mu] * ca[nu]);
                }
            }
            ++m_cur;
        }
    }

    /* 2. Inactive-active exchange modes via diagonalized active 1-RDM natural orbitals: lambda = -n_k */
    if (n_inact > 0 && n_act > 0) {
        double *ev1 = (double *)calloc((size_t)n_act, sizeof(double));
        double *U1  = (double *)calloc((size_t)(n_act * n_act), sizeof(double));
        double *c_no = (double *)calloc(nao, sizeof(double));
        if (ev1 && U1 && c_no && aim_dsyev(n_act, rdm1_act, ev1, U1) == AIM_OK) {
            for (int32_t k = 0; k < n_act; ++k) {
                if (ev1[k] <= 1e-12) continue;
                memset(c_no, 0, nao * sizeof(double));
                for (int32_t u = 0; u < n_act; ++u) {
                    int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                    double u_uk = U1[u * n_act + k];
                    const double *cu = C_mo + (size_t)pu * nao;
                    for (size_t mu = 0; mu < nao; ++mu) c_no[mu] += u_uk * cu[mu];
                }
                int32_t vk = n_r1++;
                memcpy(r1_vecs + (size_t)vk * nao, c_no, nao * sizeof(double));
                for (int32_t a = 0; a < n_inact; ++a) {
                    int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
                    const double *ca = C_mo + (size_t)pa * nao;
                    lams[m_cur] = -ev1[k];
                    r1_a[m_cur] = a;
                    r1_b[m_cur] = vk;
                    double *M = mats + (size_t)m_cur * nao * nao;
                    double s2_half = 0.5 * sqrt(2.0);
                    for (size_t mu = 0; mu < nao; ++mu) {
                        for (size_t nu = 0; nu < nao; ++nu) {
                            M[mu * nao + nu] = s2_half * (ca[mu] * c_no[nu] + c_no[mu] * ca[nu]);
                        }
                    }
                    ++m_cur;
                }
            }
        } else {
            part_rc = (ev1 && U1 && c_no) ? AIM_ERR_CONVERGE : AIM_ERR_NOMEM;
        }
        free(ev1); free(U1); free(c_no);
    }

    /* 3. Exact active-active 2-RDM cumulant spectral modes K^xc_{(uv),(xy)} */
    if (n_ap > 0) {
        size_t na = (size_t)n_act;
        size_t np = (size_t)n_ap;
        double *Kxc = (double *)calloc(np * np, sizeof(double));
        double *ev2 = (double *)calloc(np, sizeof(double));
        double *U2  = (double *)calloc(np * np, sizeof(double));
        int32_t *pu_arr = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *pv_arr = (int32_t *)malloc(np * sizeof(int32_t));
        if (Kxc && ev2 && U2 && pu_arr && pv_arr) {
            int32_t idx = 0;
            for (int32_t u = 0; u < n_act; ++u) {
                for (int32_t v = u; v < n_act; ++v) {
                    pu_arr[idx] = u;
                    pv_arr[idx] = v;
                    ++idx;
                }
            }
            for (size_t I = 0; I < np; ++I) {
                size_t u = (size_t)pu_arr[I], v = (size_t)pv_arr[I];
                double wI = (u == v) ? 1.0 : sqrt(2.0);
                double d_uv = 0.5 * (rdm1_act[u * na + v] + rdm1_act[v * na + u]);
                for (size_t J = I; J < np; ++J) {
                    size_t x = (size_t)pu_arr[J], y = (size_t)pv_arr[J];
                    double wJ = (x == y) ? 1.0 : sqrt(2.0);
                    double d_xy = 0.5 * (rdm1_act[x * na + y] + rdm1_act[y * na + x]);
                    double p_sym = 0.25 * p2_scale * (
                        rdm2_act_chem[((u * na + v) * na + x) * na + y] +
                        rdm2_act_chem[((v * na + u) * na + x) * na + y] +
                        rdm2_act_chem[((u * na + v) * na + y) * na + x] +
                        rdm2_act_chem[((v * na + u) * na + y) * na + x]);
                    double val = wI * wJ * (p_sym - d_uv * d_xy);
                    Kxc[I * np + J] = val;
                    Kxc[J * np + I] = val;
                }
            }
            if (aim_dsyev(n_ap, Kxc, ev2, U2) == AIM_OK) {
                for (size_t col = 0; col < np; ++col) {
                    if (fabs(ev2[col]) <= 1e-12) continue;
                    lams[m_cur] = ev2[col];
                    double *M = mats + (size_t)m_cur * nao * nao;
                    for (size_t I = 0; I < np; ++I) {
                        double u_ic = U2[I * np + col];
                        if (fabs(u_ic) <= 1e-15) continue;
                        int32_t u = pu_arr[I], v = pv_arr[I];
                        int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                        int32_t pv = act_mo_idx ? act_mo_idx[v] : (n_inact + v);
                        const double *cu = C_mo + (size_t)pu * nao;
                        const double *cv = C_mo + (size_t)pv * nao;
                        double pref = 0.5 * ((u == v) ? 1.0 : sqrt(2.0)) * u_ic;
                        for (size_t mu = 0; mu < nao; ++mu) {
                            for (size_t nu = 0; nu < nao; ++nu) {
                                M[mu * nao + nu] += pref * (cu[mu] * cv[nu] + cv[mu] * cu[nu]);
                            }
                        }
                    }
                    ++m_cur;
                }
            } else {
                part_rc = AIM_ERR_CONVERGE;
            }
        } else {
            part_rc = AIM_ERR_NOMEM;
        }
        free(Kxc); free(ev2); free(U2); free(pu_arr); free(pv_arr);
    }

    int32_t rc = part_rc == AIM_OK ? aim_wfn_set_cumulant_modes(wfn, m_cur, lams, mats) : part_rc;
    if (rc == AIM_OK && m_cur > 0 && n_r1 > 0) {
        wfn->n_xc_r1_vecs = n_r1;
        wfn->xc_r1_vecs = r1_vecs;
        wfn->xc_r1_mode_a = r1_a;
        wfn->xc_r1_mode_b = r1_b;
    } else {
        free(r1_vecs);
        free(r1_a);
        free(r1_b);
        if (rc != AIM_OK) aim_wfn_mark_pair_unavailable(wfn);
    }
    free(lams);
    free(mats);
    return rc;
}

int32_t aim_wfn_nao(const aim_wfn *wfn)    { return wfn ? wfn->nao : AIM_ERR_ARG; }
int32_t aim_wfn_natoms(const aim_wfn *wfn) { return wfn ? wfn->n_atoms : AIM_ERR_ARG; }
double  aim_wfn_nelec(const aim_wfn *wfn)  { return wfn ? wfn->nelec : 0.0; }

void aim_wfn_destroy(aim_wfn *wfn)
{
    if (!wfn) return;
    free(wfn->atomic_Z);
    free(wfn->atom_xyz);
    free(wfn->ao_term_off);
    free(wfn->terms);
    free(wfn->no_occ);
    free(wfn->no_C);
    free(wfn->dm1_ao);
    free(wfn->edf_terms);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    aim_wfn_clear_det_exchange(wfn);
    free(wfn->no_spin);
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    free(wfn->mo_C_im);
    free(wfn->nuclear_vel);
    free(wfn->em_pulse_modes);
    aim_freq_rdm_blocks_free(wfn->freq1_blocks, wfn->n_freq1);
    aim_freq_rdm_blocks_free(wfn->freq2_blocks, wfn->n_freq2);
    free(wfn);
}

