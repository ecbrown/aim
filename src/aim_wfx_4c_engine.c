/*
 * aim_wfx_4c_engine.c — 4-Component Relativistic Hermite Engine & Coulomb/Gaunt/Breit Worker
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

AIM_INTERNAL int32_t aim_4c_bie_sample_sink(
    int32_t basin_idx,
    int32_t atom_idx,
    int32_t tid,
    aim_int n_pts,
    const double *xyz_pts,
    const double *weights,
    void *user)
{
    (void)atom_idx;
    aim_4c_bie_collector *col = (aim_4c_bie_collector *)user;
    if (!col || tid < 0 || tid >= col->n_threads || n_pts < 0) return AIM_ERR_ARG;
    if (n_pts == 0) return AIM_OK;
    aim_4c_bie_bucket *b = &col->buckets[tid];
    size_t add = (size_t)n_pts;
    if (add > SIZE_MAX - b->len) return AIM_ERR_RANGE;
    size_t need = b->len + add;
    if (need > b->cap) {
        size_t next = b->cap ? b->cap : 1024u;
        while (next < need) {
            if (next > SIZE_MAX / 2u) { next = need; break; }
            next *= 2u;
        }
        if (next > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
        double *nxyz = (double *)realloc(b->xyz, next * 3u * sizeof(double));
        if (!nxyz) return AIM_ERR_NOMEM;
        b->xyz = nxyz;
        double *nwts = (double *)realloc(b->wts, next * sizeof(double));
        if (!nwts) return AIM_ERR_NOMEM;
        b->wts = nwts;
        int32_t *nbas = (int32_t *)realloc(b->basin, next * sizeof(int32_t));
        if (!nbas) return AIM_ERR_NOMEM;
        b->basin = nbas;
        b->cap = next;
    }
    memcpy(b->xyz + b->len * 3u, xyz_pts, add * 3u * sizeof(double));
    memcpy(b->wts + b->len, weights, add * sizeof(double));
    for (size_t i = 0; i < add; ++i) b->basin[b->len + i] = basin_idx;
    b->len = need;
    return AIM_OK;
}


AIM_INTERNAL void aim_4c_bie_engine_free(aim_4c_bie_engine *eng)
{
    if (!eng) return;
    free(eng->sh_act_off);
    free(eng->sh_act_prims);
    free(eng->prim_act_id);
    free(eng->c_act_re);
    free(eng->c_act_im);
    free(eng->d_dense_re);
    free(eng->d_dense_im);
    free(eng->prim_k2_id);
    free(eng->c_k2_pack);
    free(eng->c_k2_xpack);
    free(eng->prim_ck2_l2);
    free(eng->sh_ck2_comp);
    free(eng->sh_ck2_l2);
    free(eng->k2_nz);
    free(eng->sc_center_xyz);
    free(eng->sc_max_mc);
    free(eng->sc_max_lls);
    free(eng->sp_pairs);
    free(eng->prim_pairs);
    free(eng->e_tab);
    free(eng->h_coul_tab);
    free(eng->h_jx_tab);
    free(eng->h_jy_tab);
    free(eng->h_jz_tab);
    memset(eng, 0, sizeof(*eng));
}

static void aim_4c_pair_field_kahan_add(double value, double *sum, double *correction)
{
    const double y = value - *correction;
    const double t = *sum + y;
    *correction = (t - *sum) - y;
    *sum = t;
}

/* Contract the full real ordered-pair coefficient matrix against exact per-mode fields. This is
 * the common local bilinear core for the regional Coulomb, Gaunt, and frequency-independent
 * Breit kernels; it does not construct modes, choose a native operator, or integrate a basin. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_field_contract(
    aim_int n_modes,
    const double *ordered_pair_weights,
    const aim_4c_pair_field_mode *modes,
    aim_4c_pair_field_result *out)
{
    if (n_modes <= 0 || !ordered_pair_weights || !modes || !out) return AIM_ERR_ARG;
    const size_t n = (size_t)n_modes;
    if ((uintmax_t)n != (uintmax_t)n_modes) return AIM_ERR_RANGE;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;

    for (size_t a = 0; a < n; ++a) {
        const aim_4c_pair_field_mode *ma = &modes[a];
        if (!isfinite(ma->charge_source) || !isfinite(ma->charge_potential) ||
            !isfinite(ma->current_divergence)) return AIM_ERR_RANGE;
        for (int k = 0; k < 3; ++k) {
            if (!isfinite(ma->electric_field[k]) || !isfinite(ma->current_source_over_c[k]) ||
                !isfinite(ma->current_potential[k]) || !isfinite(ma->current_curl[k]) ||
                !isfinite(ma->retardation_potential[k])) return AIM_ERR_RANGE;
        }
    }
    for (size_t ab = 0; ab < n * n; ++ab) {
        if (!isfinite(ordered_pair_weights[ab])) return AIM_ERR_RANGE;
    }
    for (size_t a = 0; a < n; ++a) {
        for (size_t b = 0; b < n; ++b) {
            if (ordered_pair_weights[a * n + b] != ordered_pair_weights[b * n + a]) return AIM_ERR_ARG;
        }
    }
    double corr[4][5] = {{0.0}};
    double totals[4][5] = {{0.0}};
    /* channels: C, G, retardation, full Breit; entries: Q, U, F_x, F_y, F_z */
    const double inv_8pi = 1.0 / (8.0 * AIM_PI);
    for (size_t a = 0; a < n; ++a) {
        const aim_4c_pair_field_mode *ma = &modes[a];
        for (size_t b = 0; b < n; ++b) {
            const size_t ab = a * n + b;
            const double weight = ordered_pair_weights[ab];
            const aim_4c_pair_field_mode *mb = &modes[b];
            double dot_E = 0.0, dot_su = 0.0, dot_sell = 0.0, dot_sw = 0.0;
            double dot_bb = 0.0;
            double w_b[3];
            for (int k = 0; k < 3; ++k) {
                w_b[k] = mb->current_potential[k] - mb->retardation_potential[k];
                dot_E += ma->electric_field[k] * mb->electric_field[k];
                dot_su += ma->current_source_over_c[k] * mb->current_potential[k];
                dot_sell += ma->current_source_over_c[k] * mb->retardation_potential[k];
                dot_sw += ma->current_source_over_c[k] * w_b[k];
                dot_bb += ma->current_curl[k] * mb->current_curl[k];
            }
            const double q_c = 0.5 * weight * ma->charge_source * mb->charge_potential;
            const double u_c = weight * inv_8pi * dot_E;
            aim_4c_pair_field_kahan_add(q_c, &totals[0][0], &corr[0][0]);
            aim_4c_pair_field_kahan_add(u_c, &totals[0][1], &corr[0][1]);
            for (int k = 0; k < 3; ++k) {
                aim_4c_pair_field_kahan_add(weight * ma->charge_potential * mb->electric_field[k],
                                            &totals[0][2 + k], &corr[0][2 + k]);
            }

            const double cross_u_b[3] = {
                mb->current_potential[1] * ma->current_curl[2] - mb->current_potential[2] * ma->current_curl[1],
                mb->current_potential[2] * ma->current_curl[0] - mb->current_potential[0] * ma->current_curl[2],
                mb->current_potential[0] * ma->current_curl[1] - mb->current_potential[1] * ma->current_curl[0]
            };
            const double cross_l_b[3] = {
                mb->retardation_potential[1] * ma->current_curl[2] - mb->retardation_potential[2] * ma->current_curl[1],
                mb->retardation_potential[2] * ma->current_curl[0] - mb->retardation_potential[0] * ma->current_curl[2],
                mb->retardation_potential[0] * ma->current_curl[1] - mb->retardation_potential[1] * ma->current_curl[0]
            };
            const double cross_w_b[3] = {
                w_b[1] * ma->current_curl[2] - w_b[2] * ma->current_curl[1],
                w_b[2] * ma->current_curl[0] - w_b[0] * ma->current_curl[2],
                w_b[0] * ma->current_curl[1] - w_b[1] * ma->current_curl[0]
            };
            const double q_g = -0.5 * weight * dot_su;
            const double u_g = -weight * inv_8pi * (dot_bb + ma->current_divergence * mb->current_divergence);
            const double q_r = 0.5 * weight * dot_sell;
            const double u_r = weight * inv_8pi * ma->current_divergence * mb->current_divergence;
            const double q_b = -0.5 * weight * dot_sw;
            const double u_b = -weight * inv_8pi * dot_bb;
            aim_4c_pair_field_kahan_add(q_g, &totals[1][0], &corr[1][0]);
            aim_4c_pair_field_kahan_add(u_g, &totals[1][1], &corr[1][1]);
            aim_4c_pair_field_kahan_add(q_r, &totals[2][0], &corr[2][0]);
            aim_4c_pair_field_kahan_add(u_r, &totals[2][1], &corr[2][1]);
            aim_4c_pair_field_kahan_add(q_b, &totals[3][0], &corr[3][0]);
            aim_4c_pair_field_kahan_add(u_b, &totals[3][1], &corr[3][1]);
            for (int k = 0; k < 3; ++k) {
                const double f_g = weight * (ma->current_divergence * mb->current_potential[k] + cross_u_b[k]);
                const double f_r = -weight * (ma->current_divergence * mb->retardation_potential[k] + cross_l_b[k]);
                const double f_b = weight * (ma->current_divergence * w_b[k] + cross_w_b[k]);
                aim_4c_pair_field_kahan_add(f_g, &totals[1][2 + k], &corr[1][2 + k]);
                aim_4c_pair_field_kahan_add(f_r, &totals[2][2 + k], &corr[2][2 + k]);
                aim_4c_pair_field_kahan_add(f_b, &totals[3][2 + k], &corr[3][2 + k]);
            }
        }
    }

    for (int ch = 0; ch < 4; ++ch) {
        for (int k = 0; k < 5; ++k) {
            if (!isfinite(totals[ch][k])) return AIM_ERR_RANGE;
        }
    }
    out->coulomb.endpoint = totals[0][0];
    out->coulomb.volume = totals[0][1];
    out->gaunt.endpoint = totals[1][0];
    out->gaunt.volume = totals[1][1];
    out->retardation.endpoint = totals[2][0];
    out->retardation.volume = totals[2][1];
    for (int k = 0; k < 3; ++k) {
        out->coulomb.flux[k] = totals[0][2 + k];
        out->gaunt.flux[k] = totals[1][2 + k];
        out->retardation.flux[k] = totals[2][2 + k];
        out->breit.flux[k] = totals[3][2 + k];
    }
    out->breit.endpoint = totals[3][0];
    out->breit.volume = totals[3][1];
    return AIM_OK;
}

AIM_INTERNAL size_t aim_4c_bie_e1d_stride(int32_t la, int32_t lb)
{
    return (size_t)(la + 1) * (size_t)(lb + 1) * (size_t)(la + lb + 1);
}

static void aim_4c_bie_pack_1d(const double *E, int32_t la, int32_t lb, double *dst)
{
    int32_t nt = la + lb + 1;
    int32_t nt_src = la + lb + 2;
    for (int32_t i = 0; i <= la; ++i) {
        for (int32_t j = 0; j <= lb; ++j) {
            for (int32_t t = 0; t < nt; ++t) {
                dst[((size_t)i * (size_t)(lb + 1) + (size_t)j) * (size_t)nt + (size_t)t] =
                    aim_md_1d_val(E, lb, nt_src, i, j, t);
            }
        }
    }
}


static int aim_4c_sp_pair_cmp(const void *pa, const void *pb)
{
    const aim_4c_sp_pair *a = (const aim_4c_sp_pair *)pa;
    const aim_4c_sp_pair *b = (const aim_4c_sp_pair *)pb;
    int32_t ka = (a->sc_center_idx >= 0) ? a->sc_center_idx : INT32_MAX;
    int32_t kb = (b->sc_center_idx >= 0) ? b->sc_center_idx : INT32_MAX;
    if (ka != kb) return (ka < kb) ? -1 : 1;
    if (a->p != b->p) return (a->p > b->p) ? -1 : 1;
    if (a->sa != b->sa) return (a->sa < b->sa) ? -1 : 1;
    if (a->sb != b->sb) return (a->sb < b->sb) ? -1 : 1;
    return 0;
}

AIM_INTERNAL int32_t aim_4c_bie_engine_build(
    const aim_wfx_4c_density *d, uint32_t flags, aim_4c_bie_engine *eng)
{
    memset(eng, 0, sizeof(*eng));
    eng->E_dimless[0][0] = 1.0;
    for (int32_t n = 0; n < AIM_4C_BIE_SC_MAXL; ++n) {
        for (int32_t t = 0; t <= n; ++t) {
            double v = eng->E_dimless[n][t];
            if (v == 0.0) continue;
            eng->E_dimless[n + 1][t + 1] += v;
            if (t > 0) eng->E_dimless[n + 1][t - 1] += (double)t * v;
        }
    }
    for (int32_t t = 0; t < 15; ++t) {
        for (int32_t u = 0; u < 15; ++u) {
            for (int32_t v = 0; v < 15; ++v) {
                eng->tuv_lut[t][u][v] = (t + u + v <= 14) ? (uint16_t)aim_tuv_idx(t, u, v) : 0u;
            }
        }
    }
    eng->d = d;
    eng->flags = flags;
    eng->comp_keep = 3u;
    if (flags & (AIM_4C_BIE_INT_KEEP_L | AIM_4C_BIE_INT_KEEP_S)) {
        /* A component mask is defined for the Coulomb operator only. */
        if ((flags & (AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT)) ||
            ((flags & AIM_4C_BIE_INT_KEEP_L) && (flags & AIM_4C_BIE_INT_KEEP_S))) return AIM_ERR_ARG;
        eng->comp_keep = (flags & AIM_4C_BIE_INT_KEEP_L) ? 1u : 2u;
    }
    eng->need_coul = (flags & AIM_4C_BIE_COULOMB) != 0u;
    eng->need_breit = (flags & AIM_4C_BIE_BREIT) != 0u;
    eng->need_gaunt = ((flags & AIM_4C_BIE_GAUNT) != 0u) || eng->need_breit;
    eng->need_aom = (flags & AIM_4C_BIE_AOM) != 0u;

    const int32_t n_shells = d->n_shells;
    const int32_t n_prims = d->n_prims;
    const int32_t n_act = d->n_active_spinors;
    eng->n_shells = n_shells;

    eng->sh_act_off = (int32_t *)calloc((size_t)n_shells + 1u, sizeof(int32_t));
    eng->prim_act_id = (int32_t *)malloc((size_t)n_prims * sizeof(int32_t));
    if (!eng->sh_act_off || !eng->prim_act_id) {
        aim_4c_bie_engine_free(eng);
        return AIM_ERR_NOMEM;
    }

    int32_t n_act_prims = 0;
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        eng->sh_act_off[sh] = n_act_prims;
        size_t sb = d->shell_off[sh], se = d->shell_off[sh + 1];
        for (size_t mu = sb; mu < se; ++mu) {
            const uint32_t comp_bit = (d->prim_comp_base && d->prim_comp_base[mu]) ? 2u : 1u;
            if ((eng->comp_keep & comp_bit) && d->nz_c_off[2u * mu] < d->nz_c_off[2u * mu + 2u]) {
                eng->prim_act_id[mu] = n_act_prims++;
            } else {
                eng->prim_act_id[mu] = -1;
            }
        }
    }
    eng->sh_act_off[n_shells] = n_act_prims;
    eng->n_act_prims = n_act_prims;
    eng->sh_act_prims = (int32_t *)malloc((n_act_prims > 0 ? (size_t)n_act_prims : 1u) * sizeof(int32_t));
    if (!eng->sh_act_prims) { aim_4c_bie_engine_free(eng); return AIM_ERR_NOMEM; }
    for (int32_t mu = 0; mu < n_prims; ++mu) {
        if (eng->prim_act_id[mu] >= 0) eng->sh_act_prims[eng->prim_act_id[mu]] = mu;
    }

    if (n_act <= 0 || n_act_prims <= 0) return AIM_OK;

    const size_t n2 = (size_t)n_act * (size_t)n_act;
    const size_t c_span = (size_t)n_act_prims * 2u * (size_t)n_act;
    eng->d_dense_re = (double *)calloc(n2, sizeof(double));
    eng->d_dense_im = (double *)calloc(n2, sizeof(double));
    eng->c_act_re = (double *)calloc(c_span, sizeof(double));
    eng->c_act_im = (double *)calloc(c_span, sizeof(double));
    double *f_re = (double *)calloc(c_span, sizeof(double));
    double *f_im = (double *)calloc(c_span, sizeof(double));
    if (!eng->d_dense_re || !eng->d_dense_im || !eng->c_act_re || !eng->c_act_im || !f_re || !f_im) {
        free(f_re); free(f_im);
        aim_4c_bie_engine_free(eng);
        return AIM_ERR_NOMEM;
    }
    for (size_t k = 0; k < d->n_nz; ++k) {
        size_t idx = (size_t)d->nz_ai_p[k] * (size_t)n_act + (size_t)d->nz_ai_q[k];
        eng->d_dense_re[idx] = d->nz_re[k];
        eng->d_dense_im[idx] = d->nz_im[k];
    }
    {
        int d_ok = 1, d_id = 1;
        const size_t na = (size_t)n_act;
        for (size_t p = 0u; p < na && d_ok; ++p) {
            for (size_t q = 0u; q < na; ++q) {
                const size_t pq = p * na + q;
                const size_t qp = q * na + p;
                const double dr = eng->d_dense_re[pq];
                const double di = eng->d_dense_im[pq];
                const double tr = eng->d_dense_re[qp];
                const double ti = eng->d_dense_im[qp];
                if (!isfinite(dr) || !isfinite(di) || !isfinite(tr) || !isfinite(ti)) {
                    d_ok = 0;
                    break;
                }
                if (dr != (p == q ? 1.0 : 0.0) || di != 0.0) d_id = 0;
                const double scale = fmax(1.0, fmax(fmax(fabs(dr), fabs(di)), fmax(fabs(tr), fabs(ti))));
                if (fabs(dr - tr) > 128.0 * DBL_EPSILON * scale ||
                    fabs(di + ti) > 128.0 * DBL_EPSILON * scale) {
                    d_ok = 0;
                    break;
                }
            }
        }
        eng->d_checked = (uint8_t)d_ok;
        eng->d_is_identity = (uint8_t)(d_ok && d_id);
    }
    for (int32_t ap = 0; ap < n_act_prims; ++ap) {
        int32_t mu = eng->sh_act_prims[ap];
        for (int32_t sp = 0; sp < 2; ++sp) {
            size_t ch = (size_t)mu * 2u + (size_t)sp;
            size_t row = ((size_t)ap * 2u + (size_t)sp) * (size_t)n_act;
            for (size_t m = d->nz_c_off[ch]; m < d->nz_c_off[ch + 1u]; ++m) {
                int32_t ai = d->nz_c_ai[m];
                eng->c_act_re[row + (size_t)ai] = d->nz_c_re[m];
                eng->c_act_im[row + (size_t)ai] = d->nz_c_im[m];
            }
            /* f_{mu,sp,q} = sum_p conj(C_{mu,sp,p}) * D_{pq} */
            for (size_t k = 0; k < d->n_nz; ++k) {
                int32_t p = d->nz_ai_p[k], q = d->nz_ai_q[k];
                double cr = eng->c_act_re[row + (size_t)p], ci = eng->c_act_im[row + (size_t)p];
                if (cr == 0.0 && ci == 0.0) continue;
                double dr = d->nz_re[k], di = d->nz_im[k];
                f_re[row + (size_t)q] += cr * dr + ci * di;
                f_im[row + (size_t)q] += cr * di - ci * dr;
            }
        }
    }

    if (d->has_active_2rdm && d->n_k2_act > 0 && d->k2_act_spinors && d->k2_cum_re) {
        int32_t nk = d->n_k2_act;
        eng->n_k2_act = nk;
        eng->prim_k2_id = (int32_t *)malloc((size_t)n_prims * sizeof(int32_t));
        int32_t *ai_to_k2 = (int32_t *)malloc((size_t)n_act * sizeof(int32_t));
        if (!eng->prim_k2_id || !ai_to_k2) {
            free(ai_to_k2); free(f_re); free(f_im);
            aim_4c_bie_engine_free(eng);
            return AIM_ERR_NOMEM;
        }
        for (int32_t ai = 0; ai < n_act; ++ai) ai_to_k2[ai] = -1;
        for (int32_t u = 0; u < nk; ++u) ai_to_k2[d->k2_act_spinors[u]] = u;

        int32_t nk_prims = 0;
        for (int32_t mu = 0; mu < n_prims; ++mu) {
            int k2_hit = 0;
            const uint32_t comp_bit_k2 = (d->prim_comp_base && d->prim_comp_base[mu]) ? 2u : 1u;
            for (int32_t sp = 0; sp < 2 && !k2_hit && (eng->comp_keep & comp_bit_k2); ++sp) {
                size_t ch = (size_t)mu * 2u + (size_t)sp;
                for (size_t m = d->nz_c_off[ch]; m < d->nz_c_off[ch + 1u]; ++m) {
                    if (ai_to_k2[d->nz_c_ai[m]] >= 0) { k2_hit = 1; break; }
                }
            }
            eng->prim_k2_id[mu] = k2_hit ? nk_prims++ : -1;
        }
        eng->n_k2_prims = nk_prims;
        eng->sh_ck2_comp = (double *)calloc((size_t)n_shells * 2u, sizeof(double));
        eng->sh_ck2_l2   = (double *)calloc((size_t)n_shells * 2u, sizeof(double));
        if (!eng->sh_ck2_comp || !eng->sh_ck2_l2) {
            free(ai_to_k2); free(f_re); free(f_im);
            aim_4c_bie_engine_free(eng);
            return AIM_ERR_NOMEM;
        }
        if (nk_prims > 0) {
            size_t k2_span = (size_t)nk_prims * 4u * (size_t)nk;
            eng->c_k2_pack = (double *)calloc(k2_span, sizeof(double));
            eng->prim_ck2_l2 = (double *)calloc((size_t)nk_prims, sizeof(double));
            if (eng->need_breit) {
                eng->c_k2_xpack = (double *)calloc(k2_span, sizeof(double));
            }
            if (!eng->c_k2_pack || !eng->prim_ck2_l2 || (eng->need_breit && !eng->c_k2_xpack)) {
                free(ai_to_k2); free(f_re); free(f_im);
                aim_4c_bie_engine_free(eng);
                return AIM_ERR_NOMEM;
            }
            for (int32_t mu = 0; mu < n_prims; ++mu) {
                int32_t kp = eng->prim_k2_id[mu];
                if (kp < 0) continue;
                double *pack = eng->c_k2_pack + (size_t)kp * 4u * (size_t)nk;
                for (int32_t sp = 0; sp < 2; ++sp) {
                    size_t ch = (size_t)mu * 2u + (size_t)sp;
                    double *dst_r = pack + (size_t)(sp * 2) * (size_t)nk;
                    double *dst_i = dst_r + (size_t)nk;
                    for (size_t m = d->nz_c_off[ch]; m < d->nz_c_off[ch + 1u]; ++m) {
                        int32_t ku = ai_to_k2[d->nz_c_ai[m]];
                        if (ku >= 0) {
                            dst_r[ku] = d->nz_c_re[m];
                            dst_i[ku] = d->nz_c_im[m];
                        }
                    }
                }
                double pack_norm_sq = 0.0;
                for (int32_t j = 0; j < 4 * nk; ++j) pack_norm_sq += pack[j] * pack[j];
                eng->prim_ck2_l2[kp] = sqrt(pack_norm_sq);
                if (eng->c_k2_xpack) {
                    double *xpk = eng->c_k2_xpack + (size_t)kp * 4u * (size_t)nk;
                    for (int32_t x = 0; x < nk; ++x) {
                        xpk[(size_t)x * 4u + 0u] = pack[0u * (size_t)nk + (size_t)x];
                        xpk[(size_t)x * 4u + 1u] = pack[1u * (size_t)nk + (size_t)x];
                        xpk[(size_t)x * 4u + 2u] = pack[2u * (size_t)nk + (size_t)x];
                        xpk[(size_t)x * 4u + 3u] = pack[3u * (size_t)nk + (size_t)x];
                    }
                }
            }
            for (int32_t sh = 0; sh < n_shells; ++sh) {
                double smax[2] = {0.0, 0.0};
                double sl2[2] = {0.0, 0.0};
                for (int32_t ia = eng->sh_act_off[sh]; ia < eng->sh_act_off[sh + 1]; ++ia) {
                    int32_t mu = eng->sh_act_prims[ia];
                    int32_t kp = eng->prim_k2_id[mu];
                    if (kp < 0) continue;
                    int32_t cb = d->prim_comp_base[mu] ? 1 : 0;
                    if (eng->prim_ck2_l2[kp] > sl2[cb]) sl2[cb] = eng->prim_ck2_l2[kp];
                    const double *pack = eng->c_k2_pack + (size_t)kp * 4u * (size_t)nk;
                    for (int32_t sp = 0; sp < 2; ++sp) {
                        const double *pr = pack + (size_t)(sp * 2) * (size_t)nk;
                        const double *pi = pr + (size_t)nk;
                        for (int32_t ku = 0; ku < nk; ++ku) {
                            double v = fabs(pr[ku]) + fabs(pi[ku]);
                            if (v > smax[cb]) smax[cb] = v;
                        }
                    }
                }
                eng->sh_ck2_comp[2 * sh + 0] = smax[0];
                eng->sh_ck2_comp[2 * sh + 1] = smax[1];
                eng->sh_ck2_l2[2 * sh + 0]   = sl2[0];
                eng->sh_ck2_l2[2 * sh + 1]   = sl2[1];
            }
        }
        free(ai_to_k2);

        size_t nk4 = (size_t)nk * (size_t)nk * (size_t)nk * (size_t)nk;
        size_t nz_k2 = 0;
        for (size_t idx = 0; idx < nk4; ++idx) {
            if (d->k2_cum_re[idx] != 0.0 || d->k2_cum_im[idx] != 0.0) ++nz_k2;
        }
        eng->n_k2_nz = nz_k2;
        if (nz_k2 > 0) {
            eng->k2_nz = (aim_4c_k2_nz *)malloc(nz_k2 * sizeof(aim_4c_k2_nz));
            if (!eng->k2_nz) { free(f_re); free(f_im); aim_4c_bie_engine_free(eng); return AIM_ERR_NOMEM; }
            size_t pos = 0, sk = (size_t)nk;
            for (int32_t u = 0; u < nk; ++u) {
                for (int32_t v = 0; v < nk; ++v) {
                    for (int32_t x = 0; x < nk; ++x) {
                        for (int32_t y = 0; y < nk; ++y) {
                            size_t idx = (((size_t)u * sk + (size_t)v) * sk + (size_t)x) * sk + (size_t)y;
                            double lr = d->k2_cum_re[idx], li = d->k2_cum_im[idx];
                            if (lr != 0.0 || li != 0.0) {
                                eng->k2_nz[pos].u = (uint16_t)u;
                                eng->k2_nz[pos].v = (uint16_t)v;
                                eng->k2_nz[pos].x = (uint16_t)x;
                                eng->k2_nz[pos].y = (uint16_t)y;
                                eng->k2_nz[pos].lr = lr;
                                eng->k2_nz[pos].li = li;
                                ++pos;
                            }
                        }
                    }
                }
            }
        }
    }

    /* Count surviving shell pairs and buffer sizes cleanly. */
    size_t n_sp = 0, n_pp = 0, total_e = 0, total_h = 0;
    for (int32_t sa = 0; sa < n_shells; ++sa) {
        if (eng->sh_act_off[sa] == eng->sh_act_off[sa + 1]) continue;
        const aim_prim_term *ta = &d->terms[eng->sh_act_prims[eng->sh_act_off[sa]]];
        for (int32_t sb = sa; sb < n_shells; ++sb) {
            if (eng->sh_act_off[sb] == eng->sh_act_off[sb + 1]) continue;
            const aim_prim_term *tb = &d->terms[eng->sh_act_prims[eng->sh_act_off[sb]]];
            double p = ta->alpha + tb->alpha;
            double mu_ab = (ta->alpha * tb->alpha) / p;
            double dx = ta->center[0] - tb->center[0];
            double dy = ta->center[1] - tb->center[1];
            double dz = ta->center[2] - tb->center[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (mu_ab * r2 > AIM_4C_BIE_SCREEN_EXP) continue;

            int32_t max_la[3] = {0, 0, 0}, max_lb[3] = {0, 0, 0};
            uint32_t pp_here = 0;
            int32_t l_pair = 0;
            for (int32_t ia = eng->sh_act_off[sa]; ia < eng->sh_act_off[sa + 1]; ++ia) {
                int32_t mu = eng->sh_act_prims[ia];
                const aim_prim_term *ma = &d->terms[mu];
                int32_t ca = (int32_t)d->prim_comp_base[mu];
                int32_t la = ma->exp_xyz[0] + ma->exp_xyz[1] + ma->exp_xyz[2];
                for (int32_t ib = eng->sh_act_off[sb]; ib < eng->sh_act_off[sb + 1]; ++ib) {
                    int32_t nu = eng->sh_act_prims[ib];
                    const aim_prim_term *mb = &d->terms[nu];
                    int32_t cb = (int32_t)d->prim_comp_base[nu];
                    int is_ls = (ca != cb);
                    if ((is_ls && !eng->need_gaunt) || (!is_ls && !eng->need_coul)) continue;
                    int32_t lb = mb->exp_xyz[0] + mb->exp_xyz[1] + mb->exp_xyz[2];
                    if (la + lb > l_pair) l_pair = la + lb;
                    for (int32_t ax = 0; ax < 3; ++ax) {
                        if (ma->exp_xyz[ax] > max_la[ax]) max_la[ax] = ma->exp_xyz[ax];
                        if (mb->exp_xyz[ax] > max_lb[ax]) max_lb[ax] = mb->exp_xyz[ax];
                    }
                    ++pp_here;
                }
            }
            if (pp_here == 0) continue;
            size_t n_tuv = (size_t)aim_tuv_idx(l_pair + 1, 0, 0);
            ++n_sp;
            n_pp += (size_t)pp_here;
            total_h += n_tuv;
            total_e += aim_4c_bie_e1d_stride(max_la[0], max_lb[0]) +
                       aim_4c_bie_e1d_stride(max_la[1], max_lb[1]) +
                       aim_4c_bie_e1d_stride(max_la[2], max_lb[2]);
        }
    }

    eng->n_sp_pairs = n_sp;
    eng->n_prim_pairs = n_pp;
    if (n_sp == 0) { free(f_re); free(f_im); return AIM_OK; }

    eng->sp_pairs = (aim_4c_sp_pair *)calloc(n_sp, sizeof(aim_4c_sp_pair));
    eng->prim_pairs = (aim_4c_prim_pair *)malloc(n_pp * sizeof(aim_4c_prim_pair));
    eng->e_tab = (double *)malloc(total_e * sizeof(double));
    eng->h_coul_tab = eng->need_coul ? (double *)calloc(total_h, sizeof(double)) : NULL;
    eng->h_jx_tab = eng->need_gaunt ? (double *)calloc(total_h, sizeof(double)) : NULL;
    eng->h_jy_tab = eng->need_gaunt ? (double *)calloc(total_h, sizeof(double)) : NULL;
    eng->h_jz_tab = eng->need_gaunt ? (double *)calloc(total_h, sizeof(double)) : NULL;
    eng->sc_center_xyz = (double *)malloc((size_t)(n_shells > 0 ? n_shells : 1) * 3u * sizeof(double));
    eng->sc_max_mc = (int32_t *)malloc((size_t)(n_shells > 0 ? n_shells : 1) * sizeof(int32_t));
    eng->sc_max_lls = (int32_t *)malloc((size_t)(n_shells > 0 ? n_shells : 1) * sizeof(int32_t));
    if (!eng->sp_pairs || !eng->prim_pairs || !eng->e_tab ||
        !eng->sc_center_xyz || !eng->sc_max_mc || !eng->sc_max_lls ||
        (eng->need_coul && !eng->h_coul_tab) ||
        (eng->need_gaunt && (!eng->h_jx_tab || !eng->h_jy_tab || !eng->h_jz_tab))) {
        free(f_re); free(f_im);
        aim_4c_bie_engine_free(eng);
        return AIM_ERR_NOMEM;
    }

    int32_t max_d_l = 0;
    for (int32_t mu = 0; mu < d->n_prims; ++mu) {
        for (int32_t q = 0; q < 3; ++q) {
            if (d->terms[mu].exp_xyz[q] > max_d_l) max_d_l = d->terms[mu].exp_xyz[q];
        }
    }
    size_t e_str = (size_t)(max_d_l + 1) * (size_t)(max_d_l + 1) * (size_t)(2 * max_d_l + 2);
    double *Ex = (double *)malloc(3u * e_str * sizeof(double));
    if (!Ex) {
        free(f_re); free(f_im);
        aim_4c_bie_engine_free(eng);
        return AIM_ERR_NOMEM;
    }
    double *Ey = Ex + e_str, *Ez = Ex + 2u * e_str;

    size_t sp_idx = 0, pp_pos = 0, e_pos = 0, h_pos = 0;
    for (int32_t sa = 0; sa < n_shells; ++sa) {
        if (eng->sh_act_off[sa] == eng->sh_act_off[sa + 1]) continue;
        const aim_prim_term *ta = &d->terms[eng->sh_act_prims[eng->sh_act_off[sa]]];
        for (int32_t sb = sa; sb < n_shells; ++sb) {
            if (eng->sh_act_off[sb] == eng->sh_act_off[sb + 1]) continue;
            const aim_prim_term *tb = &d->terms[eng->sh_act_prims[eng->sh_act_off[sb]]];
            double p = ta->alpha + tb->alpha;
            double mu_ab = (ta->alpha * tb->alpha) / p;
            double dx = ta->center[0] - tb->center[0];
            double dy = ta->center[1] - tb->center[1];
            double dz = ta->center[2] - tb->center[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (mu_ab * r2 > AIM_4C_BIE_SCREEN_EXP) continue;

            int32_t max_la[3] = {0, 0, 0}, max_lb[3] = {0, 0, 0};
            int32_t max_c_la[3] = {0, 0, 0}, max_c_lb[3] = {0, 0, 0};
            int32_t max_ls_la[3] = {0, 0, 0}, max_ls_lb[3] = {0, 0, 0};
            int32_t has_coul = 0, has_gaunt = 0, l_pair = 0, l_c = 0, l_ls = 0;
            uint64_t mask_ayz_ll = 0, mask_byz_ll = 0;
            uint64_t mask_ayz_ss = 0, mask_byz_ss = 0;
            uint64_t mask_ayz_ls = 0, mask_byz_ls = 0;
            uint8_t mask_lza_ll = 0, mask_lzb_ll = 0;
            uint8_t mask_lza_ss = 0, mask_lzb_ss = 0;
            uint8_t mask_lza_ls = 0, mask_lzb_ls = 0;
            uint32_t n_ll = 0, n_ss = 0, n_ls = 0;
            size_t pp_start = pp_pos;
            for (int grp = 0; grp < 3; ++grp) {
                for (int32_t ia = eng->sh_act_off[sa]; ia < eng->sh_act_off[sa + 1]; ++ia) {
                    int32_t mu = eng->sh_act_prims[ia];
                    const aim_prim_term *ma = &d->terms[mu];
                    int32_t ca = (int32_t)d->prim_comp_base[mu];
                    int32_t la = ma->exp_xyz[0] + ma->exp_xyz[1] + ma->exp_xyz[2];
                    for (int32_t ib = eng->sh_act_off[sb]; ib < eng->sh_act_off[sb + 1]; ++ib) {
                        int32_t nu = eng->sh_act_prims[ib];
                        const aim_prim_term *mb = &d->terms[nu];
                        int32_t cb = (int32_t)d->prim_comp_base[nu];
                        int is_ls = (ca != cb);
                        if ((is_ls && !eng->need_gaunt) || (!is_ls && !eng->need_coul)) continue;
                        int want_grp = is_ls ? 2 : (ca == 0 ? 0 : 1);
                        if (want_grp != grp) continue;
                        if (is_ls) has_gaunt = 1; else has_coul = 1;
                        int32_t lb = mb->exp_xyz[0] + mb->exp_xyz[1] + mb->exp_xyz[2];
                        if (la + lb > l_pair) l_pair = la + lb;
                        for (int32_t ax = 0; ax < 3; ++ax) {
                            if (ma->exp_xyz[ax] > max_la[ax]) max_la[ax] = ma->exp_xyz[ax];
                            if (mb->exp_xyz[ax] > max_lb[ax]) max_lb[ax] = mb->exp_xyz[ax];
                        }
                        if (grp == 2) {
                            ++n_ls;
                            if (la + lb > l_ls) l_ls = la + lb;
                            for (int32_t ax = 0; ax < 3; ++ax) {
                                if (ma->exp_xyz[ax] > max_ls_la[ax]) max_ls_la[ax] = ma->exp_xyz[ax];
                                if (mb->exp_xyz[ax] > max_ls_lb[ax]) max_ls_lb[ax] = mb->exp_xyz[ax];
                            }
                            if (ma->exp_xyz[1] < 7 && ma->exp_xyz[2] < 7)
                                mask_ayz_ls |= (UINT64_C(1) << (ma->exp_xyz[1] * 7 + ma->exp_xyz[2]));
                            if (mb->exp_xyz[1] < 7 && mb->exp_xyz[2] < 7)
                                mask_byz_ls |= (UINT64_C(1) << (mb->exp_xyz[1] * 7 + mb->exp_xyz[2]));
                            if (ma->exp_xyz[2] < 8) mask_lza_ls |= (uint8_t)(1u << ma->exp_xyz[2]);
                            if (mb->exp_xyz[2] < 8) mask_lzb_ls |= (uint8_t)(1u << mb->exp_xyz[2]);
                        } else {
                            if (la + lb > l_c) l_c = la + lb;
                            for (int32_t ax = 0; ax < 3; ++ax) {
                                if (ma->exp_xyz[ax] > max_c_la[ax]) max_c_la[ax] = ma->exp_xyz[ax];
                                if (mb->exp_xyz[ax] > max_c_lb[ax]) max_c_lb[ax] = mb->exp_xyz[ax];
                            }
                            if (grp == 0) {
                                ++n_ll;
                                if (ma->exp_xyz[1] < 7 && ma->exp_xyz[2] < 7)
                                    mask_ayz_ll |= (UINT64_C(1) << (ma->exp_xyz[1] * 7 + ma->exp_xyz[2]));
                                if (mb->exp_xyz[1] < 7 && mb->exp_xyz[2] < 7)
                                    mask_byz_ll |= (UINT64_C(1) << (mb->exp_xyz[1] * 7 + mb->exp_xyz[2]));
                                if (ma->exp_xyz[2] < 8) mask_lza_ll |= (uint8_t)(1u << ma->exp_xyz[2]);
                                if (mb->exp_xyz[2] < 8) mask_lzb_ll |= (uint8_t)(1u << mb->exp_xyz[2]);
                            } else {
                                ++n_ss;
                                if (ma->exp_xyz[1] < 7 && ma->exp_xyz[2] < 7)
                                    mask_ayz_ss |= (UINT64_C(1) << (ma->exp_xyz[1] * 7 + ma->exp_xyz[2]));
                                if (mb->exp_xyz[1] < 7 && mb->exp_xyz[2] < 7)
                                    mask_byz_ss |= (UINT64_C(1) << (mb->exp_xyz[1] * 7 + mb->exp_xyz[2]));
                                if (ma->exp_xyz[2] < 8) mask_lza_ss |= (uint8_t)(1u << ma->exp_xyz[2]);
                                if (mb->exp_xyz[2] < 8) mask_lzb_ss |= (uint8_t)(1u << mb->exp_xyz[2]);
                            }
                        }
                        aim_4c_prim_pair *pp = &eng->prim_pairs[pp_pos++];
                        pp->mu = mu; pp->nu = nu;
                        pp->ap = eng->prim_act_id[mu]; pp->bp = eng->prim_act_id[nu];
                        pp->kap = eng->prim_k2_id ? eng->prim_k2_id[mu] : -1;
                        pp->kbp = eng->prim_k2_id ? eng->prim_k2_id[nu] : -1;
                        pp->lxa = (uint8_t)ma->exp_xyz[0]; pp->lya = (uint8_t)ma->exp_xyz[1]; pp->lza = (uint8_t)ma->exp_xyz[2];
                        pp->lxb = (uint8_t)mb->exp_xyz[0]; pp->lyb = (uint8_t)mb->exp_xyz[1]; pp->lzb = (uint8_t)mb->exp_xyz[2];
                        pp->is_ls = (uint8_t)is_ls;
                        pp->is_k2 = (eng->prim_k2_id && eng->prim_k2_id[mu] >= 0 && eng->prim_k2_id[nu] >= 0) ? 1u : 0u;
                        {
                            int32_t nx = (int32_t)pp->lxa + (int32_t)pp->lxb;
                            int32_t ny = (int32_t)pp->lya + (int32_t)pp->lyb;
                            int32_t nz = (int32_t)pp->lza + (int32_t)pp->lzb;
                            pp->n_idx = (nx + ny + nz <= AIM_4C_BIE_SC_MAXL)
                                            ? (uint16_t)aim_tuv_idx(nx, ny, nz) : 0u;
                            pp->n_m_base = (uint8_t)(((nx + 1) >> 1) + ((ny + 1) >> 1) + ((nz + 1) >> 1));
                            pp->n_m_max  = (uint8_t)((nx >> 1) + (ny >> 1) + (nz >> 1));
                        }
                    }
                }
            }
            if (pp_pos == pp_start) continue;

            double kab = (r2 == 0.0) ? 1.0 : exp(-mu_ab * r2);
            double Px = (r2 == 0.0) ? ta->center[0] : ((ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p);
            double Py = (r2 == 0.0) ? ta->center[1] : ((ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p);
            double Pz = (r2 == 0.0) ? ta->center[2] : ((ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p);
            aim_md_1d_gen_dyn(max_la[0], max_lb[0], p, Px - ta->center[0], Px - tb->center[0], kab, Ex);
            aim_md_1d_gen_dyn(max_la[1], max_lb[1], p, Py - ta->center[1], Py - tb->center[1], 1.0, Ey);
            aim_md_1d_gen_dyn(max_la[2], max_lb[2], p, Pz - ta->center[2], Pz - tb->center[2], 1.0, Ez);

            int32_t n_tuv = aim_tuv_idx(l_pair + 1, 0, 0);
            double sym_mult = (sa == sb) ? 1.0 : 2.0;

            aim_4c_sp_pair *sp = &eng->sp_pairs[sp_idx++];
            sp->sa = sa; sp->sb = sb;
            sp->L_pair = l_pair; sp->L_c = l_c; sp->L_ls = l_ls; sp->n_tuv = n_tuv;
            sp->has_coul = has_coul; sp->has_gaunt = has_gaunt;
            sp->has_ll = n_ll > 0u; sp->has_ss = n_ss > 0u; sp->has_ls = n_ls > 0u;
            sp->p = p; sp->P[0] = Px; sp->P[1] = Py; sp->P[2] = Pz;
            sp->inv_p32 = pow(AIM_PI / p, 1.5);
            sp->inv_2p  = 0.5 / p;
            sp->sym_mult = sym_mult;
            sp->sc_center_idx = -1;
            if (r2 == 0.0 && l_pair <= AIM_4C_BIE_SC_MAXL) {
                int32_t c_found = -1;
                for (int32_t c = 0; c < eng->n_sc_centers; ++c) {
                    const double *cc = eng->sc_center_xyz + (size_t)c * 3u;
                    if (cc[0] == Px && cc[1] == Py && cc[2] == Pz) { c_found = c; break; }
                }
                if (c_found < 0) {
                    c_found = eng->n_sc_centers++;
                    eng->sc_center_xyz[(size_t)c_found * 3u + 0u] = Px;
                    eng->sc_center_xyz[(size_t)c_found * 3u + 1u] = Py;
                    eng->sc_center_xyz[(size_t)c_found * 3u + 2u] = Pz;
                    eng->sc_max_mc[c_found] = 0;
                    eng->sc_max_lls[c_found] = -1;
                }
                sp->sc_center_idx = c_found;
                int32_t l_mc = l_c > l_ls ? l_c : l_ls;
                if (l_mc > eng->sc_max_mc[c_found]) eng->sc_max_mc[c_found] = l_mc;
                if (has_gaunt && l_ls > eng->sc_max_lls[c_found]) eng->sc_max_lls[c_found] = l_ls;
            }
            if (n_ls > 0u && l_pair <= 12 &&
                max_la[0] <= 6 && max_la[1] <= 6 && max_la[2] <= 6 &&
                max_lb[0] <= 6 && max_lb[1] <= 6 && max_lb[2] <= 6) {
                int32_t na_ls = 0, nb_ls = 0;
                for (uint64_t m = mask_ayz_ls; m; m &= (m - UINT64_C(1))) ++na_ls;
                for (uint64_t m = mask_byz_ls; m; m &= (m - UINT64_C(1))) ++nb_ls;
                if (na_ls * nb_ls > eng->max_ls_ayz_pairs) eng->max_ls_ayz_pairs = na_ls * nb_ls;
            }
            memcpy(sp->max_la, max_la, sizeof(max_la));
            memcpy(sp->max_lb, max_lb, sizeof(max_lb));
            memcpy(sp->max_c_la, max_c_la, sizeof(max_c_la));
            memcpy(sp->max_c_lb, max_c_lb, sizeof(max_c_lb));
            memcpy(sp->max_ls_la, max_ls_la, sizeof(max_ls_la));
            memcpy(sp->max_ls_lb, max_ls_lb, sizeof(max_ls_lb));
            sp->mask_ayz_ll = mask_ayz_ll; sp->mask_byz_ll = mask_byz_ll;
            sp->mask_ayz_ss = mask_ayz_ss; sp->mask_byz_ss = mask_byz_ss;
            sp->mask_ayz_ls = mask_ayz_ls; sp->mask_byz_ls = mask_byz_ls;
            sp->mask_lza_ll = mask_lza_ll; sp->mask_lzb_ll = mask_lzb_ll;
            sp->mask_lza_ss = mask_lza_ss; sp->mask_lzb_ss = mask_lzb_ss;
            sp->mask_lza_ls = mask_lza_ls; sp->mask_lzb_ls = mask_lzb_ls;
            sp->e_off = e_pos;
            sp->h_off = h_pos;
            sp->prim_pair_off = pp_start;
            sp->n_pp_ll = n_ll; sp->n_pp_ss = n_ss; sp->n_pp_ls = n_ls;
            sp->n_prim_pairs = (uint32_t)(pp_pos - pp_start);

            /* Tight per-primitive degree-wise L1 bounds: max_{pp} sum_{t+u+v=deg} |Ex[t] Ey[u] Ez[v]| */
            memset(sp->e_deg_c, 0, sizeof(sp->e_deg_c));
            memset(sp->e_deg_ls, 0, sizeof(sp->e_deg_ls));
            for (size_t k = pp_start; k < pp_pos; ++k) {
                const aim_4c_prim_pair *pp = &eng->prim_pairs[k];
                double *ed = pp->is_ls ? sp->e_deg_ls : sp->e_deg_c;
                double pp_d[AIM_MAX_LPAIR + 1] = {0};
                const int32_t tmax = (int32_t)pp->lxa + (int32_t)pp->lxb;
                const int32_t umax = (int32_t)pp->lya + (int32_t)pp->lyb;
                const int32_t vmax = (int32_t)pp->lza + (int32_t)pp->lzb;
                const int32_t ntx_sp = max_la[0] + max_lb[0] + 2;
                const int32_t nty_sp = max_la[1] + max_lb[1] + 2;
                const int32_t ntz_sp = max_la[2] + max_lb[2] + 2;
                for (int32_t t = 0; t <= tmax; ++t) {
                    const double ax = fabs(aim_md_1d_val(Ex, max_lb[0], ntx_sp, pp->lxa, pp->lxb, t));
                    if (ax == 0.0) continue;
                    for (int32_t u = 0; u <= umax; ++u) {
                        const double axy = ax * fabs(aim_md_1d_val(Ey, max_lb[1], nty_sp, pp->lya, pp->lyb, u));
                        if (axy == 0.0) continue;
                        for (int32_t v = 0; v <= vmax; ++v) {
                            int32_t deg = t + u + v;
                            if (deg <= AIM_MAX_LPAIR) {
                                pp_d[deg] += axy * fabs(aim_md_1d_val(Ez, max_lb[2], ntz_sp, pp->lza, pp->lzb, v));
                            }
                        }
                    }
                }
                int32_t dmax = tmax + umax + vmax;
                if (dmax > AIM_MAX_LPAIR) dmax = AIM_MAX_LPAIR;
                for (int32_t deg = 0; deg <= dmax; ++deg) {
                    if (pp_d[deg] > ed[deg]) ed[deg] = pp_d[deg];
                }
            }

            size_t sx = aim_4c_bie_e1d_stride(max_la[0], max_lb[0]);
            size_t sy = aim_4c_bie_e1d_stride(max_la[1], max_lb[1]);
            size_t sz = aim_4c_bie_e1d_stride(max_la[2], max_lb[2]);
            aim_4c_bie_pack_1d(Ex, max_la[0], max_lb[0], eng->e_tab + e_pos);
            aim_4c_bie_pack_1d(Ey, max_la[1], max_lb[1], eng->e_tab + e_pos + sx);
            aim_4c_bie_pack_1d(Ez, max_la[2], max_lb[2], eng->e_tab + e_pos + sx + sy);
            e_pos += sx + sy + sz;

            /* Build Hartree Hermite densities H_coul and H_j[0..2] */
            for (size_t k = pp_start; k < pp_pos; ++k) {
                const aim_4c_prim_pair *pp = &eng->prim_pairs[k];
                int32_t ap = eng->prim_act_id[pp->mu], bp = eng->prim_act_id[pp->nu];
                const double *fr0 = f_re + ((size_t)ap * 2u + 0u) * (size_t)n_act;
                const double *fi0 = f_im + ((size_t)ap * 2u + 0u) * (size_t)n_act;
                const double *fr1 = f_re + ((size_t)ap * 2u + 1u) * (size_t)n_act;
                const double *fi1 = f_im + ((size_t)ap * 2u + 1u) * (size_t)n_act;
                const double *cr0 = eng->c_act_re + ((size_t)bp * 2u + 0u) * (size_t)n_act;
                const double *ci0 = eng->c_act_im + ((size_t)bp * 2u + 0u) * (size_t)n_act;
                const double *cr1 = eng->c_act_re + ((size_t)bp * 2u + 1u) * (size_t)n_act;
                const double *ci1 = eng->c_act_im + ((size_t)bp * 2u + 1u) * (size_t)n_act;

                double w_c = 0.0, w_jx = 0.0, w_jy = 0.0, w_jz = 0.0;
                if (!pp->is_ls) {
                    for (int32_t q = 0; q < n_act; ++q) {
                        w_c += (fr0[q] * cr0[q] - fi0[q] * ci0[q]) +
                               (fr1[q] * cr1[q] - fi1[q] * ci1[q]);
                    }
                    w_c *= sym_mult;
                    if (w_c == 0.0) continue;
                } else {
                    double g00_r = 0.0, g11_r = 0.0, g01_r = 0.0, g01_i = 0.0, g10_r = 0.0, g10_i = 0.0;
                    for (int32_t q = 0; q < n_act; ++q) {
                        g00_r += fr0[q] * cr0[q] - fi0[q] * ci0[q];
                        g11_r += fr1[q] * cr1[q] - fi1[q] * ci1[q];
                        g01_r += fr0[q] * cr1[q] - fi0[q] * ci1[q];
                        g01_i += fr0[q] * ci1[q] + fi0[q] * cr1[q];
                        g10_r += fr1[q] * cr0[q] - fi1[q] * ci0[q];
                        g10_i += fr1[q] * ci0[q] + fi1[q] * cr0[q];
                    }
                    w_jx = sym_mult * (g01_r + g10_r);
                    w_jy = sym_mult * (g01_i - g10_i);
                    w_jz = sym_mult * (g00_r - g11_r);
                    if (w_jx == 0.0 && w_jy == 0.0 && w_jz == 0.0) continue;
                }

                int32_t tmax = (int32_t)pp->lxa + (int32_t)pp->lxb;
                int32_t umax = (int32_t)pp->lya + (int32_t)pp->lyb;
                int32_t vmax = (int32_t)pp->lza + (int32_t)pp->lzb;
                int32_t ntx_sp = max_la[0] + max_lb[0] + 2;
                int32_t nty_sp = max_la[1] + max_lb[1] + 2;
                int32_t ntz_sp = max_la[2] + max_lb[2] + 2;
                for (int32_t t = 0; t <= tmax; ++t) {
                    double ex = aim_md_1d_val(Ex, max_lb[0], ntx_sp, pp->lxa, pp->lxb, t);
                    if (ex == 0.0) continue;
                    for (int32_t u = 0; u <= umax; ++u) {
                        double exy = ex * aim_md_1d_val(Ey, max_lb[1], nty_sp, pp->lya, pp->lyb, u);
                        if (exy == 0.0) continue;
                        for (int32_t v = 0; v <= vmax; ++v) {
                            double e = exy * aim_md_1d_val(Ez, max_lb[2], ntz_sp, pp->lza, pp->lzb, v);
                            if (e == 0.0) continue;
                            size_t hid = h_pos + (size_t)aim_tuv_idx(t, u, v);
                            if (!pp->is_ls) {
                                eng->h_coul_tab[hid] += w_c * e;
                            } else {
                                eng->h_jx_tab[hid] += w_jx * e;
                                eng->h_jy_tab[hid] += w_jy * e;
                                eng->h_jz_tab[hid] += w_jz * e;
                            }
                        }
                    }
                }
            }
            uint8_t nz_hc = 0, nz_hg = 0;
            if (eng->need_coul && sp->has_coul) {
                for (int32_t tuv = 0; tuv < n_tuv; ++tuv) {
                    if (eng->h_coul_tab[h_pos + (size_t)tuv] != 0.0) { nz_hc = 1; break; }
                }
            }
            if (eng->need_gaunt && sp->has_gaunt) {
                for (int32_t tuv = 0; tuv < n_tuv; ++tuv) {
                    size_t hid = h_pos + (size_t)tuv;
                    if (eng->h_jx_tab[hid] != 0.0 || eng->h_jy_tab[hid] != 0.0 || eng->h_jz_tab[hid] != 0.0) {
                        nz_hg = 1;
                        break;
                    }
                }
            }
            sp->has_h_coul = nz_hc;
            sp->has_h_gaunt = nz_hg;
            sp->h_c_cap = 0.0;
            sp->h_g_cap = 0.0;
            if (nz_hc || nz_hg) {
                double rc_cap[AIM_MAX_LPAIR + 1];
                int32_t l_cap = l_pair <= AIM_MAX_LPAIR ? l_pair : AIM_MAX_LPAIR;
                rc_cap[0] = AIM_TWO_PI / p;
                if (l_cap >= 1) rc_cap[1] = 4.0 * sqrt(AIM_PI / p);
                for (int32_t deg = 2; deg <= l_cap; ++deg) {
                    rc_cap[deg] = 2.0 * (double)(deg - 1) * p * rc_cap[deg - 2];
                }
                if (nz_hc) {
                    double hc_cap = 0.0;
                    int32_t rpos = 0;
                    int32_t lc = sp->L_c <= l_cap ? sp->L_c : l_cap;
                    for (int32_t deg = 0; deg <= lc; ++deg) {
                        int32_t nd = (deg + 1) * (deg + 2) / 2;
                        double s_deg = 0.0;
                        for (int32_t j = 0; j < nd; ++j) s_deg += fabs(eng->h_coul_tab[h_pos + (size_t)rpos++]);
                        hc_cap += rc_cap[deg] * s_deg;
                    }
                    sp->h_c_cap = hc_cap;
                    eng->mol_hc_cap += hc_cap;
                }
                if (nz_hg) {
                    double hg_cap = 0.0;
                    int32_t rpos = 0;
                    int32_t lls = sp->L_ls <= l_cap ? sp->L_ls : l_cap;
                    for (int32_t deg = 0; deg <= lls; ++deg) {
                        int32_t nd = (deg + 1) * (deg + 2) / 2;
                        double s_deg = 0.0;
                        for (int32_t j = 0; j < nd; ++j) {
                            size_t hid = h_pos + (size_t)rpos++;
                            s_deg += fabs(eng->h_jx_tab[hid]) + fabs(eng->h_jy_tab[hid]) + fabs(eng->h_jz_tab[hid]);
                        }
                        hg_cap += rc_cap[deg] * s_deg;
                    }
                    sp->h_g_cap = (1.0 + (eng->need_breit ? 3.0 : 0.0)) * hg_cap;
                    eng->mol_hg_cap += sp->h_g_cap;
                }
            }
            h_pos += (size_t)n_tuv;
        }
    }

    free(Ex);
    free(f_re);
    free(f_im);
    if (eng->n_sp_pairs > 1u) {
        qsort(eng->sp_pairs, eng->n_sp_pairs, sizeof(aim_4c_sp_pair), aim_4c_sp_pair_cmp);
    }
    return AIM_OK;
}


static inline double aim_4c_dot(const double * restrict a, const double * restrict b, int32_t n)
{
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    int32_t i = 0;
    for (; i + 3 < n; i += 4) {
        s0 += a[i + 0] * b[i + 0];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
    }
    for (; i < n; ++i) s0 += a[i] * b[i];
    return (s0 + s1) + (s2 + s3);
}

static inline double aim_4c_dot16(const double * restrict a, const double * restrict b)
{
    double s0 = (a[0] * b[0] + a[4] * b[4]) + (a[8] * b[8]  + a[12] * b[12]);
    double s1 = (a[1] * b[1] + a[5] * b[5]) + (a[9] * b[9]  + a[13] * b[13]);
    double s2 = (a[2] * b[2] + a[6] * b[6]) + (a[10] * b[10] + a[14] * b[14]);
    double s3 = (a[3] * b[3] + a[7] * b[7]) + (a[11] * b[11] + a[15] * b[15]);
    return (s0 + s1) + (s2 + s3);
}

typedef struct aim_4c_bie_1d_ws {
    double rc_vut[13][13][14];
    double cz[7][7][13][14];
    double czy[49][49][14];
    double (*rk_vut)[15][16];
    double (*kz)[7][3][15][16];
    double (*kzy)[6][14];
} aim_4c_bie_1d_ws;

static inline void aim_4c_asymptotic_seeds(
    int32_t L_c, int32_t L_rk, double R, double invR2, double inv_p32, double inv_2p,
    int32_t need_rk, double * restrict seedC, double * restrict seedK)
{
    int32_t L_top = (need_rk && L_rk > L_c) ? L_rk : L_c;
    double cn = 1.0 / R;
    seedC[0] = inv_p32 * cn;
    if (need_rk) {
        seedK[0] = inv_p32 * (R + inv_2p * cn);
    }
    for (int32_t n = 1; n <= L_top; ++n) {
        double prev = cn;
        cn *= (-(double)(2 * n - 1) * invR2);
        if (n <= L_c) seedC[n] = inv_p32 * cn;
        if (need_rk && n <= L_rk) seedK[n] = inv_p32 * (prev + inv_2p * cn);
    }
}

static void aim_4c_build_sc_mc(
    int32_t max_L, const double Ed[13][13], const double * restrict CA,
    const uint16_t tuv_lut[15][15][15], double * restrict mc_buf)
{
    for (int32_t nx = 0; nx <= max_L; ++nx) {
        int32_t tx0 = nx & 1;
        for (int32_t ny = 0; ny <= max_L - nx; ++ny) {
            int32_t ty0 = ny & 1;
            for (int32_t nz = 0; nz <= max_L - nx - ny; ++nz) {
                int32_t tz0 = nz & 1;
                double * restrict dst = mc_buf + (size_t)tuv_lut[nx][ny][nz] * 7u;
                int32_t m_max = (nx >> 1) + (ny >> 1) + (nz >> 1);
                for (int32_t m = 0; m <= m_max; ++m) dst[m] = 0.0;
                for (int32_t t = tx0; t <= nx; t += 2) {
                    double ex = Ed[nx][t];
                    int32_t ax = (t - tx0) >> 1;
                    for (int32_t u = ty0; u <= ny; u += 2) {
                        double exy = ex * Ed[ny][u];
                        int32_t axy = ax + ((u - ty0) >> 1);
                        for (int32_t v = tz0; v <= nz; v += 2) {
                            int32_t m = axy + ((v - tz0) >> 1);
                            dst[m] += exy * Ed[nz][v] * CA[tuv_lut[t][u][v]];
                        }
                    }
                }
            }
        }
    }
}

static void aim_4c_build_sc_mk(
    int32_t max_L_ls, const double Ed[13][13],
    const double * restrict CA, const double * restrict GA,
    const uint16_t tuv_lut[15][15][15], double * restrict mk_buf)
{
    for (int32_t nx = 0; nx <= max_L_ls; ++nx) {
        int32_t tx0 = nx & 1;
        for (int32_t ny = 0; ny <= max_L_ls - nx; ++ny) {
            int32_t ty0 = ny & 1;
            for (int32_t nz = 0; nz <= max_L_ls - nx - ny; ++nz) {
                int32_t tz0 = nz & 1;
                double * restrict dst = mk_buf + (size_t)tuv_lut[nx][ny][nz] * 48u;
                int32_t m1 = (nx >> 1) + (ny >> 1) + (nz >> 1) + 1;
                for (int32_t ab = 0; ab < 6; ++ab) {
                    for (int32_t m = 0; m <= m1; ++m) dst[(size_t)ab * 8u + (size_t)m] = 0.0;
                }
                for (int32_t t = tx0; t <= nx; t += 2) {
                    double ex = Ed[nx][t];
                    int32_t ax = (t - tx0) >> 1;
                    for (int32_t u = ty0; u <= ny; u += 2) {
                        double exy = ex * Ed[ny][u];
                        int32_t axy = ax + ((u - ty0) >> 1);
                        for (int32_t v = tz0; v <= nz; v += 2) {
                            int32_t m = axy + ((v - tz0) >> 1);
                            double w = exy * Ed[nz][v];
                            uint16_t ixx = tuv_lut[t + 2][u][v];
                            uint16_t ixy = tuv_lut[t + 1][u + 1][v];
                            uint16_t ixz = tuv_lut[t + 1][u][v + 1];
                            uint16_t iyy = tuv_lut[t][u + 2][v];
                            uint16_t iyz = tuv_lut[t][u + 1][v + 1];
                            uint16_t izz = tuv_lut[t][u][v + 2];
                            dst[0u * 8u + (size_t)m] += w * GA[ixx]; dst[0u * 8u + (size_t)(m + 1)] += w * CA[ixx];
                            dst[1u * 8u + (size_t)m] += w * GA[ixy]; dst[1u * 8u + (size_t)(m + 1)] += w * CA[ixy];
                            dst[2u * 8u + (size_t)m] += w * GA[ixz]; dst[2u * 8u + (size_t)(m + 1)] += w * CA[ixz];
                            dst[3u * 8u + (size_t)m] += w * GA[iyy]; dst[3u * 8u + (size_t)(m + 1)] += w * CA[iyy];
                            dst[4u * 8u + (size_t)m] += w * GA[iyz]; dst[4u * 8u + (size_t)(m + 1)] += w * CA[iyz];
                            dst[5u * 8u + (size_t)m] += w * GA[izz]; dst[5u * 8u + (size_t)(m + 1)] += w * CA[izz];
                        }
                    }
                }
            }
        }
    }
}

/* Computes W_diag_sum and symmetric components {W00, W01+W10, W02+W20, W11, W12+W21, W22}
 * directly from Y_pack[ap] and Y_pack[bp] without A_pack memory traffic. */
static inline void aim_4c_eval_W_direct(
    const double * restrict ya, const double * restrict yb,
    double * restrict W_diag_sum, double W_sym[6])
{
    static const int32_t p_xy[4] = {3, 2, 1, 0};
    static const int32_t p_z[4]  = {2, 3, 0, 1};
    const double * restrict a0r = ya, * restrict a0i = ya + 4, * restrict a1r = ya + 8, * restrict a1i = ya + 12;
    const double * restrict b0r = yb, * restrict b0i = yb + 4, * restrict b1r = yb + 8, * restrict b1i = yb + 12;

    double s00_r = 0.0, s11_r = 0.0, d00_i = 0.0, d11_i = 0.0;
    double x01_r = 0.0, x01_i = 0.0, x10_r = 0.0, x10_i = 0.0;
    double y01_r = 0.0, y01_i = 0.0, y10_r = 0.0, y10_i = 0.0;
    for (int32_t c = 0; c < 4; ++c) {
        int32_t pa = p_xy[c];
        double sgn = (c & 1) ? -1.0 : 1.0;
        double r00 = a0r[pa] * b0r[c] + a0i[pa] * b0i[c];
        double i00 = a0r[pa] * b0i[c] - a0i[pa] * b0r[c];
        double r11 = a1r[pa] * b1r[c] + a1i[pa] * b1i[c];
        double i11 = a1r[pa] * b1i[c] - a1i[pa] * b1r[c];
        double r01 = a0r[pa] * b1r[c] + a0i[pa] * b1i[c];
        double i01 = a0r[pa] * b1i[c] - a0i[pa] * b1r[c];
        double r10 = a1r[pa] * b0r[c] + a1i[pa] * b0i[c];
        double i10 = a1r[pa] * b0i[c] - a1i[pa] * b0r[c];
        s00_r += r00; s11_r += r11;
        x01_r += r01; x01_i += i01; x10_r += r10; x10_i += i10;
        d00_i += sgn * i00; d11_i += sgn * i11;
        y01_r += sgn * r01; y01_i += sgn * i01; y10_r += sgn * r10; y10_i += sgn * i10;
    }
    double w00 = x01_r + x10_r, w01 = x01_i - x10_i, w02 = s00_r - s11_r;
    double w10 = y01_i + y10_i, w11 = y10_r - y01_r, w12 = d00_i - d11_i;

    double z00_r = 0.0, z11_r = 0.0, z01_r = 0.0, z01_i = 0.0, z10_r = 0.0, z10_i = 0.0;
    for (int32_t c = 0; c < 4; ++c) {
        int32_t pa = p_z[c];
        double sgn = (c & 1) ? -1.0 : 1.0;
        z00_r += sgn * (a0r[pa] * b0r[c] + a0i[pa] * b0i[c]);
        z11_r += sgn * (a1r[pa] * b1r[c] + a1i[pa] * b1i[c]);
        z01_r += sgn * (a0r[pa] * b1r[c] + a0i[pa] * b1i[c]);
        z01_i += sgn * (a0r[pa] * b1i[c] - a0i[pa] * b1r[c]);
        z10_r += sgn * (a1r[pa] * b0r[c] + a1i[pa] * b0i[c]);
        z10_i += sgn * (a1r[pa] * b0i[c] - a1i[pa] * b0r[c]);
    }
    double w20 = z01_r + z10_r, w21 = z01_i - z10_i, w22 = z00_r - z11_r;

    *W_diag_sum = w00 + w11 + w22;
    W_sym[0] = w00; W_sym[1] = w01 + w10; W_sym[2] = w02 + w20;
    W_sym[3] = w11; W_sym[4] = w12 + w21; W_sym[5] = w22;
}

static inline double aim_4c_eval_wb_k2(
    const double * restrict cx, const double * restrict zx, int32_t nk,
    double ik_xx, double ik_xy, double ik_xz, double ik_yy, double ik_yz, double ik_zz)
{
    double wb = 0.0;
    for (int32_t x = 0; x < nk; ++x, cx += 4, zx += 12) {
        double z1r0 = zx[0], z1i0 = zx[1], z1r1 = zx[2],  z1i1 = zx[3];
        double z2r0 = zx[4], z2i0 = zx[5], z2r1 = zx[6],  z2i1 = zx[7];
        double z3r0 = zx[8], z3i0 = zx[9], z3r1 = zx[10], z3i1 = zx[11];
        double q0r = ik_xx * z1r1 + ik_xy * (z1i1 + z2r1) + ik_xz * (z3r1 + z1r0) +
                     ik_yy * z2i1 + ik_yz * (z2r0 + z3i1) + ik_zz * z3r0;
        double q0i = ik_xx * z1i1 + ik_xy * (-z1r1 + z2i1) + ik_xz * (z3i1 + z1i0) -
                     ik_yy * z2r1 + ik_yz * (z2i0 - z3r1) + ik_zz * z3i0;
        double q1r = ik_xx * z1r0 + ik_xy * (-z1i0 + z2r0) + ik_xz * (z3r0 - z1r1) -
                     ik_yy * z2i0 + ik_yz * (-z2r1 - z3i0) - ik_zz * z3r1;
        double q1i = ik_xx * z1i0 + ik_xy * (z1r0 + z2i0) + ik_xz * (z3i0 - z1i1) +
                     ik_yy * z2r0 + ik_yz * (-z2i1 + z3r0) - ik_zz * z3i1;
        wb += (cx[0] * q0r + cx[1] * q0i) + (cx[2] * q1r + cx[3] * q1i);
    }
    return wb;
}

static inline void aim_4c_eval_wgb_k2(
    const double * restrict cx, const double * restrict zx, int32_t nk,
    double ik_xx, double ik_xy, double ik_xz, double ik_yy, double ik_yz, double ik_zz,
    double * restrict wg_out, double * restrict wb_out)
{
    double wg = 0.0, wb = 0.0;
    for (int32_t x = 0; x < nk; ++x, cx += 4, zx += 12) {
        double z1r0 = zx[0], z1i0 = zx[1], z1r1 = zx[2],  z1i1 = zx[3];
        double z2r0 = zx[4], z2i0 = zx[5], z2r1 = zx[6],  z2i1 = zx[7];
        double z3r0 = zx[8], z3i0 = zx[9], z3r1 = zx[10], z3i1 = zx[11];
        double g0r = -(z1r1 + z2i1 + z3r0);
        double g0i = -(z1i1 - z2r1 + z3i0);
        double g1r = -(z1r0 - z2i0 - z3r1);
        double g1i = -(z1i0 + z2r0 - z3i1);
        double q0r = ik_xx * z1r1 + ik_xy * (z1i1 + z2r1) + ik_xz * (z3r1 + z1r0) +
                     ik_yy * z2i1 + ik_yz * (z2r0 + z3i1) + ik_zz * z3r0;
        double q0i = ik_xx * z1i1 + ik_xy * (-z1r1 + z2i1) + ik_xz * (z3i1 + z1i0) -
                     ik_yy * z2r1 + ik_yz * (z2i0 - z3r1) + ik_zz * z3i0;
        double q1r = ik_xx * z1r0 + ik_xy * (-z1i0 + z2r0) + ik_xz * (z3r0 - z1r1) -
                     ik_yy * z2i0 + ik_yz * (-z2r1 - z3i0) - ik_zz * z3r1;
        double q1i = ik_xx * z1i0 + ik_xy * (z1r0 + z2i0) + ik_xz * (z3i0 - z1i1) +
                     ik_yy * z2r0 + ik_yz * (-z2i1 + z3r0) - ik_zz * z3i1;
        double c0 = cx[0], c1 = cx[1], c2 = cx[2], c3 = cx[3];
        wg += (c0 * g0r + c1 * g0i) + (c2 * g1r + c3 * g1i);
        wb += (c0 * q0r + c1 * q0i) + (c2 * q1r + c3 * q1i);
    }
    *wg_out = wg;
    *wb_out = wb;
}

/* AOM upper triangle S_{pq}(A) += w * psi_p^\dagger * psi_q at one point; the amplitudes are those of the active spinors */
static void aim_4c_aom_accumulate_point(int32_t n_act, const double *psi_re, const double *psi_im, double w,
                                        double * restrict aom_re, double * restrict aom_im)
{
    for (int32_t p = 0; p < n_act; ++p) {
        const double *pr = psi_re + (size_t)p * 4u, *pi = psi_im + (size_t)p * 4u;
        if ((fabs(pr[0]) + fabs(pr[1]) + fabs(pr[2]) + fabs(pr[3]) +
             fabs(pi[0]) + fabs(pi[1]) + fabs(pi[2]) + fabs(pi[3])) == 0.0) continue;
        double * restrict aomr = aom_re + (size_t)p * (size_t)n_act;
        double * restrict aomi = aom_im + (size_t)p * (size_t)n_act;
        for (int32_t q = p; q < n_act; ++q) {
            const double *qr = psi_re + (size_t)q * 4u, *qi = psi_im + (size_t)q * 4u;
            if ((fabs(qr[0]) + fabs(qr[1]) + fabs(qr[2]) + fabs(qr[3]) +
                 fabs(qi[0]) + fabs(qi[1]) + fabs(qi[2]) + fabs(qi[3])) == 0.0) continue;
            double sr = 0.0, si = 0.0;
            for (int32_t c = 0; c < 4; ++c) {
                sr += pr[c] * qr[c] + pi[c] * qi[c];
                si += pr[c] * qi[c] - pi[c] * qr[c];
            }
            aomr[q] += w * sr;
            aomi[q] += w * si;
        }
    }
}

AIM_INTERNAL void aim_4c_bie_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_4c_bie_worker_ctx *w = (aim_4c_bie_worker_ctx *)arg;
    const aim_4c_bie_engine *eng = w->eng;
    const aim_wfx_4c_density *d = eng->d;
    if (tid < 0 || tid >= w->n_threads) return;

    aim_4c_atom_bie *acc = &w->thread_acc[tid];
    const int32_t n_act = d->n_active_spinors;
    const int32_t nk = eng->n_k2_act;
    const int32_t n_act_prims = eng->n_act_prims;
    const int32_t nk_prims = eng->n_k2_prims;
    if (n_act <= 0) return;

    double * restrict aom_re = (eng->need_aom && w->thread_aom_re)
                                   ? w->thread_aom_re + (size_t)tid * (size_t)n_act * (size_t)n_act : NULL;
    double * restrict aom_im = (eng->need_aom && w->thread_aom_im)
                                   ? w->thread_aom_im + (size_t)tid * (size_t)n_act * (size_t)n_act : NULL;

    double *psi_re = (double *)malloc((size_t)n_act * 4u * sizeof(double));
    double *psi_im = (double *)malloc((size_t)n_act * 4u * sizeof(double));
    double *tilde_re = (double *)malloc((size_t)n_act * 4u * sizeof(double));
    double *tilde_im = (double *)malloc((size_t)n_act * 4u * sizeof(double));
    /* Y_pack[ap * 16]: ya0r[4], ya0i[4], ya1r[4], ya1i[4] */
    double *Y_pack = (double *)malloc((n_act_prims > 0 ? (size_t)n_act_prims : 1u) * 16u * sizeof(double));
    double *G_pack = eng->need_gaunt
                         ? (double *)malloc((n_act_prims > 0 ? (size_t)n_act_prims : 1u) * 16u * sizeof(double)) : NULL;

    double *T_re = nk > 0 ? (double *)malloc(4u * (size_t)nk * (size_t)nk * sizeof(double)) : NULL;
    double *T_im = nk > 0 ? (double *)malloc(4u * (size_t)nk * (size_t)nk * sizeof(double)) : NULL;
    double *A_re = nk > 0 ? (double *)malloc(4u * (size_t)nk * (size_t)nk * sizeof(double)) : NULL;
    double *A_im = nk > 0 ? (double *)malloc(4u * (size_t)nk * (size_t)nk * sizeof(double)) : NULL;
    double *Z0_pack = (nk > 0 && nk_prims > 0)
                          ? (double *)malloc((size_t)nk_prims * 4u * (size_t)nk * sizeof(double)) : NULL;
    double *Zg_pack = (nk > 0 && nk_prims > 0 && eng->need_gaunt)
                          ? (double *)malloc((size_t)nk_prims * 4u * (size_t)nk * sizeof(double)) : NULL;
    double *Zb_xpack = (nk > 0 && nk_prims > 0 && eng->need_breit)
                           ? (double *)malloc((size_t)nk_prims * 12u * (size_t)nk * sizeof(double)) : NULL;
    double *zop_tmp = (nk > 0 && nk_prims > 0 && eng->need_gaunt && !eng->need_breit)
                          ? (double *)malloc(12u * (size_t)nk * sizeof(double)) : NULL;

    double *prim_y_l2 = (double *)calloc(n_act_prims > 0 ? (size_t)n_act_prims : 1u, sizeof(double));
    double *prim_g_l2 = eng->need_gaunt
                            ? (double *)calloc(n_act_prims > 0 ? (size_t)n_act_prims : 1u, sizeof(double)) : NULL;
    double *prim_z0_l2 = (nk > 0 && nk_prims > 0)
                             ? (double *)calloc((size_t)nk_prims, sizeof(double)) : NULL;
    double *prim_zg_l2 = (nk > 0 && nk_prims > 0 && eng->need_gaunt)
                             ? (double *)calloc((size_t)nk_prims, sizeof(double)) : NULL;
    double *prim_zb_l2 = (nk > 0 && nk_prims > 0 && eng->need_breit)
                             ? (double *)calloc((size_t)nk_prims, sizeof(double)) : NULL;

    double *sh_y_l2  = (double *)calloc(eng->n_shells > 0 ? (size_t)eng->n_shells * 2u : 2u, sizeof(double));
    double *sh_g_l2  = eng->need_gaunt
                           ? (double *)calloc(eng->n_shells > 0 ? (size_t)eng->n_shells * 2u : 2u, sizeof(double)) : NULL;
    double *sh_z0_l2 = (nk > 0 && nk_prims > 0)
                           ? (double *)calloc(eng->n_shells > 0 ? (size_t)eng->n_shells * 2u : 2u, sizeof(double)) : NULL;
    double *sh_zg_l2 = (nk > 0 && nk_prims > 0 && eng->need_gaunt)
                           ? (double *)calloc(eng->n_shells > 0 ? (size_t)eng->n_shells * 2u : 2u, sizeof(double)) : NULL;
    double *sh_zb_l2 = (nk > 0 && nk_prims > 0 && eng->need_breit)
                           ? (double *)calloc(eng->n_shells > 0 ? (size_t)eng->n_shells * 2u : 2u, sizeof(double)) : NULL;

    aim_4c_bie_1d_ws *ws1d = (aim_4c_bie_1d_ws *)malloc(sizeof(aim_4c_bie_1d_ws));
    if (ws1d) {
        ws1d->rk_vut = NULL;
        ws1d->kz = NULL;
        ws1d->kzy = NULL;
        if (eng->need_breit && eng->max_ls_ayz_pairs > 0) {
            ws1d->rk_vut = malloc(15u * sizeof(*ws1d->rk_vut));
            ws1d->kz     = malloc(7u * sizeof(*ws1d->kz));
            ws1d->kzy    = malloc((size_t)eng->max_ls_ayz_pairs * sizeof(*ws1d->kzy));
        }
    }

    int32_t max_sc_mc_L = 0, max_sc_lls_L = -1;
    for (int32_t c = 0; c < eng->n_sc_centers; ++c) {
        if (eng->sc_max_mc[c] > max_sc_mc_L) max_sc_mc_L = eng->sc_max_mc[c];
        if (eng->sc_max_lls[c] > max_sc_lls_L) max_sc_lls_L = eng->sc_max_lls[c];
    }
    size_t n_sc_mc_mono = (eng->n_sc_centers > 0) ? (size_t)aim_tuv_idx(max_sc_mc_L + 1, 0, 0) : 0u;
    size_t n_sc_mk_mono = (eng->n_sc_centers > 0 && eng->need_breit && max_sc_lls_L >= 0)
                              ? (size_t)aim_tuv_idx(max_sc_lls_L + 1, 0, 0) : 0u;
    double *sc_mc = n_sc_mc_mono > 0u ? (double *)malloc(n_sc_mc_mono * 7u * sizeof(double)) : NULL;
    double *sc_mk = n_sc_mk_mono > 0u ? (double *)malloc(n_sc_mk_mono * 48u * sizeof(double)) : NULL;
    int32_t max_sp_L = 0;
    for (size_t sp_i = 0; sp_i < eng->n_sp_pairs; ++sp_i) {
        const aim_4c_sp_pair *sp = &eng->sp_pairs[sp_i];
        int32_t top = sp->L_pair;
        if (eng->need_breit && sp->L_ls + 2 > top) top = sp->L_ls + 2;
        if (top > max_sp_L) max_sp_L = top;
    }
    if (max_sp_L < 14) max_sp_L = 14;
    size_t max_ntuv = (size_t)(max_sp_L + 1) * (size_t)(max_sp_L + 2) * (size_t)(max_sp_L + 3) / 6u;
    double *r_work = (double *)malloc(4u * max_ntuv * sizeof(double));

    int mem_ok = (psi_re && psi_im && tilde_re && tilde_im && Y_pack && prim_y_l2 && sh_y_l2 && ws1d && r_work &&
                  (!eng->need_gaunt || (G_pack && prim_g_l2 && sh_g_l2)) &&
                  (!(eng->need_breit && eng->max_ls_ayz_pairs > 0) || (ws1d->rk_vut && ws1d->kz && ws1d->kzy)) &&
                  (n_sc_mc_mono == 0u || sc_mc) &&
                  (n_sc_mk_mono == 0u || sc_mk) &&
                  (nk <= 0 || (T_re && T_im && A_re && A_im &&
                               (nk_prims <= 0 || (Z0_pack && prim_z0_l2 && sh_z0_l2 &&
                                                  (!eng->need_gaunt || (Zg_pack && prim_zg_l2 && sh_zg_l2 &&
                                                                        (eng->need_breit || zop_tmp) &&
                                                                        (!eng->need_breit || (Zb_xpack && prim_zb_l2 && sh_zb_l2)))))))));
    if (!mem_ok) {
        free(psi_re); free(psi_im); free(tilde_re); free(tilde_im);
        free(Y_pack); free(G_pack);
        free(T_re); free(T_im); free(A_re); free(A_im);
        free(Z0_pack); free(Zg_pack); free(Zb_xpack); free(zop_tmp);
        free(prim_y_l2); free(prim_g_l2); free(prim_z0_l2); free(prim_zg_l2); free(prim_zb_l2);
        free(sh_y_l2); free(sh_g_l2); free(sh_z0_l2); free(sh_zg_l2); free(sh_zb_l2);
        if (ws1d) { free(ws1d->rk_vut); free(ws1d->kz); free(ws1d->kzy); free(ws1d); }
        free(sc_mc); free(sc_mk); free(r_work);
        return;
    }

    const double eff_pop_tol = (w->pop_tol > 0.0) ? w->pop_tol : 5e-5;
    const double base_pt_tol = fmin(5e-7, fmax(1e-16, 1e-2 * eff_pop_tol * eff_pop_tol));
    const double sp_denom = fmax(1.0, sqrt((double)(eng->n_sp_pairs + 1u)));
    const double pp_denom = fmax(1.0, 2.0 * sqrt((double)(eng->n_prim_pairs + 1u)));
    const int have_k2 = (nk > 0 && eng->n_k2_nz > 0 && nk_prims > 0 && eng->c_k2_pack != NULL);

    double *RC = r_work, *RK = r_work + max_ntuv;
    double *sc_CA = r_work + 2u * max_ntuv, *sc_GA = r_work + 3u * max_ntuv;
    double F[AIM_MAX_LPAIR + 3], seed[AIM_MAX_LPAIR + 3], seed_k[AIM_MAX_LPAIR + 3];
    double sc_deg_CA[AIM_MAX_LPAIR + 3], sc_deg_GA[AIM_MAX_LPAIR + 3];
    for (aim_int idx = begin; idx < end; ++idx) {
        const double *pt = &w->xyz[3u * (size_t)idx];
        const double w_in = w->q_override ? w->q_override[idx] : w->wts[idx];
        if (w_in == 0.0) continue;

        if (aim_wfx_4c_eval_amplitudes(d, pt, psi_re, psi_im, NULL) != AIM_OK) continue;
        double rho_full = 0.0;
        if (eng->comp_keep != 3u && w->q_override) {
            /* Compressed points carry q = integral of the full density over their cell, so the
             * volume weight q / rho uses the unmasked density. */
            for (size_t k = 0; k < d->n_nz; ++k) {
                int32_t p = d->nz_ai_p[k], s2 = d->nz_ai_q[k];
                const double *pr = psi_re + (size_t)p * 4u, *pi = psi_im + (size_t)p * 4u;
                const double *qr = psi_re + (size_t)s2 * 4u, *qi = psi_im + (size_t)s2 * 4u;
                for (int32_t c = 0; c < 4; ++c) {
                    rho_full += d->nz_re[k] * (pr[c] * qr[c] + pi[c] * qi[c]) -
                                d->nz_im[k] * (pr[c] * qi[c] - pi[c] * qr[c]);
                }
            }
        }
        if (eng->comp_keep != 3u) {
            /* Amplitude slots per spinor: large alpha, large beta, small alpha, small beta. */
            const size_t c0 = (eng->comp_keep == 1u) ? 2u : 0u;
            for (size_t p = 0; p < (size_t)n_act; ++p) {
                psi_re[p * 4u + c0] = 0.0; psi_re[p * 4u + c0 + 1u] = 0.0;
                psi_im[p * 4u + c0] = 0.0; psi_im[p * 4u + c0 + 1u] = 0.0;
            }
        }
        int any_psi_nz = 0;
        for (size_t p = 0; p < (size_t)n_act * 4u; ++p) {
            if (psi_re[p] != 0.0 || psi_im[p] != 0.0) { any_psi_nz = 1; break; }
        }
        if (!any_psi_nz) continue;

        if (w->pass_mode == AIM_4C_PASS_AOM_ONLY) {
            /* a partner whose density and potentials are its representative's: only S_A(p,q) is its own */
            if (aom_re) aim_4c_aom_accumulate_point(n_act, psi_re, psi_im, w_in, aom_re, aom_im);
            continue;
        }

        double rho1 = 0.0;
        double a1_H[3] = {0.0, 0.0, 0.0};
        memset(tilde_re, 0, (size_t)n_act * 4u * sizeof(double));
        memset(tilde_im, 0, (size_t)n_act * 4u * sizeof(double));
        for (size_t k = 0; k < d->n_nz; ++k) {
            int32_t p = d->nz_ai_p[k], s = d->nz_ai_q[k];
            double dr = d->nz_re[k], di = d->nz_im[k];
            const double *pr = psi_re + (size_t)p * 4u, *pi = psi_im + (size_t)p * 4u;
            const double *qr = psi_re + (size_t)s * 4u, *qi = psi_im + (size_t)s * 4u;
            for (int32_t c = 0; c < 4; ++c) {
                double abr = pr[c] * qr[c] + pi[c] * qi[c];
                double abi = pr[c] * qi[c] - pi[c] * qr[c];
                rho1 += dr * abr - di * abi;
                tilde_re[(size_t)s * 4u + (size_t)c] += dr * pr[c] + di * pi[c];
                tilde_im[(size_t)s * 4u + (size_t)c] += di * pr[c] - dr * pi[c];
            }
            if (eng->need_gaunt) {
                static const int partner[4] = {3, 2, 1, 0};
                double bx_r = 0.0, bx_i = 0.0, by_r = 0.0, by_i = 0.0, bz_r = 0.0, bz_i = 0.0;
                for (int32_t c = 0; c < 4; ++c) {
                    int32_t pc = partner[c];
                    double r1 = pr[c] * qr[pc] + pi[c] * qi[pc];
                    double i1 = pr[c] * qi[pc] - pi[c] * qr[pc];
                    bx_r += r1; bx_i += i1;
                    double sy_sgn = (c == 0 || c == 2) ? -1.0 : 1.0;
                    by_r += -sy_sgn * i1;
                    by_i += sy_sgn * r1;
                    int32_t zc = (c < 2) ? (c + 2) : (c - 2);
                    double sz_sgn = (c == 0 || c == 2) ? 1.0 : -1.0;
                    bz_r += sz_sgn * (pr[c] * qr[zc] + pi[c] * qi[zc]);
                    bz_i += sz_sgn * (pr[c] * qi[zc] - pi[c] * qr[zc]);
                }
                a1_H[0] += dr * bx_r - di * bx_i;
                a1_H[1] += dr * by_r - di * by_i;
                a1_H[2] += dr * bz_r - di * bz_i;
            }
        }

        const double rho_w = (eng->comp_keep != 3u && w->q_override) ? rho_full : rho1;
        if (w->q_override && rho_w <= 0.0) continue;
        const double w1 = w->q_override ? (w_in / rho_w) : w_in;
        if (w1 == 0.0) continue;

        if (w->pass_mode != 2) {
            /* V_ne (point or finite Gaussian nuclear charge distribution) */
            for (int32_t b = 0; b < d->n_atoms; ++b) {
                double zb = d->atomic_Z[b];
                if (zb == 0.0) continue;
                double rx = pt[0] - d->atom_xyz[3 * b + 0];
                double ry = pt[1] - d->atom_xyz[3 * b + 1];
                double rz = pt[2] - d->atom_xyz[3 * b + 2];
                double rb = sqrt(rx * rx + ry * ry + rz * rz);
                double zeta = d->nuclear_zeta ? d->nuclear_zeta[b] : 0.0;
                double pot = 0.0;
                if (zeta > 0.0) {
                    pot = aim_nuclear_gaussian_potential(zb, zeta, rb);
                } else if (rb > 1e-14) {
                    pot = zb / rb;
                }
                if (pot != 0.0) {
                    double dv = -w1 * pot * rho1;
                    if (b == w->target_atom) acc->V_ne_self += dv;
                    else acc->V_ne_other += dv;
                }
            }

            /* AOM upper triangle S_{pq}(A) += w1 * psi_p^\dagger * psi_q */
            if (aom_re) aim_4c_aom_accumulate_point(n_act, psi_re, psi_im, w1, aom_re, aom_im);
        }
        if (w->pass_mode == 1) {
            if (w->rho1_out) w->rho1_out[idx] = rho1;
            continue;
        }
        if (!eng->need_coul && !eng->need_gaunt && !eng->need_breit) continue; /* V_ne and AOM are done */
        const double w_abs = fabs(w1);
        const double wt_scale = (w_abs < 1e-8) ? fmin(1e4, 1e-8 / fmax(1e-12, w_abs))
                                               : (1.0 / fmax(1.0, w_abs));
        const double pt_err_tol  = base_pt_tol * wt_scale;
        const double sp_skip_tol = pt_err_tol / sp_denom;
        const double pp_post_tol = pt_err_tol / pp_denom;
        const double pp_pre_tol  = 0.5 * pp_post_tol;

        /* Transform tilde -> Y_pack[ap, 0..15] (+ G_pack for L-S Gaunt) & exact L2 norms */
        for (int32_t ap = 0; ap < n_act_prims; ++ap) {
            double * restrict yp = Y_pack + (size_t)ap * 16u;
            for (int32_t sp = 0; sp < 2; ++sp) {
                const double * restrict cr = eng->c_act_re + ((size_t)ap * 2u + (size_t)sp) * (size_t)n_act;
                const double * restrict ci = eng->c_act_im + ((size_t)ap * 2u + (size_t)sp) * (size_t)n_act;
                double yr[4] = {0.0}, yi[4] = {0.0};
                for (int32_t s = 0; s < n_act; ++s) {
                    double crs = cr[s], cis = ci[s];
                    if (crs == 0.0 && cis == 0.0) continue;
                    const double * restrict tr = tilde_re + (size_t)s * 4u;
                    const double * restrict ti = tilde_im + (size_t)s * 4u;
                    for (int32_t c1 = 0; c1 < 4; ++c1) {
                        yr[c1] += tr[c1] * crs - ti[c1] * cis;
                        yi[c1] += tr[c1] * cis + ti[c1] * crs;
                    }
                }
                double * restrict ysp = yp + (size_t)sp * 8u;
                for (int32_t c1 = 0; c1 < 4; ++c1) {
                    ysp[c1] = yr[c1];
                    ysp[4 + c1] = yi[c1];
                }
            }
            prim_y_l2[ap] = sqrt(aim_4c_dot16(yp, yp));
            if (G_pack) {
                double * restrict gp = G_pack + (size_t)ap * 16u;
                const double *a0r = yp, *a0i = yp + 4, *a1r = yp + 8, *a1i = yp + 12;
                gp[0]  = 2.0 * a1r[3] + a0r[2]; gp[1]  = -a0r[3];
                gp[2]  = 2.0 * a1r[1] + a0r[0]; gp[3]  = -a0r[1];
                gp[4]  = 2.0 * a1i[3] + a0i[2]; gp[5]  = -a0i[3];
                gp[6]  = 2.0 * a1i[1] + a0i[0]; gp[7]  = -a0i[1];
                gp[8]  = -a1r[2];               gp[9]  = 2.0 * a0r[2] + a1r[3];
                gp[10] = -a1r[0];               gp[11] = 2.0 * a0r[0] + a1r[1];
                gp[12] = -a1i[2];               gp[13] = 2.0 * a0i[2] + a1i[3];
                gp[14] = -a1i[0];               gp[15] = 2.0 * a0i[0] + a1i[1];
                prim_g_l2[ap] = sqrt(aim_4c_dot16(gp, gp));
            }
        }
        double max_sh_y_l2 = 0.0;
        for (int32_t sh = 0; sh < eng->n_shells; ++sh) {
            double ym[2] = {0.0, 0.0}, gm[2] = {0.0, 0.0};
            for (int32_t ia = eng->sh_act_off[sh]; ia < eng->sh_act_off[sh + 1]; ++ia) {
                int32_t mu = eng->sh_act_prims[ia];
                int32_t ap = eng->prim_act_id[mu];
                int32_t cb = d->prim_comp_base[mu] ? 1 : 0;
                if (prim_y_l2[ap] > ym[cb]) ym[cb] = prim_y_l2[ap];
                if (prim_g_l2 && prim_g_l2[ap] > gm[cb]) gm[cb] = prim_g_l2[ap];
            }
            sh_y_l2[2 * sh + 0] = ym[0];
            sh_y_l2[2 * sh + 1] = ym[1];
            if (ym[0] > max_sh_y_l2) max_sh_y_l2 = ym[0];
            if (ym[1] > max_sh_y_l2) max_sh_y_l2 = ym[1];
            if (sh_g_l2) {
                sh_g_l2[2 * sh + 0] = gm[0];
                sh_g_l2[2 * sh + 1] = gm[1];
            }
        }

        /* Active 2-RDM cumulant tensors A^(op)_{uv} -> T^(op)_{xy} -> packed Z0, Zg, Zb */
        const int32_t n_op = eng->need_gaunt ? 4 : 1;
        double max_sh_z_l2 = 0.0;
        if (have_k2) {
            size_t nk2 = (size_t)nk * (size_t)nk;
            for (int32_t u = 0; u < nk; ++u) {
                int32_t pu = d->k2_act_spinors[u];
                const double *pr = psi_re + (size_t)pu * 4u, *pi = psi_im + (size_t)pu * 4u;
                for (int32_t v = 0; v < nk; ++v) {
                    int32_t pv = d->k2_act_spinors[v];
                    const double *qr = psi_re + (size_t)pv * 4u, *qi = psi_im + (size_t)pv * 4u;
                    size_t uv = (size_t)u * (size_t)nk + (size_t)v;
                    double c0r = 0.0, c0i = 0.0;
                    for (int32_t c = 0; c < 4; ++c) {
                        c0r += pr[c] * qr[c] + pi[c] * qi[c];
                        c0i += pr[c] * qi[c] - pi[c] * qr[c];
                    }
                    A_re[uv] = c0r;
                    A_im[uv] = c0i;
                    if (eng->need_gaunt) {
                        static const int partner[4] = {3, 2, 1, 0};
                        double x_r = 0.0, x_i = 0.0, y_r = 0.0, y_i = 0.0, z_r = 0.0, z_i = 0.0;
                        for (int32_t c = 0; c < 4; ++c) {
                            int32_t pc = partner[c];
                            double r1 = pr[c] * qr[pc] + pi[c] * qi[pc];
                            double i1 = pr[c] * qi[pc] - pi[c] * qr[pc];
                            x_r += r1; x_i += i1;
                            double sy_sgn = (c == 0 || c == 2) ? -1.0 : 1.0;
                            y_r += -sy_sgn * i1;
                            y_i += sy_sgn * r1;
                            int32_t zc = (c < 2) ? (c + 2) : (c - 2);
                            double sz_sgn = (c == 0 || c == 2) ? 1.0 : -1.0;
                            z_r += sz_sgn * (pr[c] * qr[zc] + pi[c] * qi[zc]);
                            z_i += sz_sgn * (pr[c] * qi[zc] - pi[c] * qr[zc]);
                        }
                        A_re[nk2 + uv] = x_r; A_im[nk2 + uv] = x_i;
                        A_re[2u * nk2 + uv] = y_r; A_im[2u * nk2 + uv] = y_i;
                        A_re[3u * nk2 + uv] = z_r; A_im[3u * nk2 + uv] = z_i;
                    }
                }
            }
            memset(T_re, 0, (size_t)n_op * nk2 * sizeof(double));
            memset(T_im, 0, (size_t)n_op * nk2 * sizeof(double));
            for (size_t nz = 0; nz < eng->n_k2_nz; ++nz) {
                const aim_4c_k2_nz *knz = &eng->k2_nz[nz];
                size_t uv = (size_t)knz->u * (size_t)nk + (size_t)knz->v;
                size_t xy = (size_t)knz->x * (size_t)nk + (size_t)knz->y;
                double lr = knz->lr, li = knz->li;
                for (int32_t op = 0; op < n_op; ++op) {
                    size_t off = (size_t)op * nk2;
                    double ar = A_re[off + uv], ai = A_im[off + uv];
                    T_re[off + xy] += lr * ar - li * ai;
                    T_im[off + xy] += lr * ai + li * ar;
                }
            }
            for (int32_t kp = 0; kp < nk_prims; ++kp) {
                const double * restrict ckp = eng->c_k2_pack + (size_t)kp * 4u * (size_t)nk;
                double * restrict z0p = Z0_pack + (size_t)kp * 4u * (size_t)nk;
                for (int32_t sp = 0; sp < 2; ++sp) {
                    const double * restrict ckr = ckp + (size_t)(sp * 2) * (size_t)nk;
                    const double * restrict cki = ckr + (size_t)nk;
                    double * restrict zr = z0p + (size_t)(sp * 2) * (size_t)nk;
                    double * restrict zi = zr + (size_t)nk;
                    for (int32_t x = 0; x < nk; ++x) {
                        const double * restrict tr = T_re + (size_t)x * (size_t)nk;
                        const double * restrict ti = T_im + (size_t)x * (size_t)nk;
                        double sr = 0.0, si = 0.0;
                        for (int32_t y = 0; y < nk; ++y) {
                            sr += tr[y] * ckr[y] - ti[y] * cki[y];
                            si += tr[y] * cki[y] + ti[y] * ckr[y];
                        }
                        zr[x] = sr;
                        zi[x] = si;
                    }
                }
                prim_z0_l2[kp] = sqrt(aim_4c_dot(z0p, z0p, 4 * nk));
                if (eng->need_gaunt) {
                    double * restrict zgp = Zg_pack + (size_t)kp * 4u * (size_t)nk;
                    double * restrict zg0r = zgp + 0u * (size_t)nk, * restrict zg0i = zgp + 1u * (size_t)nk;
                    double * restrict zg1r = zgp + 2u * (size_t)nk, * restrict zg1i = zgp + 3u * (size_t)nk;
                    if (eng->need_breit) {
                        double * restrict zbp_x = Zb_xpack + (size_t)kp * 12u * (size_t)nk;
                        double sb2 = 0.0;
                        for (int32_t op = 1; op <= 3; ++op) {
                            const double *top_r = T_re + (size_t)op * nk2;
                            const double *top_i = T_im + (size_t)op * nk2;
                            for (int32_t sp = 0; sp < 2; ++sp) {
                                const double * restrict ckr = ckp + (size_t)(sp * 2) * (size_t)nk;
                                const double * restrict cki = ckr + (size_t)nk;
                                size_t slot = (size_t)(op - 1) * 4u + (size_t)sp * 2u;
                                for (int32_t x = 0; x < nk; ++x) {
                                    const double * restrict tr = top_r + (size_t)x * (size_t)nk;
                                    const double * restrict ti = top_i + (size_t)x * (size_t)nk;
                                    double sr = 0.0, si = 0.0;
                                    for (int32_t y = 0; y < nk; ++y) {
                                        sr += tr[y] * ckr[y] - ti[y] * cki[y];
                                        si += tr[y] * cki[y] + ti[y] * ckr[y];
                                    }
                                    zbp_x[(size_t)x * 12u + slot + 0u] = sr;
                                    zbp_x[(size_t)x * 12u + slot + 1u] = si;
                                    sb2 += sr * sr + si * si;
                                }
                            }
                        }
                        prim_zb_l2[kp] = sqrt(sb2);
                        for (int32_t x = 0; x < nk; ++x) {
                            const double *zx = zbp_x + (size_t)x * 12u;
                            zg0r[x] = -(zx[2] + zx[7] + zx[8]);
                            zg0i[x] = -(zx[3] - zx[6] + zx[9]);
                            zg1r[x] = -(zx[0] - zx[5] - zx[10]);
                            zg1i[x] = -(zx[1] + zx[4] - zx[11]);
                        }
                    } else {
                        double * restrict zbp = zop_tmp;
                        for (int32_t op = 1; op <= 3; ++op) {
                            const double *top_r = T_re + (size_t)op * nk2;
                            const double *top_i = T_im + (size_t)op * nk2;
                            double *dst = zbp + (size_t)(op - 1) * 4u * (size_t)nk;
                            for (int32_t sp = 0; sp < 2; ++sp) {
                                const double * restrict ckr = ckp + (size_t)(sp * 2) * (size_t)nk;
                                const double * restrict cki = ckr + (size_t)nk;
                                double * restrict zr = dst + (size_t)(sp * 2) * (size_t)nk;
                                double * restrict zi = zr + (size_t)nk;
                                for (int32_t x = 0; x < nk; ++x) {
                                    const double * restrict tr = top_r + (size_t)x * (size_t)nk;
                                    const double * restrict ti = top_i + (size_t)x * (size_t)nk;
                                    double sr = 0.0, si = 0.0;
                                    for (int32_t y = 0; y < nk; ++y) {
                                        sr += tr[y] * ckr[y] - ti[y] * cki[y];
                                        si += tr[y] * cki[y] + ti[y] * ckr[y];
                                    }
                                    zr[x] = sr;
                                    zi[x] = si;
                                }
                            }
                        }
                        const double *z1r0 = zbp + 0u * (size_t)nk, *z1i0 = zbp + 1u * (size_t)nk;
                        const double *z1r1 = zbp + 2u * (size_t)nk, *z1i1 = zbp + 3u * (size_t)nk;
                        const double *z2r0 = zbp + 4u * (size_t)nk, *z2i0 = zbp + 5u * (size_t)nk;
                        const double *z2r1 = zbp + 6u * (size_t)nk, *z2i1 = zbp + 7u * (size_t)nk;
                        const double *z3r0 = zbp + 8u * (size_t)nk, *z3i0 = zbp + 9u * (size_t)nk;
                        const double *z3r1 = zbp + 10u * (size_t)nk, *z3i1 = zbp + 11u * (size_t)nk;
                        for (int32_t x = 0; x < nk; ++x) {
                            zg0r[x] = -(z1r1[x] + z2i1[x] + z3r0[x]);
                            zg0i[x] = -(z1i1[x] - z2r1[x] + z3i0[x]);
                            zg1r[x] = -(z1r0[x] - z2i0[x] - z3r1[x]);
                            zg1i[x] = -(z1i0[x] + z2r0[x] - z3i1[x]);
                        }
                    }
                    prim_zg_l2[kp] = sqrt(aim_4c_dot(zgp, zgp, 4 * nk));
                }
            }
            for (int32_t sh = 0; sh < eng->n_shells; ++sh) {
                double z0m[2] = {0.0, 0.0}, zgm[2] = {0.0, 0.0}, zbm[2] = {0.0, 0.0};
                for (int32_t ia = eng->sh_act_off[sh]; ia < eng->sh_act_off[sh + 1]; ++ia) {
                    int32_t mu = eng->sh_act_prims[ia];
                    int32_t kp = eng->prim_k2_id[mu];
                    if (kp < 0) continue;
                    int32_t cb = d->prim_comp_base[mu] ? 1 : 0;
                    if (prim_z0_l2[kp] > z0m[cb]) z0m[cb] = prim_z0_l2[kp];
                    if (prim_zg_l2 && prim_zg_l2[kp] > zgm[cb]) zgm[cb] = prim_zg_l2[kp];
                    if (prim_zb_l2 && prim_zb_l2[kp] > zbm[cb]) zbm[cb] = prim_zb_l2[kp];
                }
                sh_z0_l2[2 * sh + 0] = z0m[0]; sh_z0_l2[2 * sh + 1] = z0m[1];
                if (z0m[0] > max_sh_z_l2) max_sh_z_l2 = z0m[0];
                if (z0m[1] > max_sh_z_l2) max_sh_z_l2 = z0m[1];
                if (sh_zg_l2) {
                    sh_zg_l2[2 * sh + 0] = zgm[0]; sh_zg_l2[2 * sh + 1] = zgm[1];
                    if (zgm[0] > max_sh_z_l2) max_sh_z_l2 = zgm[0];
                    if (zgm[1] > max_sh_z_l2) max_sh_z_l2 = zgm[1];
                }
                if (sh_zb_l2) {
                    sh_zb_l2[2 * sh + 0] = zbm[0]; sh_zb_l2[2 * sh + 1] = zbm[1];
                    if (zbm[0] > max_sh_z_l2) max_sh_z_l2 = zbm[0];
                    if (zbm[1] > max_sh_z_l2) max_sh_z_l2 = zbm[1];
                }
            }
        }

        const double abs_rho1 = fabs(rho1);
        const double a1_H_max = eng->need_gaunt
                                    ? fmax(fabs(a1_H[0]), fmax(fabs(a1_H[1]), fabs(a1_H[2])))
                                    : 0.0;
        const int want_pt_hc = eng->need_coul && (abs_rho1 > 0.0) &&
                               (abs_rho1 * eng->mol_hc_cap >= 0.01 * pt_err_tol);
        const int want_pt_hg = eng->need_gaunt && (a1_H_max > 0.0) &&
                               (a1_H_max * eng->mol_hg_cap >= 0.01 * pt_err_tol);
        if (!want_pt_hc && !want_pt_hg && max_sh_y_l2 == 0.0 && max_sh_z_l2 == 0.0) {
            continue;
        }

        double phi_H_c = 0.0;
        double pot_H_g[3] = {0.0, 0.0, 0.0};
        double bk_H[3] = {0.0, 0.0, 0.0};
        double u_c_xc = 0.0, u_g_xc = 0.0, u_b_ret_xc = 0.0;

        int32_t cur_sc = -2, sc_ca_built = 0, sc_ga_built = 0, sc_mc_built = 0, sc_mk_built = 0;
        double sc_Xc = 0.0, sc_Yc = 0.0, sc_Zc = 0.0, sc_R2c = 0.0;

        for (size_t sp_i = 0; sp_i < eng->n_sp_pairs; ++sp_i) {
            const aim_4c_sp_pair *sp = &eng->sp_pairs[sp_i];
            const int32_t sa = sp->sa, sb = sp->sb;
            if (sp->sc_center_idx != cur_sc) {
                cur_sc = sp->sc_center_idx;
                sc_ca_built = 0; sc_ga_built = 0; sc_mc_built = 0; sc_mk_built = 0;
                if (cur_sc >= 0) {
                    const double *cc = eng->sc_center_xyz + (size_t)cur_sc * 3u;
                    sc_Xc = cc[0] - pt[0]; sc_Yc = cc[1] - pt[1]; sc_Zc = cc[2] - pt[2];
                    sc_R2c = sc_Xc * sc_Xc + sc_Yc * sc_Yc + sc_Zc * sc_Zc;
                }
            }
            const int do_h_c = sp->has_h_coul && want_pt_hc && (abs_rho1 * sp->h_c_cap >= 0.1 * sp_skip_tol);
            const int do_h_g = sp->has_h_gaunt && want_pt_hg && (a1_H_max * sp->h_g_cap >= 0.1 * sp_skip_tol);
            const int has_y_ll = sp->has_ll && eng->need_coul && (sh_y_l2[2 * sa] > 0.0 && sh_y_l2[2 * sb] > 0.0);
            const int has_y_ss = sp->has_ss && eng->need_coul && (sh_y_l2[2 * sa + 1] > 0.0 && sh_y_l2[2 * sb + 1] > 0.0);
            const int has_z_ll = have_k2 && sp->has_ll && eng->need_coul &&
                                 (eng->sh_ck2_l2[2 * sa] > 0.0 && sh_z0_l2[2 * sb] > 0.0);
            const int has_z_ss = have_k2 && sp->has_ss && eng->need_coul &&
                                 (eng->sh_ck2_l2[2 * sa + 1] > 0.0 && sh_z0_l2[2 * sb + 1] > 0.0);
            const int has_y_ls = sp->has_ls && eng->need_gaunt &&
                                 ((sh_y_l2[2 * sa] > 0.0 && sh_y_l2[2 * sb + 1] > 0.0) ||
                                  (sh_y_l2[2 * sa + 1] > 0.0 && sh_y_l2[2 * sb] > 0.0));
            const int has_z_ls_g = have_k2 && sp->has_ls && eng->need_gaunt &&
                                   ((eng->sh_ck2_l2[2 * sa] > 0.0 && sh_zg_l2[2 * sb + 1] > 0.0) ||
                                    (eng->sh_ck2_l2[2 * sa + 1] > 0.0 && sh_zg_l2[2 * sb] > 0.0));
            const int has_z_ls_b = have_k2 && sp->has_ls && eng->need_breit &&
                                   ((eng->sh_ck2_l2[2 * sa] > 0.0 && sh_zb_l2[2 * sb + 1] > 0.0) ||
                                    (eng->sh_ck2_l2[2 * sa + 1] > 0.0 && sh_zb_l2[2 * sb] > 0.0));
            const int has_z_ls = has_z_ls_g || has_z_ls_b;
            if (!do_h_c && !do_h_g && !has_y_ll && !has_y_ss && !has_z_ll && !has_z_ss && !has_y_ls && !has_z_ls) {
                continue;
            }

            const int is_sc_far = (cur_sc >= 0) && (sc_R2c > 0.0) && ((sp->p * sc_R2c) >= AIM_4C_BIE_ASYM_T);
            double bound_c = 0.0, bound_ls_c = 0.0, bound_ls_k = 0.0;
            int need_ll_ex = 0, need_ll_k2 = 0, need_ss_ex = 0, need_ss_k2 = 0;
            int need_ls_ex_g = 0, need_ls_k2_g = 0, need_ls_ex_b = 0, need_ls_k2_b = 0;
            double inv2p_pow[10] = {0.0};

            if (is_sc_far) {
                const double Rc = sqrt(sc_R2c), invR2c = 1.0 / sc_R2c;
                if (!sc_ca_built) {
                    int32_t max_ca_L = eng->sc_max_mc[cur_sc];
                    if (eng->need_breit && eng->sc_max_lls[cur_sc] >= 0 && eng->sc_max_lls[cur_sc] + 2 > max_ca_L) {
                        max_ca_L = eng->sc_max_lls[cur_sc] + 2;
                    }
                    aim_4c_asymptotic_seeds(max_ca_L, 0, Rc, invR2c, 1.0, 0.0, 0, seed, NULL);
                    aim_hermite_seeded_R(max_ca_L, sc_Xc, sc_Yc, sc_Zc, seed, sc_CA);
                    int32_t rpos = 0;
                    for (int32_t deg = 0; deg <= max_ca_L; ++deg) {
                        int32_t nd = (deg + 1) * (deg + 2) / 2;
                        double mr = 0.0;
                        for (int32_t j = 0; j < nd; ++j) {
                            double a = fabs(sc_CA[rpos++]);
                            if (a > mr) mr = a;
                        }
                        sc_deg_CA[deg] = mr;
                    }
                    sc_ca_built = 1;
                }
                if (eng->need_breit && eng->sc_max_lls[cur_sc] >= 0 && !sc_ga_built &&
                    (do_h_g || has_y_ls || has_z_ls_b)) {
                    int32_t max_ga_L = eng->sc_max_lls[cur_sc] + 2;
                    aim_4c_asymptotic_seeds(0, max_ga_L, Rc, invR2c, 1.0, 0.0, 1, seed, seed_k);
                    aim_hermite_seeded_R(max_ga_L, sc_Xc, sc_Yc, sc_Zc, seed_k, sc_GA);
                    int32_t kpos = 0;
                    for (int32_t deg = 0; deg <= max_ga_L; ++deg) {
                        int32_t nd = (deg + 1) * (deg + 2) / 2;
                        double mr = 0.0;
                        for (int32_t j = 0; j < nd; ++j) {
                            double a = fabs(sc_GA[kpos++]);
                            if (a > mr) mr = a;
                        }
                        sc_deg_GA[deg] = mr;
                    }
                    sc_ga_built = 1;
                }
                const double inv_p32 = sp->inv_p32;
                const double inv_2p = sp->inv_2p;
                if (do_h_c) {
                    int32_t n_tuv_c = eng->tuv_lut[sp->L_c + 1][0][0];
                    phi_H_c += inv_p32 * aim_4c_dot(eng->h_coul_tab + sp->h_off, sc_CA, n_tuv_c);
                }
                if (do_h_g) {
                    const double * restrict hx = eng->h_jx_tab + sp->h_off;
                    const double * restrict hy = eng->h_jy_tab + sp->h_off;
                    const double * restrict hz = eng->h_jz_tab + sp->h_off;
                    int32_t n_tuv_ls = eng->tuv_lut[sp->L_ls + 1][0][0];
                    double hx_c = 0.0, hy_c = 0.0, hz_c = 0.0;
                    for (int32_t tuv = 0; tuv < n_tuv_ls; ++tuv) {
                        double cv = sc_CA[tuv];
                        hx_c += hx[tuv] * cv; hy_c += hy[tuv] * cv; hz_c += hz[tuv] * cv;
                    }
                    pot_H_g[0] += inv_p32 * hx_c; pot_H_g[1] += inv_p32 * hy_c; pot_H_g[2] += inv_p32 * hz_c;
                    if (eng->need_breit) {
                        double bg0 = 0.0, bg1 = 0.0, bg2 = 0.0, bc0 = 0.0, bc1 = 0.0, bc2 = 0.0;
                        for (int32_t t = 0; t <= sp->L_ls; ++t) {
                            for (int32_t u = 0; u <= sp->L_ls - t; ++u) {
                                for (int32_t v = 0; v <= sp->L_ls - t - u; ++v) {
                                    uint16_t hid = eng->tuv_lut[t][u][v];
                                    double h0 = hx[hid], h1 = hy[hid], h2 = hz[hid];
                                    if (h0 == 0.0 && h1 == 0.0 && h2 == 0.0) continue;
                                    uint16_t ixx = eng->tuv_lut[t + 2][u][v], ixy = eng->tuv_lut[t + 1][u + 1][v];
                                    uint16_t ixz = eng->tuv_lut[t + 1][u][v + 1], iyy = eng->tuv_lut[t][u + 2][v];
                                    uint16_t iyz = eng->tuv_lut[t][u + 1][v + 1], izz = eng->tuv_lut[t][u][v + 2];
                                    bg0 += h0 * sc_GA[ixx] + h1 * sc_GA[ixy] + h2 * sc_GA[ixz];
                                    bg1 += h0 * sc_GA[ixy] + h1 * sc_GA[iyy] + h2 * sc_GA[iyz];
                                    bg2 += h0 * sc_GA[ixz] + h1 * sc_GA[iyz] + h2 * sc_GA[izz];
                                    bc0 += h0 * sc_CA[ixx] + h1 * sc_CA[ixy] + h2 * sc_CA[ixz];
                                    bc1 += h0 * sc_CA[ixy] + h1 * sc_CA[iyy] + h2 * sc_CA[iyz];
                                    bc2 += h0 * sc_CA[ixz] + h1 * sc_CA[iyz] + h2 * sc_CA[izz];
                                }
                            }
                        }
                        bk_H[0] += inv_p32 * (bg0 + inv_2p * bc0);
                        bk_H[1] += inv_p32 * (bg1 + inv_2p * bc1);
                        bk_H[2] += inv_p32 * (bg2 + inv_2p * bc2);
                    }
                }
                for (int32_t deg = 0; deg <= sp->L_c && deg <= AIM_MAX_LPAIR; ++deg) {
                    bound_c += sp->e_deg_c[deg] * sc_deg_CA[deg];
                }
                bound_c *= inv_p32;
                if (has_y_ls || has_z_ls) {
                    for (int32_t deg = 0; deg <= sp->L_ls && deg <= AIM_MAX_LPAIR; ++deg) {
                        bound_ls_c += sp->e_deg_ls[deg] * sc_deg_CA[deg];
                    }
                    bound_ls_c *= inv_p32;
                    if (eng->need_breit) {
                        for (int32_t deg = 0; deg <= sp->L_ls && deg <= AIM_MAX_LPAIR; ++deg) {
                            bound_ls_k += sp->e_deg_ls[deg] * (sc_deg_GA[deg + 2] + inv_2p * sc_deg_CA[deg + 2]);
                        }
                        bound_ls_k *= inv_p32;
                    }
                }
            } else {
                double X_PC = sp->P[0] - pt[0], Y_PC = sp->P[1] - pt[1], Z_PC = sp->P[2] - pt[2];
                double p = sp->p;
                double R2 = X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC;
                double T = p * R2;
                const int32_t need_rk_raw = eng->need_breit && (do_h_g || (eng->need_gaunt && (has_y_ls || has_z_ls_b)));
                const int32_t L_top_rk = sp->L_ls + 2;
                const int32_t L_rc_need = (do_h_g || has_y_ls || has_z_ls_g) ? sp->L_pair : sp->L_c;
                if (T >= AIM_4C_BIE_ASYM_T && R2 > 0.0) {
                    aim_4c_asymptotic_seeds(L_rc_need, L_top_rk, sqrt(R2), 1.0 / R2, sp->inv_p32, sp->inv_2p,
                                              need_rk_raw, seed, seed_k);
                    aim_hermite_seeded_R(L_rc_need, X_PC, Y_PC, Z_PC, seed, RC);
                    if (need_rk_raw) aim_hermite_seeded_R(L_top_rk, X_PC, Y_PC, Z_PC, seed_k, RK);
                } else {
                    const int32_t L_boys = need_rk_raw ? (L_top_rk > L_rc_need ? L_top_rk : L_rc_need) : L_rc_need;
                    aim_boys_vec(L_boys, T, F);
                    double prefC = AIM_TWO_PI / p, m2p = 1.0;
                    for (int32_t n = 0; n <= L_rc_need; ++n) {
                        seed[n] = prefC * m2p * F[n];
                        m2p *= (-2.0 * p);
                    }
                    aim_hermite_seeded_R(L_rc_need, X_PC, Y_PC, Z_PC, seed, RC);
                    if (need_rk_raw) {
                        double prefK = -AIM_PI / (p * p);
                        seed[0] = prefK * (-((2.0 * T + 1.0) * F[0] + exp(-T)));
                        double m2pk = -2.0 * p;
                        for (int32_t n = 1; n <= L_top_rk; ++n) {
                            seed[n] = prefK * m2pk * (F[n - 1] - F[n]);
                            m2pk *= (-2.0 * p);
                        }
                        aim_hermite_seeded_R(L_top_rk, X_PC, Y_PC, Z_PC, seed, RK);
                    }
                }
                if (do_h_c && do_h_g) {
                    const double * restrict hc = eng->h_coul_tab + sp->h_off;
                    const double * restrict hx = eng->h_jx_tab + sp->h_off;
                    const double * restrict hy = eng->h_jy_tab + sp->h_off;
                    const double * restrict hz = eng->h_jz_tab + sp->h_off;
                    for (int32_t tuv = 0; tuv < sp->n_tuv; ++tuv) {
                        double rc_v = RC[tuv];
                        phi_H_c += hc[tuv] * rc_v;
                        pot_H_g[0] += hx[tuv] * rc_v;
                        pot_H_g[1] += hy[tuv] * rc_v;
                        pot_H_g[2] += hz[tuv] * rc_v;
                    }
                } else if (do_h_c) {
                    phi_H_c += aim_4c_dot(eng->h_coul_tab + sp->h_off, RC, sp->n_tuv);
                } else if (do_h_g) {
                    const double * restrict hx = eng->h_jx_tab + sp->h_off;
                    const double * restrict hy = eng->h_jy_tab + sp->h_off;
                    const double * restrict hz = eng->h_jz_tab + sp->h_off;
                    for (int32_t tuv = 0; tuv < sp->n_tuv; ++tuv) {
                        double rc_v = RC[tuv];
                        pot_H_g[0] += hx[tuv] * rc_v; pot_H_g[1] += hy[tuv] * rc_v; pot_H_g[2] += hz[tuv] * rc_v;
                    }
                }
                if (eng->need_breit && do_h_g) {
                    const int use_lut = (sp->L_ls + 2 <= 14);
                    for (int32_t t = 0; t <= sp->L_ls; ++t) {
                        for (int32_t u = 0; u <= sp->L_ls - t; ++u) {
                            for (int32_t v = 0; v <= sp->L_ls - t - u; ++v) {
                                size_t hid = sp->h_off + (size_t)(use_lut ? eng->tuv_lut[t][u][v] : aim_tuv_idx(t, u, v));
                                double h0 = eng->h_jx_tab[hid], h1 = eng->h_jy_tab[hid], h2 = eng->h_jz_tab[hid];
                                if (h0 == 0.0 && h1 == 0.0 && h2 == 0.0) continue;
                                double rxx = RK[use_lut ? eng->tuv_lut[t + 2][u][v] : aim_tuv_idx(t + 2, u, v)];
                                double rxy = RK[use_lut ? eng->tuv_lut[t + 1][u + 1][v] : aim_tuv_idx(t + 1, u + 1, v)];
                                double rxz = RK[use_lut ? eng->tuv_lut[t + 1][u][v + 1] : aim_tuv_idx(t + 1, u, v + 1)];
                                double ryy = RK[use_lut ? eng->tuv_lut[t][u + 2][v] : aim_tuv_idx(t, u + 2, v)];
                                double ryz = RK[use_lut ? eng->tuv_lut[t][u + 1][v + 1] : aim_tuv_idx(t, u + 1, v + 1)];
                                double rzz = RK[use_lut ? eng->tuv_lut[t][u][v + 2] : aim_tuv_idx(t, u, v + 2)];
                                bk_H[0] += h0 * rxx + h1 * rxy + h2 * rxz;
                                bk_H[1] += h0 * rxy + h1 * ryy + h2 * ryz;
                                bk_H[2] += h0 * rxz + h1 * ryz + h2 * rzz;
                            }
                        }
                    }
                }
                double deg_rc[AIM_MAX_LPAIR + 1] = {0};
                int32_t rpos = 0;
                for (int32_t deg = 0; deg <= L_rc_need && deg <= AIM_MAX_LPAIR; ++deg) {
                    int32_t nd = (deg + 1) * (deg + 2) / 2;
                    double mr = 0.0;
                    for (int32_t j = 0; j < nd; ++j) {
                        double a = fabs(RC[rpos++]);
                        if (a > mr) mr = a;
                    }
                    deg_rc[deg] = mr;
                }
                for (int32_t deg = 0; deg <= sp->L_c && deg <= AIM_MAX_LPAIR; ++deg) {
                    bound_c += sp->e_deg_c[deg] * deg_rc[deg];
                }
                if (has_y_ls || has_z_ls) {
                    for (int32_t deg = 0; deg <= sp->L_ls && deg <= AIM_MAX_LPAIR; ++deg) {
                        bound_ls_c += sp->e_deg_ls[deg] * deg_rc[deg];
                    }
                    if (eng->need_breit) {
                        double deg_rk[AIM_MAX_LPAIR + 3] = {0};
                        int32_t kpos = 0;
                        for (int32_t deg = 0; deg <= sp->L_ls + 2 && deg <= AIM_MAX_LPAIR + 2; ++deg) {
                            int32_t nd = (deg + 1) * (deg + 2) / 2;
                            double mr = 0.0;
                            for (int32_t j = 0; j < nd; ++j) {
                                double a = fabs(RK[kpos++]);
                                if (a > mr) mr = a;
                            }
                            deg_rk[deg] = mr;
                        }
                        for (int32_t deg = 0; deg <= sp->L_ls && deg <= AIM_MAX_LPAIR; ++deg) {
                            bound_ls_k += sp->e_deg_ls[deg] * deg_rk[deg + 2];
                        }
                    }
                }
            }

            /* Exact Cauchy-Schwarz shell screening separated per operator (C, G, B) */
            const double scale_ll = sp->sym_mult * (double)sp->n_pp_ll * bound_c;
            const double scale_ss = sp->sym_mult * (double)sp->n_pp_ss * bound_c;
            need_ll_ex = has_y_ll && (scale_ll * sh_y_l2[2 * sa] * sh_y_l2[2 * sb]) >= sp_skip_tol;
            need_ll_k2 = has_z_ll && (scale_ll * eng->sh_ck2_l2[2 * sa] * sh_z0_l2[2 * sb]) >= sp_skip_tol;
            need_ss_ex = has_y_ss && (scale_ss * sh_y_l2[2 * sa + 1] * sh_y_l2[2 * sb + 1]) >= sp_skip_tol;
            need_ss_k2 = has_z_ss && (scale_ss * eng->sh_ck2_l2[2 * sa + 1] * sh_z0_l2[2 * sb + 1]) >= sp_skip_tol;
            const int need_ll = need_ll_ex || need_ll_k2;
            const int need_ss = need_ss_ex || need_ss_k2;

            if (has_y_ls) {
                double g_ls = sh_g_l2[2 * sa] * sh_y_l2[2 * sb + 1] + sh_g_l2[2 * sa + 1] * sh_y_l2[2 * sb];
                need_ls_ex_g = (sp->sym_mult * (double)sp->n_pp_ls * bound_ls_c * g_ls) >= sp_skip_tol;
                if (eng->need_breit) {
                    double b_ls = sh_y_l2[2 * sa] * sh_y_l2[2 * sb + 1] + sh_y_l2[2 * sa + 1] * sh_y_l2[2 * sb];
                    need_ls_ex_b = (0.5 * sp->sym_mult * (double)sp->n_pp_ls * 7.5 * bound_ls_k * b_ls) >= sp_skip_tol;
                }
            }
            if (has_z_ls) {
                if (has_z_ls_g) {
                    double kg_ls = eng->sh_ck2_l2[2 * sa] * sh_zg_l2[2 * sb + 1] +
                                   eng->sh_ck2_l2[2 * sa + 1] * sh_zg_l2[2 * sb];
                    need_ls_k2_g = (sp->sym_mult * (double)sp->n_pp_ls * bound_ls_c * kg_ls) >= sp_skip_tol;
                }
                if (has_z_ls_b) {
                    double kb_ls = eng->sh_ck2_l2[2 * sa] * sh_zb_l2[2 * sb + 1] +
                                   eng->sh_ck2_l2[2 * sa + 1] * sh_zb_l2[2 * sb];
                    need_ls_k2_b = (0.5 * sp->sym_mult * (double)sp->n_pp_ls * 4.5 * bound_ls_k * kb_ls) >= sp_skip_tol;
                }
            }
            const int need_ls_g = need_ls_ex_g || need_ls_k2_g;
            const int need_ls_b = need_ls_ex_b || need_ls_k2_b;
            const int need_ls   = need_ls_g || need_ls_b;
            if (!need_ll && !need_ss && !need_ls) continue;

            size_t sx = aim_4c_bie_e1d_stride(sp->max_la[0], sp->max_lb[0]);
            size_t sy = aim_4c_bie_e1d_stride(sp->max_la[1], sp->max_lb[1]);
            const double *ex_tab = eng->e_tab + sp->e_off;
            const double *ey_tab = ex_tab + sx;
            const double *ez_tab = ey_tab + sy;
            const int32_t ntx = sp->max_la[0] + sp->max_lb[0] + 1;
            const int32_t nty = sp->max_la[1] + sp->max_lb[1] + 1;
            const int32_t ntz = sp->max_la[2] + sp->max_lb[2] + 1;

            const int can_geom_1d = !is_sc_far && (sp->n_prim_pairs > 2u && sp->L_pair <= 12 &&
                                                   sp->max_la[0] <= 6 && sp->max_la[1] <= 6 && sp->max_la[2] <= 6 &&
                                                   sp->max_lb[0] <= 6 && sp->max_lb[1] <= 6 && sp->max_lb[2] <= 6);
            int can_1d_c = 0, can_1d_b = 0;
            int8_t ls_a_map[49], ls_b_map[49];
            int32_t n_ls_b = 0;
            const double pp_ex_env_c = sp->sym_mult * bound_c;
            const double env_ls_c = sp->sym_mult * bound_ls_c;
            const double env_ls_b = 0.5 * sp->sym_mult * bound_ls_k;

            if (is_sc_far) {
                if ((need_ll || need_ss || need_ls_g) && !sc_mc_built) {
                    aim_4c_build_sc_mc(eng->sc_max_mc[cur_sc], eng->E_dimless, sc_CA, eng->tuv_lut, sc_mc);
                    sc_mc_built = 1;
                }
                if (need_ls_b && !sc_mk_built) {
                    aim_4c_build_sc_mk(eng->sc_max_lls[cur_sc], eng->E_dimless, sc_CA, sc_GA, eng->tuv_lut, sc_mk);
                    sc_mk_built = 1;
                }
                inv2p_pow[0] = 1.0;
                for (int32_t k = 1; k < 10; ++k) inv2p_pow[k] = inv2p_pow[k - 1] * sp->inv_2p;
            } else if (can_geom_1d) {
                uint64_t act_ayz_c = 0, act_byz_c = 0, act_ayz_b = 0, act_byz_b = 0;
                uint8_t act_lza_c = 0, act_lzb_c = 0, act_lza_b = 0, act_lzb_b = 0;
                uint32_t n_act_c = 0, n_act_b = 0;
                int has_act_ls_c = 0;

                for (int grp = 0; grp < 2; ++grp) {
                    const int do_ex = (grp == 0) ? need_ll_ex : need_ss_ex;
                    const int do_k2 = (grp == 0) ? need_ll_k2 : need_ss_k2;
                    if (!do_ex && !do_k2) continue;
                    const size_t beg_k = sp->prim_pair_off + ((grp == 0) ? 0u : (size_t)sp->n_pp_ll);
                    const size_t end_k = beg_k + (size_t)((grp == 0) ? sp->n_pp_ll : sp->n_pp_ss);
                    for (size_t k = beg_k; k < end_k; ++k) {
                        const aim_4c_prim_pair *pp = &eng->prim_pairs[k];
                        const int do_ex_pp = do_ex && (pp_ex_env_c * prim_y_l2[pp->ap] * prim_y_l2[pp->bp] >= pp_pre_tol);
                        const int do_k2_pp = do_k2 && pp->is_k2 &&
                                             (pp_ex_env_c * eng->prim_ck2_l2[pp->kap] * prim_z0_l2[pp->kbp] >= pp_pre_tol);
                        if (!do_ex_pp && !do_k2_pp) continue;
                        ++n_act_c;
                        act_ayz_c |= (UINT64_C(1) << ((int32_t)pp->lya * 7 + (int32_t)pp->lza));
                        act_byz_c |= (UINT64_C(1) << ((int32_t)pp->lyb * 7 + (int32_t)pp->lzb));
                        act_lza_c |= (uint8_t)(1u << pp->lza);
                        act_lzb_c |= (uint8_t)(1u << pp->lzb);
                    }
                }
                if (need_ls) {
                    const size_t beg_k = sp->prim_pair_off + (size_t)sp->n_pp_ll + (size_t)sp->n_pp_ss;
                    const size_t end_k = sp->prim_pair_off + (size_t)sp->n_prim_pairs;
                    for (size_t k = beg_k; k < end_k; ++k) {
                        const aim_4c_prim_pair *pp = &eng->prim_pairs[k];
                        const int do_pp_ex_g = need_ls_ex_g && (env_ls_c * prim_g_l2[pp->ap] * prim_y_l2[pp->bp] >= pp_pre_tol);
                        const int do_pp_k2_g = need_ls_k2_g && pp->is_k2 &&
                                               (env_ls_c * eng->prim_ck2_l2[pp->kap] * prim_zg_l2[pp->kbp] >= pp_pre_tol);
                        const int do_pp_ex_b = need_ls_ex_b && (7.5 * env_ls_b * prim_y_l2[pp->ap] * prim_y_l2[pp->bp] >= pp_pre_tol);
                        const int do_pp_k2_b = need_ls_k2_b && pp->is_k2 &&
                                               (4.5 * env_ls_b * eng->prim_ck2_l2[pp->kap] * prim_zb_l2[pp->kbp] >= pp_pre_tol);
                        if (do_pp_ex_g || do_pp_k2_g) {
                            ++n_act_c;
                            has_act_ls_c = 1;
                            act_ayz_c |= (UINT64_C(1) << ((int32_t)pp->lya * 7 + (int32_t)pp->lza));
                            act_byz_c |= (UINT64_C(1) << ((int32_t)pp->lyb * 7 + (int32_t)pp->lzb));
                            act_lza_c |= (uint8_t)(1u << pp->lza);
                            act_lzb_c |= (uint8_t)(1u << pp->lzb);
                        }
                        if (do_pp_ex_b || do_pp_k2_b) {
                            ++n_act_b;
                            act_ayz_b |= (UINT64_C(1) << ((int32_t)pp->lya * 7 + (int32_t)pp->lza));
                            act_byz_b |= (UINT64_C(1) << ((int32_t)pp->lyb * 7 + (int32_t)pp->lzb));
                            act_lza_b |= (uint8_t)(1u << pp->lza);
                            act_lzb_b |= (uint8_t)(1u << pp->lzb);
                        }
                    }
                }
                if (n_act_c == 0u && n_act_b == 0u) continue;

                can_1d_c = (n_act_c > 4u);
                can_1d_b = (n_act_b > 8u);
                if (can_1d_c) {
                    const int32_t L_top_c = has_act_ls_c ? sp->L_pair : sp->L_c;
                    const int32_t mt_c = (L_top_c == sp->L_pair) ? (sp->max_la[0] + sp->max_lb[0])
                                                                 : (sp->max_c_la[0] + sp->max_c_lb[0]);
                    const int32_t mu_c = (L_top_c == sp->L_pair) ? (sp->max_la[1] + sp->max_lb[1])
                                                                 : (sp->max_c_la[1] + sp->max_c_lb[1]);
                    const uint64_t mask_ayz_all = act_ayz_c;
                    const uint64_t mask_byz_all = act_byz_c;
                    const uint8_t mask_lza_all = act_lza_c;
                    const uint8_t mask_lzb_all = act_lzb_c;
                    const int32_t sp_max_lz_c = sp->max_la[2] + sp->max_lb[2];
                    const int32_t v_cap_c = sp_max_lz_c < L_top_c ? sp_max_lz_c : L_top_c;

                    for (int32_t v = 0; v <= v_cap_c; ++v) {
                        int32_t u_lim = L_top_c - v;
                        if (mu_c < u_lim) u_lim = mu_c;
                        for (int32_t u = 0; u <= u_lim; ++u) {
                            int32_t t_lim = L_top_c - v - u;
                            if (mt_c < t_lim) t_lim = mt_c;
                            double * restrict dst = ws1d->rc_vut[v][u];
                            for (int32_t t = 0; t <= t_lim; ++t) dst[t] = RC[eng->tuv_lut[t][u][v]];
                        }
                    }
                    for (int32_t lza = 0; lza <= sp->max_la[2]; ++lza) {
                        if (!(mask_lza_all & (uint8_t)(1u << lza))) continue;
                        for (int32_t lzb = 0; lzb <= sp->max_lb[2]; ++lzb) {
                            if (!(mask_lzb_all & (uint8_t)(1u << lzb))) continue;
                            const double * restrict ez_row = ez_tab + ((size_t)lza * (size_t)(sp->max_lb[2] + 1) + (size_t)lzb) * (size_t)ntz;
                            int32_t vmax = lza + lzb;
                            if (vmax > L_top_c) vmax = L_top_c;
                            double ez0 = ez_row[0];
                            for (int32_t u = 0; u <= mu_c && u <= L_top_c; ++u) {
                                int32_t t_lim = L_top_c - u;
                                if (mt_c < t_lim) t_lim = mt_c;
                                double * restrict czu = ws1d->cz[lza][lzb][u];
                                const double * restrict rcu = ws1d->rc_vut[0][u];
                                for (int32_t t = 0; t <= t_lim; ++t) czu[t] = ez0 * rcu[t];
                            }
                            for (int32_t v = 1; v <= vmax; ++v) {
                                double ezv = ez_row[v];
                                if (ezv == 0.0) continue;
                                int32_t u_lim = L_top_c - v;
                                if (mu_c < u_lim) u_lim = mu_c;
                                for (int32_t u = 0; u <= u_lim; ++u) {
                                    int32_t t_lim = L_top_c - v - u;
                                    if (mt_c < t_lim) t_lim = mt_c;
                                    double * restrict czu = ws1d->cz[lza][lzb][u];
                                    const double * restrict rcu = ws1d->rc_vut[v][u];
                                    for (int32_t t = 0; t <= t_lim; ++t) czu[t] += ezv * rcu[t];
                                }
                            }
                        }
                    }
                    for (int32_t lya = 0; lya <= sp->max_la[1]; ++lya) {
                        for (int32_t lza = 0; lza <= sp->max_la[2]; ++lza) {
                            int32_t ayz = lya * 7 + lza;
                            if (!(mask_ayz_all & (UINT64_C(1) << ayz))) continue;
                            for (int32_t lyb = 0; lyb <= sp->max_lb[1]; ++lyb) {
                                for (int32_t lzb = 0; lzb <= sp->max_lb[2]; ++lzb) {
                                    int32_t byz = lyb * 7 + lzb;
                                    if (!(mask_byz_all & (UINT64_C(1) << byz))) continue;
                                    const double * restrict ey_row = ey_tab + ((size_t)lya * (size_t)(sp->max_lb[1] + 1) + (size_t)lyb) * (size_t)nty;
                                    int32_t umax = lya + lyb;
                                    int32_t tmax_rem = L_top_c - (lya + lza + lyb + lzb);
                                    if (tmax_rem < 0) continue;
                                    if (tmax_rem > mt_c) tmax_rem = mt_c;
                                    double * restrict czy_ab = ws1d->czy[ayz][byz];
                                    {
                                        double ey0 = ey_row[0];
                                        const double * restrict cz0 = ws1d->cz[lza][lzb][0];
                                        for (int32_t t = 0; t <= tmax_rem; ++t) czy_ab[t] = ey0 * cz0[t];
                                    }
                                    for (int32_t u = 1; u <= umax && u <= L_top_c; ++u) {
                                        double eyu = ey_row[u];
                                        if (eyu == 0.0) continue;
                                        int32_t t_lim = L_top_c - u;
                                        if (tmax_rem < t_lim) t_lim = tmax_rem;
                                        const double * restrict czu = ws1d->cz[lza][lzb][u];
                                        for (int32_t t = 0; t <= t_lim; ++t) czy_ab[t] += eyu * czu[t];
                                    }
                                }
                            }
                        }
                    }
                }

                if (can_1d_b) {
                    const int32_t l_ls = sp->L_ls;
                    const int32_t l_top_b = l_ls + 2;
                    const int32_t mt_ls = sp->max_ls_la[0] + sp->max_ls_lb[0];
                    const int32_t mu_ls = sp->max_ls_la[1] + sp->max_ls_lb[1];
                    const int32_t vmax_ls = sp->max_ls_la[2] + sp->max_ls_lb[2];
                    int32_t v_rk_cap = vmax_ls + 2;
                    if (v_rk_cap > l_top_b) v_rk_cap = l_top_b;
                    for (int32_t v = 0; v <= v_rk_cap; ++v) {
                        int32_t U_lim = l_top_b - v;
                        if (mu_ls + 2 < U_lim) U_lim = mu_ls + 2;
                        for (int32_t U = 0; U <= U_lim; ++U) {
                            int32_t T_lim = l_top_b - v - U;
                            if (mt_ls + 2 < T_lim) T_lim = mt_ls + 2;
                            double * restrict dst = ws1d->rk_vut[v][U];
                            for (int32_t T_i = 0; T_i <= T_lim; ++T_i) {
                                dst[T_i] = RK[eng->tuv_lut[T_i][U][v]];
                            }
                        }
                    }
                    for (int32_t lza = 0; lza <= sp->max_ls_la[2]; ++lza) {
                        if (!(act_lza_b & (uint8_t)(1u << lza))) continue;
                        for (int32_t lzb = 0; lzb <= sp->max_ls_lb[2]; ++lzb) {
                            if (!(act_lzb_b & (uint8_t)(1u << lzb))) continue;
                            const double * restrict ez_row = ez_tab + ((size_t)lza * (size_t)(sp->max_lb[2] + 1) + (size_t)lzb) * (size_t)ntz;
                            int32_t vmax = lza + lzb;
                            if (vmax > l_ls) vmax = l_ls;
                            double ez0 = ez_row[0];
                            for (int32_t U = 0; U <= mu_ls + 2 && U <= l_top_b; ++U) {
                                int32_t T_lim0 = l_top_b - U;
                                if (mt_ls + 2 < T_lim0) T_lim0 = mt_ls + 2;
                                double * restrict kz0u = ws1d->kz[lza][lzb][0][U];
                                const double * restrict rku0 = ws1d->rk_vut[0][U];
                                for (int32_t T_i = 0; T_i <= T_lim0; ++T_i) kz0u[T_i] = ez0 * rku0[T_i];

                                if (1 <= l_top_b - U) {
                                    int32_t T_lim1 = l_top_b - 1 - U;
                                    if (mt_ls + 1 < T_lim1) T_lim1 = mt_ls + 1;
                                    double * restrict kz1u = ws1d->kz[lza][lzb][1][U];
                                    const double * restrict rku1 = ws1d->rk_vut[1][U];
                                    for (int32_t T_i = 0; T_i <= T_lim1; ++T_i) kz1u[T_i] = ez0 * rku1[T_i];
                                }
                                if (2 <= l_top_b - U) {
                                    int32_t T_lim2 = l_top_b - 2 - U;
                                    if (mt_ls < T_lim2) T_lim2 = mt_ls;
                                    double * restrict kz2u = ws1d->kz[lza][lzb][2][U];
                                    const double * restrict rku2 = ws1d->rk_vut[2][U];
                                    for (int32_t T_i = 0; T_i <= T_lim2; ++T_i) kz2u[T_i] = ez0 * rku2[T_i];
                                }
                            }
                            for (int32_t v = 1; v <= vmax; ++v) {
                                double ezv = ez_row[v];
                                if (ezv == 0.0) continue;
                                int32_t U_lim0 = l_top_b - v;
                                if (mu_ls + 2 < U_lim0) U_lim0 = mu_ls + 2;
                                for (int32_t U = 0; U <= U_lim0; ++U) {
                                    int32_t T_lim0 = l_top_b - v - U;
                                    if (mt_ls + 2 < T_lim0) T_lim0 = mt_ls + 2;
                                    double * restrict kz0u = ws1d->kz[lza][lzb][0][U];
                                    const double * restrict rku0 = ws1d->rk_vut[v][U];
                                    for (int32_t T_i = 0; T_i <= T_lim0; ++T_i) kz0u[T_i] += ezv * rku0[T_i];
                                }
                                if (v + 1 <= l_top_b) {
                                    int32_t U_lim1 = l_top_b - v - 1;
                                    if (mu_ls + 1 < U_lim1) U_lim1 = mu_ls + 1;
                                    for (int32_t U = 0; U <= U_lim1; ++U) {
                                        int32_t T_lim1 = l_top_b - v - 1 - U;
                                        if (mt_ls + 1 < T_lim1) T_lim1 = mt_ls + 1;
                                        double * restrict kz1u = ws1d->kz[lza][lzb][1][U];
                                        const double * restrict rku1 = ws1d->rk_vut[v + 1][U];
                                        for (int32_t T_i = 0; T_i <= T_lim1; ++T_i) kz1u[T_i] += ezv * rku1[T_i];
                                    }
                                }
                                if (v + 2 <= l_top_b) {
                                    int32_t U_lim2 = l_top_b - v - 2;
                                    if (mu_ls < U_lim2) U_lim2 = mu_ls;
                                    for (int32_t U = 0; U <= U_lim2; ++U) {
                                        int32_t T_lim2 = l_top_b - v - 2 - U;
                                        if (mt_ls < T_lim2) T_lim2 = mt_ls;
                                        double * restrict kz2u = ws1d->kz[lza][lzb][2][U];
                                        const double * restrict rku2 = ws1d->rk_vut[v + 2][U];
                                        for (int32_t T_i = 0; T_i <= T_lim2; ++T_i) kz2u[T_i] += ezv * rku2[T_i];
                                    }
                                }
                            }
                        }
                    }

                    int32_t n_ls_a = 0;
                    for (int32_t ayz = 0; ayz < 49; ++ayz) {
                        ls_a_map[ayz] = (act_ayz_b & (UINT64_C(1) << ayz)) ? (int8_t)(n_ls_a++) : -1;
                    }
                    n_ls_b = 0;
                    for (int32_t byz = 0; byz < 49; ++byz) {
                        ls_b_map[byz] = (act_byz_b & (UINT64_C(1) << byz)) ? (int8_t)(n_ls_b++) : -1;
                    }

                    for (int32_t lya = 0; lya <= sp->max_ls_la[1]; ++lya) {
                        for (int32_t lza = 0; lza <= sp->max_ls_la[2]; ++lza) {
                            int32_t ayz = lya * 7 + lza;
                            int32_t ia_ls = ls_a_map[ayz];
                            if (ia_ls < 0) continue;
                            for (int32_t lyb = 0; lyb <= sp->max_ls_lb[1]; ++lyb) {
                                for (int32_t lzb = 0; lzb <= sp->max_ls_lb[2]; ++lzb) {
                                    int32_t byz = lyb * 7 + lzb;
                                    int32_t ib_ls = ls_b_map[byz];
                                    if (ib_ls < 0) continue;
                                    int32_t umax = lya + lyb;
                                    int32_t tmax_rem = l_ls - (lya + lza + lyb + lzb);
                                    if (tmax_rem < 0) continue;
                                    if (tmax_rem > mt_ls) tmax_rem = mt_ls;
                                    const double * restrict ey_row = ey_tab + ((size_t)lya * (size_t)(sp->max_lb[1] + 1) + (size_t)lyb) * (size_t)nty;
                                    double (* restrict kzy_ab)[14] = ws1d->kzy[(size_t)ia_ls * (size_t)n_ls_b + (size_t)ib_ls];
                                    double * restrict k0 = kzy_ab[0], * restrict k1 = kzy_ab[1], * restrict k2 = kzy_ab[2];
                                    double * restrict k3 = kzy_ab[3], * restrict k4 = kzy_ab[4], * restrict k5 = kzy_ab[5];
                                    {
                                        double ey0 = ey_row[0];
                                        const double * restrict z0_0 = ws1d->kz[lza][lzb][0][0];
                                        const double * restrict z0_1 = ws1d->kz[lza][lzb][0][1];
                                        const double * restrict z0_2 = ws1d->kz[lza][lzb][0][2];
                                        const double * restrict z1_0 = ws1d->kz[lza][lzb][1][0];
                                        const double * restrict z1_1 = ws1d->kz[lza][lzb][1][1];
                                        const double * restrict z2_0 = ws1d->kz[lza][lzb][2][0];
                                        for (int32_t t = 0; t <= tmax_rem; ++t) {
                                            k0[t] = ey0 * z0_0[t + 2];
                                            k1[t] = ey0 * z0_1[t + 1];
                                            k2[t] = ey0 * z1_0[t + 1];
                                            k3[t] = ey0 * z0_2[t];
                                            k4[t] = ey0 * z1_1[t];
                                            k5[t] = ey0 * z2_0[t];
                                        }
                                    }
                                    for (int32_t u = 1; u <= umax && u <= l_ls; ++u) {
                                        double eyu = ey_row[u];
                                        if (eyu == 0.0) continue;
                                        int32_t t_lim = l_ls - u;
                                        if (tmax_rem < t_lim) t_lim = tmax_rem;
                                        const double * restrict z0_0 = ws1d->kz[lza][lzb][0][u];
                                        const double * restrict z0_1 = ws1d->kz[lza][lzb][0][u + 1];
                                        const double * restrict z0_2 = ws1d->kz[lza][lzb][0][u + 2];
                                        const double * restrict z1_0 = ws1d->kz[lza][lzb][1][u];
                                        const double * restrict z1_1 = ws1d->kz[lza][lzb][1][u + 1];
                                        const double * restrict z2_0 = ws1d->kz[lza][lzb][2][u];
                                        for (int32_t t = 0; t <= t_lim; ++t) {
                                            k0[t] += eyu * z0_0[t + 2];
                                            k1[t] += eyu * z0_1[t + 1];
                                            k2[t] += eyu * z1_0[t + 1];
                                            k3[t] += eyu * z0_2[t];
                                            k4[t] += eyu * z1_1[t];
                                            k5[t] += eyu * z2_0[t];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            /* 1) Partitioned L-L and S-S Coulomb loops with decoupled pre/post Cauchy-Schwarz screening */
            for (int grp = 0; grp < 2; ++grp) {
                const int do_ex = (grp == 0) ? need_ll_ex : need_ss_ex;
                const int do_k2 = (grp == 0) ? need_ll_k2 : need_ss_k2;
                if (!do_ex && !do_k2) continue;
                const uint32_t n_pp_grp = (grp == 0) ? sp->n_pp_ll : sp->n_pp_ss;
                const size_t beg_k = sp->prim_pair_off + ((grp == 0) ? 0u : (size_t)sp->n_pp_ll);
                const size_t end_k = beg_k + (size_t)n_pp_grp;
                for (size_t k = beg_k; k < end_k; ++k) {
                    const aim_4c_prim_pair *pp = &eng->prim_pairs[k];
                    const int32_t ap = pp->ap, bp = pp->bp, kap = pp->kap, kbp = pp->kbp;
                    int do_ex_pp = do_ex && (pp_ex_env_c * prim_y_l2[ap] * prim_y_l2[bp] >= pp_pre_tol);
                    int do_k2_pp = do_k2 && pp->is_k2 &&
                                   (pp_ex_env_c * eng->prim_ck2_l2[kap] * prim_z0_l2[kbp] >= pp_pre_tol);
                    if (!do_ex_pp && !do_k2_pp) continue;

                    double ic = 0.0;
                    if (is_sc_far) {
                        const double * restrict mp = sc_mc + (size_t)pp->n_idx * 7u;
                        int32_t m_max = (int32_t)pp->n_m_max;
                        double val = mp[m_max];
                        for (int32_t m = m_max - 1; m >= 0; --m) val = val * sp->inv_2p + mp[m];
                        ic = sp->inv_p32 * inv2p_pow[pp->n_m_base] * val;
                    } else if (can_1d_c) {
                        const int32_t tmax = (int32_t)pp->lxa + (int32_t)pp->lxb;
                        const int32_t ayz = (int32_t)pp->lya * 7 + (int32_t)pp->lza;
                        const int32_t byz = (int32_t)pp->lyb * 7 + (int32_t)pp->lzb;
                        const double * restrict cz_row = ws1d->czy[ayz][byz];
                        const double * restrict ex_row = ex_tab + ((size_t)pp->lxa * (size_t)(sp->max_lb[0] + 1) + (size_t)pp->lxb) * (size_t)ntx;
                        ic = aim_4c_dot(ex_row, cz_row, tmax + 1);
                    } else {
                        int32_t tmax = (int32_t)pp->lxa + (int32_t)pp->lxb;
                        int32_t umax = (int32_t)pp->lya + (int32_t)pp->lyb;
                        int32_t vmax = (int32_t)pp->lza + (int32_t)pp->lzb;
                        const int use_lut = (tmax + umax + vmax) <= 14;
                        for (int32_t t = 0; t <= tmax; ++t) {
                            double ex = aim_4c_bie_e1d(ex_tab, sp->max_lb[0], ntx, pp->lxa, pp->lxb, t);
                            if (ex == 0.0) continue;
                            for (int32_t u = 0; u <= umax; ++u) {
                                double exy = ex * aim_4c_bie_e1d(ey_tab, sp->max_lb[1], nty, pp->lya, pp->lyb, u);
                                if (exy == 0.0) continue;
                                for (int32_t v = 0; v <= vmax; ++v) {
                                    double e = exy * aim_4c_bie_e1d(ez_tab, sp->max_lb[2], ntz, pp->lza, pp->lzb, v);
                                    if (e != 0.0) ic += e * RC[use_lut ? eng->tuv_lut[t][u][v] : (uint16_t)aim_tuv_idx(t, u, v)];
                                }
                            }
                        }
                    }
                    if (ic == 0.0) continue;
                    const double abs_w = sp->sym_mult * fabs(ic);
                    if (do_ex_pp && (abs_w * prim_y_l2[ap] * prim_y_l2[bp] >= pp_post_tol)) {
                        u_c_xc -= sp->sym_mult * ic *
                                  aim_4c_dot16(Y_pack + (size_t)ap * 16u, Y_pack + (size_t)bp * 16u);
                    }
                    if (do_k2_pp && (abs_w * eng->prim_ck2_l2[kap] * prim_z0_l2[kbp] >= pp_post_tol)) {
                        u_c_xc += sp->sym_mult * ic *
                                  aim_4c_dot(eng->c_k2_pack + (size_t)kap * 4u * (size_t)nk,
                                               Z0_pack + (size_t)kbp * 4u * (size_t)nk, 4 * nk);
                    }
                }
            }

            /* 2) Partitioned L-S / S-L Gaunt + Breit loop with decoupled pre/post screening */
            if (need_ls) {
                const size_t beg_k = sp->prim_pair_off + (size_t)sp->n_pp_ll + (size_t)sp->n_pp_ss;
                const size_t end_k = sp->prim_pair_off + (size_t)sp->n_prim_pairs;
                const double tol2 = pp_post_tol * pp_post_tol;
                for (size_t k = beg_k; k < end_k; ++k) {
                    const aim_4c_prim_pair *pp = &eng->prim_pairs[k];
                    const int32_t ap = pp->ap, bp = pp->bp, kap = pp->kap, kbp = pp->kbp;
                    int do_pp_ex_g = need_ls_ex_g && (env_ls_c * prim_g_l2[ap] * prim_y_l2[bp] >= pp_pre_tol);
                    int do_pp_k2_g = need_ls_k2_g && pp->is_k2 &&
                                     (env_ls_c * eng->prim_ck2_l2[kap] * prim_zg_l2[kbp] >= pp_pre_tol);
                    int do_pp_ex_b = need_ls_ex_b && (7.5 * env_ls_b * prim_y_l2[ap] * prim_y_l2[bp] >= pp_pre_tol);
                    int do_pp_k2_b = need_ls_k2_b && pp->is_k2 &&
                                     (4.5 * env_ls_b * eng->prim_ck2_l2[kap] * prim_zb_l2[kbp] >= pp_pre_tol);
                    const int want_ic = do_pp_ex_g || do_pp_k2_g;
                    const int want_ik = do_pp_ex_b || do_pp_k2_b;
                    if (!want_ic && !want_ik) continue;

                    double ic = 0.0, ik_xx = 0.0, ik_xy = 0.0, ik_xz = 0.0, ik_yy = 0.0, ik_yz = 0.0, ik_zz = 0.0;
                    if (is_sc_far) {
                        const double fac = sp->inv_p32 * inv2p_pow[pp->n_m_base];
                        if (want_ic) {
                            const double * restrict mp = sc_mc + (size_t)pp->n_idx * 7u;
                            int32_t m_max = (int32_t)pp->n_m_max;
                            double val = mp[m_max];
                            for (int32_t m = m_max - 1; m >= 0; --m) val = val * sp->inv_2p + mp[m];
                            ic = fac * val;
                        }
                        if (want_ik) {
                            const double * restrict mk = sc_mk + (size_t)pp->n_idx * 48u;
                            int32_t m1 = (int32_t)pp->n_m_max + 1;
                            double v0 = mk[0u * 8u + (size_t)m1], v1 = mk[1u * 8u + (size_t)m1];
                            double v2 = mk[2u * 8u + (size_t)m1], v3 = mk[3u * 8u + (size_t)m1];
                            double v4 = mk[4u * 8u + (size_t)m1], v5 = mk[5u * 8u + (size_t)m1];
                            for (int32_t m = m1 - 1; m >= 0; --m) {
                                v0 = v0 * sp->inv_2p + mk[0u * 8u + (size_t)m];
                                v1 = v1 * sp->inv_2p + mk[1u * 8u + (size_t)m];
                                v2 = v2 * sp->inv_2p + mk[2u * 8u + (size_t)m];
                                v3 = v3 * sp->inv_2p + mk[3u * 8u + (size_t)m];
                                v4 = v4 * sp->inv_2p + mk[4u * 8u + (size_t)m];
                                v5 = v5 * sp->inv_2p + mk[5u * 8u + (size_t)m];
                            }
                            ik_xx = fac * v0; ik_xy = fac * v1; ik_xz = fac * v2;
                            ik_yy = fac * v3; ik_yz = fac * v4; ik_zz = fac * v5;
                        }
                    } else {
                        const int32_t tmax = (int32_t)pp->lxa + (int32_t)pp->lxb;
                        const int32_t ayz = (int32_t)pp->lya * 7 + (int32_t)pp->lza;
                        const int32_t byz = (int32_t)pp->lyb * 7 + (int32_t)pp->lzb;
                        const double * restrict ex_row = ex_tab + ((size_t)pp->lxa * (size_t)(sp->max_lb[0] + 1) + (size_t)pp->lxb) * (size_t)ntx;
                        if (want_ic && can_1d_c) {
                            ic = aim_4c_dot(ex_row, ws1d->czy[ayz][byz], tmax + 1);
                        }
                        if (want_ik && can_1d_b) {
                            const double * restrict kz_flat = ws1d->kzy[(size_t)ls_a_map[ayz] * (size_t)n_ls_b + (size_t)ls_b_map[byz]][0];
                            const double * restrict k0 = kz_flat;
                            const double * restrict k1 = kz_flat + 14;
                            const double * restrict k2 = kz_flat + 28;
                            const double * restrict k3 = kz_flat + 42;
                            const double * restrict k4 = kz_flat + 56;
                            const double * restrict k5 = kz_flat + 70;
                            for (int32_t t = 0; t <= tmax; ++t) {
                                double ex = ex_row[t];
                                ik_xx += ex * k0[t]; ik_xy += ex * k1[t]; ik_xz += ex * k2[t];
                                ik_yy += ex * k3[t]; ik_yz += ex * k4[t]; ik_zz += ex * k5[t];
                            }
                        }
                        if ((want_ic && !can_1d_c) || (want_ik && !can_1d_b)) {
                            const int d_c = want_ic && !can_1d_c;
                            const int d_k = want_ik && !can_1d_b;
                            const int32_t umax = (int32_t)pp->lya + (int32_t)pp->lyb;
                            const int32_t vmax = (int32_t)pp->lza + (int32_t)pp->lzb;
                            const int use_lut = (tmax + umax + vmax + 2) <= 14;
                            for (int32_t t = 0; t <= tmax; ++t) {
                                double ex = aim_4c_bie_e1d(ex_tab, sp->max_lb[0], ntx, pp->lxa, pp->lxb, t);
                                if (ex == 0.0) continue;
                                for (int32_t u = 0; u <= umax; ++u) {
                                    double exy = ex * aim_4c_bie_e1d(ey_tab, sp->max_lb[1], nty, pp->lya, pp->lyb, u);
                                    if (exy == 0.0) continue;
                                    for (int32_t v = 0; v <= vmax; ++v) {
                                        double e = exy * aim_4c_bie_e1d(ez_tab, sp->max_lb[2], ntz, pp->lza, pp->lzb, v);
                                        if (e == 0.0) continue;
                                        if (use_lut) {
                                            if (d_c) ic += e * RC[eng->tuv_lut[t][u][v]];
                                            if (d_k) {
                                                ik_xx += e * RK[eng->tuv_lut[t + 2][u][v]];
                                                ik_xy += e * RK[eng->tuv_lut[t + 1][u + 1][v]];
                                                ik_xz += e * RK[eng->tuv_lut[t + 1][u][v + 1]];
                                                ik_yy += e * RK[eng->tuv_lut[t][u + 2][v]];
                                                ik_yz += e * RK[eng->tuv_lut[t][u + 1][v + 1]];
                                                ik_zz += e * RK[eng->tuv_lut[t][u][v + 2]];
                                            }
                                        } else {
                                            if (d_c) ic += e * RC[aim_tuv_idx(t, u, v)];
                                            if (d_k) {
                                                ik_xx += e * RK[aim_tuv_idx(t + 2, u, v)];
                                                ik_xy += e * RK[aim_tuv_idx(t + 1, u + 1, v)];
                                                ik_xz += e * RK[aim_tuv_idx(t + 1, u, v + 1)];
                                                ik_yy += e * RK[aim_tuv_idx(t, u + 2, v)];
                                                ik_yz += e * RK[aim_tuv_idx(t, u + 1, v + 1)];
                                                ik_zz += e * RK[aim_tuv_idx(t, u, v + 2)];
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }

                    if (ic != 0.0) {
                        const double abs_w = sp->sym_mult * fabs(ic);
                        if (do_pp_ex_g && (abs_w * prim_g_l2[ap] * prim_y_l2[bp] < pp_post_tol)) do_pp_ex_g = 0;
                        if (do_pp_k2_g && (abs_w * eng->prim_ck2_l2[kap] * prim_zg_l2[kbp] < pp_post_tol)) do_pp_k2_g = 0;
                    } else {
                        do_pp_ex_g = 0; do_pp_k2_g = 0;
                    }
                    if (want_ik) {
                        double ik_frob2 = ik_xx * ik_xx + ik_yy * ik_yy + ik_zz * ik_zz +
                                          2.0 * (ik_xy * ik_xy + ik_xz * ik_xz + ik_yz * ik_yz);
                        if (ik_frob2 <= 0.0) {
                            do_pp_ex_b = 0; do_pp_k2_b = 0;
                        } else {
                            if (do_pp_ex_b) {
                                double b = 1.25 * sp->sym_mult * prim_y_l2[ap] * prim_y_l2[bp];
                                if (b * b * ik_frob2 < tol2) do_pp_ex_b = 0;
                            }
                            if (do_pp_k2_b) {
                                double b = 0.75 * sp->sym_mult * eng->prim_ck2_l2[kap] * prim_zb_l2[kbp];
                                if (b * b * ik_frob2 < tol2) do_pp_k2_b = 0;
                            }
                        }
                    }

                    if (do_pp_ex_b) {
                        double W_diag_sum = 0.0, W_sym[6];
                        aim_4c_eval_W_direct(Y_pack + (size_t)ap * 16u, Y_pack + (size_t)bp * 16u,
                                               &W_diag_sum, W_sym);
                        if (do_pp_ex_g) u_g_xc += sp->sym_mult * ic * W_diag_sum;
                        u_b_ret_xc -= 0.5 * sp->sym_mult *
                                      (ik_xx * W_sym[0] + ik_xy * W_sym[1] + ik_xz * W_sym[2] +
                                       ik_yy * W_sym[3] + ik_yz * W_sym[4] + ik_zz * W_sym[5]);
                    } else if (do_pp_ex_g) {
                        u_g_xc += sp->sym_mult * ic *
                                  aim_4c_dot16(G_pack + (size_t)ap * 16u, Y_pack + (size_t)bp * 16u);
                    }

                    if (do_pp_k2_g && do_pp_k2_b) {
                        double wg = 0.0, wb = 0.0;
                        aim_4c_eval_wgb_k2(eng->c_k2_xpack + (size_t)kap * 4u * (size_t)nk,
                                             Zb_xpack + (size_t)kbp * 12u * (size_t)nk,
                                             nk, ik_xx, ik_xy, ik_xz, ik_yy, ik_yz, ik_zz, &wg, &wb);
                        u_g_xc     += sp->sym_mult * ic * wg;
                        u_b_ret_xc += 0.5 * sp->sym_mult * wb;
                    } else if (do_pp_k2_g) {
                        const double * restrict ckp = eng->c_k2_pack + (size_t)kap * 4u * (size_t)nk;
                        const double * restrict zgp = Zg_pack + (size_t)kbp * 4u * (size_t)nk;
                        u_g_xc += sp->sym_mult * ic * aim_4c_dot(ckp, zgp, 4 * nk);
                    } else if (do_pp_k2_b) {
                        const double * restrict cx = eng->c_k2_xpack + (size_t)kap * 4u * (size_t)nk;
                        const double * restrict zx = Zb_xpack + (size_t)kbp * 12u * (size_t)nk;
                        u_b_ret_xc += 0.5 * sp->sym_mult *
                                      aim_4c_eval_wb_k2(cx, zx, nk, ik_xx, ik_xy, ik_xz, ik_yy, ik_yz, ik_zz);
                    }
                }
            }
        }

        const double h5 = 0.5 * w1;
        if (eng->need_coul) {
            const double hartree = rho1 * phi_H_c;
            acc->V_ee_coulomb_hartree += h5 * hartree;
            acc->V_ee_coulomb_xc      += h5 * (d->fixed_number_zero_pair ? -hartree : u_c_xc);
        }
        if (eng->need_gaunt) {
            double ug_H = -(a1_H[0] * pot_H_g[0] + a1_H[1] * pot_H_g[1] + a1_H[2] * pot_H_g[2]);
            acc->V_ee_gaunt_hartree += h5 * ug_H;
            acc->V_ee_gaunt_xc      += h5 * (d->fixed_number_zero_pair ? -ug_H : u_g_xc);
        }
        if (eng->need_breit) {
            double ubr_H = 0.5 * (a1_H[0] * bk_H[0] + a1_H[1] * bk_H[1] + a1_H[2] * bk_H[2]);
            acc->V_ee_breit_retard_hartree += h5 * ubr_H;
            acc->V_ee_breit_retard_xc      += h5 * (d->fixed_number_zero_pair ? -ubr_H : u_b_ret_xc);
        }
    }

    free(psi_re); free(psi_im); free(tilde_re); free(tilde_im);
    free(Y_pack); free(G_pack);
    free(T_re); free(T_im); free(A_re); free(A_im);
    free(Z0_pack); free(Zg_pack); free(Zb_xpack); free(zop_tmp);
    free(prim_y_l2); free(prim_g_l2); free(prim_z0_l2); free(prim_zg_l2); free(prim_zb_l2);
    free(sh_y_l2); free(sh_g_l2); free(sh_z0_l2); free(sh_zg_l2); free(sh_zb_l2);
    free(ws1d->rk_vut); free(ws1d->kz); free(ws1d->kzy); free(ws1d);
    free(sc_mc); free(sc_mk); free(r_work);
}

