/*
 * aim_gaussian_df.c — Two-Tier Analytical Gaussian Density-Fitting Engine
 *
 * Implements CONVENTIONS.md Section 2.2 in pure ISO C17 (zero VLAs):
 *   - Dual-source spherical AutoAux / pivoted-Cholesky (aCD) or host-provided
 *     auxiliary basis with SO(3) rotational invariance.
 *   - Tier 1a: Charge- and dipole-constrained Coulomb-metric fit + spectral
 *     compression of W^xc modes for O(N_aux) Punctured-Maxwell BIE fields.
 *   - Tier 1b: Charge-constrained H^1 Sobolev (S + 2 tau T) fit using analytical
 *     1D 3-Gaussian Laplacian projections for C^infinity order-0..6 local jets.
 *   - Tier 2 : Overlap-whitened PSD low-rank auxiliary 1-RDM (tilde Gamma >= 0)
 *     for non-negative kinetic density G >= 0.
 *   - Unified reuse for 4c spinor J^0 + Dirac 3-current channels and extra RHS.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#define AIM_GDF_MAX_L AIM_MAX_ANGULAR_MOMENTUM
#define AIM_GDF_DEFAULT_MAX_L 6
#define AIM_GDF_DIM_BATCH 32

struct aim_gaussian_df {
    aim_gaussian_df_options opt;
    aim_gaussian_df_report  report;
    aim_wfn                *aux_wfn;
    aim_ints               *aux_ints;
    aim_wfn                *cartoon_wfn;
    aim_wfn                *tier2_wfn;
    double                 *V_pinv;        /* [naux * naux] */
    double                 *M_pinv;        /* [naux * naux] */
    double                 *q_aux;         /* [naux] */
    double                 *dip_aux;       /* [3 * naux]: -int r_alpha chi_P d3r */
    double                 *c_coul;        /* [naux] */
    double                 *c_sob;         /* [naux] */
    int32_t                 n_xc;
    double                 *xc_lambdas;    /* [n_xc] */
    double                 *c_xc_modes;    /* [n_xc * naux] */
    int32_t                 n_tier2;
    double                 *tier2_occ;     /* [n_tier2] */
    double                 *tier2_coeffs;  /* [n_tier2 * naux] */
    double                 *c_current_4c;  /* nullable [3 * naux] */
    double                  c_light;
    int32_t                 n_centers;
    double                 *centers_xyz;   /* [3 * n_centers] */
    double                  sobolev_tau;
    double                 *nuclear_zeta;  /* nullable [aux_wfn->n_atoms]: Gaussian nuclear exponents of the source */
    uint8_t                *center_role;   /* nullable [aux_wfn->n_atoms]: AIM_CENTER_* of the source's centres */
    int32_t                 model_n_atoms; /* centres of the source that nuclear_zeta and center_role describe */
};

/* -------------------------------------------------------------------------
 * Normalization & Argument Defaults
 * ------------------------------------------------------------------------- */

void aim_gaussian_df_options_default(aim_gaussian_df_options *options)
{
    if (!options) return;
    memset(options, 0, sizeof(*options));
    options->max_l_aux = AIM_GDF_DEFAULT_MAX_L;
    options->disable_tier2 = 0;
    options->validate_samples = 48;
    options->aux_lindep = 1e-7;
    options->metric_lindep = 1e-11;
    options->sobolev_tau_bohr2 = 0.25;
    options->xc_eig_tol = 1e-10;
    options->tier2_occ_tol = 1e-10;
    options->max_l_aux_explicit = 1;
}

static int32_t aim_gdf_validate_options(const aim_gaussian_df_options *opt_in)
{
    if (!opt_in) return AIM_OK;
    if (opt_in->max_l_aux > AIM_GDF_MAX_L ||
        (opt_in->max_l_aux_explicit != 0 && opt_in->max_l_aux < 0)) {
        return AIM_ERR_ARG;
    }
    if (!isfinite(opt_in->aux_lindep) || !isfinite(opt_in->metric_lindep) ||
        !isfinite(opt_in->sobolev_tau_bohr2) || !isfinite(opt_in->xc_eig_tol) ||
        !isfinite(opt_in->tier2_occ_tol)) {
        return AIM_ERR_ARG;
    }
    if (opt_in->aux_lindep >= 1.0 || opt_in->metric_lindep >= 1.0 ||
        opt_in->xc_eig_tol >= 1.0 || opt_in->tier2_occ_tol >= 1.0) {
        return AIM_ERR_ARG;
    }
    return AIM_OK;
}

static aim_gaussian_df_options aim_gdf_normalize_options(const aim_gaussian_df_options *opt_in)
{
    aim_gaussian_df_options o;
    aim_gaussian_df_options_default(&o);
    if (!opt_in) return o;
    if (opt_in->max_l_aux > 0) {
        o.max_l_aux = opt_in->max_l_aux < AIM_GDF_MAX_L ? opt_in->max_l_aux : AIM_GDF_MAX_L;
        o.max_l_aux_explicit = 1;
    } else if (opt_in->max_l_aux == 0 && opt_in->max_l_aux_explicit != 0) {
        o.max_l_aux = 0;
        o.max_l_aux_explicit = 1;
    }
    o.disable_tier2 = (opt_in->disable_tier2 != 0);
    if (opt_in->validate_samples > 0) o.validate_samples = opt_in->validate_samples;
    if (opt_in->aux_lindep > 0.0 && isfinite(opt_in->aux_lindep) && opt_in->aux_lindep < 1.0) {
        o.aux_lindep = opt_in->aux_lindep;
    }
    if (opt_in->metric_lindep > 0.0 && isfinite(opt_in->metric_lindep) && opt_in->metric_lindep < 1.0) {
        o.metric_lindep = opt_in->metric_lindep;
    }
    if (opt_in->sobolev_tau_bohr2 > 0.0 && isfinite(opt_in->sobolev_tau_bohr2)) {
        o.sobolev_tau_bohr2 = opt_in->sobolev_tau_bohr2;
    }
    if (opt_in->xc_eig_tol > 0.0 && isfinite(opt_in->xc_eig_tol) && opt_in->xc_eig_tol < 1.0) {
        o.xc_eig_tol = opt_in->xc_eig_tol;
    }
    if (opt_in->tier2_occ_tol > 0.0 && isfinite(opt_in->tier2_occ_tol) && opt_in->tier2_occ_tol < 1.0) {
        o.tier2_occ_tol = opt_in->tier2_occ_tol;
    }
    return o;
}

int32_t aim_ctx_set_df_options(
    aim_ctx *ctx,
    const aim_gaussian_df_options *options_opt)
{
    if (!ctx) return AIM_ERR_ARG;
    if (!options_opt) {
        aim_gaussian_df_options_default(&ctx->df_options);
        ctx->has_df_options = 0;
        aim_params_sync_from_df_options(ctx, &ctx->df_options, 0);
        return AIM_OK;
    }
    if (aim_gdf_validate_options(options_opt) != AIM_OK) return AIM_ERR_ARG;
    ctx->df_options = aim_gdf_normalize_options(options_opt);
    ctx->has_df_options = 1;
    aim_params_sync_from_df_options(ctx, &ctx->df_options, 1);
    return AIM_OK;
}

int32_t aim_ctx_get_df_options(
    const aim_ctx *ctx,
    aim_gaussian_df_options *options_out)
{
    if (!ctx || !options_out) return AIM_ERR_ARG;
    if (ctx->has_df_options) *options_out = ctx->df_options;
    else aim_gaussian_df_options_default(options_out);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_ctx_has_df_options(const aim_ctx *ctx)
{
    return (ctx && ctx->has_df_options) ? 1 : 0;
}

int32_t aim_gaussian_df_get_options(
    const aim_gaussian_df *gdf,
    aim_gaussian_df_options *options_out)
{
    if (!gdf || !options_out) return AIM_ERR_ARG;
    *options_out = gdf->opt;
    return AIM_OK;
}

static double aim_gdf_dot_n(int32_t n, const double *a, const double *b)
{
    double s = 0.0;
    for (int32_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

static void aim_gdf_sym_matvec(int32_t n, const double *A, const double *x, double *y)
{
    if (n <= 0) return;
    if (aim_dgemv(0, n, n, 1.0, A, x, 0.0, y) != AIM_OK) {
        for (int32_t i = 0; i < n; ++i) {
            y[i] = aim_gdf_dot_n(n, A + (size_t)i * (size_t)n, x);
        }
    }
}

/* -------------------------------------------------------------------------
 * Wavefunction Cloner (Preserving Exact Primitive & Shell Layout)
 * ------------------------------------------------------------------------- */

static aim_wfn *aim_gdf_clone_basis_as_wfn(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const aim_wfn *basis_wfn,
    int32_t n_no,
    const double *no_occ,
    const double *no_C,
    double nelec,
    int32_t *status_out)
{
    int32_t rc = AIM_ERR_NOMEM;
    if (!basis_wfn || n_atoms <= 0 || !atomic_Z || !atom_xyz || basis_wfn->nao <= 0 ||
        !basis_wfn->ao_term_off || !basis_wfn->terms || n_no <= 0 || !no_occ || !no_C) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    int32_t nao = basis_wfn->nao;
    int32_t nterms = basis_wfn->ao_term_off[nao];
    if (nterms <= 0) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }

    aim_wfn *w = (aim_wfn *)calloc(1u, sizeof(aim_wfn));
    if (!w) {
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    w->n_atoms = n_atoms;
    w->cart = basis_wfn->cart;
    w->nao = nao;
    w->n_no = n_no;
    w->nelec = nelec;
    w->c_light = (basis_wfn->c_light > 0.0) ? basis_wfn->c_light : AIM_C_AU;

    w->atomic_Z = (double *)malloc((size_t)n_atoms * sizeof(double));
    w->atom_xyz = (double *)malloc((size_t)n_atoms * 3u * sizeof(double));
    w->ao_term_off = (int32_t *)malloc((size_t)(nao + 1) * sizeof(int32_t));
    w->terms = (aim_prim_term *)malloc((size_t)nterms * sizeof(aim_prim_term));
    w->no_occ = (double *)malloc((size_t)n_no * sizeof(double));
    w->no_C = (double *)malloc((size_t)n_no * (size_t)nao * sizeof(double));
    w->dm1_ao = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    double *wC = (double *)malloc((size_t)n_no * (size_t)nao * sizeof(double));
    if (!w->atomic_Z || !w->atom_xyz || !w->ao_term_off || !w->terms ||
        !w->no_occ || !w->no_C || !w->dm1_ao || !wC) {
        free(wC);
        aim_wfn_destroy(w);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }

    memcpy(w->atomic_Z, atomic_Z, (size_t)n_atoms * sizeof(double));
    memcpy(w->atom_xyz, atom_xyz, (size_t)n_atoms * 3u * sizeof(double));
    memcpy(w->ao_term_off, basis_wfn->ao_term_off, (size_t)(nao + 1) * sizeof(int32_t));
    memcpy(w->terms, basis_wfn->terms, (size_t)nterms * sizeof(aim_prim_term));
    memcpy(w->no_occ, no_occ, (size_t)n_no * sizeof(double));
    memcpy(w->no_C, no_C, (size_t)n_no * (size_t)nao * sizeof(double));

    for (int32_t i = 0; i < n_no; ++i) {
        const double *src = w->no_C + (size_t)i * (size_t)nao;
        double *dst = wC + (size_t)i * (size_t)nao;
        double occ = w->no_occ[i];
        for (int32_t mu = 0; mu < nao; ++mu) dst[mu] = occ * src[mu];
    }
    rc = aim_dgemm(1, 0, nao, nao, n_no, 1.0, w->no_C, wC, 0.0, w->dm1_ao);
    free(wC);

    if (rc == AIM_OK && basis_wfn->n_basis_shells > 0) {
        aim_wfn_basis_shells sh;
        if (aim_wfn_get_basis_shells(basis_wfn, &sh) == AIM_OK) {
            rc = aim_wfn_set_basis_shells(w, &sh);
        }
    }
    if (rc == AIM_OK) rc = aim_wfn_build_jet_plan(w);
    if (rc != AIM_OK) {
        aim_wfn_destroy(w);
        if (status_out) *status_out = rc;
        return NULL;
    }
    if (status_out) *status_out = AIM_OK;
    return w;
}

static aim_wfn *aim_gdf_build_aux_from_host(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const aim_wfn *host_aux,
    int32_t max_l_aux,
    int32_t *n_aux_shells_out,
    int32_t *status_out)
{
    if (!host_aux || host_aux->nao <= 0 || !host_aux->ao_term_off || !host_aux->terms) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    int32_t nao = host_aux->nao;
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t it = host_aux->ao_term_off[mu]; it < host_aux->ao_term_off[mu + 1]; ++it) {
            const int32_t *e = host_aux->terms[it].exp_xyz;
            if (e[0] + e[1] + e[2] > max_l_aux) {
                if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
                return NULL;
            }
        }
    }
    double occ0 = 0.0;
    double *zero_C = (double *)calloc((size_t)nao, sizeof(double));
    if (!zero_C) {
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    aim_wfn *aux = aim_gdf_clone_basis_as_wfn(
        n_atoms, atomic_Z, atom_xyz, host_aux, 1, &occ0, zero_C, 0.0, status_out);
    free(zero_C);
    if (aux && n_aux_shells_out) {
        if (aux->n_basis_shells > 0) {
            *n_aux_shells_out = aux->n_basis_shells;
        } else {
            aim_ints *tmp_i = aim_ints_create(aux);
            *n_aux_shells_out = tmp_i ? aim_ints_nshells(tmp_i) : aux->nao;
            aim_ints_destroy(tmp_i);
        }
    }
    return aux;
}

#ifdef AIM_HAVE_HDF5
static aim_wfn *aim_gdf_build_aux_from_shells(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const aim_wfn_basis_shells *sh,
    int32_t *status_out)
{
    if (n_atoms <= 0 || !atomic_Z || !atom_xyz || !sh || sh->n_shells <= 0 || sh->n_primitives <= 0) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    /* Reconstruct via aim_wfn_create_gto per-group if homogeneous, else per shell with zero orbital. */
    int homogeneous = 1;
    for (int32_t s = 1; s < sh->n_shells; ++s) {
        if (sh->is_cartesian[s] != sh->is_cartesian[0] ||
            sh->coefficients_are_normalized[s] != sh->coefficients_are_normalized[0]) {
            homogeneous = 0;
            break;
        }
    }
    int32_t n_ao = 0;
    for (int32_t s = 0; s < sh->n_shells; ++s) {
        int32_t l = sh->angular_momentum[s];
        if (l < 0 || l > AIM_GDF_MAX_L) {
            if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
            return NULL;
        }
        n_ao += sh->is_cartesian[s] ? ((l + 1) * (l + 2) / 2) : (2 * l + 1);
    }
    if (n_ao <= 0 || n_ao > AIM_MAX_SQUARE) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    double occ0 = 0.0;
    double *zero_C = (double *)calloc((size_t)n_ao, sizeof(double));
    int32_t *shell_nprim = (int32_t *)malloc((size_t)sh->n_shells * sizeof(int32_t));
    if (!zero_C || !shell_nprim) {
        free(zero_C);
        free(shell_nprim);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    for (int32_t s = 0; s < sh->n_shells; ++s) {
        shell_nprim[s] = sh->primitive_offsets[s + 1] - sh->primitive_offsets[s];
    }

    aim_wfn *aux = NULL;
    if (homogeneous) {
        aux = aim_wfn_create_gto(
            n_atoms, atomic_Z, atom_xyz, sh->n_shells,
            sh->center_index, sh->angular_momentum, shell_nprim,
            sh->exponents, sh->contraction_coefficients,
            sh->is_cartesian[0], sh->coefficients_are_normalized[0],
            1, &occ0, zero_C);
        if (aux) (void)aim_wfn_set_basis_shells(aux, sh);
        if (status_out) *status_out = aux ? AIM_OK : AIM_ERR_NOMEM;
    } else {
        /* Fallback for mixed spherical/Cartesian host archives: build each shell individually
         * via aim_wfn_create_gto and merge terms cleanly. */
        int32_t *ao_term_off = (int32_t *)calloc((size_t)n_ao + 1u, sizeof(int32_t));
        int32_t term_cap = 64, term_cnt = 0;
        aim_prim_term *terms = (aim_prim_term *)malloc((size_t)term_cap * sizeof(aim_prim_term));
        if (!ao_term_off || !terms) {
            free(ao_term_off);
            free(terms);
            free(zero_C);
            free(shell_nprim);
            if (status_out) *status_out = AIM_ERR_NOMEM;
            return NULL;
        }
        int32_t ao_pos = 0;
        int ok = 1;
        for (int32_t s = 0; s < sh->n_shells && ok; ++s) {
            int32_t c_idx = sh->center_index[s];
            int32_t l_val = sh->angular_momentum[s];
            int32_t np_val = shell_nprim[s];
            int32_t p0 = sh->primitive_offsets[s];
            int32_t n_sub_ao = sh->is_cartesian[s] ? ((l_val + 1) * (l_val + 2) / 2) : (2 * l_val + 1);
            double *sub_c = (double *)calloc((size_t)n_sub_ao, sizeof(double));
            double z1 = 0.0;
            int32_t c0 = 0;
            aim_wfn *sub = sub_c ? aim_wfn_create_gto(
                1, &z1, atom_xyz + 3 * c_idx, 1, &c0, &l_val, &np_val,
                sh->exponents + p0, sh->contraction_coefficients + p0,
                sh->is_cartesian[s], sh->coefficients_are_normalized[s],
                1, &occ0, sub_c) : NULL;
            free(sub_c);
            if (!sub) { ok = 0; break; }
            for (int32_t k = 0; k < sub->nao; ++k) {
                ao_term_off[ao_pos] = term_cnt;
                int32_t t0 = sub->ao_term_off[k], t1 = sub->ao_term_off[k + 1];
                while (term_cnt + (t1 - t0) > term_cap) {
                    term_cap *= 2;
                    aim_prim_term *nt = (aim_prim_term *)realloc(terms, (size_t)term_cap * sizeof(aim_prim_term));
                    if (!nt) { ok = 0; break; }
                    terms = nt;
                }
                if (!ok) break;
                memcpy(terms + term_cnt, sub->terms + t0, (size_t)(t1 - t0) * sizeof(aim_prim_term));
                term_cnt += (t1 - t0);
                ++ao_pos;
            }
            aim_wfn_destroy(sub);
        }
        ao_term_off[ao_pos] = term_cnt;
        if (ok) {
            aim_wfn tmp;
            memset(&tmp, 0, sizeof(tmp));
            tmp.n_atoms = n_atoms;
            tmp.nao = n_ao;
            tmp.ao_term_off = ao_term_off;
            tmp.terms = terms;
            tmp.c_light = AIM_C_AU;
            aux = aim_gdf_clone_basis_as_wfn(n_atoms, atomic_Z, atom_xyz, &tmp, 1, &occ0, zero_C, 0.0, status_out);
            if (aux) (void)aim_wfn_set_basis_shells(aux, sh);
        } else if (status_out) {
            *status_out = AIM_ERR_NOMEM;
        }
        free(ao_term_off);
        free(terms);
    }

    free(zero_C);
    free(shell_nprim);
    return aux;
}
#endif /* AIM_HAVE_HDF5 */

/* -------------------------------------------------------------------------
 * SO(3)-Invariant AutoAux / Atomic Pivoted-Cholesky Auxiliary Builder
 * ------------------------------------------------------------------------- */

typedef struct aim_gdf_center_info {
    double  xyz[3];
    double  z;
    double  alpha_min;
    double  alpha_max;
    int32_t l_max;
    int32_t has_prims;
} aim_gdf_center_info;

static aim_wfn *aim_gdf_build_autoaux(
    const aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_terms,
    const aim_prim_term *terms,
    const aim_edf_term *edf_terms,
    int32_t n_edf,
    const aim_gaussian_df_options *opt,
    int32_t max_candidates,
    int32_t *n_centers_out,
    double **centers_xyz_out,
    int32_t *n_shells_out,
    int32_t *status_out)
{
    int32_t cap = n_atoms + 32;
    aim_gdf_center_info *ctrs = (aim_gdf_center_info *)calloc((size_t)cap, sizeof(*ctrs));
    if (!ctrs) {
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    int32_t n_ctr = 0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        memcpy(ctrs[n_ctr].xyz, atom_xyz + 3 * a, 3u * sizeof(double));
        ctrs[n_ctr].z = atomic_Z[a];
        ctrs[n_ctr].alpha_min = 0.0;
        ctrs[n_ctr].alpha_max = 0.0;
        ctrs[n_ctr].l_max = 0;
        ctrs[n_ctr].has_prims = 0;
        ++n_ctr;
    }

    for (int32_t it = 0; it < n_terms + n_edf; ++it) {
        const double *cxyz = (it < n_terms) ? terms[it].center : edf_terms[it - n_terms].center;
        double alpha = (it < n_terms) ? terms[it].alpha : edf_terms[it - n_terms].alpha;
        const int32_t *ex = (it < n_terms) ? terms[it].exp_xyz : edf_terms[it - n_terms].exp_xyz;
        int32_t l = ex[0] + ex[1] + ex[2];
        if (l > AIM_MAX_ANGULAR_MOMENTUM) l = AIM_MAX_ANGULAR_MOMENTUM;
        int32_t match = -1;
        for (int32_t c = 0; c < n_ctr; ++c) {
            double dx = cxyz[0] - ctrs[c].xyz[0];
            double dy = cxyz[1] - ctrs[c].xyz[1];
            double dz = cxyz[2] - ctrs[c].xyz[2];
            if (dx * dx + dy * dy + dz * dz <= 1e-18) {
                match = c;
                break;
            }
        }
        if (match < 0) {
            if (n_ctr == cap) {
                cap *= 2;
                aim_gdf_center_info *nc = (aim_gdf_center_info *)realloc(ctrs, (size_t)cap * sizeof(*ctrs));
                if (!nc) {
                    free(ctrs);
                    if (status_out) *status_out = AIM_ERR_NOMEM;
                    return NULL;
                }
                ctrs = nc;
            }
            match = n_ctr++;
            memset(&ctrs[match], 0, sizeof(ctrs[match]));
            memcpy(ctrs[match].xyz, cxyz, 3u * sizeof(double));
        }
        if (!ctrs[match].has_prims) {
            ctrs[match].alpha_min = alpha;
            ctrs[match].alpha_max = alpha;
            ctrs[match].l_max = l;
            ctrs[match].has_prims = 1;
        } else {
            if (alpha < ctrs[match].alpha_min) ctrs[match].alpha_min = alpha;
            if (alpha > ctrs[match].alpha_max) ctrs[match].alpha_max = alpha;
            if (l > ctrs[match].l_max) ctrs[match].l_max = l;
        }
    }

    int32_t sh_cap = n_ctr * 64 + 64, n_sh = 0;
    int32_t *sh_ctr = (int32_t *)malloc((size_t)sh_cap * sizeof(int32_t));
    int32_t *sh_l = (int32_t *)malloc((size_t)sh_cap * sizeof(int32_t));
    int32_t *sh_np = (int32_t *)malloc((size_t)sh_cap * sizeof(int32_t));
    double *sh_exp = (double *)malloc((size_t)sh_cap * sizeof(double));
    double *sh_coef = (double *)malloc((size_t)sh_cap * sizeof(double));
    double *all_Z = (double *)malloc((size_t)n_ctr * sizeof(double));
    double *all_xyz = (double *)malloc((size_t)n_ctr * 3u * sizeof(double));
    if (!sh_ctr || !sh_l || !sh_np || !sh_exp || !sh_coef || !all_Z || !all_xyz) {
        free(ctrs); free(sh_ctr); free(sh_l); free(sh_np); free(sh_exp); free(sh_coef);
        free(all_Z); free(all_xyz);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }

    for (int32_t c = 0; c < n_ctr; ++c) {
        all_Z[c] = ctrs[c].z;
        memcpy(all_xyz + 3 * c, ctrs[c].xyz, 3u * sizeof(double));
    }

    int32_t max_cand = max_candidates;
    if (max_cand < 16) max_cand = 16;
    if (max_cand > 2048) max_cand = 2048;
    double *cand = (double *)malloc((size_t)max_cand * sizeof(double));
    double *diag = (double *)malloc((size_t)max_cand * sizeof(double));
    double *K = (double *)malloc((size_t)max_cand * (size_t)max_cand * sizeof(double));
    double *Lcol = (double *)malloc((size_t)max_cand * (size_t)max_cand * sizeof(double));
    if (!cand || !diag || !K || !Lcol) {
        free(cand); free(diag); free(K); free(Lcol);
        free(ctrs); free(sh_ctr); free(sh_l); free(sh_np); free(sh_exp); free(sh_coef);
        free(all_Z); free(all_xyz);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }

    int32_t *ctr_sh_start = (int32_t *)calloc((size_t)n_ctr, sizeof(int32_t));
    int32_t *ctr_sh_count = (int32_t *)calloc((size_t)n_ctr, sizeof(int32_t));
    if (!ctr_sh_start || !ctr_sh_count) {
        free(ctr_sh_start); free(ctr_sh_count);
        free(cand); free(diag); free(K); free(Lcol);
        free(ctrs); free(sh_ctr); free(sh_l); free(sh_np); free(sh_exp); free(sh_coef);
        free(all_Z); free(all_xyz);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int have_sym = 0;
    /* the auxiliary shells of equal centres are one recipe: the reuse needs the nuclear frame only, at the tolerances of
     * the run's symmetry state, and is the symmetry of the run: --symmetry off and report build every centre's own */
    aim_sym_tols sym_tols;
    (void)aim_sym_tolerances(ctx, 0.0, &sym_tols);
    if (n_ctr > 1 && aim_sym_mode(ctx) == AIM_SYM_MODE_AUTO &&
        aim_sym_detect_atoms(all_Z, NULL, NULL, NULL, n_ctr, all_xyz, sym_tols.geom_tol, sym_tols.field_tol,
                             &sym_grp) == AIM_OK &&
        sym_grp.n_ops > 1) {
        sym_grp.site_tol = sym_tols.site_tol;
        if (aim_sym_build_orbits(&sym_grp, n_ctr, all_xyz, 0.0, &sym_orb) == AIM_OK && sym_orb.n_orbits < n_ctr) {
            have_sym = 1;
        }
    }

    int32_t nao_est = 0;
    for (int32_t c = 0; c < n_ctr; ++c) {
        ctr_sh_start[c] = n_sh;
        if (have_sym && sym_orb.site_rep[c] != c) {
            int32_t rep = sym_orb.site_rep[c];
            int match_spec = (ctrs[c].has_prims == ctrs[rep].has_prims &&
                              ctrs[c].l_max == ctrs[rep].l_max &&
                              fabs(ctrs[c].alpha_min - ctrs[rep].alpha_min) <=
                                  1e-12 * (1.0 + fabs(ctrs[rep].alpha_min)) &&
                              fabs(ctrs[c].alpha_max - ctrs[rep].alpha_max) <=
                                  1e-12 * (1.0 + fabs(ctrs[rep].alpha_max)));
            if (match_spec && ctr_sh_count[rep] > 0) {
                int32_t rep_start = ctr_sh_start[rep];
                int32_t rep_cnt = ctr_sh_count[rep];
                if (n_sh + rep_cnt > sh_cap) {
                    int32_t new_cap = sh_cap * 2;
                    while (new_cap < n_sh + rep_cnt) new_cap *= 2;
                    int32_t *nc = (int32_t *)realloc(sh_ctr, (size_t)new_cap * sizeof(int32_t));
                    int32_t *nl = (int32_t *)realloc(sh_l, (size_t)new_cap * sizeof(int32_t));
                    int32_t *nn = (int32_t *)realloc(sh_np, (size_t)new_cap * sizeof(int32_t));
                    double *ne = (double *)realloc(sh_exp, (size_t)new_cap * sizeof(double));
                    double *nf = (double *)realloc(sh_coef, (size_t)new_cap * sizeof(double));
                    if (!nc || !nl || !nn || !ne || !nf) {
                        free(nc ? nc : sh_ctr); free(nl ? nl : sh_l); free(nn ? nn : sh_np);
                        free(ne ? ne : sh_exp); free(nf ? nf : sh_coef);
                        free(ctr_sh_start); free(ctr_sh_count);
                        aim_sym_orbits_free(&sym_orb); aim_sym_group_free(&sym_grp);
                        free(cand); free(diag); free(K); free(Lcol);
                        free(ctrs); free(all_Z); free(all_xyz);
                        if (status_out) *status_out = AIM_ERR_NOMEM;
                        return NULL;
                    }
                    sh_ctr = nc; sh_l = nl; sh_np = nn; sh_exp = ne; sh_coef = nf;
                    sh_cap = new_cap;
                }
                for (int32_t q = 0; q < rep_cnt; ++q) {
                    int32_t src_i = rep_start + q;
                    sh_ctr[n_sh] = c;
                    sh_l[n_sh] = sh_l[src_i];
                    sh_np[n_sh] = sh_np[src_i];
                    sh_exp[n_sh] = sh_exp[src_i];
                    sh_coef[n_sh] = sh_coef[src_i];
                    nao_est += 2 * sh_l[n_sh] + 1;
                    ++n_sh;
                }
                ctr_sh_count[c] = n_sh - ctr_sh_start[c];
                continue;
            }
        }
        double amin = ctrs[c].has_prims ? ctrs[c].alpha_min : 0.2;
        double amax = ctrs[c].has_prims ? ctrs[c].alpha_max : 2.0;
        if (amin < 1e-6) amin = 1e-6;
        if (amax < amin) amax = amin;
        int32_t l_max_c = ctrs[c].has_prims ? (2 * ctrs[c].l_max) : 0;
        if (n_ctr > 1 && ctrs[c].has_prims && l_max_c < 2) l_max_c = 2;
        if (l_max_c > opt->max_l_aux) l_max_c = opt->max_l_aux;
        if (l_max_c > AIM_GDF_MAX_L) l_max_c = AIM_GDF_MAX_L;

        for (int32_t L = 0; L <= l_max_c; ++L) {
            double ratio = (L <= 1) ? 1.85 : 2.15;
            double b_lo = (n_ctr > 1) ? amin : (2.0 * amin);
            double b_hi = 2.0 * amax;
            /* Higher angular momenta drop ultrasteep core exponents unless all primitives on center are steep. */
            if (L >= 2 && b_hi > 100.0 && 2.0 * amin < 100.0) b_hi = 100.0;
            if (L >= 4 && b_hi > 20.0 && 2.0 * amin < 20.0) b_hi = 20.0;
            if (b_hi < b_lo) b_hi = b_lo;

            int32_t n_cand = 0;
            double val = b_hi;
            while (n_cand < max_cand) {
                cand[n_cand++] = val;
                if (val <= b_lo * 1.05 || b_hi <= b_lo * 1.05) break;
                val /= ratio;
                if (val < b_lo) {
                    if (n_cand < max_cand) cand[n_cand++] = b_lo;
                    break;
                }
            }
            /* Radial Coulomb-metric pivoted Cholesky selection (SO(3) invariant). */
            size_t ld = (size_t)n_cand;
            for (int32_t p = 0; p < n_cand; ++p) {
                diag[p] = 1.0;
                for (int32_t q = 0; q < n_cand; ++q) {
                    double gm_over_am = (2.0 * sqrt(cand[p] * cand[q])) / (cand[p] + cand[q]);
                    K[(size_t)p * ld + (size_t)q] = pow(gm_over_am, (double)L + 0.5);
                }
            }
            int32_t n_kept = 0;
            while (n_kept < n_cand) {
                int32_t piv = -1;
                double dmax = opt->aux_lindep;
                for (int32_t p = 0; p < n_cand; ++p) {
                    if (diag[p] > dmax) {
                        dmax = diag[p];
                        piv = p;
                    }
                }
                if (piv < 0) break;
                double inv_sq = 1.0 / sqrt(dmax);
                for (int32_t p = 0; p < n_cand; ++p) {
                    double s = K[(size_t)p * ld + (size_t)piv];
                    for (int32_t k = 0; k < n_kept; ++k) {
                        s -= Lcol[(size_t)p * ld + (size_t)k] * Lcol[(size_t)piv * ld + (size_t)k];
                    }
                    double val_l = s * inv_sq;
                    Lcol[(size_t)p * ld + (size_t)n_kept] = val_l;
                    diag[p] -= val_l * val_l;
                }
                diag[piv] = -1.0;

                if (n_sh == sh_cap) {
                    sh_cap *= 2;
                    int32_t *nc = (int32_t *)realloc(sh_ctr, (size_t)sh_cap * sizeof(int32_t));
                    int32_t *nl = (int32_t *)realloc(sh_l, (size_t)sh_cap * sizeof(int32_t));
                    int32_t *nn = (int32_t *)realloc(sh_np, (size_t)sh_cap * sizeof(int32_t));
                    double *ne = (double *)realloc(sh_exp, (size_t)sh_cap * sizeof(double));
                    double *nf = (double *)realloc(sh_coef, (size_t)sh_cap * sizeof(double));
                    if (!nc || !nl || !nn || !ne || !nf) {
                        free(nc ? nc : sh_ctr); free(nl ? nl : sh_l); free(nn ? nn : sh_np);
                        free(ne ? ne : sh_exp); free(nf ? nf : sh_coef);
                        free(ctr_sh_start); free(ctr_sh_count);
                        aim_sym_orbits_free(&sym_orb); aim_sym_group_free(&sym_grp);
                        free(cand); free(diag); free(K); free(Lcol);
                        free(ctrs); free(all_Z); free(all_xyz);
                        if (status_out) *status_out = AIM_ERR_NOMEM;
                        return NULL;
                    }
                    sh_ctr = nc; sh_l = nl; sh_np = nn; sh_exp = ne; sh_coef = nf;
                }
                sh_ctr[n_sh] = c;
                sh_l[n_sh] = L;
                sh_np[n_sh] = 1;
                sh_exp[n_sh] = cand[piv];
                sh_coef[n_sh] = 1.0;
                ++n_sh;
                nao_est += 2 * L + 1;
                ++n_kept;
            }
        }
        ctr_sh_count[c] = n_sh - ctr_sh_start[c];
    }
    free(ctr_sh_start); free(ctr_sh_count);
    aim_sym_orbits_free(&sym_orb); aim_sym_group_free(&sym_grp);
    free(cand); free(diag); free(K); free(Lcol);

    if (nao_est <= 0 || nao_est > AIM_MAX_SQUARE) {
        free(ctrs); free(sh_ctr); free(sh_l); free(sh_np); free(sh_exp); free(sh_coef);
        free(all_Z); free(all_xyz);
        if (status_out) *status_out = (nao_est <= 0) ? AIM_ERR_ARG : AIM_ERR_RANGE;
        return NULL;
    }

    double occ0 = 0.0;
    double *zero_C = (double *)calloc((size_t)nao_est, sizeof(double));
    aim_wfn *aux = zero_C ? aim_wfn_create_gto(
        n_ctr, all_Z, all_xyz, n_sh, sh_ctr, sh_l, sh_np, sh_exp, sh_coef,
        0, 1, 1, &occ0, zero_C) : NULL;
    free(zero_C);
    free(ctrs); free(sh_ctr); free(sh_l); free(sh_np); free(sh_exp); free(sh_coef); free(all_Z);
    if (!aux) {
        free(all_xyz);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    if (n_centers_out) *n_centers_out = n_ctr;
    if (centers_xyz_out) *centers_xyz_out = all_xyz;
    else free(all_xyz);
    if (n_shells_out) *n_shells_out = n_sh;
    if (status_out) *status_out = AIM_OK;
    return aux;
}

/* -------------------------------------------------------------------------
 * 1D Analytical Moments, Cross-Overlap, and 3-Gaussian H^1 Sobolev Integrals
 * ------------------------------------------------------------------------- */

static double aim_gdf_gauss_moment_1d(int n, double alpha)
{
    if (n < 0 || (n & 1)) return 0.0;
    int m = n / 2;
    double s = sqrt(AIM_PI / alpha);
    double inv_2a = 0.5 / alpha;
    for (int k = 1; k <= m; ++k) {
        s *= (double)(2 * k - 1) * inv_2a;
    }
    return s;
}

/* 1D integral int (x - Q)^k exp(-zeta (x - Q)^2) with polynomial expansion */
static double aim_gdf_overlap_1d(int la, double alpha, double A, int lb, double beta, double B)
{
    if (la < 0 || lb < 0 || la > AIM_GDF_MAX_L || lb > AIM_GDF_MAX_L) return 0.0;
    double p = alpha + beta;
    double inv_p = 1.0 / p;
    double dx = A - B;
    double kab = exp(-(alpha * beta * inv_p) * dx * dx);
    if (kab == 0.0) return 0.0;
    double P = (alpha * A + beta * B) * inv_p;
    double PA = P - A;
    double PB = P - B;
    int max_l = (la > lb) ? la : lb;
    double ca[AIM_GDF_MAX_L + 1], cb[AIM_GDF_MAX_L + 1];
    double pa_p[AIM_GDF_MAX_L + 1], pb_p[AIM_GDF_MAX_L + 1];
    double bin[AIM_GDF_MAX_L + 1][AIM_GDF_MAX_L + 1];
    for (int i = 0; i <= max_l; ++i) {
        bin[i][0] = 1.0;
        for (int j = 1; j < i; ++j) bin[i][j] = bin[i - 1][j - 1] + bin[i - 1][j];
        bin[i][i] = 1.0;
    }
    pa_p[0] = 1.0;
    pb_p[0] = 1.0;
    for (int i = 1; i <= max_l; ++i) {
        pa_p[i] = pa_p[i - 1] * PA;
        pb_p[i] = pb_p[i - 1] * PB;
    }
    for (int i = 0; i <= la; ++i) ca[i] = bin[la][i] * pa_p[la - i];
    for (int j = 0; j <= lb; ++j) cb[j] = bin[lb][j] * pb_p[lb - j];

    double sum = 0.0;
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j <= lb; ++j) {
            int k = i + j;
            if ((k & 1) == 0) sum += ca[i] * cb[j] * aim_gdf_gauss_moment_1d(k, p);
        }
    }
    return kab * sum;
}

/* Given 1D pair poly at (P, p) summed as coeff[0..lp] (x - P)^k * exp(-p (x-P)^2) and auxiliary
 * term (x - C)^lc * exp(-beta (x-C)^2), returns BOTH:
 *   s0 = int pair * aux dx
 *   s2 = int pair * (d^2/dx^2 aux) dx */
static void aim_gdf_sob_1d_pair_aux(
    int lp, const double *poly_p, double p, double P,
    int lc, double beta, double C,
    double *s0_out, double *s2_out)
{
    double zeta = p + beta;
    double inv_z = 1.0 / zeta;
    double dpc = P - C;
    double kpc = exp(-(p * beta * inv_z) * dpc * dpc);
    if (kpc == 0.0 || lp < 0 || lc < 0 || lp > 2 * AIM_GDF_MAX_L || lc > AIM_GDF_MAX_L) {
        *s0_out = 0.0;
        *s2_out = 0.0;
        return;
    }
    double Q = (p * P + beta * C) * inv_z;
    double QP = Q - P;
    double QC = Q - C;

    /* Binomial expansion of sum_k poly_p[k] (u + QP)^k into poly_q[0..lp] */
    enum { SOB_BIN_MAX = 2 * AIM_GDF_MAX_L + 3 };
    int max_deg = (lp > lc + 2) ? lp : (lc + 2);
    double bin_stack[SOB_BIN_MAX][SOB_BIN_MAX];
    double qp_pow[SOB_BIN_MAX], qc_pow[AIM_GDF_MAX_L + 3], pq[SOB_BIN_MAX];
    double mom[2 * AIM_GDF_MAX_L + AIM_GDF_MAX_L + 4];
    int n_mom_max = lp + lc + 2;
    qp_pow[0] = 1.0;
    for (int k = 1; k <= lp; ++k) qp_pow[k] = qp_pow[k - 1] * QP;
    qc_pow[0] = 1.0;
    for (int k = 1; k <= lc + 2; ++k) qc_pow[k] = qc_pow[k - 1] * QC;

    for (int i = 0; i <= max_deg; ++i) {
        bin_stack[i][0] = 1.0;
        for (int j = 1; j < i; ++j) bin_stack[i][j] = bin_stack[i - 1][j - 1] + bin_stack[i - 1][j];
        bin_stack[i][i] = 1.0;
    }
    memset(pq, 0, (size_t)(lp + 1) * sizeof(double));
    for (int k = 0; k <= lp; ++k) {
        double v = poly_p[k];
        if (v == 0.0) continue;
        for (int m = 0; m <= k; ++m) {
            pq[m] += v * bin_stack[k][m] * qp_pow[k - m];
        }
    }
    for (int m = 0; m <= n_mom_max; ++m) {
        mom[m] = (m & 1) ? 0.0 : aim_gdf_gauss_moment_1d(m, zeta);
    }

    /* Evaluate I_n = kpc * int poly_q(u) * (u + QC)^n exp(-zeta u^2) du for n = lc-2, lc, lc+2 */
    double i_m2 = 0.0, i_0 = 0.0, i_p2 = 0.0;
    int degs[3] = {lc - 2, lc, lc + 2};
    double res[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < 3; ++d) {
        int n = degs[d];
        if (n < 0) continue;
        double acc = 0.0;
        for (int r = 0; r <= n; ++r) {
            double c_aux = bin_stack[n][r] * qc_pow[n - r];
            for (int m = 0; m <= lp; ++m) {
                if (((m + r) & 1) == 0) acc += pq[m] * c_aux * mom[m + r];
            }
        }
        res[d] = kpc * acc;
    }
    i_m2 = res[0];
    i_0  = res[1];
    i_p2 = res[2];

    *s0_out = i_0;
    double d2 = -2.0 * beta * (double)(2 * lc + 1) * i_0 + 4.0 * beta * beta * i_p2;
    if (lc >= 2) d2 += (double)(lc * (lc - 1)) * i_m2;
    *s2_out = d2;
}

static void aim_gdf_expand_1d_pair_poly(
    int la, double A, int lb, double B, double P, double *poly_out, int *deg_out)
{
    int max_ab = (la > lb) ? la : lb;
    if (la < 0 || lb < 0 || max_ab > AIM_GDF_MAX_L) {
        *deg_out = 0;
        return;
    }
    double bin[AIM_GDF_MAX_L + 1][AIM_GDF_MAX_L + 1];
    double pa_pow[AIM_GDF_MAX_L + 1], pb_pow[AIM_GDF_MAX_L + 1];
    pa_pow[0] = 1.0;
    pb_pow[0] = 1.0;
    for (int k = 1; k <= max_ab; ++k) {
        pa_pow[k] = pa_pow[k - 1] * (P - A);
        pb_pow[k] = pb_pow[k - 1] * (P - B);
    }
    for (int i = 0; i <= max_ab; ++i) {
        bin[i][0] = 1.0;
        for (int j = 1; j < i; ++j) bin[i][j] = bin[i - 1][j - 1] + bin[i - 1][j];
        bin[i][i] = 1.0;
    }
    int deg = la + lb;
    memset(poly_out, 0, (size_t)(deg + 1) * sizeof(double));
    for (int i = 0; i <= la; ++i) {
        double ci = bin[la][i] * pa_pow[la - i];
        for (int j = 0; j <= lb; ++j) {
            poly_out[i + j] += ci * bin[lb][j] * pb_pow[lb - j];
        }
    }
    *deg_out = deg;
}

static double aim_gdf_contract_2c_coul_edf_aux(
    const aim_prim_term *a, const aim_prim_term *b)
{
    /* Coulomb integral between single Cartesian primitive a and b via Hermite R^0 */
    double p = a->alpha + b->alpha;
    double q = (a->alpha * b->alpha) / p;
    double X = a->center[0] - b->center[0];
    double Y = a->center[1] - b->center[1];
    double Z = a->center[2] - b->center[2];
    int la_x = a->exp_xyz[0], la_y = a->exp_xyz[1], la_z = a->exp_xyz[2];
    int lb_x = b->exp_xyz[0], lb_y = b->exp_xyz[1], lb_z = b->exp_xyz[2];
    int L_tot = la_x + la_y + la_z + lb_x + lb_y + lb_z;
    int max_la_d = la_x > la_y ? (la_x > la_z ? la_x : la_z) : (la_y > la_z ? la_y : la_z);
    int max_lb_d = lb_x > lb_y ? (lb_x > lb_z ? lb_x : lb_z) : (lb_y > lb_z ? lb_y : lb_z);
    int max_ld = max_la_d > max_lb_d ? max_la_d : max_lb_d;
    size_t e_str = (size_t)(max_ld + 1) * (size_t)(max_ld + 2);
    size_t r_len = (size_t)(L_tot + 1) * (size_t)(L_tot + 2) * (size_t)(L_tot + 3) / 6u;
    double *work = (double *)malloc((6u * e_str + r_len) * sizeof(double));
    if (!work) return 0.0;
    double *Ex = work + 0u * e_str, *Ey = work + 1u * e_str, *Ez = work + 2u * e_str;
    double *F_x = work + 3u * e_str, *F_y = work + 4u * e_str, *F_z = work + 5u * e_str;
    double *R0 = work + 6u * e_str;

    aim_md_1d_gen_dyn(la_x, 0, a->alpha, 0.0, 0.0, 1.0, Ex);
    aim_md_1d_gen_dyn(la_y, 0, a->alpha, 0.0, 0.0, 1.0, Ey);
    aim_md_1d_gen_dyn(la_z, 0, a->alpha, 0.0, 0.0, 1.0, Ez);
    aim_md_1d_gen_dyn(lb_x, 0, b->alpha, 0.0, 0.0, 1.0, F_x);
    aim_md_1d_gen_dyn(lb_y, 0, b->alpha, 0.0, 0.0, 1.0, F_y);
    aim_md_1d_gen_dyn(lb_z, 0, b->alpha, 0.0, 0.0, 1.0, F_z);
    aim_hermite_coulomb_R0(L_tot, q, X, Y, Z, R0);

    double sum = 0.0;
    for (int t1 = 0; t1 <= la_x; ++t1) {
        double ex1 = aim_md_1d_val(Ex, 0, la_x + 2, la_x, 0, t1);
        if (ex1 == 0.0) continue;
        for (int u1 = 0; u1 <= la_y; ++u1) {
            double ey1 = ex1 * aim_md_1d_val(Ey, 0, la_y + 2, la_y, 0, u1);
            if (ey1 == 0.0) continue;
            for (int v1 = 0; v1 <= la_z; ++v1) {
                double e1 = ey1 * aim_md_1d_val(Ez, 0, la_z + 2, la_z, 0, v1);
                if (e1 == 0.0) continue;
                for (int t2 = 0; t2 <= lb_x; ++t2) {
                    double fx2 = e1 * aim_md_1d_val(F_x, 0, lb_x + 2, lb_x, 0, t2);
                    if (fx2 == 0.0) continue;
                    for (int u2 = 0; u2 <= lb_y; ++u2) {
                        double fy2 = fx2 * aim_md_1d_val(F_y, 0, lb_y + 2, lb_y, 0, u2);
                        if (fy2 == 0.0) continue;
                        for (int v2 = 0; v2 <= lb_z; ++v2) {
                            double f2 = fy2 * aim_md_1d_val(F_z, 0, lb_z + 2, lb_z, 0, v2);
                            if (f2 == 0.0) continue;
                            double sgn = ((t2 + u2 + v2) & 1) ? -1.0 : 1.0;
                            sum += sgn * f2 * R0[aim_tuv_idx(t1 + t2, u1 + u2, v1 + v2)];
                        }
                    }
                }
            }
        }
    }
    free(work);
    return a->weight * b->weight * pow(AIM_PI / p, 1.5) * sum;
}

static void aim_gdf_compute_aux_moments(
    const aim_wfn *aux,
    double *q_out,
    double *dip_out)
{
    int32_t naux = aux->nao;
    memset(q_out, 0, (size_t)naux * sizeof(double));
    memset(dip_out, 0, 3u * (size_t)naux * sizeof(double));
    for (int32_t P = 0; P < naux; ++P) {
        double qP = 0.0, dx = 0.0, dy = 0.0, dz = 0.0;
        for (int32_t it = aux->ao_term_off[P]; it < aux->ao_term_off[P + 1]; ++it) {
            const aim_prim_term *t = &aux->terms[it];
            double mx0 = aim_gdf_gauss_moment_1d(t->exp_xyz[0], t->alpha);
            double my0 = aim_gdf_gauss_moment_1d(t->exp_xyz[1], t->alpha);
            double mz0 = aim_gdf_gauss_moment_1d(t->exp_xyz[2], t->alpha);
            double mx1 = aim_gdf_gauss_moment_1d(t->exp_xyz[0] + 1, t->alpha) + t->center[0] * mx0;
            double my1 = aim_gdf_gauss_moment_1d(t->exp_xyz[1] + 1, t->alpha) + t->center[1] * my0;
            double mz1 = aim_gdf_gauss_moment_1d(t->exp_xyz[2] + 1, t->alpha) + t->center[2] * mz0;
            qP += t->weight * mx0 * my0 * mz0;
            /* Electronic dipole convention: -int r_alpha chi_P d3r */
            dx -= t->weight * mx1 * my0 * mz0;
            dy -= t->weight * mx0 * my1 * mz0;
            dz -= t->weight * mx0 * my0 * mz1;
        }
        q_out[P] = qP;
        dip_out[0 * naux + P] = dx;
        dip_out[1 * naux + P] = dy;
        dip_out[2 * naux + P] = dz;
    }
}

typedef struct aim_gdf_sob_rhs_job {
    const aim_wfn *orb;
    const aim_wfn *aux;
    const double  *dm_sym;
    const aim_edf_term *edf_terms;
    int32_t        n_edf;
    double         tau;
    double        *b_out;
    double         charge_exact;
    double         dipole_exact[3];
    int32_t       *statuses;
} aim_gdf_sob_rhs_job;

static void aim_gdf_sob_rhs_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_gdf_sob_rhs_job *jb = (aim_gdf_sob_rhs_job *)arg;
    const aim_wfn *orb = jb->orb;
    const aim_wfn *aux = jb->aux;
    int32_t nao = orb ? orb->nao : 0;

    for (aim_int Pi = begin; Pi < end; ++Pi) {
        int32_t P = (int32_t)Pi;
        double acc_P = 0.0;
        for (int32_t iaux = aux->ao_term_off[P]; iaux < aux->ao_term_off[P + 1]; ++iaux) {
            const aim_prim_term *tp = &aux->terms[iaux];
            int lpx = tp->exp_xyz[0], lpy = tp->exp_xyz[1], lpz = tp->exp_xyz[2];
            double acc_term = 0.0;

            for (int32_t mu = 0; mu < nao; ++mu) {
                for (int32_t nu = mu; nu < nao; ++nu) {
                    double dm = jb->dm_sym[(size_t)mu * (size_t)nao + (size_t)nu];
                    if (fabs(dm) < 1e-17) continue;
                    double sym = (mu == nu) ? 1.0 : 2.0;
                    double fac = sym * dm;
                    for (int32_t ta_i = orb->ao_term_off[mu]; ta_i < orb->ao_term_off[mu + 1]; ++ta_i) {
                        const aim_prim_term *ta = &orb->terms[ta_i];
                        for (int32_t tb_i = orb->ao_term_off[nu]; tb_i < orb->ao_term_off[nu + 1]; ++tb_i) {
                            const aim_prim_term *tb = &orb->terms[tb_i];
                            double w3 = fac * ta->weight * tb->weight;
                            if (w3 == 0.0) continue;
                            double p_ab = ta->alpha + tb->alpha;
                            double inv_p = 1.0 / p_ab;
                            double red_ab = (ta->alpha * tb->alpha) * inv_p;
                            double dx = ta->center[0] - tb->center[0];
                            double dy = ta->center[1] - tb->center[1];
                            double dz = ta->center[2] - tb->center[2];
                            double kab = exp(-red_ab * (dx * dx + dy * dy + dz * dz));
                            if (kab < 1e-18) continue;

                            double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) * inv_p;
                            double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) * inv_p;
                            double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) * inv_p;
                            double poly_x[2 * AIM_GDF_MAX_L + 1], poly_y[2 * AIM_GDF_MAX_L + 1], poly_z[2 * AIM_GDF_MAX_L + 1];
                            int degx = 0, degy = 0, degz = 0;
                            aim_gdf_expand_1d_pair_poly(ta->exp_xyz[0], ta->center[0], tb->exp_xyz[0], tb->center[0], Px, poly_x, &degx);
                            aim_gdf_expand_1d_pair_poly(ta->exp_xyz[1], ta->center[1], tb->exp_xyz[1], tb->center[1], Py, poly_y, &degy);
                            aim_gdf_expand_1d_pair_poly(ta->exp_xyz[2], ta->center[2], tb->exp_xyz[2], tb->center[2], Pz, poly_z, &degz);

                            double s0x, s2x, s0y, s2y, s0z, s2z;
                            aim_gdf_sob_1d_pair_aux(degx, poly_x, p_ab, Px, lpx, tp->alpha, tp->center[0], &s0x, &s2x);
                            aim_gdf_sob_1d_pair_aux(degy, poly_y, p_ab, Py, lpy, tp->alpha, tp->center[1], &s0y, &s2y);
                            aim_gdf_sob_1d_pair_aux(degz, poly_z, p_ab, Pz, lpz, tp->alpha, tp->center[2], &s0z, &s2z);

                            double val = s0x * s0y * s0z
                                       - jb->tau * (s2x * s0y * s0z + s0x * s2y * s0z + s0x * s0y * s2z);
                            acc_term += (w3 * kab) * val;
                        }
                    }
                }
            }

            for (int32_t ke = 0; ke < jb->n_edf; ++ke) {
                const aim_edf_term *et = &jb->edf_terms[ke];
                if (et->coeff == 0.0) continue;
                double poly_x[AIM_GDF_MAX_L + 1], poly_y[AIM_GDF_MAX_L + 1], poly_z[AIM_GDF_MAX_L + 1];
                memset(poly_x, 0, sizeof(poly_x));
                memset(poly_y, 0, sizeof(poly_y));
                memset(poly_z, 0, sizeof(poly_z));
                poly_x[et->exp_xyz[0]] = 1.0;
                poly_y[et->exp_xyz[1]] = 1.0;
                poly_z[et->exp_xyz[2]] = 1.0;
                double s0x, s2x, s0y, s2y, s0z, s2z;
                aim_gdf_sob_1d_pair_aux(et->exp_xyz[0], poly_x, et->alpha, et->center[0],
                                        lpx, tp->alpha, tp->center[0], &s0x, &s2x);
                aim_gdf_sob_1d_pair_aux(et->exp_xyz[1], poly_y, et->alpha, et->center[1],
                                        lpy, tp->alpha, tp->center[1], &s0y, &s2y);
                aim_gdf_sob_1d_pair_aux(et->exp_xyz[2], poly_z, et->alpha, et->center[2],
                                        lpz, tp->alpha, tp->center[2], &s0z, &s2z);
                double val = s0x * s0y * s0z
                           - jb->tau * (s2x * s0y * s0z + s0x * s2y * s0z + s0x * s0y * s2z);
                acc_term += et->coeff * val;
            }

            acc_P += tp->weight * acc_term;
        }
        jb->b_out[P] = acc_P;
    }
}

typedef struct aim_gdf_cross_s_job {
    const aim_wfn *aux;
    const aim_wfn *orb;
    double        *S_ao; /* [naux * nao] */
} aim_gdf_cross_s_job;

static void aim_gdf_cross_s_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_gdf_cross_s_job *jb = (aim_gdf_cross_s_job *)arg;
    const aim_wfn *aux = jb->aux;
    const aim_wfn *orb = jb->orb;
    int32_t nao = orb->nao;
    for (aim_int Pi = begin; Pi < end; ++Pi) {
        int32_t P = (int32_t)Pi;
        double *row = jb->S_ao + (size_t)P * (size_t)nao;
        for (int32_t mu = 0; mu < nao; ++mu) {
            double s = 0.0;
            for (int32_t ia = aux->ao_term_off[P]; ia < aux->ao_term_off[P + 1]; ++ia) {
                const aim_prim_term *ta = &aux->terms[ia];
                for (int32_t ib = orb->ao_term_off[mu]; ib < orb->ao_term_off[mu + 1]; ++ib) {
                    const aim_prim_term *tb = &orb->terms[ib];
                    double sx = aim_gdf_overlap_1d(ta->exp_xyz[0], ta->alpha, ta->center[0],
                                                   tb->exp_xyz[0], tb->alpha, tb->center[0]);
                    if (sx == 0.0) continue;
                    double sy = aim_gdf_overlap_1d(ta->exp_xyz[1], ta->alpha, ta->center[1],
                                                   tb->exp_xyz[1], tb->alpha, tb->center[1]);
                    if (sy == 0.0) continue;
                    double sz = aim_gdf_overlap_1d(ta->exp_xyz[2], ta->alpha, ta->center[2],
                                                   tb->exp_xyz[2], tb->alpha, tb->center[2]);
                    s += ta->weight * tb->weight * sx * sy * sz;
                }
            }
            row[mu] = s;
        }
    }
}

/* -------------------------------------------------------------------------
 * Conditioned Metric Pseudoinverse & Rank-Safe KKT Moment Projection
 * ------------------------------------------------------------------------- */

static int32_t aim_gdf_metric_pinv(
    int32_t n,
    const double *A_sym,
    double metric_lindep,
    double *A_pinv_out,
    int32_t *rank_out)
{
    if (n <= 0) return AIM_ERR_ARG;
    size_t n2 = (size_t)n * (size_t)n;
    double *d_inv = (double *)calloc((size_t)n, sizeof(double));
    double *A_norm = (double *)calloc(n2, sizeof(double));
    double *evals = (double *)malloc((size_t)n * sizeof(double));
    double *evecs = (double *)malloc(n2 * sizeof(double));
    double *scaled = (double *)malloc(n2 * sizeof(double));
    if (!d_inv || !A_norm || !evals || !evecs || !scaled) {
        free(d_inv); free(A_norm); free(evals); free(evecs); free(scaled);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i) {
        double aii = A_sym[(size_t)i * (size_t)n + (size_t)i];
        d_inv[i] = (aii > 0.0) ? (1.0 / sqrt(aii)) : 0.0;
    }
    for (int32_t i = 0; i < n; ++i) {
        double di = d_inv[i];
        for (int32_t j = 0; j < n; ++j) {
            A_norm[(size_t)i * (size_t)n + (size_t)j] =
                di * A_sym[(size_t)i * (size_t)n + (size_t)j] * d_inv[j];
        }
    }
    int32_t rc = aim_dsyev(n, A_norm, evals, evecs);
    if (rc == AIM_OK) {
        double emax = 0.0;
        for (int32_t k = 0; k < n; ++k) {
            if (evals[k] > emax) emax = evals[k];
        }
        double cut = metric_lindep * emax;
        int32_t rank = 0;
        for (int32_t k = 0; k < n; ++k) {
            double inv_e = (emax > 0.0 && evals[k] > cut) ? (1.0 / evals[k]) : 0.0;
            if (inv_e > 0.0) ++rank;
            for (int32_t i = 0; i < n; ++i) {
                double u_ik = d_inv[i] * evecs[(size_t)i * (size_t)n + (size_t)k];
                scaled[(size_t)i * (size_t)n + (size_t)k] = u_ik * inv_e;
                A_norm[(size_t)i * (size_t)n + (size_t)k] = u_ik;
            }
        }
        rc = aim_dgemm(0, 1, n, n, n, 1.0, scaled, A_norm, 0.0, A_pinv_out);
        if (rank_out) *rank_out = rank;
    }
    free(d_inv); free(A_norm); free(evals); free(evecs); free(scaled);
    return rc;
}

static int32_t aim_gdf_solve_kkt(
    int32_t naux,
    const double *M_pinv,
    const double *b_rhs,
    int32_t n_const, /* 1 (charge) or 4 (charge + dipole) */
    const double *C_const, /* [n_const * naux] */
    const double *d_target, /* [n_const] */
    double *c_out)
{
    double *work = (double *)malloc((size_t)(n_const + 1) * (size_t)naux * sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *Vc = work; /* [n_const * naux]: M_pinv * C_k^T */
    aim_gdf_sym_matvec(naux, M_pinv, b_rhs, c_out);
    if (n_const <= 0) {
        free(work);
        return AIM_OK;
    }
    for (int32_t m = 0; m < n_const; ++m) {
        aim_gdf_sym_matvec(naux, M_pinv, C_const + (size_t)m * (size_t)naux, Vc + (size_t)m * (size_t)naux);
    }
    double G[16], evals[4], evecs[16], rhs[4], y[4], lambda[4];
    memset(G, 0, sizeof(G));
    memset(rhs, 0, sizeof(rhs));
    for (int32_t m = 0; m < n_const; ++m) {
        rhs[m] = d_target[m] - aim_gdf_dot_n(naux, C_const + (size_t)m * (size_t)naux, c_out);
        for (int32_t l = m; l < n_const; ++l) {
            double gml = aim_gdf_dot_n(naux, C_const + (size_t)m * (size_t)naux, Vc + (size_t)l * (size_t)naux);
            G[m * n_const + l] = gml;
            G[l * n_const + m] = gml;
        }
    }
    int32_t rc = AIM_OK;
    if (n_const == 1) {
        double g0 = G[0];
        lambda[0] = (fabs(g0) > 1e-18) ? (rhs[0] / g0) : 0.0;
    } else {
        rc = aim_dsyev(n_const, G, evals, evecs);
        if (rc == AIM_OK) {
            double gmax = 0.0;
            for (int32_t m = 0; m < n_const; ++m) {
                if (evals[m] > gmax) gmax = evals[m];
            }
            for (int32_t m = 0; m < n_const; ++m) {
                double proj = 0.0;
                for (int32_t i = 0; i < n_const; ++i) proj += evecs[i * n_const + m] * rhs[i];
                y[m] = (gmax > 0.0 && evals[m] > 1e-12 * gmax) ? (proj / evals[m]) : 0.0;
            }
            for (int32_t i = 0; i < n_const; ++i) {
                double s = 0.0;
                for (int32_t m = 0; m < n_const; ++m) s += evecs[i * n_const + m] * y[m];
                lambda[i] = s;
            }
        }
    }
    if (rc == AIM_OK) {
        for (int32_t m = 0; m < n_const; ++m) {
            const double *vcm = Vc + (size_t)m * (size_t)naux;
            double lm = lambda[m];
            for (int32_t P = 0; P < naux; ++P) c_out[P] += lm * vcm[P];
        }
    }
    free(work);
    return rc;
}

/* -------------------------------------------------------------------------
 * Self-Consistent 1-Center Cartoon Wavefunction Population
 * ------------------------------------------------------------------------- */

static int aim_gdf_edf_cmp(const void *pa, const void *pb)
{
    const aim_edf_term *a = (const aim_edf_term *)pa;
    const aim_edf_term *b = (const aim_edf_term *)pb;
    for (int d = 0; d < 3; ++d) {
        if (a->center[d] < b->center[d]) return -1;
        if (a->center[d] > b->center[d]) return 1;
    }
    if (a->alpha < b->alpha) return -1;
    if (a->alpha > b->alpha) return 1;
    for (int d = 0; d < 3; ++d) {
        if (a->exp_xyz[d] < b->exp_xyz[d]) return -1;
        if (a->exp_xyz[d] > b->exp_xyz[d]) return 1;
    }
    return 0;
}

/* The nuclear charge model and the centre roles of the source state, kept so the fitted field sees the same nuclear
 * potential and drops the same repulsion among external point charges */
static int32_t aim_gdf_keep_source_model(
    aim_gaussian_df *gdf, const double *zeta, const uint8_t *roles, int32_t n_atoms)
{
    if (n_atoms <= 0) return AIM_OK;
    gdf->model_n_atoms = n_atoms;
    int any = 0;
    for (int32_t a = 0; zeta && a < n_atoms; ++a) if (zeta[a] > 0.0) any = 1;
    if (any) {
        gdf->nuclear_zeta = (double *)malloc((size_t)n_atoms * sizeof(double));
        if (!gdf->nuclear_zeta) return AIM_ERR_NOMEM;
        memcpy(gdf->nuclear_zeta, zeta, (size_t)n_atoms * sizeof(double));
    }
    if (roles) {
        gdf->center_role = (uint8_t *)malloc((size_t)n_atoms * sizeof(uint8_t));
        if (!gdf->center_role) return AIM_ERR_NOMEM;
        memcpy(gdf->center_role, roles, (size_t)n_atoms * sizeof(uint8_t));
    }
    return AIM_OK;
}

static int32_t aim_gdf_populate_cartoon_wfn(aim_gaussian_df *gdf)
{
    if (!gdf || !gdf->aux_wfn || !gdf->c_coul || !gdf->c_sob) return AIM_ERR_ARG;
    const aim_wfn *aux = gdf->aux_wfn;
    int32_t naux = aux->nao;

    aim_wfn_destroy(gdf->cartoon_wfn);
    gdf->cartoon_wfn = NULL;

    double occ0 = 0.0;
    double *zero_C = (double *)calloc((size_t)naux, sizeof(double));
    int32_t rc = AIM_OK;
    aim_wfn *cw = zero_C ? aim_gdf_clone_basis_as_wfn(
        aux->n_atoms, aux->atomic_Z, aux->atom_xyz, aux, 1, &occ0, zero_C,
        gdf->report.charge_sobolev_fit, &rc) : NULL;
    free(zero_C);
    if (!cw) return (rc != AIM_OK) ? rc : AIM_ERR_NOMEM;
    cw->c_light = (gdf->c_light > 0.0) ? gdf->c_light : AIM_C_AU;
    if (gdf->nuclear_zeta && gdf->model_n_atoms == cw->n_atoms) {
        rc = aim_wfn_set_nuclear_gaussian_exponents(cw, gdf->nuclear_zeta);
        if (rc != AIM_OK) {
            aim_wfn_destroy(cw);
            return rc;
        }
    }
    if (gdf->center_role && gdf->model_n_atoms == cw->n_atoms) {
        free(cw->center_role);
        cw->center_role = (uint8_t *)malloc((size_t)cw->n_atoms * sizeof(uint8_t));
        if (!cw->center_role) {
            aim_wfn_destroy(cw);
            return AIM_ERR_NOMEM;
        }
        memcpy(cw->center_role, gdf->center_role, (size_t)cw->n_atoms * sizeof(uint8_t));
    }

    /* 1. Populate edf_terms from (aux_wfn, c_sob) for C^inf order-0..6 jets. */
    int32_t total_terms = aux->ao_term_off[naux];
    int32_t edf_cap = total_terms > 0 ? total_terms : 1;
    aim_edf_term *edfs = (aim_edf_term *)calloc((size_t)edf_cap, sizeof(aim_edf_term));
    if (!edfs) {
        aim_wfn_destroy(cw);
        return AIM_ERR_NOMEM;
    }
    int32_t n_edf = 0;
    for (int32_t P = 0; P < naux; ++P) {
        double cP = gdf->c_sob[P];
        if (fabs(cP) <= 1e-22) continue;
        for (int32_t it = aux->ao_term_off[P]; it < aux->ao_term_off[P + 1]; ++it) {
            const aim_prim_term *t = &aux->terms[it];
            double w = cP * t->weight;
            if (fabs(w) <= 1e-24) continue;
            memcpy(edfs[n_edf].center, t->center, 3u * sizeof(double));
            edfs[n_edf].alpha = t->alpha;
            edfs[n_edf].coeff = w;
            memcpy(edfs[n_edf].exp_xyz, t->exp_xyz, 3u * sizeof(int32_t));
            ++n_edf;
        }
    }
    if (n_edf > 1) {
        qsort(edfs, (size_t)n_edf, sizeof(aim_edf_term), aim_gdf_edf_cmp);
        int32_t out_k = 0;
        for (int32_t k = 0; k < n_edf; ++k) {
            if (out_k > 0 &&
                edfs[k].alpha == edfs[out_k - 1].alpha &&
                edfs[k].center[0] == edfs[out_k - 1].center[0] &&
                edfs[k].center[1] == edfs[out_k - 1].center[1] &&
                edfs[k].center[2] == edfs[out_k - 1].center[2] &&
                edfs[k].exp_xyz[0] == edfs[out_k - 1].exp_xyz[0] &&
                edfs[k].exp_xyz[1] == edfs[out_k - 1].exp_xyz[1] &&
                edfs[k].exp_xyz[2] == edfs[out_k - 1].exp_xyz[2]) {
                edfs[out_k - 1].coeff += edfs[k].coeff;
            } else {
                if (out_k > 0 && fabs(edfs[out_k - 1].coeff) <= 1e-24) {
                    --out_k;
                }
                edfs[out_k++] = edfs[k];
            }
        }
        if (out_k > 0 && fabs(edfs[out_k - 1].coeff) <= 1e-24) {
            --out_k;
        }
        n_edf = out_k;
    }
    cw->edf_terms = edfs;
    cw->n_edf = n_edf;

    /* 2. Build 1-center Hermite table for (c_coul, c_xc_modes) -> O(N_aux * r_xc) Maxwell! */
    int32_t cap_ctr = 64, n_ctrs = 0;
    aim_hermite_ctr *ctrs = (aim_hermite_ctr *)calloc((size_t)cap_ctr, sizeof(aim_hermite_ctr));
    if (!ctrs) {
        aim_wfn_destroy(cw);
        return AIM_ERR_NOMEM;
    }
    for (int32_t P = 0; P < naux; ++P) {
        for (int32_t it = aux->ao_term_off[P]; it < aux->ao_term_off[P + 1]; ++it) {
            const aim_prim_term *t = &aux->terms[it];
            int l_tot = t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2];
            int32_t found = -1;
            for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                if (fabs(ctrs[ic].p - t->alpha) <= 1e-12 * (1.0 + t->alpha) &&
                    fabs(ctrs[ic].P[0] - t->center[0]) <= 1e-12 &&
                    fabs(ctrs[ic].P[1] - t->center[1]) <= 1e-12 &&
                    fabs(ctrs[ic].P[2] - t->center[2]) <= 1e-12) {
                    found = ic;
                    break;
                }
            }
            if (found >= 0) {
                if (l_tot > ctrs[found].L_max) ctrs[found].L_max = l_tot;
            } else {
                if (n_ctrs == cap_ctr) {
                    cap_ctr *= 2;
                    aim_hermite_ctr *nc = (aim_hermite_ctr *)realloc(ctrs, (size_t)cap_ctr * sizeof(*ctrs));
                    if (!nc) { free(ctrs); aim_wfn_destroy(cw); return AIM_ERR_NOMEM; }
                    ctrs = nc;
                }
                memcpy(ctrs[n_ctrs].P, t->center, 3u * sizeof(double));
                ctrs[n_ctrs].p = t->alpha;
                ctrs[n_ctrs].L_max = l_tot;
                ++n_ctrs;
            }
        }
    }

    int32_t n_xc = gdf->n_xc;
    int32_t n_tot_modes = 1 + n_xc;
    aim_int total_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        int Lc = ctrs[ic].L_max;
        ctrs[ic].n_tuv = ((Lc + 1) * (Lc + 2) * (Lc + 3)) / 6;
        ctrs[ic].coeff_off = total_tuv * (aim_int)n_tot_modes;
        total_tuv += ctrs[ic].n_tuv;
    }
    double *hcoeffs = (double *)calloc((size_t)(total_tuv * (aim_int)n_tot_modes + 1), sizeof(double));
    double *xc_lam = (n_xc > 0) ? (double *)malloc((size_t)n_xc * sizeof(double)) : NULL;
    if (!hcoeffs || (n_xc > 0 && !xc_lam)) {
        free(ctrs); free(hcoeffs); free(xc_lam);
        aim_wfn_destroy(cw);
        return AIM_ERR_NOMEM;
    }
    if (n_xc > 0 && gdf->xc_lambdas) {
        memcpy(xc_lam, gdf->xc_lambdas, (size_t)n_xc * sizeof(double));
    }

    size_t e_str = (size_t)(AIM_GDF_MAX_L + 1) * (size_t)(AIM_GDF_MAX_L + 2);
    double *Ex = (double *)malloc(3u * e_str * sizeof(double));
    if (!Ex) {
        free(ctrs); free(hcoeffs); free(xc_lam);
        aim_wfn_destroy(cw);
        return AIM_ERR_NOMEM;
    }
    double *Ey = Ex + e_str, *Ez = Ex + 2u * e_str;
    for (int32_t P = 0; P < naux; ++P) {
        for (int32_t it = aux->ao_term_off[P]; it < aux->ao_term_off[P + 1]; ++it) {
            const aim_prim_term *t = &aux->terms[it];
            int32_t ic_match = -1;
            for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                if (fabs(ctrs[ic].p - t->alpha) <= 1e-12 * (1.0 + t->alpha) &&
                    fabs(ctrs[ic].P[0] - t->center[0]) <= 1e-12 &&
                    fabs(ctrs[ic].P[1] - t->center[1]) <= 1e-12 &&
                    fabs(ctrs[ic].P[2] - t->center[2]) <= 1e-12) {
                    ic_match = ic;
                    break;
                }
            }
            if (ic_match < 0) continue;
            int lx = t->exp_xyz[0], ly = t->exp_xyz[1], lz = t->exp_xyz[2];
            aim_md_1d_gen_dyn(lx, 0, t->alpha, 0.0, 0.0, 1.0, Ex);
            aim_md_1d_gen_dyn(ly, 0, t->alpha, 0.0, 0.0, 1.0, Ey);
            aim_md_1d_gen_dyn(lz, 0, t->alpha, 0.0, 0.0, 1.0, Ez);
            double *dst_base = hcoeffs + ctrs[ic_match].coeff_off;
            for (int tx = 0; tx <= lx; ++tx) {
                double ex = t->weight * aim_md_1d_val(Ex, 0, lx + 2, lx, 0, tx);
                if (ex == 0.0) continue;
                for (int u = 0; u <= ly; ++u) {
                    double exy = ex * aim_md_1d_val(Ey, 0, ly + 2, ly, 0, u);
                    if (exy == 0.0) continue;
                    for (int v = 0; v <= lz; ++v) {
                        double prod = exy * aim_md_1d_val(Ez, 0, lz + 2, lz, 0, v);
                        if (prod == 0.0) continue;
                        double *row = dst_base + (aim_int)aim_tuv_idx(tx, u, v) * n_tot_modes;
                        row[0] += prod * gdf->c_coul[P];
                        for (int32_t nu = 0; nu < n_xc; ++nu) {
                            row[1 + nu] += prod * gdf->c_xc_modes[(size_t)nu * (size_t)naux + (size_t)P];
                        }
                    }
                }
            }
        }
    }
    free(Ex);

    cw->n_xc_modes = n_xc;
    cw->xc_lambdas = xc_lam;
    cw->n_hcenters = n_ctrs;
    cw->hcenters = ctrs;
    cw->herm_coeffs = hcoeffs;
    cw->herm_dirty = 0;
    cw->pair_unavailable = (n_xc == 0);
    aim_wfn_detect_mirror_planes(cw);
    (void)aim_wfn_build_jet_plan(cw);
    gdf->cartoon_wfn = cw;
    return AIM_OK;
}

static int32_t aim_gdf_populate_tier2_wfn(aim_gaussian_df *gdf)
{
    if (!gdf || !gdf->aux_wfn) return AIM_ERR_ARG;
    aim_wfn_destroy(gdf->tier2_wfn);
    gdf->tier2_wfn = NULL;
    if (gdf->n_tier2 <= 0 || !gdf->tier2_occ || !gdf->tier2_coeffs) return AIM_OK;

    const aim_wfn *aux = gdf->aux_wfn;
    int32_t status = AIM_OK;
    gdf->tier2_wfn = aim_gdf_clone_basis_as_wfn(
        aux->n_atoms, aux->atomic_Z, aux->atom_xyz, aux,
        gdf->n_tier2, gdf->tier2_occ, gdf->tier2_coeffs, gdf->report.tier2_trace, &status);
    if (gdf->tier2_wfn) {
        gdf->tier2_wfn->c_light = (gdf->c_light > 0.0) ? gdf->c_light : AIM_C_AU;
    }
    return status;
}

/* -------------------------------------------------------------------------
 * Exact Matrix Construction & Validation Sampling
 * ------------------------------------------------------------------------- */

static int32_t aim_gdf_init_metrics(aim_gaussian_df *gdf)
{
    if (!gdf || !gdf->aux_wfn) return AIM_ERR_ARG;
    int32_t naux = gdf->aux_wfn->nao;
    gdf->aux_ints = aim_ints_create(gdf->aux_wfn);
    if (!gdf->aux_ints) return AIM_ERR_NOMEM;

    double *V = (double *)calloc((size_t)naux * (size_t)naux, sizeof(double));
    double *S = (double *)calloc((size_t)naux * (size_t)naux, sizeof(double));
    double *T = (double *)calloc((size_t)naux * (size_t)naux, sizeof(double));
    double *M = (double *)calloc((size_t)naux * (size_t)naux, sizeof(double));
    gdf->V_pinv = (double *)malloc((size_t)naux * (size_t)naux * sizeof(double));
    gdf->M_pinv = (double *)malloc((size_t)naux * (size_t)naux * sizeof(double));
    gdf->q_aux = (double *)malloc((size_t)naux * sizeof(double));
    gdf->dip_aux = (double *)malloc(3u * (size_t)naux * sizeof(double));
    if (!V || !S || !T || !M || !gdf->V_pinv || !gdf->M_pinv || !gdf->q_aux || !gdf->dip_aux) {
        free(V); free(S); free(T); free(M);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_ints_2c(gdf->aux_ints, V);
    if (rc == AIM_OK) rc = aim_ints_int1e(gdf->aux_ints, S, T, NULL);
    if (rc == AIM_OK) {
        const size_t n2 = (size_t)naux * (size_t)naux;
        const double two_tau = 2.0 * gdf->sobolev_tau;
        for (size_t i = 0; i < n2; ++i) M[i] = S[i] + two_tau * T[i];
        rc = aim_gdf_metric_pinv(naux, V, gdf->opt.metric_lindep, gdf->V_pinv, &gdf->report.n_coulomb_fit);
        if (rc == AIM_OK) {
            rc = aim_gdf_metric_pinv(naux, M, gdf->opt.metric_lindep, gdf->M_pinv, &gdf->report.n_sobolev_fit);
        }
    }
    if (rc == AIM_OK) aim_gdf_compute_aux_moments(gdf->aux_wfn, gdf->q_aux, gdf->dip_aux);

    free(V); free(S); free(T); free(M);
    return rc;
}

static void aim_gdf_halton_pt(int32_t idx, int32_t nat, const double *xyz, double out[3])
{
    static const int primes[3] = {2, 3, 5};
    double u[3];
    for (int d = 0; d < 3; ++d) {
        double f = 1.0, r = 0.0;
        int32_t i = idx + 1;
        while (i > 0) {
            f /= (double)primes[d];
            r += f * (double)(i % primes[d]);
            i /= primes[d];
        }
        u[d] = r;
    }
    int32_t a = idx % (nat > 0 ? nat : 1);
    double radius = 0.15 + 2.85 * u[0];
    double cos_t = 1.0 - 2.0 * u[1];
    double sin_t = sqrt(fmax(0.0, 1.0 - cos_t * cos_t));
    double phi = AIM_TWO_PI * u[2];
    out[0] = xyz[3 * a + 0] + radius * sin_t * cos(phi);
    out[1] = xyz[3 * a + 1] + radius * sin_t * sin(phi);
    out[2] = xyz[3 * a + 2] + radius * cos_t;
}

static void aim_gdf_run_validation_wfn(
    aim_gaussian_df *gdf,
    const aim_wfn *exact_wfn)
{
    int32_t npts = gdf->opt.validate_samples;
    if (npts <= 0 || !exact_wfn || !gdf->cartoon_wfn) return;
    double max_rho = 0.0, max_g = 0.0, max_h = 0.0, h1_acc = 0.0;
    double *scr = (double *)malloc((size_t)(10 * exact_wfn->nao + 1) * sizeof(double));
    if (!scr) return;
    int32_t n_ok = 0;
    for (int32_t k = 0; k < npts; ++k) {
        double pt[3];
        aim_gdf_halton_pt(k, exact_wfn->n_atoms, exact_wfn->atom_xyz, pt);
        double rho_e = 0.0, g_e[3] = {0}, h_e[9] = {0};
        aim_eval_density_point_buf(exact_wfn, pt, 2, scr, &rho_e, g_e, h_e, NULL, NULL, NULL);
        double jet[10];
        if (aim_gaussian_df_eval_jet(gdf, pt, 2, jet) != AIM_OK) continue;
        double dr = fabs(jet[0] - rho_e);
        double dg2 = 0.0;
        for (int d = 0; d < 3; ++d) {
            double gd = jet[1 + d] - g_e[d];
            dg2 += gd * gd;
        }
        double dg = sqrt(dg2);
        double h_fit[9] = {jet[4], jet[5], jet[6], jet[5], jet[7], jet[8], jet[6], jet[8], jet[9]};
        double dh2 = 0.0;
        for (int i = 0; i < 9; ++i) {
            double hd = h_fit[i] - h_e[i];
            dh2 += hd * hd;
        }
        double dh = sqrt(dh2);
        if (dr > max_rho) max_rho = dr;
        if (dg > max_g) max_g = dg;
        if (dh > max_h) max_h = dh;
        h1_acc += dr * dr + gdf->sobolev_tau * dg2;
        ++n_ok;
    }
    free(scr);
    gdf->report.n_validate_pts = n_ok;
    gdf->report.sample_max_err_rho = max_rho;
    gdf->report.sample_max_err_grad = max_g;
    gdf->report.sample_max_err_hess = max_h;
    if (n_ok > 0) gdf->report.sobolev_h1_residual = sqrt(h1_acc / (double)n_ok);
}

static void aim_gdf_run_validation_4c(
    aim_gaussian_df *gdf,
    const aim_wfx_4c_density *d4)
{
    int32_t npts = gdf->opt.validate_samples;
    if (npts <= 0 || !d4 || !gdf->cartoon_wfn) return;
    double max_rho = 0.0, max_g = 0.0, max_h = 0.0, h1_acc = 0.0;
    int32_t n_ok = 0;
    for (int32_t k = 0; k < npts; ++k) {
        double pt[3];
        aim_gdf_halton_pt(k, d4->n_atoms, d4->atom_xyz, pt);
        double rho_e = 0.0, g_e[3] = {0}, h_e[9] = {0};
        if (aim_wfx_4c_density_eval_point(d4, pt, 2, &rho_e, g_e, h_e) != AIM_OK) continue;
        double jet[10];
        if (aim_gaussian_df_eval_jet(gdf, pt, 2, jet) != AIM_OK) continue;
        double dr = fabs(jet[0] - rho_e);
        double dg2 = 0.0;
        for (int d = 0; d < 3; ++d) {
            double gd = jet[1 + d] - g_e[d];
            dg2 += gd * gd;
        }
        double dg = sqrt(dg2);
        double h_fit[9] = {jet[4], jet[5], jet[6], jet[5], jet[7], jet[8], jet[6], jet[8], jet[9]};
        double dh2 = 0.0;
        for (int i = 0; i < 9; ++i) {
            double hd = h_fit[i] - h_e[i];
            dh2 += hd * hd;
        }
        double dh = sqrt(dh2);
        if (dr > max_rho) max_rho = dr;
        if (dg > max_g) max_g = dg;
        if (dh > max_h) max_h = dh;
        h1_acc += dr * dr + gdf->sobolev_tau * dg2;
        ++n_ok;
    }
    gdf->report.n_validate_pts = n_ok;
    gdf->report.sample_max_err_rho = max_rho;
    gdf->report.sample_max_err_grad = max_g;
    gdf->report.sample_max_err_hess = max_h;
    if (n_ok > 0) gdf->report.sobolev_h1_residual = sqrt(h1_acc / (double)n_ok);
}

/* -------------------------------------------------------------------------
 * Shared Tier 1a/1b/XC + Tier 2 Assembly for Scalar/2c/4c Representations
 * ------------------------------------------------------------------------- */

static int32_t aim_gdf_extract_wfn_moments(
    const aim_wfn *wfn,
    const aim_ints *orb_ints,
    const double *dm_sym,
    double *charge_out,
    double dip_out[3],
    double *T_orb_out)
{
    int32_t nao = wfn->nao;
    double *S = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    double *T = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    if (!S || !T) { free(S); free(T); return AIM_ERR_NOMEM; }
    int32_t rc = aim_ints_int1e(orb_ints, S, T, NULL);
    if (rc == AIM_OK) {
        size_t n2 = (size_t)nao * (size_t)nao;
        double q = 0.0, tkin = 0.0;
        for (size_t i = 0; i < n2; ++i) {
            q += dm_sym[i] * S[i];
            tkin += dm_sym[i] * T[i];
        }
        double dip[3] = {0.0, 0.0, 0.0};
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int32_t nu = mu; nu < nao; ++nu) {
                double dm = dm_sym[(size_t)mu * (size_t)nao + (size_t)nu];
                if (fabs(dm) < 1e-18) continue;
                double sym = (mu == nu) ? 1.0 : 2.0;
                double wdm = sym * dm;
                for (int32_t ia = wfn->ao_term_off[mu]; ia < wfn->ao_term_off[mu + 1]; ++ia) {
                    const aim_prim_term *ta = &wfn->terms[ia];
                    for (int32_t ib = wfn->ao_term_off[nu]; ib < wfn->ao_term_off[nu + 1]; ++ib) {
                        const aim_prim_term *tb = &wfn->terms[ib];
                        double p = ta->alpha + tb->alpha;
                        double inv_p = 1.0 / p;
                        double P[3] = {
                            (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) * inv_p,
                            (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) * inv_p,
                            (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) * inv_p
                        };
                        double sx0 = aim_gdf_overlap_1d(ta->exp_xyz[0], ta->alpha, ta->center[0], tb->exp_xyz[0], tb->alpha, tb->center[0]);
                        double sy0 = aim_gdf_overlap_1d(ta->exp_xyz[1], ta->alpha, ta->center[1], tb->exp_xyz[1], tb->alpha, tb->center[1]);
                        double sz0 = aim_gdf_overlap_1d(ta->exp_xyz[2], ta->alpha, ta->center[2], tb->exp_xyz[2], tb->alpha, tb->center[2]);
                        double sx1 = P[0] * sx0 + aim_gdf_overlap_1d(ta->exp_xyz[0] + 1, ta->alpha, ta->center[0], tb->exp_xyz[0], tb->alpha, tb->center[0]);
                        /* Exact int x * phi_a phi_b dx via (x - B) + B_x: reuse aim_gdf_overlap_1d(la+1) + A_x * sx0! */
                        (void)sx1;
                        double mx = aim_gdf_overlap_1d(ta->exp_xyz[0] + 1, ta->alpha, ta->center[0], tb->exp_xyz[0], tb->alpha, tb->center[0]) + ta->center[0] * sx0;
                        double my = aim_gdf_overlap_1d(ta->exp_xyz[1] + 1, ta->alpha, ta->center[1], tb->exp_xyz[1], tb->alpha, tb->center[1]) + ta->center[1] * sy0;
                        double mz = aim_gdf_overlap_1d(ta->exp_xyz[2] + 1, ta->alpha, ta->center[2], tb->exp_xyz[2], tb->alpha, tb->center[2]) + ta->center[2] * sz0;
                        double w3 = wdm * ta->weight * tb->weight;
                        dip[0] -= w3 * mx * sy0 * sz0;
                        dip[1] -= w3 * sx0 * my * sz0;
                        dip[2] -= w3 * sx0 * sy0 * mz;
                    }
                }
            }
        }
        for (int32_t ke = 0; ke < wfn->n_edf; ++ke) {
            const aim_edf_term *et = &wfn->edf_terms[ke];
            double mx0 = aim_gdf_gauss_moment_1d(et->exp_xyz[0], et->alpha);
            double my0 = aim_gdf_gauss_moment_1d(et->exp_xyz[1], et->alpha);
            double mz0 = aim_gdf_gauss_moment_1d(et->exp_xyz[2], et->alpha);
            double mx1 = aim_gdf_gauss_moment_1d(et->exp_xyz[0] + 1, et->alpha) + et->center[0] * mx0;
            double my1 = aim_gdf_gauss_moment_1d(et->exp_xyz[1] + 1, et->alpha) + et->center[1] * my0;
            double mz1 = aim_gdf_gauss_moment_1d(et->exp_xyz[2] + 1, et->alpha) + et->center[2] * mz0;
            q += et->coeff * mx0 * my0 * mz0;
            dip[0] -= et->coeff * mx1 * my0 * mz0;
            dip[1] -= et->coeff * mx0 * my1 * mz0;
            dip[2] -= et->coeff * mx0 * my0 * mz1;
        }
        *charge_out = q;
        if (dip_out) memcpy(dip_out, dip, 3u * sizeof(double));
        if (T_orb_out) *T_orb_out = tkin;
    }
    free(S); free(T);
    return rc;
}

static int32_t aim_gdf_fit_tier2(
    aim_ctx *ctx,
    aim_gaussian_df *gdf,
    const aim_wfn *orb,
    const double *dm_sym,
    double target_trace,
    double t_orb)
{
    int32_t naux = gdf->aux_wfn->nao;
    int32_t nao = orb->nao;
    size_t na2 = (size_t)naux * (size_t)naux;
    double *S_aux = (double *)calloc(na2, sizeof(double));
    double *T_aux = (double *)calloc(na2, sizeof(double));
    double *S_ao = (double *)calloc((size_t)naux * (size_t)nao, sizeof(double));
    double *s_ev = (double *)malloc((size_t)naux * sizeof(double));
    double *s_U = (double *)malloc(na2 * sizeof(double));
    double *S_half_inv = (double *)calloc(na2, sizeof(double));
    double *T1 = (double *)malloc((size_t)naux * (size_t)nao * sizeof(double));
    double *T2 = (double *)malloc((size_t)naux * (size_t)nao * sizeof(double));
    double *G2 = (double *)calloc(na2, sizeof(double));
    double *g_ev = (double *)malloc((size_t)naux * sizeof(double));
    double *g_U = (double *)malloc(na2 * sizeof(double));
    if (!S_aux || !T_aux || !S_ao || !s_ev || !s_U || !S_half_inv || !T1 || !T2 || !G2 || !g_ev || !g_U) {
        free(S_aux); free(T_aux); free(S_ao); free(s_ev); free(s_U); free(S_half_inv);
        free(T1); free(T2); free(G2); free(g_ev); free(g_U);
        return AIM_ERR_NOMEM;
    }

    double *d_inv = (double *)calloc((size_t)naux, sizeof(double));
    double *S_norm = (double *)calloc(na2, sizeof(double));
    int32_t rc = (d_inv && S_norm) ? aim_ints_int1e(gdf->aux_ints, S_aux, T_aux, NULL) : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        aim_gdf_cross_s_job job = {gdf->aux_wfn, orb, S_ao};
        aim_parallel_for(ctx, (aim_int)naux, aim_gdf_cross_s_worker, &job);
        for (int32_t i = 0; i < naux; ++i) {
            double sii = S_aux[(size_t)i * (size_t)naux + (size_t)i];
            d_inv[i] = (sii > 0.0) ? (1.0 / sqrt(sii)) : 0.0;
        }
        for (int32_t i = 0; i < naux; ++i) {
            double di = d_inv[i];
            for (int32_t j = 0; j < naux; ++j) {
                S_norm[(size_t)i * (size_t)naux + (size_t)j] =
                    di * S_aux[(size_t)i * (size_t)naux + (size_t)j] * d_inv[j];
            }
        }
        rc = aim_dsyev(naux, S_norm, s_ev, s_U);
    }
    if (rc == AIM_OK) {
        double smax = 0.0;
        for (int32_t k = 0; k < naux; ++k) {
            if (s_ev[k] > smax) smax = s_ev[k];
        }
        double cut = gdf->opt.metric_lindep * smax;
        for (int32_t k = 0; k < naux; ++k) {
            double inv_sq = (smax > 0.0 && s_ev[k] > cut) ? (1.0 / sqrt(s_ev[k])) : 0.0;
            for (int32_t Q = 0; Q < naux; ++Q) {
                S_half_inv[(size_t)k * (size_t)naux + (size_t)Q] =
                    inv_sq * s_U[(size_t)Q * (size_t)naux + (size_t)k] * d_inv[Q];
            }
        }
    }
    free(d_inv);
    free(S_norm);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, naux, nao, naux, 1.0, S_half_inv, S_ao, 0.0, T1);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, naux, nao, nao, 1.0, T1, dm_sym, 0.0, T2);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, naux, naux, nao, 1.0, T2, T1, 0.0, G2);
    if (rc == AIM_OK) {
        /* Enforce exact symmetry before eigendecomposition */
        for (int32_t i = 0; i < naux; ++i) {
            for (int32_t j = i + 1; j < naux; ++j) {
                double v = 0.5 * (G2[(size_t)i * (size_t)naux + (size_t)j] + G2[(size_t)j * (size_t)naux + (size_t)i]);
                G2[(size_t)i * (size_t)naux + (size_t)j] = v;
                G2[(size_t)j * (size_t)naux + (size_t)i] = v;
            }
        }
        rc = aim_dsyev(naux, G2, g_ev, g_U);
    }
    if (rc == AIM_OK) {
        double gmax = 0.0;
        for (int32_t k = 0; k < naux; ++k) {
            if (g_ev[k] > gmax) gmax = g_ev[k];
        }
        double gcut = gdf->opt.tier2_occ_tol * gmax;
        int32_t n_keep = 0;
        double sum_occ = 0.0;
        for (int32_t k = naux - 1; k >= 0; --k) {
            if (gmax > 0.0 && g_ev[k] > gcut) {
                ++n_keep;
                sum_occ += g_ev[k];
            }
        }
        if (n_keep > 0 && sum_occ > 1e-14) {
            gdf->n_tier2 = n_keep;
            gdf->tier2_occ = (double *)malloc((size_t)n_keep * sizeof(double));
            gdf->tier2_coeffs = (double *)malloc((size_t)n_keep * (size_t)naux * sizeof(double));
            if (!gdf->tier2_occ || !gdf->tier2_coeffs) rc = AIM_ERR_NOMEM;
            else {
                double scale = (target_trace > 1e-14) ? (target_trace / sum_occ) : 1.0;
                int32_t dst = 0;
                for (int32_t k = naux - 1; k >= 0; --k) {
                    if (!(g_ev[k] > gcut)) continue;
                    gdf->tier2_occ[dst] = g_ev[k] * scale;
                    double *row = gdf->tier2_coeffs + (size_t)dst * (size_t)naux;
                    /* tilde C_r = W^T * u_r */
                    for (int32_t P = 0; P < naux; ++P) {
                        double s = 0.0;
                        for (int32_t Q = 0; Q < naux; ++Q) {
                            s += S_half_inv[(size_t)Q * (size_t)naux + (size_t)P] * g_U[(size_t)Q * (size_t)naux + (size_t)k];
                        }
                        row[P] = s;
                    }
                    ++dst;
                }
                double *dm_t2 = (double *)calloc(na2, sizeof(double));
                if (dm_t2) {
                    for (int32_t r = 0; r < n_keep; ++r) {
                        const double *cr = gdf->tier2_coeffs + (size_t)r * (size_t)naux;
                        double occ = gdf->tier2_occ[r];
                        for (int32_t i = 0; i < naux; ++i) {
                            double oci = occ * cr[i];
                            for (int32_t j = 0; j < naux; ++j) dm_t2[(size_t)i * (size_t)naux + (size_t)j] += oci * cr[j];
                        }
                    }
                    double t_fit = 0.0;
                    for (size_t i = 0; i < na2; ++i) t_fit += dm_t2[i] * T_aux[i];
                    gdf->report.n_tier2_modes = n_keep;
                    gdf->report.tier2_trace = (target_trace > 1e-14) ? target_trace : sum_occ;
                    gdf->report.tier2_kinetic_residual_ha = fabs(t_fit - t_orb);
                    free(dm_t2);
                }
                if (rc == AIM_OK) rc = aim_gdf_populate_tier2_wfn(gdf);
            }
        }
    }

    free(S_aux); free(T_aux); free(S_ao); free(s_ev); free(s_U); free(S_half_inv);
    free(T1); free(T2); free(G2); free(g_ev); free(g_U);
    return rc;
}

static void aim_gdf_extract_xc_mode_dm(
    const aim_wfn *wfn,
    int32_t im,
    double *dm_out,
    double *lambda_out)
{
    int32_t nao = wfn->nao;
    size_t n2 = (size_t)nao * (size_t)nao;
    memset(dm_out, 0, n2 * sizeof(double));
    *lambda_out = wfn->xc_lambdas ? wfn->xc_lambdas[im] : 0.0;
    if (wfn->xc_is_det_exchange && wfn->xc_det_mode_a && wfn->xc_det_mode_b && wfn->n_no > 0) {
        int32_t ia = wfn->xc_det_mode_a[im], ib = wfn->xc_det_mode_b[im];
        if (ia >= 0 && ia < wfn->n_no && ib >= 0 && ib < wfn->n_no) {
            double fac = (ia == ib) ? 1.0 : 1.41421356237309504880;
            const double *ca = wfn->no_C + (size_t)ia * (size_t)nao;
            const double *cb = wfn->no_C + (size_t)ib * (size_t)nao;
            const double *cia = wfn->mo_C_im ? (wfn->mo_C_im + (size_t)ia * (size_t)nao) : NULL;
            const double *cib = wfn->mo_C_im ? (wfn->mo_C_im + (size_t)ib * (size_t)nao) : NULL;
            double hf = 0.5 * fac;
            for (int32_t i = 0; i < nao; ++i) {
                for (int32_t j = 0; j < nao; ++j) {
                    double v = ca[i] * cb[j] + cb[i] * ca[j];
                    if (cia && cib) v += cia[i] * cib[j] + cib[i] * cia[j];
                    dm_out[(size_t)i * (size_t)nao + (size_t)j] = hf * v;
                }
            }
        }
    } else if (wfn->n_xc_r1_vecs > 0 && wfn->xc_r1_vecs && wfn->xc_r1_mode_a && wfn->xc_r1_mode_b &&
               wfn->xc_r1_mode_a[im] >= 0 && wfn->xc_r1_mode_b[im] >= 0) {
        int32_t ia = wfn->xc_r1_mode_a[im], ib = wfn->xc_r1_mode_b[im];
        double fac = (ia == ib) ? 1.0 : 1.41421356237309504880;
        const double *va = wfn->xc_r1_vecs + (size_t)ia * (size_t)nao;
        const double *vb = wfn->xc_r1_vecs + (size_t)ib * (size_t)nao;
        double hf = 0.5 * fac;
        for (int32_t i = 0; i < nao; ++i) {
            for (int32_t j = 0; j < nao; ++j) {
                dm_out[(size_t)i * (size_t)nao + (size_t)j] = hf * (va[i] * vb[j] + vb[i] * va[j]);
            }
        }
    } else if (wfn->xc_ao_mats) {
        const double *M = wfn->xc_ao_mats + (size_t)im * n2;
        for (int32_t i = 0; i < nao; ++i) {
            for (int32_t j = 0; j < nao; ++j) {
                dm_out[(size_t)i * (size_t)nao + (size_t)j] = 0.5 * (M[(size_t)i * (size_t)nao + (size_t)j] + M[(size_t)j * (size_t)nao + (size_t)i]);
            }
        }
    }
}

/* -------------------------------------------------------------------------
 * Public Constructors: Scalar/2c Wavefunction & 4c Spinor Container
 * ------------------------------------------------------------------------- */

aim_gaussian_df *aim_gaussian_df_build_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_wfn *host_aux_opt,
    const aim_gaussian_df_options *options_opt,
    aim_gaussian_df_report *report_out_opt,
    int32_t *status_out_opt)
{
    int32_t rc = AIM_ERR_ARG;
    if (!wfn || wfn->nao <= 0 || wfn->n_atoms <= 0 ||
        aim_gdf_validate_options(options_opt) != AIM_OK) {
        if (status_out_opt) *status_out_opt = AIM_ERR_ARG;
        return NULL;
    }
    /* the fit is built from the density matrix in the field-free basis; the density of London orbitals is not that */
    if (aim_wfn_london_active(wfn)) {
        if (status_out_opt) *status_out_opt = AIM_ERR_UNSUPPORTED;
        return NULL;
    }

    aim_gaussian_df *gdf = (aim_gaussian_df *)calloc(1u, sizeof(*gdf));
    if (!gdf) {
        if (status_out_opt) *status_out_opt = AIM_ERR_NOMEM;
        return NULL;
    }
    const aim_gaussian_df_options *eff_opt =
        options_opt ? options_opt : ((ctx && ctx->has_df_options) ? &ctx->df_options : NULL);
    gdf->opt = aim_gdf_normalize_options(eff_opt);
    gdf->sobolev_tau = gdf->opt.sobolev_tau_bohr2;
    gdf->c_light = (wfn->c_light > 0.0) ? wfn->c_light : AIM_C_AU;

    if (host_aux_opt) {
        gdf->aux_wfn = aim_gdf_build_aux_from_host(
            wfn->n_atoms, wfn->atomic_Z, wfn->atom_xyz, host_aux_opt,
            gdf->opt.max_l_aux, &gdf->report.n_aux_shells, &rc);
        gdf->report.used_host_aux = (gdf->aux_wfn != NULL);
        if (gdf->aux_wfn) {
            gdf->n_centers = wfn->n_atoms;
            gdf->centers_xyz = (double *)malloc((size_t)wfn->n_atoms * 3u * sizeof(double));
            if (!gdf->centers_xyz) rc = AIM_ERR_NOMEM;
            else memcpy(gdf->centers_xyz, wfn->atom_xyz, (size_t)wfn->n_atoms * 3u * sizeof(double));
        }
    } else {
        int32_t n_terms = wfn->ao_term_off ? wfn->ao_term_off[wfn->nao] : 0;
        int32_t max_cand = (int32_t)aim_ctx_param_i64_or(ctx, "df.max_candidates", 96);
        gdf->aux_wfn = aim_gdf_build_autoaux(
            ctx, wfn->n_atoms, wfn->atomic_Z, wfn->atom_xyz, n_terms, wfn->terms,
            wfn->edf_terms, wfn->n_edf, &gdf->opt, max_cand,
            &gdf->n_centers, &gdf->centers_xyz, &gdf->report.n_aux_shells, &rc);
        gdf->report.used_host_aux = 0;
    }
    if (rc == AIM_OK && gdf->aux_wfn) rc = aim_gdf_keep_source_model(gdf, wfn->nuclear_zeta, wfn->center_role, wfn->n_atoms);
    if (!gdf->aux_wfn || rc != AIM_OK) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = (rc != AIM_OK) ? rc : AIM_ERR_NOMEM;
        return NULL;
    }

    int32_t naux = gdf->aux_wfn->nao;
    int32_t nao = wfn->nao;
    gdf->report.n_centers = gdf->n_centers;
    gdf->report.n_aux_funcs = naux;
    gdf->report.is_four_component = 0;

    rc = aim_gdf_init_metrics(gdf);
    aim_ints *orb_ints = (rc == AIM_OK) ? aim_ints_create(wfn) : NULL;
    if (rc == AIM_OK && !orb_ints) rc = AIM_ERR_NOMEM;

    size_t nao2 = (size_t)nao * (size_t)nao;
    double *dm_sym = (double *)malloc(nao2 * sizeof(double));
    double *b_coul = (double *)calloc((size_t)naux, sizeof(double));
    double *b_sob = (double *)calloc((size_t)naux, sizeof(double));
    double *C_con = (double *)malloc(4u * (size_t)naux * sizeof(double));
    gdf->c_coul = (double *)calloc((size_t)naux, sizeof(double));
    gdf->c_sob = (double *)calloc((size_t)naux, sizeof(double));
    if (!dm_sym || !b_coul || !b_sob || !C_con || !gdf->c_coul || !gdf->c_sob) rc = AIM_ERR_NOMEM;

    double q_exact = 0.0, dip_exact[3] = {0.0, 0.0, 0.0}, t_orb = 0.0;
    if (rc == AIM_OK) {
        if (wfn->dm1_ao) {
            for (int32_t i = 0; i < nao; ++i) {
                for (int32_t j = 0; j < nao; ++j) {
                    dm_sym[(size_t)i * (size_t)nao + (size_t)j] =
                        0.5 * (wfn->dm1_ao[(size_t)i * (size_t)nao + (size_t)j] +
                               wfn->dm1_ao[(size_t)j * (size_t)nao + (size_t)i]);
                }
            }
        } else {
            memset(dm_sym, 0, nao2 * sizeof(double));
        }
        rc = aim_gdf_extract_wfn_moments(wfn, orb_ints, dm_sym, &q_exact, dip_exact, &t_orb);
    }

    if (rc == AIM_OK) {
        /* Exact 3c RHS + EDF analytical 2c RHS for Coulomb fit */
        rc = aim_ints_3c_contract_dms(
            ctx, orb_ints, gdf->aux_ints, 1, dm_sym, b_coul, &gdf->report.schwarz_max_pair_diag_ha);
        if (rc == AIM_OK && wfn->n_edf > 0 && wfn->edf_terms) {
            for (int32_t P = 0; P < naux; ++P) {
                double s_edf = 0.0;
                for (int32_t it = gdf->aux_wfn->ao_term_off[P]; it < gdf->aux_wfn->ao_term_off[P + 1]; ++it) {
                    const aim_prim_term *tp = &gdf->aux_wfn->terms[it];
                    for (int32_t ke = 0; ke < wfn->n_edf; ++ke) {
                        const aim_edf_term *et = &wfn->edf_terms[ke];
                        aim_prim_term tb;
                        memcpy(tb.center, et->center, 3u * sizeof(double));
                        tb.alpha = et->alpha;
                        tb.weight = et->coeff;
                        memcpy(tb.exp_xyz, et->exp_xyz, 3u * sizeof(int32_t));
                        s_edf += aim_gdf_contract_2c_coul_edf_aux(tp, &tb);
                    }
                }
                b_coul[P] += s_edf;
            }
        }
    }

    if (rc == AIM_OK) {
        memcpy(C_con + 0 * naux, gdf->q_aux, (size_t)naux * sizeof(double));
        memcpy(C_con + 1 * naux, gdf->dip_aux, 3u * (size_t)naux * sizeof(double));
        double targets[4] = {q_exact, dip_exact[0], dip_exact[1], dip_exact[2]};
        rc = aim_gdf_solve_kkt(naux, gdf->V_pinv, b_coul, 4, C_con, targets, gdf->c_coul);
    }

    if (rc == AIM_OK) {
        /* Exact vs Fitted Coulomb self-energy and upper bound / variational residual */
        double *J_ao = (double *)calloc(nao2, sizeof(double));
        if (!J_ao) rc = AIM_ERR_NOMEM;
        else {
            rc = aim_ints_jk(ctx, orb_ints, 1, dm_sym, 1e-15, J_ao, NULL, NULL);
            if (rc == AIM_OK) {
                double u_exact = 0.0;
                for (size_t i = 0; i < nao2; ++i) u_exact += 0.5 * dm_sym[i] * J_ao[i];
                if (wfn->n_edf > 0 && wfn->edf_terms) {
                    /* Add EDF-EDF and orbital-EDF Coulomb interaction if present via points/2c */
                    for (int32_t k1 = 0; k1 < wfn->n_edf; ++k1) {
                        aim_prim_term t1;
                        memcpy(t1.center, wfn->edf_terms[k1].center, 3u * sizeof(double));
                        t1.alpha = wfn->edf_terms[k1].alpha;
                        t1.weight = wfn->edf_terms[k1].coeff;
                        memcpy(t1.exp_xyz, wfn->edf_terms[k1].exp_xyz, 3u * sizeof(int32_t));
                        for (int32_t k2 = 0; k2 < wfn->n_edf; ++k2) {
                            aim_prim_term t2;
                            memcpy(t2.center, wfn->edf_terms[k2].center, 3u * sizeof(double));
                            t2.alpha = wfn->edf_terms[k2].alpha;
                            t2.weight = wfn->edf_terms[k2].coeff;
                            memcpy(t2.exp_xyz, wfn->edf_terms[k2].exp_xyz, 3u * sizeof(int32_t));
                            u_exact += 0.5 * aim_gdf_contract_2c_coul_edf_aux(&t1, &t2);
                        }
                    }
                }
                double *V_c = (double *)malloc((size_t)naux * sizeof(double));
                double *V_mat = (double *)malloc((size_t)naux * (size_t)naux * sizeof(double));
                if (V_c && V_mat && aim_ints_2c(gdf->aux_ints, V_mat) == AIM_OK) {
                    aim_gdf_sym_matvec(naux, V_mat, gdf->c_coul, V_c);
                    double u_fit = 0.5 * aim_gdf_dot_n(naux, gdf->c_coul, V_c);
                    double c_b = aim_gdf_dot_n(naux, gdf->c_coul, b_coul);
                    gdf->report.coulomb_self_exact_ha = u_exact;
                    gdf->report.coulomb_self_fit_ha = c_b - u_fit;
                    gdf->report.coulomb_residual_ha = fmax(0.0, u_exact - (c_b - u_fit));
                }
                free(V_c);
                free(V_mat);
            }
            free(J_ao);
        }
    }

    if (rc == AIM_OK) {
        /* Analytical H^1 Sobolev RHS & charge-constrained solve */
        aim_gdf_sob_rhs_job sjob = {
            wfn, gdf->aux_wfn, dm_sym, wfn->edf_terms, wfn->n_edf, gdf->sobolev_tau,
            b_sob, q_exact, {dip_exact[0], dip_exact[1], dip_exact[2]}, NULL
        };
        aim_parallel_for(ctx, (aim_int)naux, aim_gdf_sob_rhs_worker, &sjob);
        rc = aim_gdf_solve_kkt(naux, gdf->M_pinv, b_sob, 1, gdf->q_aux, &q_exact, gdf->c_sob);
    }

    if (rc == AIM_OK && wfn->n_xc_modes > 0 && !wfn->pair_unavailable) {
        /* Streamed batched 3c contractions for W^xc = sum_m lambda_m d^(m) d^(m)^T spectral compression */
        int32_t n_xc_in = wfn->n_xc_modes;
        gdf->report.n_xc_input_modes = n_xc_in;
        size_t na2 = (size_t)naux * (size_t)naux;
        double *W_xc = (double *)calloc(na2, sizeof(double));
        double *dm_batch = (double *)malloc((size_t)AIM_GDF_DIM_BATCH * nao2 * sizeof(double));
        double *b_batch = (double *)malloc((size_t)AIM_GDF_DIM_BATCH * (size_t)naux * sizeof(double));
        double *d_m = (double *)malloc((size_t)naux * sizeof(double));
        double *w_ev = (double *)malloc((size_t)naux * sizeof(double));
        double *w_U = (double *)malloc(na2 * sizeof(double));
        double lam_batch[AIM_GDF_DIM_BATCH];
        if (!W_xc || !dm_batch || !b_batch || !d_m || !w_ev || !w_U) {
            rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t first = 0; first < n_xc_in && rc == AIM_OK; first += AIM_GDF_DIM_BATCH) {
                int32_t cnt = n_xc_in - first;
                if (cnt > AIM_GDF_DIM_BATCH) cnt = AIM_GDF_DIM_BATCH;
                for (int32_t k = 0; k < cnt; ++k) {
                    aim_gdf_extract_xc_mode_dm(
                        wfn, first + k, dm_batch + (size_t)k * nao2, &lam_batch[k]);
                }
                rc = aim_ints_3c_contract_dms(
                    ctx, orb_ints, gdf->aux_ints, cnt, dm_batch, b_batch, NULL);
                if (rc != AIM_OK) break;
                for (int32_t k = 0; k < cnt; ++k) {
                    if (lam_batch[k] == 0.0) continue;
                    aim_gdf_sym_matvec(naux, gdf->V_pinv, b_batch + (size_t)k * (size_t)naux, d_m);
                    (void)aim_dger(naux, naux, lam_batch[k], d_m, d_m, W_xc, naux);
                }
            }
            if (rc == AIM_OK) {
                for (int32_t i = 0; i < naux; ++i) {
                    for (int32_t j = i + 1; j < naux; ++j) {
                        double s = 0.5 * (W_xc[(size_t)i * (size_t)naux + (size_t)j] + W_xc[(size_t)j * (size_t)naux + (size_t)i]);
                        W_xc[(size_t)i * (size_t)naux + (size_t)j] = s;
                        W_xc[(size_t)j * (size_t)naux + (size_t)i] = s;
                    }
                }
                rc = aim_dsyev(naux, W_xc, w_ev, w_U);
            }
            if (rc == AIM_OK) {
                double wmax = 0.0;
                for (int32_t k = 0; k < naux; ++k) {
                    double av = fabs(w_ev[k]);
                    if (av > wmax) wmax = av;
                }
                double wcut = gdf->opt.xc_eig_tol * wmax;
                int32_t n_keep = 0;
                for (int32_t k = 0; k < naux; ++k) {
                    if (wmax > 0.0 && fabs(w_ev[k]) > wcut) ++n_keep;
                }
                if (n_keep > 0) {
                    gdf->n_xc = n_keep;
                    gdf->xc_lambdas = (double *)malloc((size_t)n_keep * sizeof(double));
                    gdf->c_xc_modes = (double *)malloc((size_t)n_keep * (size_t)naux * sizeof(double));
                    if (!gdf->xc_lambdas || !gdf->c_xc_modes) rc = AIM_ERR_NOMEM;
                    else {
                        int32_t dst = 0;
                        for (int32_t k = 0; k < naux; ++k) {
                            if (fabs(w_ev[k]) > wcut) {
                                gdf->xc_lambdas[dst] = w_ev[k];
                                for (int32_t P = 0; P < naux; ++P) {
                                    gdf->c_xc_modes[(size_t)dst * (size_t)naux + (size_t)P] =
                                        w_U[(size_t)P * (size_t)naux + (size_t)k];
                                }
                                ++dst;
                            }
                        }
                        gdf->report.n_xc_compressed_modes = n_keep;
                    }
                }
            }
        }
        free(W_xc); free(dm_batch); free(b_batch); free(d_m); free(w_ev); free(w_U);
    }

    if (rc == AIM_OK && !gdf->opt.disable_tier2) {
        rc = aim_gdf_fit_tier2(ctx, gdf, wfn, dm_sym, q_exact, t_orb);
    }

    if (rc == AIM_OK) {
        gdf->report.charge_exact = q_exact;
        gdf->report.charge_coulomb_fit = aim_gdf_dot_n(naux, gdf->q_aux, gdf->c_coul);
        gdf->report.charge_sobolev_fit = aim_gdf_dot_n(naux, gdf->q_aux, gdf->c_sob);
        memcpy(gdf->report.dipole_exact, dip_exact, 3u * sizeof(double));
        for (int d = 0; d < 3; ++d) {
            gdf->report.dipole_coulomb_fit[d] =
                aim_gdf_dot_n(naux, gdf->dip_aux + (size_t)d * (size_t)naux, gdf->c_coul);
        }
        rc = aim_gdf_populate_cartoon_wfn(gdf);
    }

    if (rc == AIM_OK) aim_gdf_run_validation_wfn(gdf, wfn);

    free(dm_sym); free(b_coul); free(b_sob); free(C_con);
    aim_ints_destroy(orb_ints);
    if (rc != AIM_OK) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = rc;
        return NULL;
    }
    if (report_out_opt) *report_out_opt = gdf->report;
    if (status_out_opt) *status_out_opt = AIM_OK;
    return gdf;
}

static void aim_gdf_4c_sigma_dm(
    const aim_wfx_4c_density *d4,
    const double *C_re,
    const double *C_im,
    const double *T_re,
    const double *T_im,
    double c_light,
    double *dm_J0,
    double *dm_jx,
    double *dm_jy,
    double *dm_jz)
{
    int32_t np = d4->n_prims;
    int32_t na = d4->n_active_spinors;
    size_t np2 = (size_t)np * (size_t)np;
    memset(dm_J0, 0, np2 * sizeof(double));
    if (dm_jx) {
        memset(dm_jx, 0, np2 * sizeof(double));
        memset(dm_jy, 0, np2 * sizeof(double));
        memset(dm_jz, 0, np2 * sizeof(double));
    }

    for (int32_t mu = 0; mu < np; ++mu) {
        uint8_t ca = d4->prim_comp_base[mu];
        const size_t ma0 = ((size_t)mu * 2u + 0u) * (size_t)na;
        const size_t ma1 = ((size_t)mu * 2u + 1u) * (size_t)na;
        for (int32_t nu = mu; nu < np; ++nu) {
            uint8_t cb = d4->prim_comp_base[nu];
            const size_t nb0 = ((size_t)nu * 2u + 0u) * (size_t)na;
            const size_t nb1 = ((size_t)nu * 2u + 1u) * (size_t)na;
            if (ca == cb) {
                double gam = 0.0;
                for (int32_t p = 0; p < na; ++p) {
                    gam += (C_re[ma0 + p] * T_re[nb0 + p] + C_im[ma0 + p] * T_im[nb0 + p]) +
                           (C_re[ma1 + p] * T_re[nb1 + p] + C_im[ma1 + p] * T_im[nb1 + p]);
                }
                dm_J0[(size_t)mu * (size_t)np + (size_t)nu] = gam;
                dm_J0[(size_t)nu * (size_t)np + (size_t)mu] = gam;
            } else if (dm_jx) {
                /* Sum bra=mu -> ket=nu PLUS bra=nu -> ket=mu to symmetrize in (phi_mu * phi_nu). */
                double vx = 0.0, vy = 0.0, vz = 0.0;
                for (int32_t p = 0; p < na; ++p) {
                    /* bra = mu, ket = nu */
                    vx += (C_re[ma0 + p] * T_re[nb1 + p] + C_im[ma0 + p] * T_im[nb1 + p]) +
                          (C_re[ma1 + p] * T_re[nb0 + p] + C_im[ma1 + p] * T_im[nb0 + p]);
                    vy += (C_re[ma0 + p] * T_im[nb1 + p] - C_im[ma0 + p] * T_re[nb1 + p]) +
                          (-C_re[ma1 + p] * T_im[nb0 + p] + C_im[ma1 + p] * T_re[nb0 + p]);
                    vz += (C_re[ma0 + p] * T_re[nb0 + p] + C_im[ma0 + p] * T_im[nb0 + p]) -
                          (C_re[ma1 + p] * T_re[nb1 + p] + C_im[ma1 + p] * T_im[nb1 + p]);
                    /* bra = nu, ket = mu */
                    vx += (C_re[nb0 + p] * T_re[ma1 + p] + C_im[nb0 + p] * T_im[ma1 + p]) +
                          (C_re[nb1 + p] * T_re[ma0 + p] + C_im[nb1 + p] * T_im[ma0 + p]);
                    vy += (C_re[nb0 + p] * T_im[ma1 + p] - C_im[nb0 + p] * T_re[ma1 + p]) +
                          (-C_re[nb1 + p] * T_im[ma0 + p] + C_im[nb1 + p] * T_re[ma0 + p]);
                    vz += (C_re[nb0 + p] * T_re[ma0 + p] + C_im[nb0 + p] * T_im[ma0 + p]) -
                          (C_re[nb1 + p] * T_re[ma1 + p] + C_im[nb1 + p] * T_im[ma1 + p]);
                }
                double hx = 0.5 * c_light * vx;
                double hy = 0.5 * c_light * vy;
                double hz = 0.5 * c_light * vz;
                dm_jx[(size_t)mu * (size_t)np + (size_t)nu] = hx;
                dm_jx[(size_t)nu * (size_t)np + (size_t)mu] = hx;
                dm_jy[(size_t)mu * (size_t)np + (size_t)nu] = hy;
                dm_jy[(size_t)nu * (size_t)np + (size_t)mu] = hy;
                dm_jz[(size_t)mu * (size_t)np + (size_t)nu] = hz;
                dm_jz[(size_t)nu * (size_t)np + (size_t)mu] = hz;
            }
        }
    }
}

aim_gaussian_df *aim_gaussian_df_build_4c(
    aim_ctx *ctx,
    const aim_wfx_4c_density *d4,
    const aim_wfn *host_aux_opt,
    const aim_gaussian_df_options *options_opt,
    aim_gaussian_df_report *report_out_opt,
    int32_t *status_out_opt)
{
    int32_t rc = AIM_ERR_ARG;
    if (!d4 || d4->n_atoms <= 0 || !d4->atomic_Z || !d4->atom_xyz || d4->n_prims <= 0 || !d4->terms ||
        aim_gdf_validate_options(options_opt) != AIM_OK) {
        if (status_out_opt) *status_out_opt = AIM_ERR_ARG;
        return NULL;
    }

    aim_gaussian_df *gdf = (aim_gaussian_df *)calloc(1u, sizeof(*gdf));
    if (!gdf) {
        if (status_out_opt) *status_out_opt = AIM_ERR_NOMEM;
        return NULL;
    }
    const aim_gaussian_df_options *eff_opt =
        options_opt ? options_opt : ((ctx && ctx->has_df_options) ? &ctx->df_options : NULL);
    gdf->opt = aim_gdf_normalize_options(eff_opt);
    gdf->sobolev_tau = gdf->opt.sobolev_tau_bohr2;
    gdf->c_light = (d4->c_light > 0.0) ? d4->c_light : AIM_C_AU;

    if (host_aux_opt) {
        gdf->aux_wfn = aim_gdf_build_aux_from_host(
            d4->n_atoms, d4->atomic_Z, d4->atom_xyz, host_aux_opt,
            gdf->opt.max_l_aux, &gdf->report.n_aux_shells, &rc);
        gdf->report.used_host_aux = (gdf->aux_wfn != NULL);
        if (gdf->aux_wfn) {
            gdf->n_centers = d4->n_atoms;
            gdf->centers_xyz = (double *)malloc((size_t)d4->n_atoms * 3u * sizeof(double));
            if (!gdf->centers_xyz) rc = AIM_ERR_NOMEM;
            else memcpy(gdf->centers_xyz, d4->atom_xyz, (size_t)d4->n_atoms * 3u * sizeof(double));
        }
    } else {
        int32_t max_cand = (int32_t)aim_ctx_param_i64_or(ctx, "df.max_candidates", 96);
        gdf->aux_wfn = aim_gdf_build_autoaux(
            ctx, d4->n_atoms, d4->atomic_Z, d4->atom_xyz, d4->n_prims, d4->terms,
            NULL, 0, &gdf->opt, max_cand,
            &gdf->n_centers, &gdf->centers_xyz, &gdf->report.n_aux_shells, &rc);
        gdf->report.used_host_aux = 0;
    }
    if (rc == AIM_OK && gdf->aux_wfn) rc = aim_gdf_keep_source_model(gdf, d4->nuclear_zeta, d4->center_role, d4->n_atoms);
    if (!gdf->aux_wfn || rc != AIM_OK) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = (rc != AIM_OK) ? rc : AIM_ERR_NOMEM;
        return NULL;
    }

    int32_t naux = gdf->aux_wfn->nao;
    int32_t np = d4->n_prims;
    int32_t na = d4->n_active_spinors > 0 ? d4->n_active_spinors : 1;
    gdf->report.n_centers = gdf->n_centers;
    gdf->report.n_aux_funcs = naux;
    gdf->report.is_four_component = 1;

    rc = aim_gdf_init_metrics(gdf);
    if (rc != AIM_OK) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = rc;
        return NULL;
    }

    /* Build temporary scalar uncontracted orb4c_wfn matching d4->terms. */
    aim_wfn orb4c_tmp;
    memset(&orb4c_tmp, 0, sizeof(orb4c_tmp));
    orb4c_tmp.n_atoms = d4->n_atoms;
    orb4c_tmp.atomic_Z = d4->atomic_Z;
    orb4c_tmp.atom_xyz = d4->atom_xyz;
    orb4c_tmp.cart = 1;
    orb4c_tmp.nao = np;
    orb4c_tmp.c_light = gdf->c_light;
    int32_t *ao_off = (int32_t *)malloc((size_t)(np + 1) * sizeof(int32_t));
    aim_prim_term *terms4 = (aim_prim_term *)malloc((size_t)np * sizeof(aim_prim_term));
    double *zero_C = (double *)calloc((size_t)np, sizeof(double));
    double occ0 = 0.0;
    if (!ao_off || !terms4 || !zero_C) rc = AIM_ERR_NOMEM;
    else {
        for (int32_t mu = 0; mu < np; ++mu) {
            ao_off[mu] = mu;
            terms4[mu] = d4->terms[mu];
            terms4[mu].weight = 1.0;
        }
        ao_off[np] = np;
        orb4c_tmp.ao_term_off = ao_off;
        orb4c_tmp.terms = terms4;
    }
    aim_wfn *orb4c = (rc == AIM_OK) ? aim_gdf_clone_basis_as_wfn(
        d4->n_atoms, d4->atomic_Z, d4->atom_xyz, &orb4c_tmp, 1, &occ0, zero_C, 0.0, &rc) : NULL;
    free(ao_off); free(terms4); free(zero_C);
    aim_ints *orb_ints = (orb4c && rc == AIM_OK) ? aim_ints_create(orb4c) : NULL;
    if (rc == AIM_OK && (!orb4c || !orb_ints)) rc = AIM_ERR_NOMEM;

    const int has_cur = (d4->n_prim_s > 0 && d4->n_active_spinors > 0 && d4->n_nz > 0);
    const int32_t n_dms = has_cur ? 4 : 1;
    size_t ch_sz = (size_t)np * 2u * (size_t)na;
    size_t np2 = (size_t)np * (size_t)np;
    double *C_re = (double *)calloc(ch_sz, sizeof(double));
    double *C_im = (double *)calloc(ch_sz, sizeof(double));
    double *T_re = (double *)calloc(ch_sz, sizeof(double));
    double *T_im = (double *)calloc(ch_sz, sizeof(double));
    double *dms = (double *)calloc((size_t)n_dms * np2, sizeof(double));
    double *b_coul_4 = (double *)calloc((size_t)n_dms * (size_t)naux, sizeof(double));
    double *b_sob = (double *)calloc((size_t)naux, sizeof(double));
    double *C_con = (double *)malloc(4u * (size_t)naux * sizeof(double));
    gdf->c_coul = (double *)calloc((size_t)naux, sizeof(double));
    gdf->c_sob = (double *)calloc((size_t)naux, sizeof(double));
    if (has_cur) gdf->c_current_4c = (double *)calloc(3u * (size_t)naux, sizeof(double));
    if (!C_re || !C_im || !T_re || !T_im || !dms || !b_coul_4 || !b_sob ||
        !C_con || !gdf->c_coul || !gdf->c_sob || (has_cur && !gdf->c_current_4c)) {
        rc = AIM_ERR_NOMEM;
    }

    if (rc == AIM_OK && d4->n_active_spinors > 0 && d4->n_nz > 0) {
        for (int32_t mu = 0; mu < np; ++mu) {
            for (int32_t sp = 0; sp < 2; ++sp) {
                const size_t ch = (size_t)mu * 2u + (size_t)sp;
                for (size_t m = d4->nz_c_off[ch]; m < d4->nz_c_off[ch + 1u]; ++m) {
                    int32_t ai = d4->nz_c_ai[m];
                    C_re[ch * (size_t)na + (size_t)ai] = d4->nz_c_re[m];
                    C_im[ch * (size_t)na + (size_t)ai] = d4->nz_c_im[m];
                }
            }
        }
        for (size_t k = 0; k < d4->n_nz; ++k) {
            int32_t p = d4->nz_ai_p[k], q = d4->nz_ai_q[k];
            double dr = d4->nz_re[k], di = d4->nz_im[k];
            for (size_t ch = 0; ch < (size_t)np * 2u; ++ch) {
                double cqr = C_re[ch * (size_t)na + (size_t)q];
                double cqi = C_im[ch * (size_t)na + (size_t)q];
                T_re[ch * (size_t)na + (size_t)p] += dr * cqr - di * cqi;
                T_im[ch * (size_t)na + (size_t)p] += dr * cqi + di * cqr;
            }
        }
        aim_gdf_4c_sigma_dm(
            d4, C_re, C_im, T_re, T_im, gdf->c_light,
            dms + 0 * np2,
            has_cur ? (dms + 1 * np2) : NULL,
            has_cur ? (dms + 2 * np2) : NULL,
            has_cur ? (dms + 3 * np2) : NULL);
    }

    double q_exact = 0.0, dip_exact[3] = {0.0, 0.0, 0.0}, t_orb = 0.0;
    if (rc == AIM_OK) {
        rc = aim_gdf_extract_wfn_moments(orb4c, orb_ints, dms, &q_exact, dip_exact, &t_orb);
    }
    if (rc == AIM_OK) {
        rc = aim_ints_3c_contract_dms(
            ctx, orb_ints, gdf->aux_ints, 1, dms, b_coul_4, &gdf->report.schwarz_max_pair_diag_ha);
    }
    if (rc == AIM_OK) {
        memcpy(C_con + 0 * naux, gdf->q_aux, (size_t)naux * sizeof(double));
        memcpy(C_con + 1 * naux, gdf->dip_aux, 3u * (size_t)naux * sizeof(double));
        double targets[4] = {q_exact, dip_exact[0], dip_exact[1], dip_exact[2]};
        rc = aim_gdf_solve_kkt(naux, gdf->V_pinv, b_coul_4, 4, C_con, targets, gdf->c_coul);
    }
    if (rc == AIM_OK && has_cur) {
        for (int32_t comp = 0; comp < 3 && rc == AIM_OK; ++comp) {
            const double *dm_c = dms + (size_t)(1 + comp) * np2;
            double j_int = 0.0;
            rc = aim_gdf_extract_wfn_moments(orb4c, orb_ints, dm_c, &j_int, NULL, NULL);
            if (rc == AIM_OK) {
                aim_gdf_sob_rhs_job cjob = {
                    orb4c, gdf->aux_wfn, dm_c, NULL, 0, gdf->sobolev_tau,
                    b_sob, j_int, {0.0, 0.0, 0.0}, NULL
                };
                aim_parallel_for(ctx, (aim_int)naux, aim_gdf_sob_rhs_worker, &cjob);
                rc = aim_gdf_solve_kkt(
                    naux, gdf->M_pinv, b_sob, 1, gdf->q_aux, &j_int,
                    gdf->c_current_4c + (size_t)comp * (size_t)naux);
            }
        }
    }
    if (rc == AIM_OK) {
        double *J_ao = (double *)calloc(np2, sizeof(double));
        double *V_c = (double *)malloc((size_t)naux * sizeof(double));
        double *V_mat = (double *)malloc((size_t)naux * (size_t)naux * sizeof(double));
        if (J_ao && V_c && V_mat &&
            aim_ints_jk(ctx, orb_ints, 1, dms, 1e-15, J_ao, NULL, NULL) == AIM_OK &&
            aim_ints_2c(gdf->aux_ints, V_mat) == AIM_OK) {
            double u_exact = 0.0;
            for (size_t i = 0; i < np2; ++i) u_exact += 0.5 * dms[i] * J_ao[i];
            aim_gdf_sym_matvec(naux, V_mat, gdf->c_coul, V_c);
            double u_fit = 0.5 * aim_gdf_dot_n(naux, gdf->c_coul, V_c);
            double c_b = aim_gdf_dot_n(naux, gdf->c_coul, b_coul_4);
            gdf->report.coulomb_self_exact_ha = u_exact;
            gdf->report.coulomb_self_fit_ha = c_b - u_fit;
            gdf->report.coulomb_residual_ha = fmax(0.0, u_exact - (c_b - u_fit));
        }
        free(J_ao); free(V_c); free(V_mat);

        aim_gdf_sob_rhs_job sjob = {
            orb4c, gdf->aux_wfn, dms, NULL, 0, gdf->sobolev_tau,
            b_sob, q_exact, {dip_exact[0], dip_exact[1], dip_exact[2]}, NULL
        };
        aim_parallel_for(ctx, (aim_int)naux, aim_gdf_sob_rhs_worker, &sjob);
        rc = aim_gdf_solve_kkt(naux, gdf->M_pinv, b_sob, 1, gdf->q_aux, &q_exact, gdf->c_sob);
    }

    if (rc == AIM_OK && !gdf->opt.disable_tier2) {
        rc = aim_gdf_fit_tier2(ctx, gdf, orb4c, dms, q_exact, t_orb);
    }

    if (rc == AIM_OK) {
        gdf->report.charge_exact = q_exact;
        gdf->report.charge_coulomb_fit = aim_gdf_dot_n(naux, gdf->q_aux, gdf->c_coul);
        gdf->report.charge_sobolev_fit = aim_gdf_dot_n(naux, gdf->q_aux, gdf->c_sob);
        memcpy(gdf->report.dipole_exact, dip_exact, 3u * sizeof(double));
        for (int d = 0; d < 3; ++d) {
            gdf->report.dipole_coulomb_fit[d] =
                aim_gdf_dot_n(naux, gdf->dip_aux + (size_t)d * (size_t)naux, gdf->c_coul);
        }
        rc = aim_gdf_populate_cartoon_wfn(gdf);
    }
    if (rc == AIM_OK) aim_gdf_run_validation_4c(gdf, d4);

    free(C_re); free(C_im); free(T_re); free(T_im); free(dms);
    free(b_coul_4); free(b_sob); free(C_con);
    aim_ints_destroy(orb_ints);
    aim_wfn_destroy(orb4c);
    if (rc != AIM_OK) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = rc;
        return NULL;
    }
    if (report_out_opt) *report_out_opt = gdf->report;
    if (status_out_opt) *status_out_opt = AIM_OK;
    return gdf;
}

void aim_gaussian_df_destroy(aim_gaussian_df *gdf)
{
    if (!gdf) return;
    aim_ints_destroy(gdf->aux_ints);
    aim_wfn_destroy(gdf->cartoon_wfn);
    aim_wfn_destroy(gdf->tier2_wfn);
    aim_wfn_destroy(gdf->aux_wfn);
    free(gdf->V_pinv);
    free(gdf->M_pinv);
    free(gdf->q_aux);
    free(gdf->dip_aux);
    free(gdf->c_coul);
    free(gdf->c_sob);
    free(gdf->xc_lambdas);
    free(gdf->c_xc_modes);
    free(gdf->tier2_occ);
    free(gdf->tier2_coeffs);
    free(gdf->c_current_4c);
    free(gdf->centers_xyz);
    free(gdf->nuclear_zeta);
    free(gdf->center_role);
    free(gdf);
}

/* -------------------------------------------------------------------------
 * Extra-RHS Fitting & Evaluators
 * ------------------------------------------------------------------------- */

int32_t aim_gaussian_df_fit_extra_density(
    aim_ctx *ctx,
    aim_gaussian_df *gdf,
    const aim_wfn *orb_wfn,
    const double *dm_ao_sym,
    int32_t constrain_charge,
    double target_charge,
    double *c_coulomb_out,
    double *c_sobolev_out)
{
    if (!gdf || !gdf->aux_wfn || !orb_wfn || !dm_ao_sym || (!c_coulomb_out && !c_sobolev_out)) {
        return AIM_ERR_ARG;
    }
    if (!gdf->aux_ints || !gdf->V_pinv || !gdf->M_pinv || !gdf->q_aux) {
        return AIM_ERR_UNSUPPORTED;
    }
    int32_t naux = gdf->aux_wfn->nao;
    int32_t nao = orb_wfn->nao;
    if (nao <= 0) return AIM_ERR_ARG;

    size_t n2 = (size_t)nao * (size_t)nao;
    double *dm_sym = (double *)malloc(n2 * sizeof(double));
    double *b_vec = (double *)calloc((size_t)naux, sizeof(double));
    if (!dm_sym || !b_vec) {
        free(dm_sym); free(b_vec);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < nao; ++i) {
        for (int32_t j = 0; j < nao; ++j) {
            dm_sym[(size_t)i * (size_t)nao + (size_t)j] =
                0.5 * (dm_ao_sym[(size_t)i * (size_t)nao + (size_t)j] +
                       dm_ao_sym[(size_t)j * (size_t)nao + (size_t)i]);
        }
    }

    int32_t rc = AIM_OK;
    if (c_coulomb_out) {
        aim_ints *orb_ints = aim_ints_create(orb_wfn);
        if (!orb_ints) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_ints_3c_contract_dms(ctx, orb_ints, gdf->aux_ints, 1, dm_sym, b_vec, NULL);
        aim_ints_destroy(orb_ints);
        if (rc == AIM_OK) {
            rc = aim_gdf_solve_kkt(
                naux, gdf->V_pinv, b_vec, constrain_charge ? 1 : 0, gdf->q_aux, &target_charge, c_coulomb_out);
        }
    }
    if (rc == AIM_OK && c_sobolev_out) {
        aim_gdf_sob_rhs_job sjob = {
            orb_wfn, gdf->aux_wfn, dm_sym, NULL, 0, gdf->sobolev_tau,
            b_vec, target_charge, {0.0, 0.0, 0.0}, NULL
        };
        aim_parallel_for(ctx, (aim_int)naux, aim_gdf_sob_rhs_worker, &sjob);
        rc = aim_gdf_solve_kkt(
            naux, gdf->M_pinv, b_vec, constrain_charge ? 1 : 0, gdf->q_aux, &target_charge, c_sobolev_out);
    }
    if (rc == AIM_OK) ++gdf->report.n_extra_rhs;

    free(dm_sym);
    free(b_vec);
    return rc;
}

int32_t aim_gaussian_df_eval_jet(
    const aim_gaussian_df *gdf,
    const double xyz[3],
    int32_t order,
    double *jet_out)
{
    if (!gdf || !gdf->cartoon_wfn || !xyz || !jet_out ||
        order < 0 || order > AIM_AO_JET_MAX_ORDER) {
        return AIM_ERR_ARG;
    }
    int32_t rc = aim_eval_density_jet(gdf->cartoon_wfn, xyz, order, jet_out, NULL, NULL, NULL);
    if (rc == AIM_ERR_PRECISION) rc = AIM_OK;
    return rc;
}

AIM_INTERNAL int32_t aim_gaussian_df_kinetic_eval(
    void *user,
    const double xyz[3],
    double *scratch,
    double *G_out,
    double *K_out)
{
    const aim_gaussian_df *gdf = (const aim_gaussian_df *)user;
    if (!gdf || !gdf->cartoon_wfn || !xyz) return AIM_ERR_ARG;
    double g_val = 0.0, lap_sob = 0.0;
    if (gdf->cartoon_wfn) {
        aim_eval_density_point_buf(gdf->cartoon_wfn, xyz, 2, scratch, NULL, NULL, NULL, &lap_sob, NULL, NULL);
    }
    if (gdf->tier2_wfn) {
        aim_eval_density_point_buf(gdf->tier2_wfn, xyz, 1, scratch, NULL, NULL, NULL, NULL, &g_val, NULL);
    }
    if (g_val < 0.0) g_val = 0.0;
    if (G_out) *G_out = g_val;
    if (K_out) *K_out = g_val - 0.25 * lap_sob;
    return AIM_OK;
}

typedef struct aim_gdf_batch_job {
    const aim_gaussian_df *gdf;
    const double          *xyz_pts;
    int32_t                deriv_order;
    int32_t                compute_kinetic;
    double                *rho_out;
    double                *grad_out;
    double                *hess_out;
    double                *g_kin_out;
    double                *k_kin_out;
    int32_t               *failed;
} aim_gdf_batch_job;

static void aim_gdf_batch_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_gdf_batch_job *jb = (aim_gdf_batch_job *)arg;
    const aim_gaussian_df *gdf = jb->gdf;
    int32_t nao_s = gdf->cartoon_wfn->nao;
    if (gdf->tier2_wfn && gdf->tier2_wfn->nao > nao_s) nao_s = gdf->tier2_wfn->nao;
    double *scr = (double *)malloc((size_t)(10 * (nao_s > 0 ? nao_s : 1)) * sizeof(double));
    if (!scr) {
        for (aim_int i = begin; i < end; ++i) jb->failed[i] = 1;
        return;
    }
    for (aim_int i = begin; i < end; ++i) {
        const double *pt = jb->xyz_pts + 3 * i;
        aim_eval_density_point_buf(
            gdf->cartoon_wfn, pt, jb->deriv_order, scr,
            jb->rho_out ? &jb->rho_out[i] : NULL,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : NULL,
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : NULL,
            NULL, NULL, NULL);
        if (jb->compute_kinetic && (jb->g_kin_out || jb->k_kin_out)) {
            double gk = 0.0, kk = 0.0;
            (void)aim_gaussian_df_kinetic_eval((void *)gdf, pt, scr, &gk, &kk);
            if (jb->g_kin_out) jb->g_kin_out[i] = gk;
            if (jb->k_kin_out) jb->k_kin_out[i] = kk;
        }
    }
    free(scr);
}

int32_t aim_gaussian_df_eval_batch(
    aim_ctx *ctx,
    const aim_gaussian_df *gdf,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    int32_t compute_kinetic,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *g_kin_out,
    double *k_kin_out)
{
    if (!gdf || !gdf->cartoon_wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts) ||
        deriv_order < 0 || deriv_order > 2) {
        return AIM_ERR_ARG;
    }
    if (compute_kinetic && (g_kin_out || k_kin_out) && !gdf->tier2_wfn) {
        return AIM_ERR_UNSUPPORTED;
    }
    if (n_pts == 0) return AIM_OK;
    int32_t *failed = (int32_t *)calloc((size_t)n_pts, sizeof(int32_t));
    if (!failed) return AIM_ERR_NOMEM;
    aim_gdf_batch_job job = {
        gdf, xyz_pts, deriv_order, compute_kinetic != 0,
        rho_out, grad_out, hess_out, g_kin_out, k_kin_out, failed
    };
    aim_parallel_for(ctx, n_pts, aim_gdf_batch_worker, &job);
    int32_t rc = AIM_OK;
    for (aim_int i = 0; i < n_pts; ++i) {
        if (failed[i]) { rc = AIM_ERR_NOMEM; break; }
    }
    free(failed);
    return rc;
}

int32_t aim_gaussian_df_eval_maxwell(
    const aim_gaussian_df *gdf,
    const double pt[3],
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out3,
    double *phi_e_out,
    double *E_e_out3,
    double *u_bie_out)
{
    if (!gdf || !gdf->cartoon_wfn || !pt) return AIM_ERR_ARG;
    int32_t n_tot = 1 + gdf->cartoon_wfn->n_xc_modes;
    double *scr = (double *)malloc(10u * (size_t)n_tot * sizeof(double));
    if (!scr) return AIM_ERR_NOMEM;
    aim_eval_maxwell_point(
        gdf->cartoon_wfn, pt, punctured_atom_A, scr,
        phi_tot_out, E_tot_out3, phi_e_out, E_e_out3, u_bie_out);
    free(scr);
    return AIM_OK;
}

int32_t aim_gaussian_df_eval_4c_current(
    const aim_gaussian_df *gdf,
    const double pt[3],
    double j_vec_out3[3],
    double vec_pot_out3[3])
{
    if (!gdf || !gdf->aux_wfn || !pt || (!j_vec_out3 && !vec_pot_out3)) return AIM_ERR_ARG;
    if (!gdf->c_current_4c) return AIM_ERR_UNSUPPORTED;

    int32_t naux = gdf->aux_wfn->nao;
    if (j_vec_out3) {
        double *chi = (double *)malloc((size_t)naux * sizeof(double));
        if (!chi) return AIM_ERR_NOMEM;
        int32_t rc = aim_eval_ao_jet(gdf->aux_wfn, pt, 0, chi);
        if (rc != AIM_OK) { free(chi); return rc; }
        for (int comp = 0; comp < 3; ++comp) {
            j_vec_out3[comp] = aim_gdf_dot_n(naux, gdf->c_current_4c + (size_t)comp * (size_t)naux, chi);
        }
        free(chi);
    }
    if (vec_pot_out3) {
        double inv_c = 1.0 / ((gdf->c_light > 0.0) ? gdf->c_light : AIM_C_AU);
        double a_acc[3] = {0.0, 0.0, 0.0};
        const aim_wfn *aux = gdf->aux_wfn;
        int32_t max_l = 0;
        for (int32_t P = 0; P < naux; ++P) {
            for (int32_t it = aux->ao_term_off[P]; it < aux->ao_term_off[P + 1]; ++it) {
                int lt = aux->terms[it].exp_xyz[0] + aux->terms[it].exp_xyz[1] + aux->terms[it].exp_xyz[2];
                if (lt > max_l) max_l = lt;
            }
        }
        size_t e_str = (size_t)(max_l + 1) * (size_t)(max_l + 2);
        size_t r_len = (size_t)(max_l + 1) * (size_t)(max_l + 2) * (size_t)(max_l + 3) / 6u;
        double *work = (double *)malloc((3u * e_str + r_len) * sizeof(double));
        if (!work) return AIM_ERR_NOMEM;
        double *Ex = work, *Ey = work + e_str, *Ez = work + 2u * e_str, *R0 = work + 3u * e_str;
        for (int32_t P = 0; P < naux; ++P) {
            double jx = gdf->c_current_4c[0 * naux + P];
            double jy = gdf->c_current_4c[1 * naux + P];
            double jz = gdf->c_current_4c[2 * naux + P];
            if (jx == 0.0 && jy == 0.0 && jz == 0.0) continue;
            for (int32_t it = aux->ao_term_off[P]; it < aux->ao_term_off[P + 1]; ++it) {
                const aim_prim_term *t = &aux->terms[it];
                int lx = t->exp_xyz[0], ly = t->exp_xyz[1], lz = t->exp_xyz[2];
                aim_md_1d_gen_dyn(lx, 0, t->alpha, 0.0, 0.0, 1.0, Ex);
                aim_md_1d_gen_dyn(ly, 0, t->alpha, 0.0, 0.0, 1.0, Ey);
                aim_md_1d_gen_dyn(lz, 0, t->alpha, 0.0, 0.0, 1.0, Ez);
                aim_hermite_coulomb_R0(
                    lx + ly + lz, t->alpha,
                    t->center[0] - pt[0], t->center[1] - pt[1], t->center[2] - pt[2], R0);
                double pot = 0.0;
                for (int tx = 0; tx <= lx; ++tx) {
                    double ex = t->weight * aim_md_1d_val(Ex, 0, lx + 2, lx, 0, tx);
                    if (ex == 0.0) continue;
                    for (int u = 0; u <= ly; ++u) {
                        double exy = ex * aim_md_1d_val(Ey, 0, ly + 2, ly, 0, u);
                        if (exy == 0.0) continue;
                        for (int v = 0; v <= lz; ++v) {
                            double ez = aim_md_1d_val(Ez, 0, lz + 2, lz, 0, v);
                            if (ez != 0.0) pot += exy * ez * R0[aim_tuv_idx(tx, u, v)];
                        }
                    }
                }
                a_acc[0] += jx * pot;
                a_acc[1] += jy * pot;
                a_acc[2] += jz * pot;
            }
        }
        free(work);
        vec_pot_out3[0] = inv_c * a_acc[0];
        vec_pot_out3[1] = inv_c * a_acc[1];
        vec_pot_out3[2] = inv_c * a_acc[2];
    }
    return AIM_OK;
}

static int32_t aim_gdf_source_eval(
    void *user,
    const double xyz[3],
    int32_t deriv_order,
    double *scratch,
    double *rho_out,
    double grad_out[3],
    double hess_out[9])
{
    const aim_gaussian_df *gdf = (const aim_gaussian_df *)user;
    if (!gdf || !gdf->cartoon_wfn || !xyz || !rho_out || deriv_order < 0 || deriv_order > 2) {
        return AIM_ERR_ARG;
    }
    aim_eval_density_point_buf(
        gdf->cartoon_wfn, xyz, deriv_order, scratch, rho_out,
        (deriv_order >= 1) ? grad_out : NULL,
        (deriv_order >= 2) ? hess_out : NULL,
        NULL, NULL, NULL);
    return AIM_OK;
}

int32_t aim_gaussian_df_as_source(
    const aim_gaussian_df *gdf,
    aim_density_source *source_out)
{
    if (!gdf || !gdf->cartoon_wfn || !source_out) return AIM_ERR_ARG;
    memset(source_out, 0, sizeof(*source_out));
    source_out->eval = aim_gdf_source_eval;
    source_out->user = (void *)gdf;
    source_out->n_scratch = (aim_int)(10 * (gdf->cartoon_wfn->nao > 0 ? gdf->cartoon_wfn->nao : 1));
    source_out->n_centers = gdf->cartoon_wfn->n_atoms;
    source_out->center_xyz = gdf->cartoon_wfn->atom_xyz;
    return AIM_OK;
}

const aim_wfn *aim_gaussian_df_cartoon_wfn(const aim_gaussian_df *gdf)
{
    return gdf ? gdf->cartoon_wfn : NULL;
}

const aim_wfn *aim_gaussian_df_aux_wfn(const aim_gaussian_df *gdf)
{
    return gdf ? gdf->aux_wfn : NULL;
}

int32_t aim_gaussian_df_get_report(
    const aim_gaussian_df *gdf,
    aim_gaussian_df_report *report_out)
{
    if (!gdf || !report_out) return AIM_ERR_ARG;
    *report_out = gdf->report;
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * HDF5-Only Internal Helpers (Guarded for -Wunused-function in aim.wasm)
 * ------------------------------------------------------------------------- */

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_gaussian_df_kinetic_n_scratch(
    const aim_gaussian_df *gdf,
    aim_int *n_scratch_out)
{
    if (!gdf || !gdf->cartoon_wfn || !n_scratch_out) return AIM_ERR_ARG;
    if (!gdf->tier2_wfn) return AIM_ERR_UNSUPPORTED;
    int32_t n = gdf->cartoon_wfn->nao;
    if (gdf->tier2_wfn->nao > n) n = gdf->tier2_wfn->nao;
    *n_scratch_out = (aim_int)(10 * (n > 0 ? n : 1));
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_gaussian_df_eval_bie_point(
    const aim_gaussian_df *gdf,
    const double pt[3],
    double *rho_out,
    double *vne_out,
    double *vh_out,
    double *vxc_out)
{
    if (!gdf || !gdf->aux_wfn || !gdf->cartoon_wfn || !pt) return AIM_ERR_ARG;
    const aim_wfn *cw = gdf->cartoon_wfn;
    const aim_wfn *aux = gdf->aux_wfn;
    int32_t naux = aux->nao;
    int32_t n_tot = 1 + cw->n_xc_modes;
    double chi_stack[512];
    double p_stack[128];
    double *chi_heap = (naux > 512) ? (double *)malloc((size_t)naux * sizeof(double)) : NULL;
    double *p_heap = (n_tot > 128) ? (double *)malloc((size_t)n_tot * sizeof(double)) : NULL;
    double *chi = chi_heap ? chi_heap : chi_stack;
    double *p_loc = p_heap ? p_heap : p_stack;
    if ((naux > 512 && !chi_heap) || (n_tot > 128 && !p_heap)) {
        free(chi_heap); free(p_heap);
        return AIM_ERR_NOMEM;
    }
    memset(p_loc, 0, (size_t)n_tot * sizeof(double));

    int32_t rc = aim_eval_ao_jet(aux, pt, 0, chi);
    if (rc != AIM_OK) {
        free(chi_heap); free(p_heap);
        return rc;
    }

    /* Evaluate 1-center Hermite scalar potentials p_loc[0..n_xc] from cw->hcenters */
    int32_t max_L = 0;
    for (int32_t ic = 0; ic < cw->n_hcenters; ++ic) {
        if (cw->hcenters[ic].L_max > max_L) max_L = cw->hcenters[ic].L_max;
    }
    double R0_stack[680];
    double *R0_heap = NULL;
    if (max_L > 14) {
        size_t need_r = (size_t)(max_L + 1) * (size_t)(max_L + 2) * (size_t)(max_L + 3) / 6u;
        R0_heap = (double *)malloc(need_r * sizeof(double));
        if (!R0_heap) {
            free(chi_heap); free(p_heap);
            return AIM_ERR_NOMEM;
        }
    }
    double *R0 = R0_heap ? R0_heap : R0_stack;
    for (int32_t ic = 0; ic < cw->n_hcenters; ++ic) {
        const aim_hermite_ctr *ctr = &cw->hcenters[ic];
        aim_hermite_coulomb_R0(
            ctr->L_max, ctr->p,
            ctr->P[0] - pt[0], ctr->P[1] - pt[1], ctr->P[2] - pt[2], R0);
        const double *hc = cw->herm_coeffs + ctr->coeff_off;
        for (int32_t id0 = 0; id0 < ctr->n_tuv; ++id0) {
            double rp = R0[id0];
            const double *row = hc + (aim_int)id0 * n_tot;
            for (int32_t im = 0; im < n_tot; ++im) p_loc[im] += row[im] * rp;
        }
    }
    free(R0_heap);

    double rho = aim_gdf_dot_n(naux, gdf->c_sob, chi);
    double phi_nuc = 0.0;
    for (int32_t a = 0; a < cw->n_atoms; ++a) {
        double dx = pt[0] - cw->atom_xyz[3 * a + 0];
        double dy = pt[1] - cw->atom_xyz[3 * a + 1];
        double dz = pt[2] - cw->atom_xyz[3 * a + 2];
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        phi_nuc += aim_wfn_nuclear_phi(cw, a, r);
    }
    double vxc = 0.0;
    for (int32_t nu = 0; nu < cw->n_xc_modes; ++nu) {
        double rho_nu = aim_gdf_dot_n(naux, gdf->c_xc_modes + (size_t)nu * (size_t)naux, chi);
        vxc += 0.5 * cw->xc_lambdas[nu] * rho_nu * p_loc[1 + nu];
    }

    double vh = 0.5 * rho * p_loc[0];
    free(chi_heap);
    free(p_heap);
    if (rho_out) *rho_out = rho;
    if (vne_out) *vne_out = -rho * phi_nuc;
    if (vh_out)  *vh_out  = vh;
    if (vxc_out) *vxc_out = vxc;
    return AIM_OK;
}

AIM_INTERNAL void aim_gaussian_df_get_raw_arrays(
    const aim_gaussian_df *gdf,
    const aim_wfn **aux_wfn_out,
    aim_gaussian_df_options *opt_out,
    const double **c_coul_out,
    const double **c_sob_out,
    int32_t *n_xc_out,
    const double **xc_lambdas_out,
    const double **c_xc_modes_out,
    int32_t *n_tier2_out,
    const double **tier2_occ_out,
    const double **tier2_coeffs_out,
    const double **c_current_4c_out)
{
    if (!gdf) return;
    if (aux_wfn_out) *aux_wfn_out = gdf->aux_wfn;
    if (opt_out) *opt_out = gdf->opt;
    if (c_coul_out) *c_coul_out = gdf->c_coul;
    if (c_sob_out) *c_sob_out = gdf->c_sob;
    if (n_xc_out) *n_xc_out = gdf->n_xc;
    if (xc_lambdas_out) *xc_lambdas_out = gdf->xc_lambdas;
    if (c_xc_modes_out) *c_xc_modes_out = gdf->c_xc_modes;
    if (n_tier2_out) *n_tier2_out = gdf->n_tier2;
    if (tier2_occ_out) *tier2_occ_out = gdf->tier2_occ;
    if (tier2_coeffs_out) *tier2_coeffs_out = gdf->tier2_coeffs;
    if (c_current_4c_out) *c_current_4c_out = gdf->c_current_4c;
}

AIM_INTERNAL aim_gaussian_df *aim_gaussian_df_from_raw(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const aim_wfn_basis_shells *aux_shells,
    const aim_gaussian_df_report *rep,
    const aim_gaussian_df_options *opt_in,
    const double *c_coul,
    const double *c_sob,
    int32_t n_xc,
    const double *xc_lambdas_opt,
    const double *c_xc_modes_opt,
    int32_t n_tier2,
    const double *tier2_occ_opt,
    const double *tier2_coeffs_opt,
    const double *c_current_4c_opt,
    int32_t *status_out_opt)
{
    int32_t rc = AIM_ERR_ARG;
    if (n_atoms <= 0 || !atomic_Z || !atom_xyz || !aux_shells || !rep || !c_coul || !c_sob ||
        n_xc < 0 || n_tier2 < 0 || aim_gdf_validate_options(opt_in) != AIM_OK) {
        if (status_out_opt) *status_out_opt = AIM_ERR_ARG;
        return NULL;
    }

    aim_gaussian_df *gdf = (aim_gaussian_df *)calloc(1u, sizeof(*gdf));
    if (!gdf) {
        if (status_out_opt) *status_out_opt = AIM_ERR_NOMEM;
        return NULL;
    }
    gdf->opt = aim_gdf_normalize_options(opt_in);
    gdf->sobolev_tau = gdf->opt.sobolev_tau_bohr2;
    gdf->report = *rep;
    gdf->c_light = AIM_C_AU;

    gdf->aux_wfn = aim_gdf_build_aux_from_shells(n_atoms, atomic_Z, atom_xyz, aux_shells, &rc);
    if (!gdf->aux_wfn || rc != AIM_OK) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = (rc != AIM_OK) ? rc : AIM_ERR_NOMEM;
        return NULL;
    }
    int32_t naux = gdf->aux_wfn->nao;
    gdf->n_centers = n_atoms;
    gdf->centers_xyz = (double *)malloc((size_t)n_atoms * 3u * sizeof(double));
    gdf->c_coul = (double *)malloc((size_t)naux * sizeof(double));
    gdf->c_sob = (double *)malloc((size_t)naux * sizeof(double));
    if (!gdf->centers_xyz || !gdf->c_coul || !gdf->c_sob) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = AIM_ERR_NOMEM;
        return NULL;
    }
    memcpy(gdf->centers_xyz, atom_xyz, (size_t)n_atoms * 3u * sizeof(double));
    memcpy(gdf->c_coul, c_coul, (size_t)naux * sizeof(double));
    memcpy(gdf->c_sob, c_sob, (size_t)naux * sizeof(double));

    if (n_xc > 0 && xc_lambdas_opt && c_xc_modes_opt) {
        gdf->n_xc = n_xc;
        gdf->xc_lambdas = (double *)malloc((size_t)n_xc * sizeof(double));
        gdf->c_xc_modes = (double *)malloc((size_t)n_xc * (size_t)naux * sizeof(double));
        if (!gdf->xc_lambdas || !gdf->c_xc_modes) {
            aim_gaussian_df_destroy(gdf);
            if (status_out_opt) *status_out_opt = AIM_ERR_NOMEM;
            return NULL;
        }
        memcpy(gdf->xc_lambdas, xc_lambdas_opt, (size_t)n_xc * sizeof(double));
        memcpy(gdf->c_xc_modes, c_xc_modes_opt, (size_t)n_xc * (size_t)naux * sizeof(double));
    }
    if (n_tier2 > 0 && tier2_occ_opt && tier2_coeffs_opt) {
        gdf->n_tier2 = n_tier2;
        gdf->tier2_occ = (double *)malloc((size_t)n_tier2 * sizeof(double));
        gdf->tier2_coeffs = (double *)malloc((size_t)n_tier2 * (size_t)naux * sizeof(double));
        if (!gdf->tier2_occ || !gdf->tier2_coeffs) {
            aim_gaussian_df_destroy(gdf);
            if (status_out_opt) *status_out_opt = AIM_ERR_NOMEM;
            return NULL;
        }
        memcpy(gdf->tier2_occ, tier2_occ_opt, (size_t)n_tier2 * sizeof(double));
        memcpy(gdf->tier2_coeffs, tier2_coeffs_opt, (size_t)n_tier2 * (size_t)naux * sizeof(double));
        rc = aim_gdf_populate_tier2_wfn(gdf);
        if (rc != AIM_OK) {
            aim_gaussian_df_destroy(gdf);
            if (status_out_opt) *status_out_opt = rc;
            return NULL;
        }
    }
    if (c_current_4c_opt) {
        gdf->c_current_4c = (double *)malloc(3u * (size_t)naux * sizeof(double));
        if (!gdf->c_current_4c) {
            aim_gaussian_df_destroy(gdf);
            if (status_out_opt) *status_out_opt = AIM_ERR_NOMEM;
            return NULL;
        }
        memcpy(gdf->c_current_4c, c_current_4c_opt, 3u * (size_t)naux * sizeof(double));
    }

    rc = aim_gdf_populate_cartoon_wfn(gdf);
    if (rc != AIM_OK) {
        aim_gaussian_df_destroy(gdf);
        if (status_out_opt) *status_out_opt = rc;
        return NULL;
    }
    if (status_out_opt) *status_out_opt = AIM_OK;
    return gdf;
}
#endif /* AIM_HAVE_HDF5 */
