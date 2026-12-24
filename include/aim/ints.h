/*
 * aim/ints.h — Analytical McMurchie-Davidson 1e/2e/3c/DF integrals & external providers
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_INTS_H
#define AIM_INTS_H

#include "aim/wfn.h"

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 4. Native Analytical McMurchie-Davidson 1e & 2e Molecular Integrals
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_md_int1e(
    const aim_wfn *wfn,
    double *S_out,     /* [nao * nao] nullable */
    double *T_out,     /* [nao * nao] nullable */
    double *Vnuc_out); /* [nao * nao] nullable */

AIM_API int32_t aim_md_int2e_full(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double *eri_out);  /* [nao * nao * nao * nao] chemists' (mu nu | kappa lambda) */

/* Shell-based integral handle. AOs sharing a centre, an angular momentum and an exponent list form a shell; the
 * handle holds the Hermite expansion of every primitive pair (memory O(nao^2)) and is read-only after creation, so
 * one handle may serve concurrent calls. Returns NULL for l > AIM_MAX_ANGULAR_MOMENTUM or on allocation failure. */
typedef struct aim_ints aim_ints;

/* Screening threshold tau (hartree). A shell quartet is skipped when its Cauchy-Schwarz bound Q_ab Q_cd (J/K builds:
 * times the largest density element it multiplies) is below tau, and primitive quartets are skipped whose bounds sum
 * to less than tau per integral. For the dense integrals every element is therefore within about 2 tau of the
 * unscreened one, up to rounding. tau = 0 skips nothing. */
#define AIM_INTS_TAU_DEFAULT 1e-13

typedef struct aim_ints_stats {
    int64_t n_quartets;       /* unique shell quartets (J/K: summed over batches, same count) */
    int64_t n_screened;       /* shell quartets skipped */
    int64_t n_prim_screened;  /* primitive quartets skipped inside evaluated shell quartets */
    double  screened_bound;   /* largest bound of any skipped shell quartet */
    char    provider[40];     /* who computed the integrals: "internal" or "name version" */
} aim_ints_stats;

AIM_API aim_ints *aim_ints_create(const aim_wfn *wfn);
AIM_API void        aim_ints_destroy(aim_ints *ints);
AIM_API int32_t     aim_ints_nao(const aim_ints *ints);
AIM_API int32_t     aim_ints_nshells(const aim_ints *ints);

/* ao_out: nullable [nfunc] AO indices of the shell (not necessarily contiguous) */
AIM_API int32_t aim_ints_shell(
    const aim_ints *ints,
    int32_t shell,
    int32_t *l_out,
    int32_t *nfunc_out,
    int32_t *nprim_out,
    int32_t *ao_out);

/* Q_out[nshells * nshells]: |(ab|cd)| <= Q[a,b] Q[c,d] for all functions of the shells */
AIM_API int32_t aim_ints_schwarz(const aim_ints *ints, double *Q_out);

/* All integrals, eri_out[nao^4], threaded through ctx; results are bit-identical for any thread count */
AIM_API int32_t aim_ints_eri_dense(
    aim_ctx *ctx,
    const aim_ints *ints,
    double tau,
    double *eri_out,
    aim_ints_stats *stats_out /* nullable */);

/* Direct builds, without a nao^4 array for the caller: J[d][mn] = sum_kl (mn|kl) D[d][kl], K[d][mn] = sum_kl (mk|nl) D[d][kl]
 * for n_dm densities, row-major [n_dm * nao * nao], D not necessarily symmetric. Screening uses the density elements a
 * quartet multiplies; tau bounds each skipped quartet, so the error of an element of J or K is a sum of such terms.
 * Bit-identical for any thread count. Memory: threads x (2 n_dm nao^2 + one quartet) beyond the handle, and the store below.
 *
 * With tau = 0 every canonical shell quartet is evaluated whatever the density, so the handle keeps the blocks of the
 * quartets once it has seen two such builds (the second evaluates and keeps them) and the builds that follow only digest
 * them: the same bits as the builds that evaluate, for any thread count. The store is the handle's own memory, at most
 * 2 GiB (about 215 AOs), freed with the handle; a handle whose blocks do not fit, or that cannot allocate them, evaluates
 * every build as before. A build with tau > 0 evaluates and never reads the store. */
AIM_API int32_t aim_ints_jk(
    aim_ctx *ctx,
    const aim_ints *ints,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,                  /* nullable */
    double *K_out,                  /* nullable */
    aim_ints_stats *stats_out);   /* nullable */

/* Two- and three-centre Coulomb integrals over an auxiliary basis supplied by the caller (any aim_wfn, turned
 * into a handle with aim_ints_create): V_out[naux * naux] = (P|Q), out[nao * nao * naux] = (mn|P). Unscreened. */
AIM_API int32_t aim_ints_2c(const aim_ints *aux, double *V_out);
AIM_API int32_t aim_ints_3c(aim_ctx *ctx, const aim_ints *orb, const aim_ints *aux, double *out);

/* Density fitting in the Coulomb metric, (mn|kl) ~ sum_Q B[mn Q] B[kl Q]. The metric, scaled to unit diagonal, is
 * factorised by pivoted Cholesky; auxiliary functions whose pivot does not exceed lindep (> 0) are dropped as
 * linearly dependent and counted. The fitting error is measured exactly: residual r_mn = (mn|mn) - sum_Q B[mn Q]^2
 * (>= 0 up to rounding) bounds every element, |(mn|kl) - fit| <= sqrt(r_mn r_kl) <= max_residual.
 * Memory: nao^2 naux doubles. */
#define AIM_DF_LINDEP_DEFAULT 1e-12

typedef struct aim_df aim_df;

typedef struct aim_df_report {
    int32_t n_aux;                  /* auxiliary functions supplied */
    int32_t n_fit;                  /* kept; n_aux - n_fit were dropped as linearly dependent */
    double  smallest_pivot;         /* smallest kept pivot of the unit-diagonal metric */
    double  largest_dropped_pivot;  /* 0 if none was dropped */
    double  max_residual;           /* hartree */
    double  min_residual;           /* negative values show the rounding level */
} aim_df_report;

AIM_API aim_df *aim_df_create(
    aim_ctx *ctx,
    const aim_ints *orb,
    const aim_ints *aux,
    double lindep,
    aim_df_report *report_out /* nullable */);
AIM_API void    aim_df_destroy(aim_df *df);
AIM_API int32_t aim_df_residual(const aim_df *df, double *residual_out /* [nao * nao] */);
/* as aim_ints_jk, with the fitted integrals */
AIM_API int32_t aim_df_jk(
    aim_ctx *ctx,
    const aim_df *df,
    int32_t n_dm,
    const double *D,
    double *J_out,   /* nullable */
    double *K_out);  /* nullable */

/* The Boys function as the engine evaluates it: F_out[m_max + 1] = F_0..F_m_max(T), T >= 0, for m_max up to four
 * times the largest l in the handle, to better than 1e-14 relative (table with a bounded Taylor remainder below
 * T = 36, erf and upward recursion above). */
AIM_API int32_t aim_ints_boys(const aim_ints *ints, int32_t m_max, double T, double *F_out);

/* S, T and V_ne (each [nao * nao], nullable) from the handle's provider. V_ne is the attraction of the nuclear
 * charge model the wavefunction declared: Z/r for a point nucleus, Z erf(sqrt(zeta) r)/r for a Gaussian one. */
AIM_API int32_t aim_ints_int1e(const aim_ints *ints, double *S_out, double *T_out, double *Vnuc_out);

/* Optional external providers of the shell integrals. The internal engine is the default and the reference; a
 * provider is used only by a handle created with aim_ints_create_with_provider, and never as a fallback. The
 * library links none: a provider is a table of functions, filled by the caller or by the init symbol of a shared
 * library loaded explicitly with aim_ints_provider_load. Handles with a provider serve int1e, eri_shells,
 * schwarz, eri_dense and jk (shell-level screening only). Boys tables, two-/three-centre integrals and density fitting
 * are internal and refuse such handles.
 *
 * Contract. Function f of a shell is sum_k sum_c weights[(k * nfunc + f) * ncart + c] x^lx y^ly z^lz
 * exp(-exponents[k] r^2), r from center, ncart = (l+1)(l+2)/2 monomials with lx descending, then ly descending; all
 * normalisation is in the weights. A libcint shell must have l <= 8, nfunc <= 64, and nprim <= libcint's NPRIM_MAX;
 * it refuses a function whose weights cannot be factored into one radial contraction and one angular combination.
 * Integral blocks are row-major in shell function order: pair_1e writes [na * nb]
 * blocks (nullable), eri_shells writes (ab|cd) into [na * nb * nc * nd]. Both must be callable concurrently on one
 * state and deterministic, and return AIM_OK or an error code. create returns NULL and sets *status on failure;
 * the views are valid only during the call. The ABI carries point nuclear charges only, so a wavefunction that
 * declares Gaussian nuclei (aim_wfn_set_nuclear_gaussian_exponents) is refused with AIM_ERR_UNSUPPORTED; the internal
 * engine, whose handles from aim_ints_create follow the declared model, evaluates its nuclear attraction. */
#define AIM_INTS_PROVIDER_ABI 1u

typedef struct aim_ints_shell_view {
    int32_t       l, nfunc, nprim;
    double        center[3];
    const double *exponents;   /* [nprim] */
    const double *weights;     /* [nprim * nfunc * ncart] */
} aim_ints_shell_view;

typedef struct aim_ints_provider {
    uint32_t    abi_version;   /* AIM_INTS_PROVIDER_ABI */
    const char *name;
    const char *version;
    void *(*create)(int32_t n_shells, const aim_ints_shell_view *shells, int32_t n_atoms, const double *atomic_Z,
                    const double *atom_xyz, int32_t *status);
    void (*destroy)(void *state);
    int32_t (*pair_1e)(const void *state, int32_t a, int32_t b, double *S, double *T, double *Vnuc);
    int32_t (*eri_shells)(const void *state, int32_t a, int32_t b, int32_t c, int32_t d, double *out);
} aim_ints_provider;

typedef int32_t (*aim_ints_provider_init_fn)(aim_ints_provider *provider_out);
typedef struct aim_ints_provider_dso aim_ints_provider_dso;

/* init_symbol NULL: "aim_ints_provider_init". Unload only after every handle using the provider is destroyed. */
AIM_API aim_ints_provider_dso *aim_ints_provider_load(
    const char *dso_path,
    const char *init_symbol,
    aim_ints_provider *provider_out,
    int32_t *status_out);
AIM_API void aim_ints_provider_unload(aim_ints_provider_dso *dso);

AIM_API aim_ints *aim_ints_create_with_provider(
    const aim_wfn *wfn,
    const aim_ints_provider *provider,
    int32_t *status_out /* nullable */);
AIM_API const char *aim_ints_provider_name(const aim_ints *ints);

/* Experimental preview for 0.0.4. As aim_wfn_run_scf, with one explicit provider handle used for overlap, core integrals, and every
 * direct J/K build in the same solve. The provider ABI supports point nuclei only. No global provider
 * state or implicit fallback is used; the returned wavefunction owns its ordinary native basis data.
 * The Newton solve is outside the stable normal-entry qualification. */
AIM_API aim_wfn *aim_wfn_run_scf_with_provider(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    int32_t multiplicity,
    const aim_ints_provider *provider,
    aim_scf_solve_report *report_out);

/* (ab|cd) of one shell quartet, row-major out[na * nb * nc * nd] in the AO order of aim_ints_shell */
AIM_API int32_t aim_ints_eri_shells(
    const aim_ints *ints,
    int32_t a,
    int32_t b,
    int32_t c,
    int32_t d,
    double *out);

/* Scoured Operator Inventory (McMurchie-Davidson, libcint, libint2, gen1int) & Energy Recomputation */
typedef struct aim_int_operator_info {
    const char *id;
    const char *category;
    int32_t     components;
    const char *formula;
    int32_t     in_internal_md;
    int32_t     in_libcint;
    int32_t     in_libint2;
    int32_t     in_gen1int;
} aim_int_operator_info;

AIM_API int32_t aim_ints_operator_count(void);
AIM_API int32_t aim_ints_operator_get(int32_t index, aim_int_operator_info *out);

AIM_API int32_t aim_md_int1e_multipole(
    const aim_wfn *wfn,
    const double origin[3],
    int32_t max_order,
    double *dipole3_out,
    double *quad6_out);

/* Molecular charge dipole in e bohr for an all-electron AO density, including
 * the point nuclear charges. A null origin selects the Cartesian origin.
 * EDF cores and complex orbitals with magnetic London phases are unsupported. */
AIM_API int32_t aim_md_molecular_dipole(
    const aim_wfn *wfn, const double origin[3], double dipole_out[3]);

AIM_API int32_t aim_md_int1e_momentum(
    const aim_wfn *wfn,
    const double origin[3],
    double *lin_mom3_out,
    double *ang_mom3_out);

AIM_API int32_t aim_md_int1e_rel_scalar(
    const aim_wfn *wfn,
    double *mass_vel_out,
    double *darwin_out);

typedef struct aim_energy_breakdown {
    double e_kinetic;
    double e_Vnuc;
    double e_1e;
    double e_coulomb_J;
    double e_xc_or_K;
    double e_2e;
    double e_Vnn;
    double e_total;
    double e_mvd_rel_corr;
    char   provider[40];
    double e_uniform_electric; /* -E dot mu, total electronic and nuclear dipole about the coordinate origin */
    double e_external_charge_self; /* repulsion among external point charges, signed: NOT in e_Vnn or e_total (aim_wfn_center_role) */
    int32_t n_external_charges;    /* centres with charge and no function centred on them */
    /* A Kohn-Sham model handle (aim_wfn_set_ks_definition, aim/ks_dft.h): e_coulomb_J is J, e_xc_or_K the exact exchange
     * of the orbitals times the exact-exchange coefficient, e_2e their sum (the host's two_electron term), and the
     * semilocal exchange-correlation energy below, by atom-centred quadrature, is in e_total. NaN for any other handle. */
    double e_xc_semilocal;         /* hartree, on the central adaptive multicentre rule at a hundredth of quad.tol */
    double e_xc_semilocal_error;   /* hartree, that value minus the one on the rule at quad.tol: the quadrature's own estimate of its error */
} aim_energy_breakdown;

/* e_Vnn is the repulsion of the nuclei with each other and with the external point charges; the repulsion among
 * the external point charges themselves is not part of the Hamiltonian the host solved and is reported apart, as
 * e_external_charge_self (CONVENTIONS.md 4.2).
 * AIM_ERR_UNSUPPORTED is not always empty-handed, because a host's energy manifest is compared with the terms that
 * are determined (aim_h5_audit_native_terms): with the pair density unavailable (a Kohn-Sham state) e_kinetic, e_Vnuc,
 * e_1e (the one-electron energy of the density), e_Vnn and the external-charge self-energy are set, and e_coulomb_J,
 * e_xc_or_K, e_2e, e_total, e_mvd_rel_corr and e_uniform_electric are NaN; with an effective-core density, a magnetic
 * field or vector potential, or no density matrix, only e_Vnn and the external-charge self-energy are set and the
 * rest is NaN. Any other return leaves out zeroed or unspecified. */
AIM_API int32_t aim_recompute_total_energy(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_ints *ints_opt,  /* nullable, matching AO basis and nuclear geometry/charges */
    aim_energy_breakdown *out);

/* -------------------------------------------------------------------------
 * Two-Tier Analytical Gaussian Density Fitting (CONVENTIONS.md Section 2.2)
 *   Tier 1a: Charge- and dipole-constrained Coulomb-metric fit of rho & W^xc
 *            spectral modes for O(N_aux) Boys-Hermite Punctured-Maxwell BIE
 *            with aim_df Cauchy-Schwarz bounds.
 *   Tier 1b: Charge-constrained H^1 Sobolev fit for C^infinity order-0..6
 *            local density jets (IAS / flow / cartoon scenes).
 *   Tier 2 : Overlap-whitened PSD low-rank auxiliary 1-RDM (tilde Gamma >= 0)
 *            for G >= 0, K, J, and 4c spinor/Gaunt/Breit current channels.
 * ------------------------------------------------------------------------- */
typedef struct aim_gaussian_df_options {
    int32_t max_l_aux;          /* max auxiliary L (0..6; <=0 selects 6 unless max_l_aux_explicit) */
    int32_t disable_tier2;      /* 0 = build Tier-2 whitened PSD 1-RDM, 1 = Tier-1 only */
    int32_t validate_samples;   /* validation sample points (<=0 selects 48) */
    double  aux_lindep;         /* atomic pivoted-Cholesky threshold for AutoAux (<=0 selects 1e-7, <1) */
    double  metric_lindep;      /* spectral rank cutoff for V and M^(H1) (<=0 selects 1e-11, <1) */
    double  sobolev_tau_bohr2;  /* H^1 gradient weight tau in S + 2*tau*T (<=0 selects 0.25) */
    double  xc_eig_tol;         /* spectral compression cutoff on W^xc (<=0 selects 1e-10, <1) */
    double  tier2_occ_tol;      /* PSD occupation cutoff relative to max occ (<=0 selects 1e-10, <1) */
    int32_t max_l_aux_explicit; /* 1 = honor max_l_aux == 0 (s-only) instead of defaulting 0 -> 6 */
} aim_gaussian_df_options;

typedef struct aim_gaussian_df_report {
    int32_t used_host_aux;
    int32_t is_four_component;
    int32_t n_centers;
    int32_t n_aux_shells;
    int32_t n_aux_funcs;
    int32_t n_coulomb_fit;
    int32_t n_sobolev_fit;
    int32_t n_xc_input_modes;
    int32_t n_xc_compressed_modes;
    int32_t n_tier2_modes;
    int32_t n_validate_pts;
    int32_t n_extra_rhs;
    double  charge_exact;
    double  charge_coulomb_fit;
    double  charge_sobolev_fit;
    double  dipole_exact[3];
    double  dipole_coulomb_fit[3];
    double  coulomb_self_exact_ha;
    double  coulomb_self_fit_ha;
    double  coulomb_residual_ha;
    double  schwarz_max_pair_diag_ha;
    double  sobolev_h1_residual;
    double  tier2_trace;
    double  tier2_kinetic_residual_ha;
    double  sample_max_err_rho;
    double  sample_max_err_grad;
    double  sample_max_err_hess;
} aim_gaussian_df_report;

AIM_API void aim_gaussian_df_options_default(aim_gaussian_df_options *options);

AIM_API aim_gaussian_df *aim_gaussian_df_build_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_wfn *host_aux_opt,
    const aim_gaussian_df_options *options_opt,
    aim_gaussian_df_report *report_out_opt,
    int32_t *status_out_opt);

AIM_API aim_gaussian_df *aim_gaussian_df_build_4c(
    aim_ctx *ctx,
    const aim_wfx_4c_density *d4,
    const aim_wfn *host_aux_opt,
    const aim_gaussian_df_options *options_opt,
    aim_gaussian_df_report *report_out_opt,
    int32_t *status_out_opt);

AIM_API void aim_gaussian_df_destroy(aim_gaussian_df *gdf);

AIM_API int32_t aim_gaussian_df_fit_extra_density(
    aim_ctx *ctx,
    aim_gaussian_df *gdf,
    const aim_wfn *orb_wfn,
    const double *dm_ao_sym,
    int32_t constrain_charge,
    double target_charge,
    double *c_coulomb_out,
    double *c_sobolev_out);

AIM_API int32_t aim_gaussian_df_eval_jet(
    const aim_gaussian_df *gdf,
    const double xyz[3],
    int32_t order,
    double *jet_out);

AIM_API int32_t aim_gaussian_df_eval_batch(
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
    double *k_kin_out);

AIM_API int32_t aim_gaussian_df_eval_maxwell(
    const aim_gaussian_df *gdf,
    const double pt[3],
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out3,
    double *phi_e_out,
    double *E_e_out3,
    double *u_bie_out);

AIM_API int32_t aim_gaussian_df_eval_4c_current(
    const aim_gaussian_df *gdf,
    const double pt[3],
    double j_vec_out3[3],
    double vec_pot_out3[3]);

AIM_API const aim_wfn *aim_gaussian_df_cartoon_wfn(
    const aim_gaussian_df *gdf);

AIM_API const aim_wfn *aim_gaussian_df_aux_wfn(
    const aim_gaussian_df *gdf);

AIM_API int32_t aim_gaussian_df_get_report(
    const aim_gaussian_df *gdf,
    aim_gaussian_df_report *report_out);

AIM_API int32_t aim_ctx_set_df_options(
    aim_ctx *ctx,
    const aim_gaussian_df_options *options_opt);

AIM_API int32_t aim_ctx_get_df_options(
    const aim_ctx *ctx,
    aim_gaussian_df_options *options_out);

AIM_API int32_t aim_gaussian_df_get_options(
    const aim_gaussian_df *gdf,
    aim_gaussian_df_options *options_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_INTS_H */
