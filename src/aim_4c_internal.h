/*
 * aim_4c_internal.h — Shared 4-Component Relativistic Pair-Engine Declarations
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_4C_INTERNAL_H
#define AIM_4C_INTERNAL_H

#include "aim_internal.h"
#include "aim_sym_double_group.h"

#define AIM_4C_BIE_SCREEN_EXP 140.0
#define AIM_4C_BIE_ASYM_T     50.0
#define AIM_4C_BIE_SC_MAXL    12
#define AIM_4C_BIE_SC_NMONO   455 /* aim_tuv_idx(12 + 1, 0, 0) */

/* Internal engine flags selecting one spinor component class for the Coulomb operator.
 * The Dirac-Coulomb interaction is diagonal in components (psi^dagger psi = L^dagger L +
 * S^dagger S), so an engine that keeps only large (or only small) primitives and zeroes the
 * other component of every amplitude evaluates exactly the (LL|LL) (or (SS|SS)) integral class,
 * Hartree and exchange-correlation alike; (LL|SS) is the full operator minus both. Gaunt and
 * Breit couple L and S and are not defined under a mask. */
#define AIM_4C_BIE_INT_KEEP_L (1u << 16)
#define AIM_4C_BIE_INT_KEEP_S (1u << 17)

/* Flat per-thread leaf sample accumulator filled by BK sample_sink. */
typedef struct aim_4c_bie_bucket {
    double *xyz;
    double *wts;
    int32_t *basin;
    size_t len;
    size_t cap;
} aim_4c_bie_bucket;

typedef struct aim_4c_bie_collector {
    int32_t n_threads;
    int32_t n_basins;
    aim_4c_bie_bucket *buckets;
} aim_4c_bie_collector;


typedef struct aim_4c_sp_pair {
    int32_t sa;
    int32_t sb;
    int32_t L_pair;
    int32_t L_c;
    int32_t L_ls;
    int32_t n_tuv;
    int32_t has_coul;
    int32_t has_gaunt;
    int32_t sc_center_idx; /* -1 if two-center or L_pair > AIM_4C_BIE_SC_MAXL */
    uint8_t has_h_coul;
    uint8_t has_h_gaunt;
    uint8_t has_ll;
    uint8_t has_ss;
    uint8_t has_ls;
    double  p;
    double  inv_p32;
    double  inv_2p;
    double  P[3];
    double  sym_mult;
    int32_t max_la[3];
    int32_t max_lb[3];
    int32_t max_c_la[3];
    int32_t max_c_lb[3];
    int32_t max_ls_la[3];
    int32_t max_ls_lb[3];
    size_t  e_off;     /* offset into flat E table: x, y, z spans packed back-to-back */
    size_t  h_off;     /* offset into flat H_coul / H_j tables (in n_tuv units) */
    double  e_deg_c[AIM_MAX_LPAIR + 1];  /* strict degree-wise bound on |E| for LL/SS */
    double  e_deg_ls[AIM_MAX_LPAIR + 1]; /* strict degree-wise bound on |E| for LS */
    uint64_t mask_ayz_ll, mask_byz_ll;
    uint64_t mask_ayz_ss, mask_byz_ss;
    uint64_t mask_ayz_ls, mask_byz_ls;
    uint8_t  mask_lza_ll, mask_lzb_ll;
    uint8_t  mask_lza_ss, mask_lzb_ss;
    uint8_t  mask_lza_ls, mask_lzb_ls;
    double  h_c_cap;
    double  h_g_cap;
    uint32_t n_pp_ll;
    uint32_t n_pp_ss;
    uint32_t n_pp_ls;
    uint32_t n_prim_pairs;
    size_t   prim_pair_off;
} aim_4c_sp_pair;

typedef struct aim_4c_prim_pair {
    int32_t mu;
    int32_t nu;
    int32_t ap;
    int32_t bp;
    int32_t kap;
    int32_t kbp;
    uint8_t lxa, lya, lza;
    uint8_t lxb, lyb, lzb;
    uint8_t is_ls;
    uint8_t is_k2;
    uint16_t n_idx;   /* aim_tuv_idx(lxa+lxb, lya+lyb, lza+lzb) when L <= SC_MAXL */
    uint8_t n_m_base; /* ((nx+1)>>1) + ((ny+1)>>1) + ((nz+1)>>1) */
    uint8_t n_m_max;  /* (nx>>1) + (ny>>1) + (nz>>1) */
} aim_4c_prim_pair;

typedef struct aim_4c_k2_nz {
    uint16_t u, v, x, y;
    double lr, li;
} aim_4c_k2_nz;

typedef struct aim_4c_bie_engine {
    const aim_wfx_4c_density *d;
    uint32_t flags;
    uint32_t comp_keep;   /* bit 0 keeps large, bit 1 keeps small primitives (3 = all) */
    int32_t need_coul;
    int32_t need_gaunt;
    int32_t need_breit;
    int32_t need_aom;

    int32_t n_shells;
    int32_t *sh_act_off;   /* [n_shells + 1] */
    int32_t *sh_act_prims; /* active primitives per shell */
    int32_t *prim_act_id;  /* [d->n_prims], -1 or index in [0, n_act_prims) */
    int32_t  n_act_prims;

    /* Compact active-spinor coeff table for surviving active primitives:
     * idx = ((prim_act * 2 + sp) * n_act + ai) */
    double *c_act_re;
    double *c_act_im;
    double *d_dense_re; /* [n_act * n_act] */
    double *d_dense_im; /* [n_act * n_act] */
    uint8_t d_checked;
    uint8_t d_is_identity;

    /* Optional k2 active spinor dense slice packed [prim_k2][0=re0,1=im0,2=re1,3=im1][nk] */
    int32_t  n_k2_act;
    int32_t *prim_k2_id;    /* [d->n_prims], -1 or [0, n_k2_prims) */
    int32_t  n_k2_prims;
    double  *c_k2_pack;
    double  *c_k2_xpack;    /* [nk_prims * nk * 4]: {cr0, ci0, cr1, ci1} per x */
    double  *prim_ck2_l2;   /* [nk_prims]: ||c_k2[kp]||_2 */
    double  *sh_ck2_comp;   /* [n_shells * 2]: max |c_k2_re|+|c_k2_im| for L (0) and S (1) */
    double  *sh_ck2_l2;     /* [n_shells * 2]: max ||c_k2||_2 for L (0) and S (1) */
    aim_4c_k2_nz *k2_nz;
    size_t   n_k2_nz;

    /* Same-center far-field Hermite collapse metadata & workspace sizing */
    int32_t  n_sc_centers;
    double  *sc_center_xyz; /* [n_sc_centers * 3] */
    int32_t *sc_max_mc;     /* [n_sc_centers] max L for Coulomb/Gaunt ic on center */
    int32_t *sc_max_lls;    /* [n_sc_centers] max L_ls for Breit ik on center (-1 if none) */
    int32_t  max_ls_ayz_pairs;
    double   E_dimless[13][13];
    uint16_t tuv_lut[15][15][15];

    /* Surviving shell-pair engine */
    aim_4c_sp_pair *sp_pairs;
    size_t n_sp_pairs;
    aim_4c_prim_pair *prim_pairs;
    size_t n_prim_pairs;
    double *e_tab;
    double *h_coul_tab;
    double *h_jx_tab;
    double *h_jy_tab;
    double *h_jz_tab;
    double  mol_hc_cap;
    double  mol_hg_cap;
    const char *progress_tag; /* nullable, names the reference that the engine serves in the progress lines ("native") */
} aim_4c_bie_engine;


static inline double aim_4c_bie_e1d(const double *tab, int32_t lb, int32_t nt, int32_t i, int32_t j, int32_t t)
{
    return tab[((size_t)i * (size_t)(lb + 1) + (size_t)j) * (size_t)nt + (size_t)t];
}


typedef struct aim_4c_bie_worker_ctx {
    const aim_4c_bie_engine *eng;
    int32_t target_basin;
    int32_t target_atom;
    aim_int n_pts;
    const double *xyz;
    const double *wts;
    const double *q_override;
    double *rho1_out;
    int32_t pass_mode;             /* 0 = unified 1e+2e, 1 = 1e+V_ne+AOM (+rho1_out), 2 = 2e only,
                                    * 3 = AOM only (AIM_4C_PASS_AOM_ONLY: no density, no V_ne, no 2e) */
    double pop_tol;
    int32_t n_threads;
    aim_4c_atom_bie *thread_acc; /* [n_threads] */
    double *thread_aom_re;         /* [n_threads * n_act * n_act] */
    double *thread_aom_im;         /* [n_threads * n_act * n_act] */
} aim_4c_bie_worker_ctx;

/* One basis column in the real Hermitian transition representation A = U f. A diagonal
 * transition has one term. A p < q real mode has U[pq] = U[qp] = 1; its imaginary mode has
 * U[pq] = i and U[qp] = -i. `source_coefficient` is U^{-1} for evaluating f from transition
 * bilinears: one-half on both real entries, and -i/2, +i/2 on the imaginary entries. There are
 * exactly n_spinors^2 real modes. */
typedef struct aim_4c_pair_mode_transition {
    int32_t p[2];
    int32_t q[2];
    double coefficient_re[2];
    double coefficient_im[2];
    double source_coefficient_re[2];
    double source_coefficient_im[2];
    uint8_t n_terms;
} aim_4c_pair_mode_transition;

/* Complex value used for ordered spinor-transition matrices and their bilinear pair-density
 * contraction. The contraction is bilinear (no complex conjugation). */
typedef struct aim_4c_pair_complex {
    double re;
    double im;
} aim_4c_pair_complex;

/* Full small-reference representation. `ordered_pair_weights` is W = Re(U^T Gamma U),
 * row-major [n_modes * n_modes]. Primitive coefficients are copied once in the four-component
 * order L-alpha, L-beta, S-alpha, S-beta, packed as [primitive][component][spinor]. This object
 * is deliberately bounded by checked allocations; it is not the production large-basis path. */
typedef struct aim_4c_pair_mode_basis {
    int32_t n_spinors;
    int32_t n_prims;
    size_t n_modes;
    aim_4c_pair_mode_transition *transitions;
    double *ordered_pair_weights;
    double *coef_re;
    double *coef_im;
} aim_4c_pair_mode_basis;

struct aim_4c_fast_plan; /* src/aim_wfx_4c_fast.c */
struct aim_4c_fast_work;

/* Primitive spinor coefficients without the small-reference O(n^4) ordered-mode matrix. The
 * density and its arrays must remain immutable for the lifetime of the basis. Prepare once
 * before sharing it with workers. Destroy and rebuild for any geometry, basis or state change. */
typedef struct aim_4c_pair_transition_basis {
    const aim_wfx_4c_density *density;
    int32_t n_spinors;
    int32_t n_prims;
    double *coef_re;
    double *coef_im;
    uint8_t *prim_comp_mask; /* [n_prims] bit 0 = nonzero L (0,1), bit 1 = nonzero S (2,3) */
    size_t *chan_nz_off;     /* [4 * n_prims + 1] sparse nonzero spinor CSR per (prim, comp) */
    int32_t *chan_nz_q;
    double *chan_nz_re;
    double *chan_nz_im;
    int32_t n_prim_l_act;
    int32_t n_prim_s_act;
    int32_t *prim_l_idx;
    int32_t *prim_s_idx;
    double *dense_cl;
    double *dense_cs;
    double *dense_cl_half; /* [2 * n_prim_l_act * 2 * n_spinors]: half 0 then half 1, each [nl x 2n] */
    double *dense_cs_half; /* [2 * n_prim_s_act * 2 * n_spinors]: half 0 then half 1, each [ns x 2n] */
    int32_t n_cl_cols;
    int32_t n_cs_cols;
    int32_t n_clh_cols[2];
    int32_t n_csh_cols[2];
    int32_t *cl_col_idx;
    int32_t *cs_col_idx;
    int32_t *clh_col_idx[2];
    int32_t *csh_col_idx[2];
    double *dense_cl_act;
    double *dense_cs_act;
    double *dense_cl_half_act[2];
    double *dense_cs_half_act[2];
    int32_t n_grp_l;
    int32_t n_grp_s;
    int32_t *prim_l_grp;
    int32_t *prim_s_grp;
    double *prim_l_w;
    double *prim_s_w;
    double *dense_cl_grp;
    double *dense_cs_grp;
    double *dense_cl_tilde; /* [4 * n_grp_l * 2 * n_spinors] */
    double *dense_clh_grp[2];
    double *dense_csh_grp[2];
    struct aim_4c_pair_preparation *prepared;
    /* The fast exact engine of src/aim_wfx_4c_fast.c, shared and read-only like the rest of the basis; NULL when it was
     * not requested or does not fit its bound. fast_primary: 1 when it replaces the generic path (more than 512
     * primitives, or AIM_4C_FIELD_ENGINE=fast), 0 when the legacy path stays primary and it only serves a retry. */
    struct aim_4c_fast_plan *fast;
    int32_t fast_primary;
    const char *fast_reason; /* why no fast plan exists although the policy wanted one, or NULL: a static string */
    int32_t fast_retry;      /* the regional driver, which counts and names a retry, has set it: a legacy-primary plan then retries a refused point */
} aim_4c_pair_transition_basis;

enum {
    AIM_4C_PAIR_TRANSITION_CHARGE_SOURCE = 0,
    AIM_4C_PAIR_TRANSITION_CHARGE_POTENTIAL = 1,
    AIM_4C_PAIR_TRANSITION_ELECTRIC_X = 2,
    AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X = 5,
    AIM_4C_PAIR_TRANSITION_CURRENT_POTENTIAL_X = 8,
    AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X = 11,
    AIM_4C_PAIR_TRANSITION_CURRENT_DIVERGENCE = 14,
    AIM_4C_PAIR_TRANSITION_RETARDATION_X = 15,
    AIM_4C_PAIR_TRANSITION_FIELD_COUNT = 18
};

struct aim_4c_pair_radial_entry;

/* Reusable point workspace. `values` and `correction` each store 18 row-major complex n x n
 * transition matrices in the order above. After accumulation the contract reuses correction
 * as scratch. The optional radial pair cache is private to this workspace and is recomputed at
 * every point. One workspace belongs to one caller/thread. */
typedef struct aim_4c_pair_transition_fields {
    const aim_wfx_4c_density *density;
    int32_t n_spinors;
    aim_4c_pair_complex *values;
    aim_4c_pair_complex *correction;
    aim_4c_pair_complex *row_work;
    aim_4c_pair_complex *row_corr;
    double *dgemm_work;
    size_t dgemm_work_count;
    const aim_wfx_4c_density *radial_density;
    struct aim_4c_pair_radial_entry *radial_pairs;
    double *radial_values;
    int32_t *radial_slot_map; /* [n_prims * n_prims] -> slot in radial_pairs, or -1 */
    size_t radial_pair_count;
    size_t radial_value_count;
    size_t radial_slot_map_count;
    struct aim_4c_fast_work *fast_work; /* private to this workspace, created with the fast plan */
} aim_4c_pair_transition_fields;

/* One real source mode and its exact free-space Coulomb convolutions at a point. The electric
 * source is a signed charge density. The current source is s = j_charge / c = -psi^dagger alpha psi,
 * without a factor of c; the pair kernels use s twice. `retardation_potential` is ell = (H/2)*s,
 * H_ij = d_i d_j |r|, and the transverse potential is formed as w = u - ell. */
typedef struct aim_4c_pair_field_mode {
    double charge_source;
    double charge_potential;
    double electric_field[3];
    double current_source_over_c[3];
    double current_potential[3];
    double current_curl[3];
    double current_divergence;
    double retardation_potential[3];
} aim_4c_pair_field_mode;

/* Pointwise Q (symmetric endpoint source), U (chosen field density), and F (Green-identity flux)
 * for each interaction channel. The endpoint and volume values are in Hartree/bohr^3; flux is in
 * Hartree/bohr^2. Breit is the algebraic Gaunt + retardation channel, accumulated directly to
 * preserve a small transverse term when the longitudinal parts nearly cancel. */
typedef struct aim_4c_pair_field_channel {
    double endpoint;
    double volume;
    double flux[3];
} aim_4c_pair_field_channel;

typedef struct aim_4c_pair_field_result {
    aim_4c_pair_field_channel coulomb;
    aim_4c_pair_field_channel gaunt;
    aim_4c_pair_field_channel retardation;
    aim_4c_pair_field_channel breit;
} aim_4c_pair_field_result;

enum {
    AIM_4C_ALLSPACE_N = 0,
    AIM_4C_ALLSPACE_T_DIRAC_SIGNED,
    AIM_4C_ALLSPACE_VNE_ENDPOINT,
    AIM_4C_ALLSPACE_VNE_FIELD,
    AIM_4C_ALLSPACE_C_ENDPOINT,
    AIM_4C_ALLSPACE_C_VOLUME,
    AIM_4C_ALLSPACE_G_ENDPOINT,
    AIM_4C_ALLSPACE_G_VOLUME,
    AIM_4C_ALLSPACE_R_ENDPOINT,
    AIM_4C_ALLSPACE_R_VOLUME,
    AIM_4C_ALLSPACE_B_ENDPOINT,
    AIM_4C_ALLSPACE_B_VOLUME,
    AIM_4C_ALLSPACE_N_VALUES
};

/* Immutable after initialization. The borrowed density must outlive the plan and all workspaces.
 * A private determinant control can omit host records. A project must separately validate the
 * state-bound native manifest, selected operator and independent molecular closure. */
typedef struct aim_4c_field_plan {
    const aim_wfx_4c_density *density;
    aim_density_source source;
    aim_4c_bie_engine engine;
    aim_4c_pair_transition_basis basis;
    aim_kinetic_eval_fn kinetic_eval;
    aim_int kinetic_scratch;
} aim_4c_field_plan;

typedef struct aim_4c_field_profile_workspace {
    aim_basin_channel_work work;
    int32_t worker_id;
    int64_t panels_evaluated;
    int64_t panels_accepted;
    int64_t panels_unconverged;
} aim_4c_field_profile_workspace;

typedef struct aim_4c_field_workspace {
    const aim_4c_field_plan *plan;
    aim_4c_pair_transition_fields fields;
    double *source_scratch;
    double *kinetic_scratch;
    /* Allocated only when regional progress output is explicitly enabled. */
    aim_4c_field_profile_workspace *regional_profile;
} aim_4c_field_workspace;

/* Zero-initialize before first use. Share the plan, with a separate workspace for each worker. */
AIM_INTERNAL int32_t aim_4c_field_operator_supported(const aim_wfx_4c_density *density);
/* One definition of the pair densities the field kernel contracts, shared by the project gate and
 * the plan. It is the selected state's determinant pair density D_pq D_rs - D_ps D_rq of its
 * 1-RDM or, when the loader accepted an exact active 2-RDM for that state, that determinant part
 * plus the loaded active cumulant kappa (the same bilinear contraction in every C, G, R and B
 * endpoint, volume and flux channel). It returns 1 when the pair data are available, in an
 * exact tier, and structurally consistent (cumulant arrays and active map well formed), and 0
 * otherwise. A state that returns 0 is refused; it is never reduced to its determinant part. */
AIM_INTERNAL int32_t aim_4c_field_pair_density_supported(const aim_wfx_4c_density *density);
/* Resource limits of the exact analytic molecular reference (aim_4c_mol_ref_energy and the native
 * terms). The contraction visits one primitive-pair quartet for every pair of primitive
 * shell-pair products that survives its screen, and holds the primitive pair density as a dense
 * complex (2 n)^2 matrix. A zero member selects the default. Above a limit the reference is
 * refused with AIM_ERR_UNSUPPORTED and aim_last_error_detail() names the limit; it is never
 * replaced by quadrature or reduced in accuracy. */
typedef struct aim_4c_ref_limits {
    uint64_t max_quartets;
    uint64_t max_matrix_bytes;
} aim_4c_ref_limits;
AIM_INTERNAL int32_t aim_4c_mol_ref_energy_limited(
    aim_ctx *ctx, const aim_wfx_4c_density *density, uint32_t operator_flag,
    const aim_4c_ref_limits *limits, double *energy_out);
AIM_INTERNAL int32_t aim_4c_field_plan_init(aim_4c_field_plan *plan, const aim_wfx_4c_density *density);
AIM_INTERNAL void aim_4c_field_plan_free(aim_4c_field_plan *plan);
AIM_INTERNAL int32_t aim_4c_field_workspace_init(aim_4c_field_workspace *work, const aim_4c_field_plan *plan);
AIM_INTERNAL void aim_4c_field_workspace_free(aim_4c_field_workspace *work);
/* The Vne endpoint is the full signed electronic-source term. The Vne volume uses the declared
 * charge distribution. nn_out, if requested, is the volume of distinct point-nuclear cross
 * fields for the host's Z_i Z_j/R_ij kernel. No self fields or point endpoints are added. */
AIM_INTERNAL int32_t aim_4c_field_point(
    const aim_4c_field_plan *plan, aim_4c_field_workspace *work, const double xyz[3],
    double values[AIM_4C_ALLSPACE_N_VALUES], double *nn_out);
/* As aim_4c_field_point, and electron_field_out (optional) receives the electric field E_e = -grad phi_e of the signed electron
 * charge density (the field that its Vne field channel dots into the nuclear fields), in hartree/(e bohr). */
AIM_INTERNAL int32_t aim_4c_field_point_ext(
    const aim_4c_field_plan *plan, aim_4c_field_workspace *work, const double xyz[3],
    double values[AIM_4C_ALLSPACE_N_VALUES], double *nn_out, double electron_field_out[3]);

typedef struct aim_4c_allspace_field_result {
    double value[AIM_4C_ALLSPACE_N_VALUES];
    double error[AIM_4C_ALLSPACE_N_VALUES];
    int32_t radial_order;
    int32_t angular_points;
    int32_t spherical_radial;
    int64_t n_points;
    int32_t n_regions;
    double V_nn_field, V_nn_error, reference_V_nn;
    double plane_max_abs_grad, plane_max_abs_flux, orbital_tolerance;
    double exterior_V_nn, symmetric_V_ne;
    aim_h5_4c_field_region region[2];
} aim_4c_allspace_field_result;

/* A general adaptive calculation owns the variable-length basin tables. Its
 * aggregate uses the same molecular channel order as the reference methods. */
typedef struct aim_4c_regional_field_result {
    aim_4c_allspace_field_result aggregate;
    aim_h5_4c_adaptive_region *regions;
    aim_atom_result *atoms;
    aim_basin_error *errors;
    int32_t n_rows;
    int32_t n_folded_origins;
    int32_t max_phi_fold;
    /* the route of the cubature of each origin (aim_cubature_route): the single certified axial meridian or the full azimuthal cubature */
    int32_t n_axial_origins;      /* origins integrated on ONE axial meridian with weight 2 pi */
    int32_t n_full_origins;       /* origins integrated by the full azimuthal cubature */
    int32_t n_axial_withdrawn;    /* origins whose axial meridian was withdrawn (the sentinel disagreed, or it missed its budgets: the full cubature ran) */
    int64_t axial_lines;          /* meridians integrated by the axial route */
    double  axial_sentinel_worst; /* the largest mismatch of the sentinel rays, in units of its threshold (below 1: agree) */
    double  axial_res_leak, axial_res_occupation, axial_tolerance; /* the 1-RDM certificate: the residuals and the tolerance they meet */
    char    axial_note[240];      /* why the axial route was not used or was withdrawn, for the first origin that did not use it */
} aim_4c_regional_field_result;

AIM_INTERNAL void aim_4c_regional_field_result_free(aim_4c_regional_field_result *result);

/* The certificate of continuous axial symmetry of the integrand (CONVENTIONS.md, the axial meridian route of the field cubature): the part
 * that concerns the state and the group, with the 1-RDM tested under rotations about the axis (`tols`: those of the run's symmetry state,
 * NULL for none), and the part that concerns an origin on the axis, the field channels at the probe points about it. */
typedef struct aim_4c_axial_cert {
    int32_t evaluated; /* the state-level checks have been made */
    int32_t ok;
    double  res_leak, res_occupation, res_closure, tolerance;
    char    reason[200];
} aim_4c_axial_cert;
AIM_INTERNAL void aim_4c_regional_axial_state_cert(const aim_4c_field_plan *plan, const aim_sym_group *group, const aim_sym_tols *tols,
                                                    aim_4c_axial_cert *cert);
/* 1: the channels at the probe points about `origin` are invariant under two rotations about the axis; 0: they differ; -1: the origin is
 * not on the axis (nothing was evaluated); -2: the field could not be evaluated */
AIM_INTERNAL int  aim_4c_regional_axial_probe(const aim_4c_field_plan *plan, const aim_sym_group *group, const double origin[3]);
AIM_INTERNAL int32_t aim_wfx_4c_bie_regional_field(
    aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_cp *cps,
    const aim_cp_search_report *search, uint32_t operator_flag,
    double population_tolerance, double energy_tolerance, int64_t max_rays,
    aim_4c_regional_field_result *result);

/* Provenance required to build an operator in a caller-supplied positive-energy
 * spinor span.  The span itself defines the fixed no-pair projector.  The
 * integrals are in the exact input-column order; Kramers pairs are optional
 * metadata and never imply an exact spin or total-angular-momentum label. */
enum {
    AIM_4C_KB_UNSPECIFIED = 0,
    AIM_4C_KB_RKB = 1
};
enum {
    AIM_4C_MOL_OPERATOR_DC = 1,
    AIM_4C_MOL_OPERATOR_DCG = 2, /* DC plus the exact Gaunt kernel */
    AIM_4C_MOL_OPERATOR_DCB = 3  /* DCG plus the exact Breit retardation kernel */
};

typedef struct aim_4c_spinor_span {
    int32_t n_primitives;
    int32_t n_spinors;
    const aim_prim_term *terms; /* scalar Cartesian Gaussian primitives */
    /* Split-complex [primitive][Dirac component][spinor], components are
     * L-alpha, L-beta, S-alpha, S-beta. Primitive terms may be shared by all
     * four components; coefficients for an absent component are zero. */
    const double *coefficient_re;
    const double *coefficient_im;
    int32_t positive_energy; /* caller's verified positive-energy span flag */
    int32_t fixed_projector; /* 1: use this span as one fixed no-pair projector */
    int32_t kinetic_balance; /* currently AIM_4C_KB_RKB only */
    double c_light;          /* atomic units */
    double orthonormal_tolerance;
    int32_t n_kramers_pairs; /* zero when pair metadata is not supplied */
    const int32_t *time_reverse_partner; /* optional involution on spinor indices */
    const double *time_reverse_phase_re; /* Theta psi_i = phase_i psi_partner[i] */
    const double *time_reverse_phase_im;
    const int32_t *source_spinor_index; /* optional caller-owned external index map, e.g. WFX */
    const char *span_source; /* concise solver/export provenance, may be empty */
} aim_4c_spinor_span;

typedef struct aim_4c_spinor_integrals {
    int32_t n_spinors;
    int32_t operator_kind;
    int32_t fixed_projector_rank;
    int32_t positive_energy_asserted;
    int32_t kinetic_balance;
    int32_t normalization_verified;
    int32_t n_atoms;
    int32_t finite_nucleus_mode; /* 0 point for all centres, 1 Gaussian for at least one */
    int32_t n_kramers_pairs;
    double c_light;
    double overlap_defect;
    double normalization_tolerance;
    double *atomic_Z; /* owned [n_atoms], effective point charges for h */
    double *atom_xyz; /* owned [3*n_atoms], bohr */
    double *nuclear_zeta; /* owned [n_atoms], Gaussian exponent; zero means point */
    int32_t *time_reverse_partner; /* owned [n_spinors] or NULL */
    double *time_reverse_phase_re; /* owned [n_spinors] or NULL */
    double *time_reverse_phase_im; /* owned [n_spinors] or NULL */
    int32_t *source_spinor_index; /* owned external source index map, or NULL */
    double *h_re, *h_im; /* Hermitian one-electron matrix [n_spinors^2] */
    /* Antisymmetrized g[p,r,q,s] = <p r|q s> - <p s|q r>, row-major
     * [p][r][q][s], split real/imaginary. With Gamma2[p,r,q,s] =
     * <a^dagger_p a^dagger_r a_s a_q>, E2 = (1/4) sum g Gamma2. */
    double *g_re, *g_im; /* [n_spinors^4] */
    char span_source[64];
} aim_4c_spinor_integrals;

/* Independent one-electron projection in the supplied spinor span. */
AIM_INTERNAL int32_t aim_4c_spinor_one_electron(const aim_wfn *molecule, const aim_4c_spinor_span *span,
                                               double *h_re, double *h_im, double *overlap_defect_out);

/* Build h and the requested exact no-pair DC, DCG or DCB operator in the
 * supplied span. `integrals_out` must be zero-initialized. The molecular
 * object contributes nuclear charges, positions, and the declared point/
 * Gaussian charge radii only. This is an integral builder; it does not
 * generate molecular orbitals or run SCF. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_spinor_integrals_build(
    const aim_wfn *molecule,
    const aim_4c_spinor_span *span,
    int32_t operator_kind,
    aim_4c_spinor_integrals *integrals_out);
AIM_INTERNAL void aim_4c_spinor_integrals_free(aim_4c_spinor_integrals *integrals);

/* Native, geometry-generated positive-energy Gaussian spinor space. The
 * molecular Gaussian basis is assembled internally from the built-in basis
 * library; no WFX or prior SCF orbitals are required. The spatial and finite
 * double groups are geometry/basis symmetries only. They do not label atomic
 * J multiplets, and time reversal is carried separately by `span`. */
typedef struct aim_4c_native_span_options {
    const char *basis_name;          /* built-in STO-3G, cc-pVDZ, aug-cc-pVDZ, 6-31G**, EPR, or Dyall v2z */
    const double *nuclear_zeta;      /* [n_atoms] bohr^-2, NULL means point nuclei */
    double c_light;                  /* atomic units; <= 0 selects AIM_C_AU */
    double overlap_relative_cutoff;  /* <= 0 selects 1e-12 */
    double gap_minimum;              /* Hartree; <= 0 requires a strictly positive computed gap */
    double eigensolver_tolerance;    /* residual / orthonormality; <= 0 selects 1e-8 */
} aim_4c_native_span_options;

typedef struct aim_4c_native_span_certificate {
    int32_t n_atoms;
    int32_t n_ao;
    int32_t overlap_rank;
    int32_t n_spinors;
    int32_t n_kramers_pairs;
    int32_t fixed_projector_rank;
    int32_t kinetic_balance;
    int32_t normalization_verified;
    int32_t finite_nucleus_mode;
    int32_t n_geometry_operations;           /* Before any span projection or fallback. Zero if detection failed. */
    int32_t n_certified_spatial_operations;  /* Retained operations that passed the positive-span checks. */
    int32_t geometry_is_axial;
    int32_t n_spatial_operations;
    int32_t n_double_group_elements;
    double c_light;
    double overlap_cutoff;
    double overlap_min_retained;
    double overlap_max;
    double negative_energy_max_ha;
    double positive_energy_min_ha;
    double spectral_gap_ha;
    double spectral_gap_lower_bound_ha;
    double maximum_eigen_residual_ha;
    double maximum_eigen_orthogonality_defect;
    double spinor_overlap_defect;
    double one_body_parity_defect_ha;
    double symmetry_leakage;
    char basis_name[32];
    char nuclear_model[32];
    char projector_convention[64];
    char one_body_operator[64];
} aim_4c_native_span_certificate;

typedef struct aim_4c_native_span {
    aim_wfn *molecule;               /* owned AO basis and nuclear model */
    aim_4c_spinor_span span;         /* borrowed view into the following owned arrays */
    aim_4c_native_span_certificate certificate;
    aim_prim_term *terms;
    double *coefficient_re, *coefficient_im;
    double *orbital_energies_ha;
    int32_t *time_reverse_partner;
    double *time_reverse_phase_re, *time_reverse_phase_im;
    aim_sym_group spatial_group;
    aim_sym_double_group double_group;
} aim_4c_native_span;

/* Build the complete finite-basis positive-energy subspace of the field-free
 * one-electron Dirac operator with restricted kinetic balance. The fixed
 * no-pair projector is the spectral projector onto that complete positive
 * branch. This is a one-electron span generator, not a relativistic Hartree-
 * Fock/Kohn-Sham/GASSCF iteration or a coupled-perturbed response solver.
 * Geometry, charges and positions are in atomic units and bohr. Output must
 * be zeroed. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_native_span_build(
    const aim_ctx *ctx, int32_t n_atoms, const double *nuclear_charges,
    const double *atom_xyz_bohr, const aim_4c_native_span_options *options,
    aim_4c_native_span *span_out);
AIM_INTERNAL void aim_4c_native_span_free(aim_4c_native_span *span);
/* Full finite double-group action on the positive-energy spinor columns,
 * returned one element at a time as split-complex U[p,q]. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_native_span_double_group_matrix(
    const aim_4c_native_span *span, int32_t element, double *real_out,
    double *imag_out, double *leakage_out);
/* Require every detected geometry operation before a native KR solve. */
AIM_INTERNAL int32_t aim_gasscf_kr_native_group_check(const aim_4c_native_span *span);
/* Geometry-native KR-SA-GASSCF route. This owns a native RKB P+ span, exact
 * DC/DCG/DCB no-pair integrals, and every certified positive-energy double-
 * group action. `pair_space` is in the canonical Kramers pair order derived
 * from the owner; an uncertified symmetry, incomplete root sector, or bounded
 * determinant-action overflow is returned as a strict refusal. */
AIM_INTERNAL int32_t aim_gasscf_kr_native_solve(
    const aim_ctx *ctx, int32_t n_atoms, const double *nuclear_charges,
    const double *atom_xyz_bohr, const aim_4c_native_span_options *span_options,
    int32_t operator_kind, int32_t pair_space_count, const int32_t *pair_space,
    const aim_gasscf_kr_operator_spec *spec, const aim_gasscf_ensemble_spec *states,
    const double *weights,
    uint64_t *determinants_out, double *orbital_unitary_re_out,
    double *orbital_unitary_im_out, double *ci_re_out, double *ci_im_out,
    int32_t *root_time_reverse_partner_out, double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out, aim_4c_native_span_certificate *certificate_out,
    aim_4c_native_span *native_span_out, aim_4c_spinor_integrals *integrals_out,
    aim_gasscf_kr_operator_report *report_out);
/* Exact primitive quartet integrals of H_ij = d_i d_j |r_12|, returned as
 * {xx, xy, xz, yy, yz, zz}; the Breit operator contributes one half of this
 * tensor contracted with alpha_i(1) alpha_j(2). */
AIM_INTERNAL int32_t aim_4c_breit_retardation_primitive_integrals(
    const aim_prim_term *a, const aim_prim_term *b,
    const aim_prim_term *c, const aim_prim_term *d,
    double hessian_out[6]);

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfx_4c_bie_allspace_field(
    const aim_wfx_4c_density *density, aim_4c_allspace_field_result *result_out);
/* The caller supplies its installed 4c orbital certificate and exact J0 search results.
 * A production project also verifies the native operator and molecular references. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfx_4c_bie_mirror_field(
    const aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_cp *cps,
    const aim_cp_search_report *report, aim_4c_allspace_field_result *result_out);


AIM_INTERNAL int32_t aim_4c_bie_sample_sink(
    int32_t basin_idx,
    int32_t atom_idx,
    int32_t tid,
    aim_int n_pts,
    const double *xyz_pts,
    const double *weights,
    void *user);
AIM_INTERNAL void aim_4c_bie_engine_free(aim_4c_bie_engine *eng);
AIM_INTERNAL size_t aim_4c_bie_e1d_stride(int32_t la, int32_t lb);
AIM_INTERNAL int32_t aim_4c_bie_engine_build(
    const aim_wfx_4c_density *d, uint32_t flags, aim_4c_bie_engine *eng);
AIM_INTERNAL void aim_4c_bie_worker(aim_int begin, aim_int end, int32_t tid, void *arg);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_field_contract(
    aim_int n_modes,
    const double *ordered_pair_weights,
    const aim_4c_pair_field_mode *modes,
    aim_4c_pair_field_result *out);
/* Contract two row-major complex transition matrices A[p,q] and B[r,s] against
 * D[p,q]D[r,s] - D[p,s]D[r,q] + kappa[p,q,r,s], using the engine's validated state. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_density_bilinear(
    const aim_4c_bie_engine *eng,
    const aim_4c_pair_complex *left,
    const aim_4c_pair_complex *right,
    aim_4c_pair_complex *out);
/* `basis_out` must be zero-initialized and is unchanged on failure. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_mode_basis_build(
    const aim_wfx_4c_density *density, aim_4c_pair_mode_basis *basis_out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_mode_basis_free(aim_4c_pair_mode_basis *basis);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_mode_fields_at(
    const aim_wfx_4c_density *density, const aim_4c_pair_mode_basis *basis,
    const double xyz[3], aim_int mode_capacity, aim_4c_pair_field_mode *modes_out);
/* `basis_out` must be zero-initialized and is unchanged on failure. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_basis_build(
    const aim_wfx_4c_density *density, aim_4c_pair_transition_basis *basis_out);
/* Optional, for repeated field points only. The limit covers the entire additional preparation,
 * including temporary storage. If it cannot fit, evaluation continues by the direct path. */
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_basis_prepare(
    aim_4c_pair_transition_basis *basis, size_t max_bytes);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_basis_free(
    aim_4c_pair_transition_basis *basis);
/* `fields_out` must be zero-initialized. One workspace is private to a caller/thread and can be
 * reused for points from the same density after a successful basis build. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_fields_init(
    int32_t n_spinors, aim_4c_pair_transition_fields *fields_out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_fields_prepare_radial(
    aim_4c_pair_transition_fields *fields, const aim_wfx_4c_density *density);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_fields_free(
    aim_4c_pair_transition_fields *fields);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_fields_at(
    const aim_wfx_4c_density *density, const aim_4c_pair_transition_basis *basis,
    const double xyz[3], aim_4c_pair_transition_fields *fields);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_field_contract_ext(
    const aim_4c_bie_engine *eng, const aim_4c_pair_transition_fields *fields,
    int need_flux, aim_4c_pair_field_result *out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_field_contract(
    const aim_4c_bie_engine *eng, const aim_4c_pair_transition_fields *fields,
    aim_4c_pair_field_result *out);

/* ---- Fast exact engine for the transition fields of a large basis (src/aim_wfx_4c_fast.c) -------------------------------
 * The plan is built from a prepared basis (coefficients, masks) and is shared and read-only; a work object belongs to one
 * worker. aim_4c_fast_fields_at writes the 18 matrices in the layout of aim_4c_pair_transition_fields (all of fields 0 and
 * 5-7, the upper triangle p <= q of the others; every one exactly Hermitian): the caller mirrors the upper triangle and
 * applies its gates. AIM_ERR_UNSUPPORTED from the build (also when the plan exceeds AIM_4C_FAST_PLAN_MAX_BYTES or the
 * work AIM_4C_FAST_WORK_MAX_BYTES) leaves the caller on the legacy engine. */
AIM_INTERNAL int32_t aim_4c_fast_plan_build(
    const aim_wfx_4c_density *d, const aim_4c_pair_transition_basis *basis, struct aim_4c_fast_plan **plan_out);
AIM_INTERNAL void aim_4c_fast_plan_free(struct aim_4c_fast_plan *plan);
AIM_INTERNAL int32_t aim_4c_fast_work_create(const struct aim_4c_fast_plan *plan, struct aim_4c_fast_work **work_out);
AIM_INTERNAL void aim_4c_fast_work_free(struct aim_4c_fast_work *work);
/* The engine policy of a plan (AIM_4C_FIELD_ENGINE = legacy | fast | auto, default auto): builds basis->fast and sets
 * basis->fast_primary (1: it replaces the legacy engine, that is for more than 512 primitives or more than 256 spinors, or
 * when forced; 0: the legacy engine stays primary and the fast one only serves a retry of a point that the legacy gates
 * refused). In auto mode a plan that does not fit its bound leaves the legacy engine and names the reason in
 * basis->fast_reason; in fast mode it is an error. */
AIM_INTERNAL int32_t aim_4c_fast_select(const aim_wfx_4c_density *d, aim_4c_pair_transition_basis *basis);
/* Retries of the legacy engine by the fast one are counted per plan (reentrant). */
AIM_INTERNAL void aim_4c_fast_note_retry(struct aim_4c_fast_work *work);
AIM_INTERNAL void aim_4c_fast_work_bind(struct aim_4c_fast_work *work, const struct aim_4c_fast_plan *plan, int32_t worker_id);
AIM_INTERNAL int64_t aim_4c_fast_retry_count(const struct aim_4c_fast_plan *plan);
AIM_INTERNAL int32_t aim_4c_fast_point_counts(const struct aim_4c_fast_plan *plan, int64_t out[4]);
AIM_INTERNAL uint64_t aim_4c_fast_plan_bytes(const struct aim_4c_fast_plan *plan);
AIM_INTERNAL int32_t aim_4c_fast_dd_enable(struct aim_4c_fast_plan *plan);
AIM_INTERNAL int32_t aim_4c_fast_structure(const struct aim_4c_fast_plan *plan);
AIM_INTERNAL size_t aim_4c_fast_jet_scratch(const struct aim_4c_fast_plan *plan);
AIM_INTERNAL void aim_4c_fast_jet_grant(struct aim_4c_fast_plan *plan, size_t doubles);
AIM_INTERNAL int32_t aim_4c_fast_jet_enable(
    struct aim_4c_fast_plan *plan, const aim_4c_pair_transition_basis *basis, int density_is_identity);
AIM_INTERNAL int32_t aim_4c_fast_log_density_jet1(
    const struct aim_4c_fast_plan *plan, const double xyz[3], double *scratch, double *ln_rho, double grad_ln_rho[3]);
AIM_INTERNAL int32_t aim_4c_fast_fields_policy_at(
    const struct aim_4c_fast_plan *plan, struct aim_4c_fast_work *work, const double xyz[3], aim_4c_pair_complex *values);
AIM_INTERNAL int32_t aim_4c_fast_dd_report(const struct aim_4c_fast_plan *plan, char *buf, size_t cap);
AIM_INTERNAL int64_t aim_4c_fast_dd_events(const struct aim_4c_fast_plan *plan);
/* the double-double check of one point (the upper triangles of the eighteen matrices `values` are compared with the DD ones and replaced by
 * them when they differ by more than 1e-11 of max(1, the largest element)); a test calls it with perturbed matrices */
AIM_INTERNAL void aim_4c_fast_dd_certify(
    const struct aim_4c_fast_plan *plan, struct aim_4c_fast_work *work, const double xyz[3], aim_4c_pair_complex *values, int32_t near_nucleus);
AIM_INTERNAL int32_t aim_4c_fast_dd_policy_text(const struct aim_4c_fast_plan *plan, char *buf, size_t cap);
AIM_INTERNAL int32_t aim_4c_fast_fields_at_dd(
    const struct aim_4c_fast_plan *plan, struct aim_4c_fast_work *work, const double xyz[3],
    aim_4c_pair_complex *values, aim_4c_pair_complex *values_lo);
AIM_INTERNAL uint64_t aim_4c_fast_work_bytes(const struct aim_4c_fast_plan *plan);
/* The 18 matrices by the fast engine into fields->values, mirrored and gated (pair_modes.c). */
AIM_INTERNAL int32_t aim_4c_pair_transition_fields_fast_at(
    const aim_wfx_4c_density *d, const aim_4c_pair_transition_basis *basis,
    const double xyz[3], aim_4c_pair_transition_fields *fields);
AIM_INTERNAL int32_t aim_4c_fast_fields_at(
    const struct aim_4c_fast_plan *plan, struct aim_4c_fast_work *work, const double xyz[3], aim_4c_pair_complex *values);

/* ---- Partner basins of a four-component run (src/aim_wfx_4c_partner.c) -------------------------------------------
 * A basin that is the image of another under the certified group has the values of its representative: V_ne, V_ee and
 * the energies are scalar invariants of the group. What its own sample points can add is the orbital-resolved overlap
 * S_A(p,q), which is not invariant (it rotates with the spinor representation, item H) and so is accumulated per basin.
 * The density pass (rho1 for the compression) and V_ne are skipped for a partner whose points are the images of the
 * representative's, in the same order, which the plan verifies point by point; any other partner is computed as before. */
#define AIM_4C_PASS_AOM_ONLY 3

typedef struct aim_4c_partner_plan {
    int32_t  n_basins;
    int32_t *rep;       /* [n_basins] the basin whose values stand for b: b for a representative, and for a basin that
                         * failed a guard (computed on its own); the representative of its orbit otherwise */
    int32_t *op;        /* [n_basins] operation of the certified group that takes rep[b] to b (0: identity), -1 none */
    uint8_t *verified;  /* [n_basins] 1: the sample points of b are the images of those of rep[b] under op[b], in order,
                         * with the same weights */
    int32_t  n_partners;  /* basins with rep[b] != b */
    int32_t  n_verified;  /* ... of which verified */
    int32_t  n_refused;   /* orbit members that failed a guard (population, nucleus, charge) and are computed on their own */
} aim_4c_partner_plan;

AIM_INTERNAL int32_t aim_4c_partner_plan_build(
    const aim_wfx_4c_density *d,
    const aim_sym_group *grp,            /* the group of the run's state; one operation or none: no partner */
    int32_t n_basins,
    const aim_basin_flow_result *basins, /* the flow's basins, in the order of the sample sink */
    double pop_tol,
    const size_t *counts,                /* [n_basins] sample points of each basin, as the sink delivered them */
    const double *const *xyz,            /* [n_basins] points, 3 doubles each */
    const double *const *wts,            /* [n_basins] weights */
    aim_4c_partner_plan *out);
AIM_INTERNAL void aim_4c_partner_plan_free(aim_4c_partner_plan *plan);

/* The sentinel of the two-electron copy. The certificate of a four-component state tests scalar observables (rho, grad rho,
 * the current, the scalar pair density); the Gaunt and Breit terms contract the spin structure of the one-matrix, which a
 * state that is not covariant under the joint rotation of space and spin (the spinors of a model, or a host state whose
 * spin frame is pinned) does not carry through an operation that the certificate accepts. For every (representative,
 * operation) of the plan the per-point two-electron terms are evaluated at a few of the representative's samples, those of
 * the largest w rho, and at their images, and compared on the scale of each term; an operation that fails takes its
 * partners out of the plan (they are computed on their own, in C1) and the note says by how much. eng carries the terms
 * that are requested; thread_acc is the caller's [n_threads] scratch. Returns the number of partners refused here. */
AIM_INTERNAL int32_t aim_4c_partner_sentinel(
    aim_ctx *ctx,
    const aim_wfx_4c_density *d,
    const aim_4c_bie_engine *eng,
    const aim_sym_group *grp,
    const size_t *counts,
    const double *const *xyz,
    const double *const *wts,
    double pop_tol,
    int32_t n_threads,
    aim_4c_atom_bie *thread_acc,
    aim_4c_partner_plan *plan,
    double *worst_dev_out);

/* What one aim_wfx_4c_bie_basin_errors_work call did, in points per pass. */
typedef struct aim_4c_bie_work {
    int32_t n_basins;
    int32_t n_representatives;        /* basins whose V_ee and V_ne were computed (the rest copy a representative) */
    int32_t n_partners;               /* basins that are the image of a representative of the certified group */
    int32_t n_partners_verified;      /* ... whose points are the representative's, imaged and in order */
    int32_t n_partners_refused;       /* orbit members that failed a guard and were computed on their own */
    int32_t used_compression;         /* 1: the two-electron terms were evaluated on the compressed density pass */
    int32_t installed_state;          /* 1: the call certified the group itself, once, for the flow and for itself */
    int64_t n_points_flow;            /* sample points the flow delivered, all basins */
    int64_t n_points_density;         /* density pass (rho1, V_ne; pass 0 and 1): the representatives' points */
    int64_t n_points_aom_only;        /* AOM-only pass (pass 3): the verified partners' points */
    int64_t n_points_aom;             /* points at which S_A(p,q) was accumulated (all passes) */
    int64_t n_points_2e;              /* two-electron pass: compressed cells (pass 2) or every point of the unified pass */
    int64_t n_points_masked;          /* LL and SS block passes of the native operator */
    int64_t n_cells_compressed;       /* compressed cells of all basins taking part in the compression */
} aim_4c_bie_work;

AIM_INTERNAL int32_t aim_wfx_4c_bie_basin_errors_work(
    aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_4c_bie_options *options,
    int32_t max_atoms, aim_4c_atom_bie *atoms_out, double *delta_ab_out,
    aim_4c_bie_report *report_out, aim_basin_error *errors_out, aim_4c_bie_work *work_out);

#endif /* AIM_4C_INTERNAL_H */
