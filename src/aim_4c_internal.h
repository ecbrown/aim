/*
 * aim_4c_internal.h — Shared 4-Component Relativistic Pair-Engine Declarations
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_4C_INTERNAL_H
#define AIM_4C_INTERNAL_H

#include "aim_internal.h"

#define AIM_4C_IQA_SCREEN_EXP 140.0
#define AIM_4C_IQA_ASYM_T     50.0
#define AIM_4C_IQA_SC_MAXL    12
#define AIM_4C_IQA_SC_NMONO   455 /* aim_tuv_idx(12 + 1, 0, 0) */

/* Internal engine flags selecting one spinor component class for the Coulomb operator.
 * The Dirac-Coulomb interaction is diagonal in components (psi^dagger psi = L^dagger L +
 * S^dagger S), so an engine that keeps only large (or only small) primitives and zeroes the
 * other component of every amplitude evaluates exactly the (LL|LL) (or (SS|SS)) integral class,
 * Hartree and exchange-correlation alike; (LL|SS) is the full operator minus both. Gaunt and
 * Breit couple L and S and are not defined under a mask. */
#define AIM_4C_IQA_INT_KEEP_L (1u << 16)
#define AIM_4C_IQA_INT_KEEP_S (1u << 17)

/* Flat per-thread leaf sample accumulator filled by BK sample_sink. */
typedef struct aim_4c_iqa_bucket {
    double *xyz;
    double *wts;
    int32_t *basin;
    size_t len;
    size_t cap;
} aim_4c_iqa_bucket;

typedef struct aim_4c_iqa_collector {
    int32_t n_threads;
    int32_t n_basins;
    aim_4c_iqa_bucket *buckets;
} aim_4c_iqa_collector;


typedef struct aim_4c_sp_pair {
    int32_t sa;
    int32_t sb;
    int32_t L_pair;
    int32_t L_c;
    int32_t L_ls;
    int32_t n_tuv;
    int32_t has_coul;
    int32_t has_gaunt;
    int32_t sc_center_idx; /* -1 if two-center or L_pair > AIM_4C_IQA_SC_MAXL */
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

typedef struct aim_4c_iqa_engine {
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
} aim_4c_iqa_engine;


static inline double aim_4c_iqa_e1d(const double *tab, int32_t lb, int32_t nt, int32_t i, int32_t j, int32_t t)
{
    return tab[((size_t)i * (size_t)(lb + 1) + (size_t)j) * (size_t)nt + (size_t)t];
}


typedef struct aim_4c_iqa_worker_ctx {
    const aim_4c_iqa_engine *eng;
    int32_t target_basin;
    int32_t target_atom;
    aim_int n_pts;
    const double *xyz;
    const double *wts;
    const double *q_override;
    double *rho1_out;
    int32_t pass_mode;             /* 0 = unified 1e+2e, 1 = 1e+V_ne+AOM (+rho1_out), 2 = 2e only */
    double pop_tol;
    int32_t n_threads;
    aim_4c_atom_iqa *thread_acc; /* [n_threads] */
    double *thread_aom_re;         /* [n_threads * n_act * n_act] */
    double *thread_aom_im;         /* [n_threads * n_act * n_act] */
} aim_4c_iqa_worker_ctx;


AIM_INTERNAL int32_t aim_4c_iqa_sample_sink(
    int32_t basin_idx,
    int32_t atom_idx,
    int32_t tid,
    aim_int n_pts,
    const double *xyz_pts,
    const double *weights,
    void *user);
AIM_INTERNAL void aim_4c_iqa_engine_free(aim_4c_iqa_engine *eng);
AIM_INTERNAL size_t aim_4c_iqa_e1d_stride(int32_t la, int32_t lb);
AIM_INTERNAL int32_t aim_4c_iqa_engine_build(
    const aim_wfx_4c_density *d, uint32_t flags, aim_4c_iqa_engine *eng);
AIM_INTERNAL void aim_4c_iqa_worker(aim_int begin, aim_int end, int32_t tid, void *arg);

#endif /* AIM_4C_INTERNAL_H */
