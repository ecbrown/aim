/*
 * aim/legacy.h — Quarantined Legacy Literature Comparison Wall & Generous Reconciliations
 *
 * Isolates historical regional-virial energy estimates, Oviedo pairwise IQA splits,
 * and Keith-Bader origin-dependent response/dipole decompositions strictly behind
 * AIM_ENABLE_LEGACY_LITERATURE and explicit caller opt-in.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_LEGACY_H
#define AIM_LEGACY_H

#include "aim/h5.h"
#include "aim/fci.h"
#include "aim/observables.h"

#ifdef AIM_ENABLE_LEGACY_LITERATURE

#ifdef __cplusplus
extern "C" {
#endif

enum aim_legacy_wall_bits {
    AIM_LEGACY_WALL_BADER_VIRIAL   = 1,
    AIM_LEGACY_WALL_OVIEDO_IQA     = 2,
    AIM_LEGACY_WALL_KEITH_RESPONSE = 4,
    AIM_LEGACY_WALL_ALL            = 7
};

/* Reconciliation with Bader (1990) equilibrium regional-virial definition (-G vs G + V_BIE). */
typedef struct aim_legacy_bader_reconcile {
    int32_t atom_index;
    double  E_virial_assumed;           /* -G(Omega_A): exact only at stationary equilibrium with L=0 */
    double  E_bie_canonical;            /* G(Omega_A) + V_BIE(Omega_A): exact at all geometries */
    double  virial_defect;              /* 2*G(Omega_A) + V_BIE(Omega_A) */
    double  boundary_lagrangian_defect; /* raw K(Omega_A) - G(Omega_A) */
    double  reconciliation_residual;    /* |(E_bie - E_virial_assumed) - virial_defect| */
} aim_legacy_bader_reconcile;

/* Reconciliation with Oviedo Group (Blanco, Martin Pendas, Francisco 2005) pairwise IQA partition. */
typedef struct aim_legacy_oviedo_reconcile {
    int32_t atom_index;
    double  E_self_oviedo;              /* G(A) + V_ne_AA + V_ee_AA */
    double  V_inter_oviedo_halfsum;     /* 0.5 * sum_{B != A} V_inter(A, B) */
    double  E_eff_oviedo;               /* E_self_oviedo + V_inter_oviedo_halfsum */
    double  E_bie_canonical;            /* canonical local punctured-Maxwell E_BIE(Omega_A) */
    double  dV_maxwell_surface;         /* local difference E_eff_oviedo - E_bie_canonical = dV_surf */
} aim_legacy_oviedo_reconcile;

/* Reconciliation with Keith-Bader (IGAIM / CSGT / AIMPAC) CT + polarization dipole partition. */
typedef struct aim_legacy_keith_reconcile {
    int32_t atom_index;
    double  nuclear_charge;
    double  N;
    double  q;
    double  mu_pol_aim[3];              /* canonical atomic polarization moment */
    double  mu_ct_legacy[3];            /* q_A * (R_A - R_origin): origin-dependent when Q_tot != 0 */
    double  mu_bond_flux_aim[3];        /* origin-invariant Kirchhoff bond-charge flux contribution */
} aim_legacy_keith_reconcile;

AIM_API int32_t aim_legacy_reconcile_bader(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    aim_legacy_bader_reconcile *out);

AIM_API int32_t aim_legacy_reconcile_oviedo(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *e_intra,              /* [n_atoms] */
    const double *e_inter_matrix,       /* [n_atoms * n_atoms] */
    aim_legacy_oviedo_reconcile *out);

AIM_API int32_t aim_legacy_reconcile_keith(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *origin_xyz3,          /* nullable; defaults to {0, 0, 0} */
    int32_t n_bonds,                    /* 0 falls back to nearest-neighbor chain/complete graph */
    const int32_t *bond_pairs2,         /* nullable [2 * n_bonds] */
    aim_legacy_keith_reconcile *out);

typedef struct aim_legacy_keith_bader_mc_reconcile {
    int32_t rung_id;
    double  E0_ha;
    double  c2_par_bader_negT;          /* coefficient of F^2 in the clamped -T expectation */
    double  c2_par_lchem_exact;         /* coefficient of F^2 in the same clamped NR total energy */
    double  virial_stark_defect;        /* c2_par_bader_negT - c2_par_lchem_exact */
    double  raw_cation_shift_10bohr;    /* absolute change in raw ionic dipole (e bohr), |10 sum q| */
    double  joint_N_A;                  /* joint-manifold regional expectation */
    double  comp_line_N_A;              /* conditional electron population on classical comparator line */
} aim_legacy_keith_bader_mc_reconcile;

AIM_API int32_t aim_legacy_reconcile_keith_bader_mc(
    int32_t legacy_opt_in,
    const aim_h2p_series_report *series,
    aim_legacy_keith_bader_mc_reconcile *out);

typedef struct aim_legacy_keith_polarizability_reconcile {
    int32_t basin_index;
    int32_t atom_index;
    double  dq_dE[3];
    double  alpha_pol_aim[9];
    double  alpha_ct_legacy[9];      /* (R_A - R_origin) * dq_dE^T: origin-dependent when Q_tot != 0 or dq_dE != 0 */
    double  alpha_total_legacy[9];   /* alpha_pol_aim + alpha_ct_legacy */
    double  alpha_ct_flux_aim[9];    /* canonical origin-invariant 2D IAS conductance charge-flux term */
    double  alpha_total_aim[9];      /* alpha_pol_aim + alpha_ct_flux_aim */
} aim_legacy_keith_polarizability_reconcile;

AIM_API int32_t aim_legacy_reconcile_keith_polarizability(
    int32_t legacy_opt_in,
    int32_t n_basins,
    const aim_electric_basin_result *basins,
    const double *origin_xyz3,       /* nullable; defaults to {0, 0, 0} */
    aim_legacy_keith_polarizability_reconcile *out);

/* Persist quarantined legacy comparison strictly under /aim/legacy_literature/... */
AIM_API int32_t aim_legacy_write_h5(
    int32_t legacy_opt_in,
    const char *h5_path,
    int32_t n_atoms,
    const aim_legacy_bader_reconcile *bader_opt,
    const aim_legacy_oviedo_reconcile *oviedo_opt,
    const aim_legacy_keith_reconcile *keith_opt);

#ifdef __cplusplus
}
#endif

#endif /* AIM_ENABLE_LEGACY_LITERATURE */

#endif /* AIM_LEGACY_H */
