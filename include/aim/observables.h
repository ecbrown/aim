/*
 * aim/observables.h — Complete Pointwise Field Observatory, Exact AOM Localization /
 *                     Delocalization (lambda / delta), & Energy-Tied Ring Aromaticity
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_OBSERVABLES_H
#define AIM_OBSERVABLES_H

#include "aim/h5.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Complete pointwise real-space AIM observable suite at one coordinate r_bohr:
 * covers Bader (1990), TOPOND, critic2, Multiwfn, and canonical AIM fields.
 * Scalar EDF cores lack orbital currents and kinetic stresses; these entries are NaN. */
typedef struct aim_point_observables {
    double rho;             /* electron density rho(r) (with <EDF>) */
    double grad_norm;       /* |grad rho(r)| */
    double grad[3];         /* Cartesian grad rho(r) */
    double hess[9];         /* symmetric row-major Hessian d_a d_b rho(r) */
    double hess_eig[3];     /* ascending Hessian eigenvalues lambda_1 <= lambda_2 <= lambda_3 */
    double laplacian;       /* del^2 rho(r) = lambda_1 + lambda_2 + lambda_3 */
    double L_topond;        /* -del^2 rho(r) (Gatti TOPOND convention; positive in VSCCs) */
    double ellipticity;     /* lambda_1 / lambda_2 - 1 when lambda_2 < 0, else NaN */
    double bond_metallicity;/* rho / del^2 rho when |del^2 rho| > 0, else NaN */

    double G;               /* positive-definite kinetic energy density >= 0 */
    double K;               /* Schrodinger Laplacian kinetic energy density */
    double L_bader;         /* K - G = -0.25 * del^2 rho */
    double G_parallel;      /* component of G along unit grad rho */
    double G_perp;          /* G - G_parallel */
    double j_paramag[3];    /* paramagnetic orbital probability current (0 for real orbitals) */
    double G_weizsacker;    /* |grad rho|^2 / (8 rho) */
    double D_pauli;         /* intrinsic Pauli density G - G_weizsacker - |j_paramag|^2/(2 rho) */
    double G_tf;            /* uniform-gas Thomas-Fermi kinetic density (3/10)(3 pi^2)^(2/3) rho^(5/3) */

    double stress[9];       /* Bader symmetric 3x3 quantum stress tensor sigma_{ab}(r) */
    double stress_trace;    /* Tr(sigma) = -G - K = 0.25 del^2 rho - 2G */
    double F_ehrenfest[3];  /* Ehrenfest force density F_a = -sum_b d_b sigma_{ab} */

    double elf;             /* Becke-Edgecombe Electron Localization Function in [0, 1] */
    double lol;             /* Schmider-Becke Localized Orbital Locator in [0, 1] */
    double rdg;             /* Reduced Density Gradient s = |grad rho| / (2 (3 pi^2)^(1/3) rho^(4/3)) */
    double nci;             /* sign(lambda_2) * rho (Johnson-Yang non-covalent interaction descriptor) */
    double dori;            /* Density Overlap Regions Indicator in [0, 1] */
    double shannon_entropy; /* -rho ln rho */
    double fisher_info;     /* |grad rho|^2 / rho */
    double esp;             /* electrostatic potential phi_tot(r) in hartree / |e| */
    double v_virial;        /* local virial potential energy density Tr(sigma) = -2G + 0.25 del^2 rho */
    double H_cremer_kraka;  /* total energy density H = G + v_virial = 0.25 del^2 rho - G */
} aim_point_observables;

AIM_API int32_t aim_eval_observables_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t include_esp,
    aim_point_observables *out);

/* Per-basin Atomic Overlap Matrix (AOM) & Fermion Localization / Delocalization summary. */
typedef struct aim_aom_atom_result {
    int32_t atom_index;
    double  N;                     /* basin population N(Omega_A) from AOM trace */
    double  lambda_loc;            /* Fermi-hole localization index lambda(A) */
    double  deloc_total;           /* sum_{B != A} delta(A, B) */
    double  percent_loc;           /* l(Omega_A) = lambda(A) / N(Omega_A) */
    double  variance;              /* N(Omega_A) - lambda(A) = 0.5 * deloc_total */
    double  sum_rule_residual;     /* N(Omega_A) - (lambda(A) + 0.5 * deloc_total) */
    double  quadrupole_traceless[9]; /* -int_{Omega_A} (3 d_a d_b - r^2 delta_{ab}) rho dV */
    double  r_bonded;              /* shortest nuclear distance to a resolved BCP connected to A, NaN if none */
    double  r_nonbonded;           /* effective spherical 0.001 a.u. radius (3*V/(4*pi))^(1/3) */
} aim_aom_atom_result;

AIM_API int32_t aim_compute_aom_localization(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_atoms,
    const aim_atom_result *atoms_opt,  /* nullable per-atom isodensity volumes in atom order */
    int32_t radial_n,                  /* <= 0 selects 24 */
    int32_t lebedev_n,                 /* <= 0 selects 50 */
    aim_aom_atom_result *aom_out,      /* [n_atoms] */
    double *aom_re_out,                /* nullable [n_atoms * n_no * n_no] */
    double *delta_out,                 /* nullable [n_atoms * n_atoms] */
    double *vxc_pair_out);             /* nullable [n_atoms * n_atoms] symmetric V_xc(A,B) in hartree */

#define AIM_DEFAULT_MAX_RING_MEMBERS 12
#define AIM_MAX_RING_MEMBERS 256

/* Fundamental topological ring & AIM energy-tied atomic aromaticity partition. */
typedef struct aim_ring_aromaticity {
    int32_t  n_members;
    int32_t  member_cap;
    int32_t *member_atoms;
    int32_t  rcp_index;
    double   ring_center[3];
    double   I_ring;                               /* Giambiagi-Bultinck multicenter index */
    double   I_ring_norm;                          /* |I_ring|^(1 / n_members) */
    double   MCI;                                  /* multicenter delocalization index (NaN for n_members > 20) */
    double   PDI;                                  /* para-delocalization index (n_members == 6; else NaN) */
    double   E_xc_12_sum;                          /* summed 1,2-bonded ring XC energy in hartree */
    double   E_xc_trans_sum;                       /* summed >=1,3 trans-annular XC stabilization in hartree */
    double   E_arom_total;                         /* signed trans-annular exchange weighted by local bond equalization */
    double  *per_atom_E_xc_12;
    double  *per_atom_E_xc_trans;
    double  *per_atom_eta_eq;
    double  *per_atom_E_arom;                      /* local contribution to the exchange-based estimator (hartree) */
    double  *per_atom_weight;                      /* fraction of E_arom_total carried by atom A */
} aim_ring_aromaticity;

AIM_API void aim_ring_aromaticity_free(int32_t n_rings, aim_ring_aromaticity *rings);

AIM_API int32_t aim_compute_aromaticity(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t radial_n,
    int32_t lebedev_n,
    int32_t max_rings,
    aim_ring_aromaticity *rings_out,
    int32_t *n_rings_out); /* required capacity; positive insufficient max_rings returns AIM_ERR_RANGE */

/* Persist /aim/localization and /aim/aromaticity datasets into aim_h5 container. */
AIM_API int32_t aim_h5_write_localization_and_aromaticity(
    const char *h5_path,
    int32_t n_atoms,
    int32_t n_orb,
    const aim_aom_atom_result *aom_atoms,
    const double *aom_re_opt,
    const double *delta_mat_opt,
    const double *vxc_mat_opt,
    int32_t n_rings,
    const aim_ring_aromaticity *rings_opt);

/* AIM-Guided GASSCF / CASSCF Active-Space Selector via Real-Space Basin Overlap S_ij(Omega_A) */
enum aim_gasscf_space_kind {
    AIM_GAS_INACTIVE_CORE  = 0,
    AIM_GAS1_ACTIVE_OCC    = 1,
    AIM_GAS2_ACTIVE_CORR   = 2,
    AIM_GAS_SECONDARY_VIRT = 3
};

typedef struct aim_gasscf_orbital_entry {
    int32_t mo_index;              /* 0-based orbital/NO index (including orthogonal virtuals when n_no < nao) */
    double  occupation;            /* orbital occupation in [0, 2] */
    double  target_basin_weight;   /* fraction of integrated S_ii belonging to the selected basins */
    double  boundary_entanglement; /* 4 * w_i * (1 - w_i) peak across active-basin boundary */
    int32_t gas_space;             /* enum aim_gasscf_space_kind */
} aim_gasscf_orbital_entry;

typedef struct aim_gasscf_plan {
    int32_t n_orb;
    int32_t n_selected_basins;
    int32_t n_inactive_orb;
    int32_t n_gas1_orb;
    int32_t n_gas2_orb;
    int32_t n_active_orb;
    int32_t n_active_elec;
    double  target_electron_sum;
    double  inter_region_deloc;
    char    deck_snippet[2048];
} aim_gasscf_plan;

AIM_API int32_t aim_select_gasscf_active_space(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_selected_basins,
    const int32_t *selected_basins_1based,
    int32_t max_active_orb,
    const char *host_slug_opt,
    aim_gasscf_plan *plan_out,
    int32_t orb_cap,
    aim_gasscf_orbital_entry *orbs_out);

/* State-Interaction Transition Density Partition <Psi_0 | Op | Psi_1> over Real-Space Basins */
typedef struct aim_state_interaction_atom {
    int32_t atom_index;
    double  q_trans;          /* signed transition charge int_{Omega_A} rho^{01}(r) dV */
    double  dipole_local[3];  /* intra-basin polarization int_{Omega_A} (r - R_A) rho^{01} dV */
    double  dipole_flux_ct[3];/* inter-basin charge-transfer flux (R_A - R_CoC) * q_trans */
    double  dipole_total[3];  /* dipole_local + dipole_flux_ct */
    double  mag_dipole_local[3];
    double  mag_dipole_flux[3];
    double  mag_dipole_total[3];
} aim_state_interaction_atom;

typedef struct aim_state_interaction_report {
    int32_t n_atoms;
    double  delta_E_au;
    double  overlap_01;
    double  sum_q_trans;
    double  mu_length_exact[3];
    double  mu_length_basin_sum[3];
    double  p_velocity_exact[3];
    double  m_magnetic_exact[3];
    double  m_magnetic_basin_sum[3];
    double  oscillator_strength_len;
    double  rotatory_strength_cgs_au;
    double  closure_error_mu;
    double  closure_error_mag;
} aim_state_interaction_report;

AIM_API int32_t aim_eval_state_interaction(
    aim_ctx *ctx,
    const aim_wfn *wfn_0,
    const aim_wfn *wfn_1,
    const double *tdm_ao_opt, /* nullable [nao * nao]; NULL constructs a model frontier transition of the one-electron core Hamiltonian */
    double delta_E_au,
    int32_t radial_n,         /* <= 0 selects 20 */
    int32_t lebedev_n,        /* <= 0 selects 50 */
    aim_state_interaction_atom *atoms_out,
    aim_state_interaction_report *rep_out);

/* London-orbital coupled Hartree–Fock response of a field-free, real, closed-shell
 * stationary determinant or a one-electron ground state. Other states return
 * AIM_ERR_UNSUPPORTED. The molecular moment is the analytic AO integral of
 * (r-R_CoC) x j^(B)/(2c), in Gaussian Hartree atomic units. Multiplication by
 * c^2 gives the conventional atomic units of magnetizability. The finite-basis
 * energy curvature additionally contains London-basis derivative terms. */
typedef struct aim_magnetic_atom_result {
    int32_t atom_index;
    double  chi_iso_local_au;          /* Keith local basin moment (r - R_A) x J^(B) */
    double  chi_iso_flux_au;           /* AIM IAS current-transfer flux correction (R_A - R_CoC) x F_A */
    double  chi_iso_total_au;          /* local + flux */
    double  chi_zz_local_au;
    double  chi_zz_flux_au;
    double  chi_zz_total_au;
    double  nmr_sigma_iso_ppm;         /* total isotropic Biot-Savart shielding at nucleus N */
    double  nmr_sigma_intra_basin_ppm; /* intra-basin contribution N <- Omega_N */
    double  nmr_sigma_neighbor_flux_ppm; /* sum_{A != N} sigma(N <- Omega_A) */
} aim_magnetic_atom_result;

typedef struct aim_magnetic_response_report {
    int32_t n_atoms;
    double  chi_iso_mol_au;
    double  chi_iso_keith_local_sum_au;
    double  chi_iso_flux_corr_sum_au;
    double  chi_zz_mol_au;
    double  chi_zz_keith_local_sum_au;
    double  chi_zz_flux_corr_sum_au;
    double  keith_local_fraction;      /* sum(local_zz) / chi_zz_mol when |chi_zz_mol| > 0 */
    double  closure_error_chi; /* tensor L1 difference: basin cubature versus analytic molecular moment */
    double  smallest_rotation_curvature_ha; /* NaN if no occupied–virtual pairs */
    int32_t n_negative_rotation_curvatures; /* nonzero on a magnetically unstable RHF branch */
} aim_magnetic_response_report;

AIM_API int32_t aim_eval_magnetic_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t radial_n,
    int32_t lebedev_n,
    aim_magnetic_atom_result *atoms_out,
    double *nmr_basin_matrix_ppm_out, /* nullable [n_atoms * n_atoms]: target N x source basin A */
    aim_magnetic_response_report *rep_out);

/* Origin-invariant coupled-perturbed RHF / 1e electric polarizability with exact
 * Leibniz-Reynolds moving-IAS boundary transport and 2D IAS conductance flux.
 * Supports multi-attractor wavefunctions including non-nuclear attractors (NNAs). */
typedef struct aim_electric_basin_result {
    int32_t basin_index;
    int32_t atom_index;              /* 0..n_atoms-1 for nuclear basin, -1 for NNA */
    double  nuclear_charge;          /* Z_A for nuclear basin, 0.0 for NNA */
    double  center[3];               /* R_A (nucleus or field-free NNA maximum) */
    double  N;
    double  q;
    double  dipole_pol[3];           /* -int_{Omega_A} (r - R_A) rho dV */
    double  dipole_bond_flux[3];     /* origin-invariant 2D IAS conductance charge-flux dipole */
    double  dq_dE[3];                /* d q(Omega_A) / d E_j = -(dN_bulk_dE[j] + dN_ias_dE[j]) */
    double  dN_bulk_dE[3];           /* int_{Omega_A} (d rho / d E_j) dV */
    double  dN_ias_dE[3];            /* oint_{partial Omega_A} rho (dx_IAS / d E_j . n_A) dS */
    double  alpha_bulk[9];           /* -int_{Omega_A} (r_i - R_{A,i}) (d rho / d E_j) dV */
    double  alpha_ias_surface[9];    /* -oint_{partial Omega_A} (x_i - R_{A,i}) rho (dx_IAS / d E_j . n_A) dS */
    double  alpha_pol[9];            /* alpha_bulk + alpha_ias_surface */
    double  alpha_ct_flux[9];        /* origin-invariant 2D IAS / relative-vector charge-flux term */
    double  alpha_total[9];          /* alpha_pol + alpha_ct_flux (strictly origin-invariant per basin) */
    double  alpha_iso;               /* (alpha_total[0] + alpha_total[4] + alpha_total[8]) / 3 */
} aim_electric_basin_result;

typedef struct aim_electric_response_report {
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    double  net_charge;
    double  mu_mol_exact[3];
    double  alpha_mol_exact[9];
    double  alpha_iso_mol_exact;
    double  alpha_aniso_mol_exact;
    double  alpha_basin_sum[9];
    double  alpha_pol_sum[9];
    double  alpha_ct_flux_sum[9];
    double  closure_error_alpha;
    double  closure_error_charge_deriv;
    double  smallest_rotation_curvature_ha;
    int32_t n_negative_rotation_curvatures;
} aim_electric_response_report;

AIM_API int32_t aim_eval_electric_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t radial_n,
    int32_t lebedev_n,
    int32_t max_basins,
    aim_electric_basin_result *basins_out, /* nullable [max_basins] */
    double *ias_conductance_out,           /* nullable [max_basins * max_basins] */
    aim_electric_response_report *rep_out);

/* Five-Class Classic AIM Literature Benchmark Corpus (Bader, Laidig, Keith, & Oviedo Revisited) */
enum aim_corpus_class {
    AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES = 1,
    AIM_CORPUS_CLASS_MULTIPLE_BONDS     = 2,
    AIM_CORPUS_CLASS_CH2_TRANSFER       = 3,
    AIM_CORPUS_CLASS_NNA_IONIC          = 4,
    AIM_CORPUS_CLASS_CHARGED_IONS       = 5
};

typedef struct aim_corpus_entry_spec {
    int32_t index;
    int32_t corpus_class;
    int32_t n_atoms;
    int32_t net_charge;
    int32_t multiplicity;
    int32_t expected_nna;
    char    slug[32];
    char    formula[32];
    char    focus_note[128];
    double  nuclear_charges[16];
    double  coordinates_bohr[48];
} aim_corpus_entry_spec;

typedef struct aim_corpus_entry_result {
    int32_t index;
    int32_t corpus_class;
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    int32_t n_unconverged_basins;
    int32_t cp_counts_nbrc[4];
    int32_t cp_euler;
    double  scf_energy_ha;
    double  n_electrons;
    double  sum_N;
    double  closure_residual_N;
    double  sum_L_ha;
    double  max_abs_L_ha;
    double  sum_E_iqa_ha;
    double  closure_residual_iqa_ha;
    double  max_bcp_ellipticity;
    double  min_bcp_laplacian;
    double  max_bcp_laplacian;
    double  zero_ode_rms_zf_cos;
    double  zero_ode_N_elec;
    double  zero_ode_closure_N;
    double  alpha_iso_mol_au;
    double  alpha_closure_err;
    double  max_origin_shift_basin_diff;
    double  mol_alpha_zz_from_scf;
    double  iqa_internal_zz_curvature;
    aim_atom_result basins[16];
    aim_electric_basin_result electric_basins[16];
} aim_corpus_entry_result;

typedef struct aim_ch2_transferability_report {
    double ch4_scf_ha;
    double c2h6_scf_ha;
    double c3h8_scf_ha;
    double c4h10_scf_ha;
    double c6h6_scf_ha;
    double c3h8_ch2_N;
    double c4h10_ch2_N;
    double diff_32_N;
    double diff_43_N;
    double c3h8_ch2_G_ha;
    double c4h10_ch2_G_ha;
    double diff_32_G_ha;
    double diff_43_G_ha;
    double c3h8_ch2_E_iqa_ha;
    double c4h10_ch2_E_iqa_ha;
    double diff_32_E_iqa_ha;
    double diff_43_E_iqa_ha;
    double c3h8_ch2_alpha_iso;
    double c4h10_ch2_alpha_iso;
    double diff_32_alpha_iso;
    double diff_43_alpha_iso;
    double c6h6_ch_unit_N;
    double c6h6_ch_unit_G_ha;
    double c6h6_ch_unit_E_iqa_ha;
    double c6h6_ch_unit_alpha_iso;
    double transfer_spread_N;
    double transfer_spread_G_ha;
    double transfer_spread_alpha_iso;
} aim_ch2_transferability_report;

AIM_API int32_t aim_corpus_count(void);
AIM_API int32_t aim_corpus_get(int32_t index, aim_corpus_entry_spec *spec_out);
AIM_API int32_t aim_corpus_find(const char *slug, int32_t corpus_class_opt, aim_corpus_entry_spec *spec_out);

AIM_API aim_wfn *aim_corpus_build_wfn(
    aim_ctx *ctx,
    int32_t index,
    const double shift_bohr_opt[3],
    const double electric_field_opt[3],
    double *scf_energy_out);

AIM_API int32_t aim_corpus_evaluate_entry(
    aim_ctx *ctx,
    int32_t index,
    int32_t compute_iqa,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_iqa_curvature,
    int32_t radial_n,
    int32_t lebedev_n,
    aim_corpus_entry_result *res_out);

AIM_API int32_t aim_corpus_eval_ch2_transferability(
    aim_ctx *ctx,
    int32_t compute_iqa,
    int32_t radial_n,
    int32_t lebedev_n,
    aim_ch2_transferability_report *rep_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_OBSERVABLES_H */
