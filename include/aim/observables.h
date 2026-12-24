/*
 * aim/observables.h — Complete Pointwise Field Observatory, Exact AOM Localization /
 *                     Delocalization (lambda / delta), & Energy-Tied Ring Aromaticity
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_OBSERVABLES_H
#define AIM_OBSERVABLES_H

#include "aim/h5.h"
#include "aim/export.h"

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

/* Status of every AOM-derived output.
 *
 * What is built from the atomic overlap matrices (the AOM and its populations, lambda(A), delta(A,B), the AOM quadrupoles,
 * V_xc(A,B), the ring indices, the four-component lambda and delta, the basin-resolved terms of the NMR couplings that are
 * traced with the AOM, and the AOM weights of the GASSCF active-space plan) is an approximation: the quadrature of an integrand
 * that is discontinuous at the zero-flux surfaces has no error estimate. Every such output is labelled with this string: in the
 * summary lines of the command line, in the
 * JSON ("approximation", one field per quantity group), and as the attribute "status" of the datasets of the .aimh5
 * (aim_h5_read_aom_status lists them). Nothing is changed numerically.
 *
 * Measured scatter (native RHF, default settings), the only bound there is until there is an estimate:
 *   - between the quadrature tolerance settings 1e-3, 1e-4 and 1e-5 of the same run (water, methane) a population changes by
 *     up to 1.5e-2 (1.3e-2 on the symmetric grids), lambda(A) by up to 1.3e-2 and delta(A,B) by up to 1.7e-3;
 *   - against --symmetry off, which tunes its own grid, the populations differ by 5.4e-4 (water), 1.5e-3 (ammonia) and
 *     5.8e-3 (methane), lambda(A) by 5.8e-4, 1.6e-3 and 4.7e-3, and delta(A,B) by 3.6e-5 to 5.6e-4;
 *   - on the same grid, with and without the symmetry reduction of the AOM, they agree to 1e-13. */
#define AIM_AOM_STATUS "approximate: no error estimate in " AIM_VERSION_STRING
AIM_API const char *aim_aom_status(void);

/* Per-basin Atomic Overlap Matrix (AOM) & Fermion Localization / Delocalization summary. All of it carries AIM_AOM_STATUS.
 *
 * Which states: a determinant (RHF, ROHF, UHF: the exchange of the occupied orbitals), and a correlated state with an exact 2-RDM
 * (pair-density tier AIM_XC_EXACT_2RDM: the GASSCF and FCI states of aim). For the second, lambda(A), delta(A,B) and V_xc(A,B) are
 * the integrals of the exact exchange-correlation cumulant of the pair density over the basins, so that
 * lambda(A) + (1/2) sum_{B != A} delta(A,B) = N(A) holds with the correlated pair density, up to the quadrature of the AOM, and the
 * modes of the cumulant must be expressed in the natural orbitals of the state (else AIM_ERR_UNSUPPORTED) and the pair density must
 * integrate to the electron number (else AIM_ERR_PRECISION), with the reason in aim_last_error_detail(). A state whose pair density
 * is a Kohn-Sham model or a low-rank fit with a residual is refused (AIM_ERR_UNSUPPORTED). */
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
    aim_aom_atom_result *aom_out,      /* [n_atoms] */
    double *aom_re_out,                /* nullable [n_atoms * n_no * n_no] */
    double *delta_out,                 /* nullable [n_atoms * n_atoms] */
    double *vxc_pair_out);             /* nullable [n_atoms * n_atoms] symmetric V_xc(A,B) in hartree */

#define AIM_DEFAULT_MAX_RING_MEMBERS 12
#define AIM_MAX_RING_MEMBERS 256

/* Fundamental topological ring & AIM energy-tied atomic aromaticity partition. For a determinant I_ring and MCI are the determinant
 * formulas; for a correlated state (an exact 2-RDM) they are the natural-orbital form, in which each natural orbital enters each
 * spin channel with the weight n_i / 2 (the determinant formula for occupations 0 and 2; the higher cumulants are neglected, an
 * approximation like the rest of the AOM quantities). PDI, E_xc_12_sum, E_xc_trans_sum and the bond equalization of E_arom_total
 * are from the exact pair density. */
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

/* Spin-pure Generalized Active Space SCF (GASSCF / CASSCF / RASSCF) Solver */
#define AIM_GASSCF_MAX_SPACES 6
#define AIM_GASSCF_MAX_ACT_ORBITALS 12

typedef struct aim_gasscf_spec {
    int32_t multiplicity;                    /* 2S + 1 (>= 1; <= 0 preserves seed multiplicity) */
    int32_t n_inactive;                      /* < 0 auto-selects inactive/active partition */
    int32_t n_gas;                           /* 0 = auto (CAS/RAS/GAS); 1..AIM_GASSCF_MAX_SPACES */
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES]; /* active MOs in each GAS shell */
    int32_t cum_min[AIM_GASSCF_MAX_SPACES];  /* cumulative minimum electrons in GAS 0..g */
    int32_t cum_max[AIM_GASSCF_MAX_SPACES];  /* cumulative maximum electrons in GAS 0..g */
    int32_t max_iterations;                  /* <= 0 selects 200 macroiterations */
    double  grad_tol;                        /* <= 0 selects 1e-5 Ha: the largest element of the orbital gradient */
    int32_t accept_unconverged;              /* 0: a solve whose orbital gradient is still above grad_tol after max_iterations returns
                                              * NULL; nonzero: return the last wavefunction, with converged = 0 and AIM_ERR_CONVERGE */
} aim_gasscf_spec;

typedef struct aim_gasscf_solve_report {
    int32_t converged;
    int32_t iterations;
    int32_t nao;
    int32_t n_mo;
    int32_t n_inactive;
    int32_t n_active_orb;
    int32_t n_active_elec;
    int32_t n_gas;
    int32_t n_det;
    int32_t two_spin_S;
    double  seed_energy_ha;
    double  total_energy_ha;
    double  correlation_energy_ha;
    double  s2_expectation;                  /* exact S(S+1) on spin-pure GASSCF state */
    double  spin_contamination;              /* |s2_expectation - S*(S+1)| (< 1e-10) */
    double  orbital_grad_max;                /* of the orbitals that are returned (the last step's, not the one before) */
    int32_t status;                          /* AIM_OK; AIM_ERR_CONVERGE: not converged (the numbers above are those of the last step);
                                              * another code: nothing was solved */
    char    detail[200];                     /* status explanation, or a note that an optional report diagnostic was unavailable */
    /* What the point group did to the optimization. A symmetry-adapted GASSCF (--symmetry auto, the default) is a CONSTRAINED optimization:
     * the orbitals carry the irreps of the point group under which the orbital spaces are closed and the step keeps them, so the
     * result is the best symmetric solution. Where the C1 optimum breaks the symmetry it can be lower (the default space of CH3 by
     * 2.5 mEh, the triplet O2 CAS(6,6) by 23 mEh); --symmetry off is the unconstrained optimum. */
    int32_t sym_constrained;                 /* 1: constrained to a point group; 0: a C1 optimization */
    char    sym_group[16];                   /* the group of the integrals ("C1": none) */
    char    sym_subgroup[16];                /* the Abelian subgroup whose irreps label the orbitals ("": they are not labelled) */
    int32_t sym_ops_projected;               /* operations that the orbital step was projected on beyond the labels (0: none) */
    int32_t sym_ci_dim;                      /* determinants in the solved sector (n_det when not reduced) */
    char    sym_constraint[256];             /* the same in words, e.g. "constrained to D3h (full group projection of the orbital step on 12
                                              * operations; ...)" or "unconstrained: --symmetry off, a C1 optimization" */
} aim_gasscf_solve_report;

/* aim_wfn_run_gasscf and aim_wfn_gasscf_from_geometry return NULL when the scalar solve did not converge (unless the specification
 * accepts the last step) or when it could not be set up; the report says which. The state-averaged joint solver is the separate
 * experimental-preview API aim_wfn_run_gasscf_ensemble. */
AIM_API aim_wfn *aim_wfn_run_gasscf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out);

AIM_API aim_wfn *aim_wfn_gasscf_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out);

/* State-Interaction Transition Density Partition <Psi_0 | Op | Psi_1> over Real-Space Basins */
typedef struct aim_state_interaction_atom {
    int32_t atom_index;
    double  q_trans;          /* electronic transition charge -int_{Omega_A} rho^{01}(r) dV */
    double  dipole_local[3];  /* electronic transition dipole -int_{Omega_A} (r - R_A) rho^{01} dV */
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
    /* A refusal with AIM_ERR_PRECISION because the rotation Hessian has a mode that the data cannot tell from a null mode
     * (|eigenvalue| not above 1e-8 of the largest) fills smallest_rotation_curvature_ha and names the mode here: the
     * occupied orbital and the virtual orbital (from 0, the first virtual being 0) with the largest weight in it, its
     * eigenvalue in hartree and its ratio to the largest eigenvalue. A response that succeeds sets the two indices to -1. */
    int32_t null_mode_occupied;
    int32_t null_mode_virtual;
    double  null_mode_eigenvalue_ha;
    double  null_mode_ratio;
} aim_electric_response_report;

AIM_API int32_t aim_eval_electric_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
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
    double  sum_E_bie_ha;
    double  closure_residual_bie_ha;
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
    double  bie_internal_zz_curvature;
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
    double c3h8_ch2_E_bie_ha;
    double c4h10_ch2_E_bie_ha;
    double diff_32_E_bie_ha;
    double diff_43_E_bie_ha;
    double c3h8_ch2_alpha_iso;
    double c4h10_ch2_alpha_iso;
    double diff_32_alpha_iso;
    double diff_43_alpha_iso;
    double c6h6_ch_unit_N;
    double c6h6_ch_unit_G_ha;
    double c6h6_ch_unit_E_bie_ha;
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
    int32_t compute_bie,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_bie_curvature,
    aim_corpus_entry_result *res_out);

/* The same two in a named Gaussian basis (basis_name_opt: as aim_wfn_from_geometry_basis_field takes it, e.g. "cc-pvdz", which has
 * H to Ne), where the entry's lowest closed-shell state is the stable one; NULL or "" is the compact built-in basis of
 * aim_wfn_from_geometry, and the two functions above call these with it. They return NULL (AIM_ERR_CONVERGE) when the basis has no
 * entry for an element of the molecule or the SCF does not converge. compute_bie of the evaluation is 1 for the basin integration
 * by rays with the basin interaction energies, 0 for the natural flow (by rays without the energies for an entry that expects a
 * non-nuclear attractor), and 2 for the rays without the energies for any entry, the basin integration that needs only the
 * populations and the kinetic integrals when the natural flow does not converge in a basis. Added in 1.1.1. */
AIM_API aim_wfn *aim_corpus_build_wfn_basis(
    aim_ctx *ctx,
    int32_t index,
    const char *basis_name_opt,
    const double shift_bohr_opt[3],
    const double electric_field_opt[3],
    double *scf_energy_out);

AIM_API int32_t aim_corpus_evaluate_entry_basis(
    aim_ctx *ctx,
    int32_t index,
    const char *basis_name_opt,
    int32_t compute_bie,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_bie_curvature,
    aim_corpus_entry_result *res_out);

AIM_API int32_t aim_corpus_eval_ch2_transferability(
    aim_ctx *ctx,
    int32_t compute_bie,
    aim_ch2_transferability_report *rep_out);

/* Isotope Table, EPR Hyperfine A_N, Ramsey NMR J_AB, & Nuclear-Spin AB/ABX Spectra */
typedef struct aim_nuclear_isotope_info {
    int32_t atomic_number;
    int32_t mass_number;
    int32_t two_spin_I;
    double  spin_I;
    double  g_nuclear;
    double  gamma_mhz_per_t;
    char    symbol[8];
} aim_nuclear_isotope_info;

AIM_API int32_t aim_nuclear_isotope_lookup(
    int32_t atomic_number,
    int32_t mass_number_opt, /* <= 0 selects default NMR/EPR-active isotope */
    aim_nuclear_isotope_info *info_out);

/* Nuclear masses are keyed by an explicit nuclide (Z,A); this lookup never chooses a default isotope. AME2020
 * supplies neutral-atom masses and standard uncertainties. For nuclides without a direct CODATA bare-nucleus mass,
 * AIM converts the AME atomic mass with the published approximate total-electron-binding correction. The returned
 * mass and its standard uncertainty are in electron masses; the electronic-binding RMS field is a separate model
 * diagnostic and is not folded into that standard uncertainty. The AME and CODATA m_e/u uncertainty components are
 * combined in quadrature; no cross-source covariance is supplied. */
enum aim_nuclear_mass_source {
    AIM_NUCLEAR_MASS_SOURCE_CODATA_2022_BARE = 1,
    AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED = 2
};

enum aim_nuclear_mass_flags {
    AIM_NUCLEAR_MASS_FLAG_AME_ESTIMATED = 1u << 0, /* AME '#' marker: estimated, non-experimental mass value */
    AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_APPROX = 1u << 1,
    AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_MODEL_OUTSIDE_RANGE = 1u << 2
};

typedef struct aim_nuclear_mass_info {
    int32_t atomic_number;
    int32_t mass_number;
    uint32_t source; /* enum aim_nuclear_mass_source */
    uint32_t flags;  /* enum aim_nuclear_mass_flags bit set */
    double nuclear_mass_me; /* nominal bare nuclear mass in electron masses */
    double nuclear_mass_uncertainty_me; /* propagated CODATA/AME standard uncertainty; excludes binding-model RMS */
    double nuclear_mass_systematic_rms_me; /* mass-equivalent of electron_binding_model_rms_ha; NAN outside fit range */
    double atomic_mass_u; /* AME2020 neutral-atom mass in unified atomic mass units */
    double atomic_mass_uncertainty_u; /* AME2020 standard uncertainty in unified atomic mass units */
    double electron_binding_ha; /* approximate total neutral-atom electron binding energy */
    double electron_binding_model_rms_ha; /* 150 eV global RMS through Z=106; NAN above */
} aim_nuclear_mass_info;

AIM_API int32_t aim_nuclear_mass_lookup(
    int32_t atomic_number,
    int32_t mass_number,
    aim_nuclear_mass_info *info_out);

AIM_API const char *aim_nuclear_mass_source_name(uint32_t source);

typedef struct aim_epr_nucleus_result {
    int32_t atom_index;
    int32_t mass_number;
    int32_t two_spin_I;
    double  g_nuclear;
    double  spin_density_at_nuc;
    double  A_fc_mhz;
    double  A_sd_mhz[9];
    double  A_pso_mhz[9];
    double  A_total_mhz[9];
    double  A_iso_mhz;
    double  A_aniso_mhz[3];
    double  A_intra_basin_iso_mhz;
    double  A_ias_flux_iso_mhz;
    double  closure_error_iso_mhz;
} aim_epr_nucleus_result;

typedef struct aim_epr_hyperfine_report {
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    int32_t two_spin_S;
    double  s2_expectation;
    double  spin_contamination;
    double  max_closure_error_mhz;
    double  hsf_vs_cusp_max_err_mhz;
} aim_epr_hyperfine_report;

AIM_API int32_t aim_eval_epr_hyperfine(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const int32_t *mass_numbers_opt, /* nullable [n_atoms] */
    int32_t max_basins,
    aim_epr_nucleus_result *nuclei_out, /* [n_atoms] */
    double *basin_matrix_iso_mhz_out,   /* nullable [n_atoms * max_basins] */
    aim_epr_hyperfine_report *rep_out);

typedef struct aim_4c_epr_nucleus_result {
    int32_t atom_index;
    int32_t mass_number;
    double  g_nuclear;
    double  A_4c_mol_mhz[9];
    double  A_4c_reg_sum_mhz[9];
    double  A_4c_iso_mol_mhz;
    double  A_4c_iso_reg_sum_mhz;
    double  A_4c_intra_iso_mhz;
    double  A_4c_ias_flux_iso_mhz;
    double  d_mol_native_iso_mhz;
    double  d_reg_mol_iso_mhz;
    double  d_reg_native_iso_mhz;
} aim_4c_epr_nucleus_result;

AIM_API int32_t aim_eval_4c_epr_hyperfine(
    aim_ctx *ctx,
    const aim_wfx_4c_density *d4,
    double effective_spin_S,
    const int32_t *mass_numbers_opt, /* nullable [real_n_atoms] */
    const double *host_A_mhz_9n_opt, /* nullable [9 * real_n_atoms] */
    int32_t max_basins,
    aim_4c_epr_nucleus_result *nuclei_out, /* [real_n_atoms] */
    double *basin_matrix_iso_mhz_out,      /* nullable [real_n_atoms * max_basins] */
    aim_epr_hyperfine_report *rep_out);

typedef struct aim_nmr_j_pair_result {
    int32_t atom_a;
    int32_t atom_b;
    int32_t mass_a;
    int32_t mass_b;
    double  distance_bohr;
    double  J_dso_hz[9];
    double  J_pso_hz[9];
    double  J_fc_hz[9];
    double  J_sd_hz[9];
    double  J_fc_sd_cross_hz[9];
    double  J_total_hz[9];
    double  J_dso_iso_hz;
    double  J_pso_iso_hz;
    double  J_fc_iso_hz;
    double  J_sd_iso_hz;
    double  J_iso_hz;
    double  K_iso_si_1e19;
    double  J_intra_ab_iso_hz;
    double  J_bridge_other_iso_hz;
    double  closure_error_iso_hz;
} aim_nmr_j_pair_result;

typedef struct aim_nmr_j_report {
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    int32_t n_pairs;
    double  max_closure_error_hz;
    double  smallest_singlet_curvature_ha;
    double  smallest_triplet_curvature_ha;
    int32_t n_negative_curvatures;
} aim_nmr_j_report;

AIM_API int32_t aim_eval_nmr_j_coupling(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const int32_t *mass_numbers_opt, /* nullable [n_atoms] */
    int32_t max_pairs,
    int32_t max_basins,
    aim_nmr_j_pair_result *pairs_out,   /* nullable [max_pairs] */
    double *pair_basin_iso_hz_out,      /* nullable [max_pairs * max_basins] */
    aim_nmr_j_report *rep_out);

#define AIM_NMR_MAX_ACTIVE_SPINS 8

typedef struct aim_nmr_spin_site {
    int32_t atomic_number;
    int32_t mass_number;
    double  sigma_iso_ppm;
    double  sigma_ref_ppm;
    double  shift_delta_ppm;
    char    label[16];
} aim_nmr_spin_site;

typedef struct aim_nmr_transition_line {
    double  frequency_hz;
    double  offset_from_mean_larmor_hz;
    double  intensity;
    int32_t upper_state;
    int32_t lower_state;
} aim_nmr_transition_line;

typedef struct aim_nmr_spectrum_report {
    int32_t n_spins;
    int32_t hilbert_dim;
    int32_t n_lines;
    double  field_tesla;
    double  min_delta_nu_over_j;
    double  total_intensity;
    double  site_larmor_hz[AIM_NMR_MAX_ACTIVE_SPINS];
    char    regime_label[32];
} aim_nmr_spectrum_report;

AIM_API int32_t aim_solve_nmr_spin_spectrum(
    int32_t n_spins,
    const aim_nmr_spin_site *sites,
    const double *j_iso_hz_matrix, /* [n_spins * n_spins] symmetric */
    double field_tesla,
    int32_t max_lines,
    aim_nmr_transition_line *lines_out,
    aim_nmr_spectrum_report *rep_out);

AIM_API int32_t aim_eval_nmr_abx_molecule(
    aim_ctx *ctx,
    const aim_wfn *wfn_opt,
    int32_t n_selected_atoms,
    const int32_t *atom_indices_0based,
    const int32_t *mass_numbers_opt,
    const double *host_sigma_ppm_opt,
    const double *host_j_iso_hz_opt,
    double field_tesla,
    int32_t max_lines,
    aim_nmr_spin_site *sites_out,
    aim_nmr_transition_line *lines_out,
    aim_nmr_spectrum_report *rep_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_OBSERVABLES_H */
