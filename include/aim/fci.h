/*
 * aim/fci.h — Molecular Gaussian and prolate-spheroidal CI solvers.
 *
 * The one-electron ETO solver supports clamped two-center relativistic
 * calculations and the nonrelativistic limit. The two-electron ETO entry
 * uses a nonrelativistic singlet space in an axial electric field.
 *
 * The GTO solver uses Slater determinants for electronic systems and
 * species-product (tensor-product) states for one electron and one to four quantum protons
 * or deuterons (the dense CI for one or two, a matrix-free Davidson iteration
 * on the tensor-product space for three or four; the protons are distinguishable
 * lab-pinned sites, CONVENTIONS.md Section 4.15). One electron with clamped
 * nuclei has the no-pair Dirac route in the RKB span (enable_relativistic
 * without enable_neo_fci; aim_fci_write_state_wfx exports its four-component
 * state to `aim run`) and, nonrelativistically, a static magnetic field in a
 * London (GIAO) orbital basis. The full no-pair GTO model uses zero-field positive-energy
 * RKB projectors, both spin sectors at each distinguishable nuclear site,
 * and four-component Coulomb and Gaunt integrals (AIM_FCI_REL_DIRAC_COULOMB_BREIT
 * adds the Breit retardation). Static electric fields
 * couple to all components. Each quantum nucleus is modeled as a Dirac
 * spin-1/2 species. The RKB_LL comparator freezes a nuclear spin sector and
 * contracts two-body Coulomb integrals over the large components only.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_FCI_H
#define AIM_FCI_H

#include "aim/ga_lchem.h"

#ifdef __cplusplus
extern "C" {
#endif

#define AIM_FCI_MAX_ROOTS 1024
/* Most quantum nuclei that the tensor-product NEO-FCI carries (one electron and up to four quantum Z == 1 nuclei). */
#define AIM_FCI_MAX_QUANTUM 4

enum aim_fci_relativistic_model {
    AIM_FCI_REL_NONE = 0,
    AIM_FCI_REL_DIRAC_COULOMB_GAUNT = 1,
    AIM_FCI_REL_RKB_LL = 2,
    AIM_FCI_REL_DIRAC_COULOMB_BREIT = 3 /* as 1, with the exact Breit retardation between every pair of species */
};

/* The four-component spinor state of a clamped-nuclei Dirac calculation (see aim_fci_result::state_4c). Opaque. */
typedef struct aim_fci_state4c aim_fci_state4c;

typedef struct aim_fci_config {
    const char *basis_name;        /* built-in Gaussian basis name, including "dyall-v2z" */
    const aim_wfn *template_basis_wfn; /* optional custom AO basis override (NULL uses basis_name) */
    const char *neo_basis_name;    /* "prot-sp", "prot-sp-iso", "prot-pb4-d", "nakai-3-sp" */
    int32_t net_charge;
    int32_t multiplicity;          /* electronic 2|M_S|+1 determinant sector, or 0 for the minimum by parity */
    int32_t n_roots;               /* 1 .. AIM_FCI_MAX_ROOTS */
    double  e_field_au[3];         /* uniform static electric field (Fx, Fy, Fz) */
    double  b_field_au[3];         /* uniform static magnetic induction (Bx, By, Bz) */
    double  gauge_origin_bohr[3];
    double  c_au;                  /* <= 0 uses AIM_C_AU when enable_relativistic == 1; >= 1e7 forces NR limit */
    int32_t clamped_bo;            /* 1 = lab-frame charges; 0 = CM-effective dipole charges. NEO basis sites stay lab-pinned */
    int32_t enable_neo_fci;        /* 1 = quantize Z == 1 nuclei in exact tensor-product NEO-FCI */
    int32_t enable_relativistic;   /* enum aim_fci_relativistic_model */
    int32_t finite_nucleus;        /* 1 = leading finite-charge-radius contact correction in finite-c GTO NEO */
    int32_t neo_solver;            /* nonrelativistic NEO-FCI: 0 = dense CI for one or two quantum nuclei and the matrix-free
                                    * Davidson iteration (aim_tp_ci.c) for three or four; 1 = the matrix-free iteration for
                                    * any number, as a cross-check of the dense route */
} aim_fci_config;

typedef struct aim_fci_result {
    int32_t nao;
    int32_t n_mo;
    int32_t n_alpha;               /* fixed electronic alpha/beta counts; both -1 in spinor CI */
    int32_t n_beta;
    int32_t n_det;
    int32_t n_roots;
    int32_t roots_cap;
    int32_t n_quantum_nuclei;
    double  total_mass_me;
    double  net_charge_au;
    double *energies_ha;           /* owned [roots_cap] state energies, hartree */
    double  nuclear_repulsion_ha;
    double  electronic_kinetic_ha;
    double  nuclear_kinetic_ha;
    double  nuclear_species_kinetic_ha[2];
    double  rel_energy_shift_ha;   /* finite-c E0 minus matched nonrelativistic E0, hartree */
    double  small_comp_elec;
    double  small_comp_nuc;
    double  nmr_sigma_iso_ppm[2];  /* total shielding, NaN if no current response was evaluated */
    double  nmr_sigma_dia_ppm[2];  /* projected GTO isotropic diamagnetic contribution,
                                    * 10^6 <1/r_eN>/(3 c^2), ppm */
    double  two_rdm_energy_err_ha;
    double  dipole_au[3];
    double  alpha_sos_au[9];
    double  transition_dipole_01_au[3];
    double  cusp_slope_ratio;      /* measured -(1 / 2 rho) d rho / dr|_{r->0.005} / Z_A */
    aim_wfn **root_wfn;            /* owned [roots_cap] electronic charge marginals; RKB_LL supplies ground-state large components */
    aim_mc_state *mc_state;        /* ground-state marginal species, available for NR and full DCG NEO-FCI; the electron slot of the
                                      DCG state (small components not zero) is a four-component density the state owns: the flux of the
                                      small-component density (AIM_MC_DIAG_SMALL_COMPONENT_FLUX) and the Dirac kinetic energy density are
                                      available; with one or two quantum nuclei the state also holds their spinors and the pair 2-RDMs, and
                                      its basin interaction energies hold the kinetic energies, the Coulomb channels and the Gaunt interaction of
                                      each pair (the contact term of a finite nuclear charge radius and the Breit retardation are refused by name) */
    double *transition_rdm_01_ao;  /* owned [nao*nao] spin-summed real <0|a† a|1> in the AO basis */
    aim_fci_state4c *state_4c;     /* owned, clamped one-electron Dirac runs only: the spinor state of every root,
                                    * for aim_fci_write_state_wfx; NULL for every other run */
    /* 1.2.0, appended so that the layout of the members above is that of earlier versions */
    double  nuclear_species_kinetic_all_ha[AIM_FCI_MAX_QUANTUM]; /* the kinetic energy of every quantum nucleus (zeros
                                    * beyond n_quantum_nuclei); the first two are repeated in nuclear_species_kinetic_ha */
    double  nuclear_site_overlap_max; /* tensor-product NEO-FCI: the largest overlap of two basis functions on different
                                    * quantum nuclei, the bound on the exchange that the Hartree product of distinguishable
                                    * sites leaves out (0 for one quantum nucleus) */
    double  neo_solver_residual;   /* matrix-free route: the residual norm of the converged Davidson vector, else 0 */
} aim_fci_result;

typedef struct aim_eto_dm_config {
    double  R_bohr;                /* internuclear separation (when Z_B == 0, auxiliary focus span; default 2.0) */
    double  Z_A;
    double  Z_B;                   /* set 0.0 for isolated one-center atom */
    double  mass_A_me;             /* <= 0 uses proton mass for Z=1 */
    double  mass_B_me;             /* <= 0 uses proton mass for Z=1 */
    double  c_au;                  /* <= 0 uses AIM_C_AU; >= 1e7 uses c -> inf Pauli limit */
    int32_t finite_nucleus;        /* 0 = point nucleus, 1 = Visscher-Dyall Gaussian erf(sqrt(zeta) r)/r */
    int32_t clamped_bo;            /* 1 = clamped nuclei, 0 = CM-frame effective charges + reduced mass */
    int32_t m_max;                 /* <= 0 -> 1 when transverse fields/B nonzero, else 0 */
    int32_t n_xi;                  /* 0 uses 8 */
    int32_t n_eta;                 /* 0 uses 5 */
    double  zeta_scale;            /* <= 0 scales the exponent with internuclear distance and charges */
    double  e_field_au[3];
    double  b_field_au[3];
    double  gauge_origin_bohr[3];
} aim_eto_dm_config;

typedef struct aim_eto_dm_result {
    double  c_used_au;
    double  R_bohr;
    double  E_total_ha;            /* electronic energy - c^2 + Z_A Z_B / R (Ha) */
    double  E_elec_ha;
    double  E_recoil_ha;
    double  T_beta_ha;             /* 2 c^2 <chi|chi> (or <T> in c -> inf limit) */
    double  T_D_ha;                /* <E_elec - V> */
    double  dipole_au[3];          /* CM/effective total dipole moment */
    double  orbital_mag_au[3];     /* NaN when the orbital/spin separation is unavailable */
    double  small_fraction;        /* <chi|chi> */
    double  z_bcp_bohr;            /* zero-flux axial BCP position (NaN if Z_B == 0 or transverse F) */
    double  rho_bcp;
    double  N_A;                   /* NaN for an unresolved interatomic surface */
    double  N_B;
    double  N_residual;            /* N_A + N_B - 1 */
    double  mu_A[3];
    double  mu_B[3];
    double  T_beta_A;
    double  T_beta_B;
    double  E_aim_A;
    double  E_aim_B;
    double  E_aim_sum;
    double  E_aim_closure_err;
    double  sigma_iso_A_ppm;        /* current response in ppm, model 1/c² at finite c; physical alpha² in the NR limit */
    double  sigma_A_in_A_ppm;
    double  sigma_A_in_B_ppm;
    double  sigma_iso_B_ppm;
    double  sigma_B_in_A_ppm;
    double  sigma_B_in_B_ppm;
    double  sigma_A_shift_err_ppm; /* Current-integral drift after shifting the magnetic gauge (+7,-5,+10) bohr */
    double  sigma_B_shift_err_ppm;
    double  chi_iso_au;
    double  cusp_slope_ratio_A;     /* Spherical density cusp ratio for the point-charge NR problem, else NaN */
    double  bcp_hessian_eig[3];    /* Spatial eigenvalues of the number density at its axial BCP, NaN if unavailable */
} aim_eto_dm_result;

/* Seven-node Chebyshev comparator, including the fitted equilibrium
 * and fitted clamped values. Keep this caller-allocated layout stable. */
typedef struct aim_eto_vib_result {
    double  R_eq_bohr;
    double  omega_vib_au;
    double  zpe_ha;
    double  E_v0_ha;
    double  alpha_par_bo;
    double  alpha_par_v0;
    double  alpha_perp_bo;
    double  alpha_perp_v0;
    double  sigma_A_bo_ppm;
    double  sigma_A_v0_ppm;
    double  sigma_B_bo_ppm;
    double  sigma_B_v0_ppm;
} aim_eto_vib_result;

typedef struct aim_eto_vib_jets {
    double  R_eq_bohr;               /* Stationary point from analytic dE/dR. */
    double  alpha_par_bo;            /* Axial -E_FF at R_eq from the stationary pencil. */
    double  alpha_par_stark_au;      /* Separate fixed-R axial Stark response at R_eq. */
    double  d2E_dR2_ha_bohr2;        /* Includes the derivative of the 1/R repulsion. */
    double  d3E_dR3_ha_bohr3;        /* Includes the derivative of the 1/R repulsion. */
    double  d2alpha_par_dR2_au_bohr2; /* Axial -E_RRFF at R_eq. */
    int32_t n_xi;                    /* Spatial m=0 basis orders used for the jets. */
    int32_t n_eta;
} aim_eto_vib_jets;

typedef struct aim_stark_closure_report {
    double  R_bohr;
    double  E0_ha;
    double  mu_z0_au;
    double  alpha_par_ff;
    double  alpha_par_sos;
    double  alpha_perp_ff;
    double  alpha_perp_sos;
    double  dN_A_dFz;
    double  dz_bcp_dFz;
    double  alpha_par_ct;
    double  alpha_par_pol;
    double  alpha_par_aim_sum;
    double  alpha_par_closure_err;
    double  alpha_par_origin_shift_err;
    double  c2_par_exact;
    double  c2_perp_exact;
    double  c2_par_bader_negT;
    double  c2_perp_bader_negT;
    double  c2_par_virial_identity;
    double  c2_par_aim_lchem;
    double  c2_perp_aim_lchem;
    double  E_aim_closure_err;
    double  T_elec_ha;
    double  T_nuc_ha;
    double  cusp_slope_ratio;
    /* A one-electron density that a diffuse basis makes change sign far out has zero surfaces. The zero-flux surface
     * between the two atoms ends where it meets one, and the regions beyond are not atoms (CONVENTIONS.md, K3 and
     * Principle 5): their population and responses are reported here and added to the sums of the closure, never
     * assigned to an atom. All are 0 and u_zero_surface is NaN when the density has no zero surface; alpha_par_outer
     * is NaN for a multicomponent density. alpha_par_aim_sum is the sum over the two atoms and the outer regions;
     * alpha_par_ct is the charge transfer between the two atoms, so alpha_par_pol = alpha_par_aim_sum - alpha_par_ct
     * contains alpha_par_outer. */
    double  N_outer;           /* electrons in the regions beyond the zero surfaces */
    double  dN_outer_dFz;      /* their first-order response to F_z */
    double  alpha_par_outer;   /* their share of alpha_par_aim_sum */
    double  u_zero_surface;    /* prolate u where the interatomic surface meets a zero surface, else NaN */
} aim_stark_closure_report;

AIM_API void aim_fci_config_default(aim_fci_config *cfg);
AIM_API void aim_eto_dm_config_default(aim_eto_dm_config *cfg);

/* Lab-frame, field-free multicomponent Hartree-Fock with one or two
 * distinguishable quantum hydrogen isotopes and a closed-shell electronic
 * determinant (also supports a single electron). Remaining nuclei are
 * classical point charges. Lengths in bohr, nuclear masses in electron masses.
 * Dense NEO-HF, NEO-FCI and multielectron FCI currently refuse Dyall v2z when
 * any electronic atomic number exceeds 10. The one-electron ordinary FCI path
 * has no dense ERI tensor and remains available at higher Z. Dyall v2z basis
 * construction admits H through Og, subject to each solver's other limits.
 * The nonrelativistic NEO-HF and tensor-product NEO-FCI routes return
 * AIM_ERR_RANGE when their known AIM-owned dense numeric workspace exceeds
 * 512 MiB. NEO-HF counts the combined ERI, one-body matrices and species
 * sectors; NEO-FCI also counts cross-species tensors and dense CI H/U using
 * retained nuclear ranks. Ordinary multielectron FCI keeps its existing
 * AO/MO integral-transform check. The separate relativistic NEO spinor route
 * is not covered by this NEO workspace estimate. These limits exclude
 * allocator overhead, basis/result objects and private BLAS/LAPACK or integral
 * backend scratch. Custom templates are judged by checked dimensions and
 * retained ranks rather than by atomic number alone. */
typedef struct aim_neo_hf_result {
    double energy_ha;
    double max_density_change;
    int32_t iterations, electron_nao, nuclear_nao;
} aim_neo_hf_result;

/* Nuclear "prot-pb4-d-cart" selects 4s3p2d Cartesian (25 functions).
 * Its current implementation supports electronic s,p shells. */
AIM_API int32_t aim_run_neo_hf(aim_ctx *ctx, int32_t n_atoms, const double *charges,
                               const double *atom_xyz_bohr, int32_t net_charge, int32_t n_quantum,
                               const int32_t *quantum_atoms_0based, const double *quantum_masses_me,
                               const char *electron_basis, const char *proton_basis,
                               aim_neo_hf_result *out);

AIM_API int32_t aim_run_fci(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const aim_fci_config *cfg,
    aim_fci_result *out);

AIM_API void aim_fci_result_free(aim_fci_result *res);

/* Write the four-component state of root `root` of a clamped one-electron Dirac run (enable_relativistic with
 * enable_neo_fci == 0) as an AIM-WFX-3.0 file that `aim run` reads as a four-component state: the Kramers pair of the
 * root (the spinor and its time-reversed partner), the spinor alone occupied (a pure state, so the one electron has no
 * self-interaction in the pair density), the Hamiltonian label 4C-DC, the speed of light and the nuclear charge model
 * of the run. The scalar J^0 handle root_wfn[root] is the density of this same spinor. Returns AIM_ERR_UNSUPPORTED
 * (aim_last_error_detail names why) for a run that kept no spinor state (not relativistic, NEO, or the nonrelativistic
 * limit c >= 1e7, which has no small component). */
AIM_API int32_t aim_fci_write_state_wfx(const aim_fci_result *res, int32_t root, const char *path);

AIM_API int32_t aim_run_eto_dirac_maxwell(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg,
    aim_eto_dm_result *out);

/* Axial m=0 singlet space, field origin at the midpoint. The cusp ratio
 * uses the radial derivative of the spherical mean density divided by -2 Z rho. */
AIM_API int32_t aim_run_eto_2e_fci(
    aim_ctx *ctx,
    double R_bohr,
    double Z_A,
    double Z_B,
    double e_field_z_au,
    int32_t n_xi,
    int32_t n_eta,
    double *E0_ha_out,
    double *cusp_ratio_A_out);

/* Clamped one-electron isotope comparator with a seven-node Chebyshev fit. */
AIM_API int32_t aim_eval_eto_vibrational_isotope(
    aim_ctx *ctx,
    double mass_A_me,
    double mass_B_me,
    double c_au,
    int32_t finite_nucleus,
    aim_eto_vib_result *out);

/* Stationary clamped one-electron ETO derivatives for two unit charges,
 * with point (0) or finite Gaussian (1) nuclear attraction and 1/R repulsion.
 * The simple axial root must have an equilibrium within [1.8,2.2] bohr.
 * Above 128 spatial functions the mixed response returns AIM_ERR_UNSUPPORTED.
 * jets_out is required. A non-NULL comparator_out_opt also requests the
 * separate seven-node fit at its own equilibrium. Only success writes outputs.
 * No spectral fit supplies any jet. Magnetic and transverse R jets are unavailable. */
AIM_API int32_t aim_eval_eto_vibrational_isotope_jets(
    aim_ctx *ctx,
    double mass_A_me,
    double mass_B_me,
    double c_au,
    int32_t finite_nucleus,
    aim_eto_vib_result *comparator_out_opt,
    aim_eto_vib_jets *jets_out);

typedef enum aim_h2p_series_rung_id {
    AIM_H2P_RUNG_KEITH_BADER_ETO   = 0, /* Clamped nonrelativistic electronic ETO */
    AIM_H2P_RUNG_AIM_ETO           = 1, /* Clamped Dirac electronic ETO */
    AIM_H2P_RUNG_AIM_QUANTUM_NR    = 2, /* Two electronic channels and nonrelativistic nuclear radial DVR */
    AIM_H2P_RUNG_AIM_QUANTUM_REL   = 3  /* Dirac electronic channels with nonrelativistic nuclear radial DVR */
} aim_h2p_series_rung_id;

/* Unavailable scalar observables use NaN. A count or rank of -1 means
 * unavailable; read a signature only when its corresponding rank is valid. */
typedef struct aim_h2p_series_rung {
    int32_t rung_id;
    char    label[48];
    int32_t is_joint_manifold;       /* 0 = clamped nuclei, 1 = body-fixed J=0 radial/electronic density */
    char    expectation_definition[96]; /* explicit statement of what expectation value is reported */
    double  E0_ha;
    double  rel_shift_ha;            /* E0(c) - E0(c -> inf) */
    double  nu01_cm1;                /* v=0 -> v=1 fundamental vibrational frequency (NaN in clamped BO) */
    double  abs_err_vs_exp_ha;       /* |E0_ha - E_exp_ha| */
    double  abs_err_vs_exp_cm1;      /* |E0_ha - E_exp_ha| in cm^-1 */
    double  T_elec_ha;
    double  T_nuc_A_ha;
    double  T_nuc_B_ha;
    double  small_comp_elec;
    double  small_comp_nuc;
    double  exp_z_A_bohr;            /* <z_A> in CM frame */
    double  exp_z_B_bohr;            /* <z_B> in CM frame */
    double  exp_R_bohr;              /* <|R_B - R_A|> (equals R_cl in BO; <R>_Psi in joint) */
    double  exp_inv_R_au;            /* <1/|R_B - R_A|> (Jensen inequality: > 1/<R> in quantum) */
    double  exp_ze_rel_bohr;         /* <z_e - 0.5*(z_A + z_B)> midpoint asymmetry in HD+ */
    double  joint_R_star_bohr;       /* collinear joint-density critical point R* (NaN in BO) */
    double  joint_ze_rel_star_bohr;  /* collinear joint-density critical point z_e_rel* */
    int32_t joint_hess_rank;         /* normal joint Hessian rank (4 at non-degenerate 3-body collinear CP) */
    int32_t joint_hess_sig;          /* normal joint Hessian signature (-2 for (-,-,-,+)) */
    double  joint_N_A;               /* joint-manifold regional expectation <chi_{Omega_A^joint} N_e> */
    double  joint_N_B;               /* joint-manifold regional expectation <chi_{Omega_B^joint} N_e> */
    double  joint_delta_N_BA;        /* joint_N_B - joint_N_A */
    double  comp_line_N_A;           /* conditional electronic basin N_A along classical comparator line R_cl */
    double  comp_line_N_B;           /* conditional electronic basin N_B along classical comparator line R_cl */
    double  comp_line_delta_N_BA;    /* comp_line_N_B - comp_line_N_A */
    double  comp_line_z_bcp_bohr;    /* axial zero-flux BCP on classical comparator line */
    double  N_A;                     /* 3D electronic number-density basin population around H */
    double  N_B;                     /* 3D electronic number-density basin population around H or D */
    double  delta_N_BA;              /* N_B - N_A */
    double  z_bcp_bohr;              /* axial 3D space zero-flux BCP coordinate */
    double  mu_z_cm_au;              /* permanent dipole in the body-fixed center-of-mass frame */
    double  cusp_slope_ratio_A;      /* local radial slope on the clamped or conditional electronic slice */
    double  alpha_par_au;            /* DVR includes complementary clamped polarizability at three knots */
    double  alpha_perp_au;           /* DVR average of transverse ground-channel clamped response */
    double  stark_c2_exact_par;      /* d^2 E / (2 dF_z^2) = -0.5 alpha_par < 0 */
    double  stark_c2_model_par;      /* independently integrated regional energy curvature when available */
    double  stark_c2_exact_perp;     /* -alpha_perp/2; DVR uses the radial average above */
    double  stark_c2_model_perp;
    double  origin_shift_10bohr_err; /* |alpha_par(shifted +10 bohr) - alpha_par(0)| */
    double  lchem_energy_closure_err; /* maximum axial |E_A+E_B-E| over zero and ±F, Ha */
    double  nmr_sigma_A_ppm;         /* total shielding at site A, NaN on the DVR rungs */
    double  nmr_sigma_B_ppm;         /* total shielding at site B, NaN on the DVR rungs */
    int32_t space_cp_nbrc[4];        /* 3D spatial critical point counts {n, b, r, c} */
    int32_t spacetime_stationary_rank4; /* 4D spacetime rank on stationary eigenstate worldline (= 3) */
    int32_t spacetime_event_rank4;   /* 4D spacetime rank at driven/coherent event (= 4) */
    int32_t spacetime_event_sig4;    /* 4D spacetime signature at event (= -2: (-,-,-,+)) */
    double  spacetime_event_txyz[4]; /* (t, x, y, z) coordinates of 4D spacetime event */
    double  kinetic_c2_par;          /* axial field curvature coefficient of T_beta */
    /* Coherent number density of normalized |0> + 0.1 exp(-i gap t)|1>;
     * g/u electronic states for clamped nuclei, v=0,1 for radial DVR.
     * Coordinates (t in atomic units, xyz in bohr) are body-fixed and
     * relative to the nuclear midpoint; the nuclear radius is traced out.
     * Counts describe isolated axial CPs with rho > 1e-8 a0^-3. */
    double  spacetime_gap_ha;
    double  nmr_sigma_clamped_A_ppm; /* clamped electronic shielding, averaged over R on DVR rungs */
    double  nmr_sigma_clamped_B_ppm;
    double  nmr_sigma_dia_A_ppm;     /* atom-centered leading Pauli diamagnetic term, joint <1/r_eA> */
    double  nmr_sigma_dia_B_ppm;
    double  matrix_energy_closure_err_ha; /* max field-free and ±F projected Rayleigh residual (Ha), DVR */
    double  regional_c2_par[2];      /* F_z^2 coefficients of the separate regional energies, in atomic units */
} aim_h2p_series_rung;

typedef struct aim_h2p_series_report {
    int32_t is_hd_plus;              /* 0 = H2+, 1 = HD+ */
    double  R_bohr;
    double  classical_R_bohr;        /* registered classical comparator line separation */
    double  classical_nuclei_z_bohr[2]; /* {-0.5*R_cl, +0.5*R_cl} comparator nuclei positions */
    double  E_exp_ha;                /* threshold-derived energy: -D0 - ionization energy of the neutral fragment */
    double  D0_exp_cm1;              /* published spectroscopic dissociation energy D0 (cm^-1) */
    double  R_exp_bohr;              /* variational three-body reference <R> at v=N=0 (bohr) */
    double  nu01_exp_cm1;            /* published experimental v=0 -> v=1 fundamental (cm^-1) */
    double  gto_neo_fci_nr_E0_ha;    /* lab-pinned GTO NR NEO-FCI benchmark (for openLOWDIN/ChronusQ parity) */
    double  gto_neo_fci_4c_E0_ha;    /* field-free Dirac-Coulomb-Gaunt; distinguishable quantum nuclear sites */
    aim_h2p_series_rung rungs[4];
    /* Independent spin-averaged three-body Pauli benchmark, through order
     * alpha^2 with finite masses. Its variational scalar J=0 ground state
     * and J=1 magnetic response use the same radial and prolate basis sizes. */
    double  sigma_pauli_ppm[2];        /* isotropic nuclear shieldings, H and H/D */
    double  sigma_pauli_electron_ppm;  /* 10^6 (1 - |g_bound|/2) at this order */
    double  sigma_pauli_ground_energy_ha;
    int32_t sigma_pauli_modes_radial;  /* sine modes in the internuclear separation */
    int32_t sigma_pauli_nxi;           /* electronic prolate radial functions */
    int32_t sigma_pauli_neta;          /* electronic prolate angular functions */
} aim_h2p_series_report;

/* Diatomic aligned along z. Evaluates exact analytic response and closures at
 * F = 0 via Rayleigh-Schrodinger perturbation theory. Regional properties
 * unavailable for a model are NaN. */
AIM_API int32_t aim_eval_stark_closure(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const char *basis_name,
    int32_t clamped_bo,
    int32_t enable_neo_fci,
    aim_stark_closure_report *out);

/* Zero R requests the default 2 bohr. A positive comparator radius must lie
 * inside the radial DVR knot interval. Analytic perturbation response is used
 * across all four rungs without finite-difference field steps. */
AIM_API int32_t aim_eval_h2p_hd_series(
    aim_ctx *ctx,
    int32_t is_hd_plus,
    double R_bohr,
    const char *e_basis_name,
    const char *neo_basis_name,
    aim_h2p_series_report *out);

/* Constants set of the H2+/HD+ precision benchmark. CODATA2018 is the default: the set of the literature tables
 * (Korobov et al.) whose frequencies are the benchmark's references, so the comparison with them is meaningful;
 * CODATA2014 is the set of the earlier tables. CODATA2022 is aim's own set (aim/constants.h): no published reference
 * frequency exists for it, so nu01_nr_ref_mhz, nu01_korobov_ref_mhz and nu01_diff_korobov_mhz are NaN there. The
 * command line prints the shift of the fundamental frequency from the set in use to CODATA2022 on a line of its own. */
typedef enum aim_ion_constants_preset {
    AIM_ION_CONSTANTS_CODATA2018 = 0,
    AIM_ION_CONSTANTS_CODATA2014 = 1,
    AIM_ION_CONSTANTS_CODATA2022 = 2
} aim_ion_constants_preset;

typedef struct aim_ion_precision_config {
    int32_t constants_preset;
    int32_t is_hd_plus;
    int32_t nr_grid;
    int32_t np_u;
    int32_t np_th;
    int32_t n_j1_cusp;
    int32_t n_quad_bethe;
    int32_t include_deuteron_pol;
    double ias_tol;
    double bethe_lambda1_au;
    double bethe_lambda2_au;
    double araki_rho1_au;
    double araki_rho2_au;
} aim_ion_precision_config;

typedef struct aim_ion_operator_closure {
    double total;
    double omega[2];
    double raw_sum;
    double residual;
    double geom_omega[2];
} aim_ion_operator_closure;

typedef struct aim_ion_level_report {
    int32_t v_vib;
    double energy_nr_au;
    double energy_nr_coarse_au;
    double energy_nr_diff_au;
    double electron_norm_omega[2];
    double electron_norm_sum;
    double electron_norm_geom[2];
    double t_e_g_au;
    double t_e_k_au;
    double t_e_l_au;
    double t_a_g_au;
    double t_a_k_au;
    double t_a_l_au;
    double t_b_g_au;
    double t_b_k_au;
    double t_b_l_au;
    aim_ion_operator_closure t_e;
    aim_ion_operator_closure t_a;
    aim_ion_operator_closure t_b;
    aim_ion_operator_closure t_total;
    aim_ion_operator_closure v_ea;
    aim_ion_operator_closure v_eb;
    aim_ion_operator_closure v_ab;
    aim_ion_operator_closure v_total;
    double dilation_flux_g_omega[2];
    double dilation_flux_k_omega[2];
    double dilation_flux_l_omega[2];
    double dilation_flux_l_surface;
    double virial_2t_plus_v_au;
    double virial_abs_residual_au;
    double r_joint_au;
    double inv_r_joint_au;
    double jensen_gap_au;
    aim_ion_operator_closure delta_ea;
    aim_ion_operator_closure delta_eb;
    double delta_ea_drachman;
    double delta_eb_drachman;
    double delta_ea_drachman_diff;
    double delta_eb_drachman_diff;
    aim_ion_operator_closure pe4;
    double pe4_drachman;
    double pe4_drachman_diff;
    aim_ion_operator_closure pa4;
    aim_ion_operator_closure pb4;
    aim_ion_operator_closure r_ae;
    aim_ion_operator_closure r_be;
    aim_ion_operator_closure r_ab;
    double bp_kin_omega[2];
    double bp_darwin_p_omega[2];
    double bp_darwin_p_total_au;
    double bp_orbit_orbit_omega[2];
    double bp_recoil_total_au;
    double fns_a_au;
    double fns_b_au;
    double fns_deut_pol_au;
    double fns_total_au;
    double e_alpha2_total_au;
    double e_alpha2_neg_cm1;
    double e_4c_match_supplement_au;
    double bethe_lnk0_3body;
    double bethe_lnk0_fixed_control;
    double bethe_dv_au;
    double bethe_j2_au;
    double bethe_dv_ratio_diff;
    double bethe_low_int_au;
    double bethe_med_int_au;
    double bethe_tail_int_au;
    double bethe_chi_pair[2][2];
    double bethe_chi_pair_sum;
    double bethe_chi_pair_residual;
    double bethe_lnk0_lambda1;
    double bethe_lnk0_lambda2;
    double bethe_cutoff_match_diff;
    double araki_q_ea_ibp;
    double araki_q_eb_ibp;
    double araki_q_ea_ball1;
    double araki_q_eb_ball1;
    double araki_q_ea_ball2;
    double araki_q_eb_ball2;
    double araki_ball_regulator_diff;
    double araki_q_ab;
    double e_alpha3_se_vp_au;
    double e_alpha3_recoil_au;
    double e_alpha3_fns_au;
    double e_alpha3_total_au;
    double e_alpha3_neg_cm1;
    double e_alpha4_au;
    double e_alpha5_au;
    double e_alpha6_au;
    double e_4plus_high_au;
    double e_total_qed_au;
    double topo_3d_spatial_z0;
    double topo_4d_worldline_r_bohr;
    double topo_4d_worldline_gap;
    double topo_comp_clamped_e_au;
    double topo_comp_r_cl_bohr;
} aim_ion_level_report;

typedef struct aim_ion_precision_report {
    int32_t constants_preset;
    int32_t is_hd_plus;
    double m_a_au;
    double m_b_au;
    double alpha_inv;
    double rydberg_mhz;
    double ha_to_mhz;
    double ha_to_cm1;
    double ias_max_flux_residual;
    aim_ion_level_report levels[2];
    double nu01_nr_mhz;
    double nu01_nr_coarse_mhz;
    double nu01_nr_ref_mhz;
    double nu01_alpha2_mhz;
    double nu01_alpha2_fns_mhz;
    double nu01_alpha2_total_mhz;
    double nu01_alpha3_se_vp_mhz;
    double nu01_alpha3_recoil_mhz;
    double nu01_alpha3_bethe_fixed_ctrl_mhz;
    double nu01_alpha4_mhz;
    double nu01_alpha5_mhz;
    double nu01_alpha6_mhz;
    double nu01_total_mhz;
    double nu01_korobov_ref_mhz;
    double nu01_exp_ref_mhz;
    double nu01_diff_korobov_mhz;
    double nu01_diff_exp_mhz;
} aim_ion_precision_report;

AIM_API void aim_ion_precision_config_default(
    aim_ion_precision_config *cfg,
    int32_t is_hd_plus);

AIM_API int32_t aim_eval_ion_precision_benchmark(
    aim_ctx *ctx,
    const aim_ion_precision_config *cfg,
    aim_ion_precision_report *out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_FCI_H */
