/*
 * aim/ga_lchem.h — G_{4,4,0} Schwinger-Bader algebra, sector plugins, 15-rung L_chem & MC-AIM
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GA_LCHEM_H
#define AIM_GA_LCHEM_H

#include "aim/basin.h"

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 10. G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Core, Dyadic <-> Witt
 *     Isomorphism, Auto-Telescoping Compton Horizon, & Sector Plugins
 * ------------------------------------------------------------------------- */
#define AIM_GA44_DIM       256
#define AIM_PLUGIN_ABI_V1  1u

/* Explicitly tagged 2-body XC / cumulant tiers (CONVENTIONS.md Section 6, Principle 5) */
enum aim_xc_tier {
    AIM_XC_NONE          = 0, /* Hartree only / 1e exact */
    AIM_XC_EXACT_2RDM    = 1, /* Exact inactive + active 2-RDM cumulant (KS/KR-SA-GASSCF, FCI) */
    AIM_XC_LOWRANK_MODES = 2, /* Low-rank Cholesky / DF / natural-geminal modes + honest residual */
    AIM_XC_KS_DFT        = 3, /* Semilocal/hybrid Kohn-Sham DFT adapter (never conflated with 2-RDM) */
    AIM_XC_HF_EXCHANGE   = 4, /* Single-determinant RHF/ROHF/UHF Fock exchange cumulant */
    AIM_XC_UNAVAILABLE   = 5  /* The data do not determine the pair density: BIE requests return AIM_ERR_UNSUPPORTED */
};

/* Auto-telescoping Schwinger-Bader horizon selector (lambda_C = 0 on L_BO; 1/c on L_chem) */
enum aim_horizon_mode {
    AIM_HORIZON_AUTO    = 0,
    AIM_HORIZON_SHARP   = 1, /* Heaviside zero-flux basin (lambda_C = 0) */
    AIM_HORIZON_COMPTON = 2  /* Furry Compton POVM + Erf-Maxwell (lambda_C = 1/c) */
};

/* Sector plugin capability flags */
enum aim_plugin_caps {
    AIM_PCAP_WITT_1RDM      = (1u << 0),
    AIM_PCAP_EXACT_2RDM     = (1u << 1),
    AIM_PCAP_LOWRANK_MODES  = (1u << 2),
    AIM_PCAP_KS_DFT         = (1u << 3),
    AIM_PCAP_RELATIVISTIC   = (1u << 4),
    AIM_PCAP_NONBO_WEYL     = (1u << 5),
    AIM_PCAP_PERIODIC_BLOCH = (1u << 6)
};

/* Fixed 256-blade West-Coast G_{4,4,0} multivector (+1,-1,-1,-1, +1,-1, +1,+1):
 * bitmask b in 0..255 represents canonical ordered wedge product of g_0 .. g_7. */
typedef struct aim_mv44 {
    double c[AIM_GA44_DIM];
} aim_mv44;

typedef struct aim_plugin_dso aim_plugin_dso;

/* Polynomial-scaling osp(2 M_F | 2 M_B) -> G_{4,4,0} sector plugin vtable */
typedef struct aim_sector_plugin {
    uint32_t    abi_version;        /* AIM_PLUGIN_ABI_V1 */
    const char *name;               /* e.g. "dirac_4c_krgas", "pyscf_manybody", "cp2k_quickstep" */
    int32_t     m_fermi;            /* M_F fermionic Witt pairs in G_{M_F, M_F, 0} */
    int32_t     m_bose;             /* M_B bosonic Weyl pairs in W_{M_B, M_B} */
    int32_t     xc_tier;            /* enum aim_xc_tier */
    int32_t     horizon_mode;       /* enum aim_horizon_mode */
    uint32_t    capabilities;       /* bitwise OR of enum aim_plugin_caps */
    double      xc_trunc_residual;  /* raw unforced cumulant trace residual for LOWRANK_MODES */
    void       *provider_ctx;

    /* Project osp(2 M_F | 2 M_B) state into a aim_wfn* handle (1-RDM + tagged cumulant + <EDF>) */
    int32_t   (*build_wfn)(void *pctx, aim_ctx *ctx, aim_wfn **wfn_out);

    /* Optional provider-supplied body-frame scalar/current jet. Its field definition and status
     * belong to the provider; this callback alone does not define an all-particle MC-AIM Gamma
     * or connect the field to AIM critical-point/basin analysis. */
    int32_t   (*eval_osmotic_ga44)(
        void *pctx,
        aim_int n_pts,
        const double *xyz_pts,
        double *gamma_osm_out,
        double *grad_gamma_out,
        aim_mv44 *mv_current_out);

    /* Optional symplectic Weyl W_{M_B, M_B} bosonic nuclear/phonon/cavity moments {occ, <q>, <p>} */
    int32_t   (*fetch_weyl_moments)(void *pctx, int32_t *n_modes_out, double *moments_out3);

    void      (*destroy)(void *pctx);
} aim_sector_plugin;

typedef int32_t (*aim_plugin_init_fn)(aim_sector_plugin *out_plugin);

/* West-Coast G_{4,4,0} multivector algebra (+1,-1,-1,-1, +1,-1, +1,+1) */
AIM_API int32_t aim_ga44_metric_sig(int32_t *sig_out8);
AIM_API void    aim_mv44_zero(aim_mv44 *out);
AIM_API void    aim_mv44_scalar(double s, aim_mv44 *out);
AIM_API int32_t aim_mv44_blade(uint32_t mask, double coeff, aim_mv44 *out);
AIM_API int32_t aim_mv44_gp(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_wedge(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_lcontract(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_reverse(const aim_mv44 *A, aim_mv44 *out);
AIM_API int32_t aim_mv44_commutator(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);

/* Conformal G_{1,1,0} null Witt pair (e_o, e_inf) & Bader virial bivector D_vir = e_o ^ e_inf */
AIM_API int32_t aim_mv44_null_conformal(
    aim_mv44 *eo_out,
    aim_mv44 *einf_out,
    aim_mv44 *dvir_out);

/* Bijective Isomorphism: 3x3 Gibbs Dyadic M[9] <-> G_{3,3,0}^+ Grade-2 Witt Bivector B_M in G_{4,4,0}
 *   B_M = 0.5 * sum_{i,j=1}^3 M_{ij} (w_i ^ w^j),  [B_A, B_B] == B_{[A, B]},  Tr(M) recovered exactly. */
AIM_API int32_t aim_dyadic3x3_to_witt44(const double *M9, aim_mv44 *B_out);
AIM_API int32_t aim_witt44_to_dyadic3x3(const aim_mv44 *B_in, double *M9_out, double *trace_out);

/* Faraday bivector F = E + c I_4 B and Maxwell observables from -F v F/(8 pi).
 * T_dyadic9_out is the row-major traction stress sigma_ij. With metric (+---)
 * and x^0 = c t, the outward field momentum flux is T_EM^ij = -sigma_ij. */
AIM_API int32_t aim_maxwell_faraday_stress44(
    const double *E3,
    const double *B3,
    double c_au,
    aim_mv44 *F_out,
    double *lagrangian_em_out,
    double *energy_dens_out,
    double *poynting3_out,
    double *T_dyadic9_out);

/* Origin-covariant charged-basin dipole D_A = d_raw + Q_A e_o under rotor T_{-Y0} = 1 + 0.5 Y0 ^ e_inf */
AIM_API int32_t aim_covariant_dipole44(
    const double *d_raw3,
    double Q_net,
    const double *shift_Y3,
    aim_mv44 *D_orig_out,
    aim_mv44 *D_shifted_out,
    double *d_shifted3_out);

/* Madelung-Takabayasi-Hestenes 4c polar spinor decomposition in G_{1,3,0}^+ (zero _Complex):
 * returns the electron-sector density Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 >= 0. It may vanish
 * at nodes and is not the mass-weighted all-particle MC-AIM field. */
AIM_API int32_t aim_dirac_polar_mth(
    const double *spinor_even8,
    double *gamma_osm_out,
    double *sigma_bar_out,
    double *omega_ps_out,
    double *rho0_out,
    double *beta_yt_out,
    double *current4_out,
    double *rotor_even8_out);

/* Auto-telescoping Compton Erf-Maxwell kernel & Furry POVM skin (lambda_C = 0 -> sharp L_BO Bader) */
AIM_API double  aim_resolve_horizon_lambda_c(int32_t horizon_mode, uint32_t plugin_caps, double c_au);
AIM_API int32_t aim_compton_erf_coulomb(double r, double lambda_c, double *phi_out, double *e_rad_out);
AIM_API double  aim_compton_povm_weight(double s_signed, double mean_curv_H, double lambda_c);

/* Tagged XC metadata & dual static/DSO sector-plugin loaders (dlopen / LoadLibraryA) */
AIM_API int32_t aim_wfn_set_xc_metadata(aim_wfn *wfn, int32_t xc_tier, double trunc_residual, double lambda_c);
AIM_API int32_t aim_wfn_xc_info(const aim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out);
AIM_API aim_wfn *aim_wfn_from_sector_plugin(aim_ctx *ctx, const aim_sector_plugin *plugin, int32_t *status_out);
AIM_API aim_plugin_dso *aim_plugin_load_dso(const char *dso_path, const char *init_symbol, aim_sector_plugin *plugin_out, int32_t *status_out);
AIM_API void    aim_plugin_unload_dso(aim_plugin_dso *dso, aim_sector_plugin *plugin_inout);

/* -------------------------------------------------------------------------
 * 10. 15-Rung L_chem Model for H2+ & HD+
 * ------------------------------------------------------------------------- */
enum aim_lchem_rung_flags {
    AIM_LCHEM_BO_ONLY     = 0u,
    AIM_LCHEM_E_PAR       = (1u << 0),
    AIM_LCHEM_E_PERP      = (1u << 1),
    AIM_LCHEM_B_STATIC    = (1u << 2),
    AIM_LCHEM_E_OMEGA     = (1u << 3),
    AIM_LCHEM_MASS_DBOC   = (1u << 4),
    AIM_LCHEM_NUCLEI_3B   = (1u << 5),
    AIM_LCHEM_FINITE_SIZE = (1u << 6),
    AIM_LCHEM_DIRAC       = (1u << 7),
    AIM_LCHEM_DIRAC_B     = (1u << 8),
    AIM_LCHEM_MOMENTS     = (1u << 9),
    AIM_LCHEM_ROT_MAG     = (1u << 10),
    AIM_LCHEM_DIRAC_NUC   = (1u << 11),
    AIM_LCHEM_MIXED_OPT   = (1u << 12),
    AIM_LCHEM_CAVITY      = (1u << 13),
    AIM_LCHEM_QED_LAMB    = (1u << 14),
    AIM_LCHEM_ALL_MAX     = 0x7FFFu
};

typedef struct aim_h2p_lchem_params {
    int32_t  is_hd_plus;     /* 0 = H2+, 1 = HD+ */
    uint32_t rung_flags;     /* bitmask of enum aim_lchem_rung_flags */
    int32_t  J_rot;          /* rotational angular momentum J >= 0 */
    double   R_bohr;         /* internuclear distance R > 0.15; QED flag requires R <= 7 bohr */
    double   F_z_au;         /* static axial electric field */
    double   F_x_au;         /* static transverse electric field */
    double   B_z_au;         /* static axial magnetic induction */
    double   omega_au;       /* optical driving frequency */
    double   gamma_damp_au;  /* resonant Lorentzian damping */
    double   lambda_cav_au;  /* Pauli-Fierz cavity coupling strength */
    double   omega_cav_au;   /* quantized cavity mode frequency */
    double   c_au;           /* speed of light (<= 0 uses AIM_C_AU) */
} aim_h2p_lchem_params;

typedef struct aim_h2p_lchem_result {
    double E_BO;
    double alpha_par;
    double alpha_perp;
    double E_DBOC;
    double E_nonBO_shift;
    double N_atom1;
    double N_atom2;
    double z_bcp;
    double rho_bcp;
    double lap_bcp;
    double E_fns;
    double E_Dirac_shift;
    double E_recoil_rel;
    double E_QED_tot; /* fixed-nucleus electronic O(alpha^3) Bethe-log radiative contact term only */
    double E_cavity_PF;
    double E_total_max;
    double E_BIE_atom1;
    double E_BIE_atom2;
    double re_alpha_w;
    double im_alpha_w;
    double beta_zzz;
    double alpha_prime_xy;
    double delta_g_par_ppm;
    double delta_g_perp_ppm;
    double bF_1_MHz;
    double bF_2_MHz;
    double NQCC_D_kHz;
    double g_rot;
    double n_photon;
    double g_super_norm;
} aim_h2p_lchem_result;

/* Sign convention of this model: a positive F_z (F_x) draws the electron toward +z (+x), toward atom 2.
 * Populations: the zero-flux surface of the first-order density is followed from the bond critical point and
 * both atoms are integrated independently; N_atom1 + N_atom2 - 1 is not forced.
 * NaN marks what the model cannot supply:
 *  - E_DBOC (MASS_DBOC or NUCLEI_3B): not computed; hence E_total_max;
 *  - HD+ with NUCLEI_3B: the finite-mass g/u asymmetry, hence every quantity that depends on the density;
 *  - F_x and F_z both nonzero: the surface is not one of revolution, so no populations;
 *  - F_x nonzero: no bond-critical-point values;
 *  - an F_z so strong (or R so large) that the first-order density has no bond critical point or no surface
 *    reaching the density tail: no BCP, populations or atomic energies;
 *  - E_BIE_atom1/2: whenever a requested term has no basin partition (transverse field, B^2 diamagnetic,
 *    DBOC, mass-velocity, recoil, rotation, cavity). Otherwise they are the one-electron BIE energies plus
 *    each nucleus' contact terms, and their sum is not forced onto E_total_max.
 * The B-field g-shift anisotropy (DIRAC_B), the rotational g factor (ROT_MAG) and the recoil expression
 * (DIRAC_NUC) contain coefficients with no cited derivation; aim_h2p_lchem_diag.empirical_flags marks them. */
typedef struct aim_h2p_lchem_diag {
    double   N_residual;        /* N_atom1 + N_atom2 - 1, as computed */
    double   N_error_estimate;  /* embedded error estimate of the surface-direction quadrature */
    double   E_el_atom1;        /* one-electron BIE energy of the density (NaN if F_x != 0) */
    double   E_el_atom2;
    double   E_el_residual;     /* E_el_atom1 + E_el_atom2 - (E_BO - alpha_par F_z^2 / 2); O(F_z^4) */
    double   E_BIE_residual;    /* E_BIE_atom1 + E_BIE_atom2 - E_total_max */
    double   surface_eta_end;   /* eta of the surface at large xi */
    double   surface_xi_frozen; /* beyond this xi (negligible density) eta is held constant */
    uint32_t unsupported_flags; /* requested rungs with outputs returned as NaN */
    uint32_t empirical_flags;   /* requested rungs whose values contain uncited coefficients */
} aim_h2p_lchem_diag;

AIM_API int32_t aim_h2p_lchem_max_diag(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res,
    aim_h2p_lchem_diag *diag_out /* may be NULL */);

/* diag_flat10: the members of aim_h2p_lchem_diag in order */
AIM_API int32_t aim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *model_params9,
    double *diag_flat10);

AIM_API int32_t aim_h2p_lchem_max(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res);

AIM_API int32_t aim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *model_params9,
    double *result_flat30);

/* =========================================================================
 * Multicomponent Non-Born-Oppenheimer (MC-AIM) Prototype (<Non-BO Quantum Species>)
 * =========================================================================
 * Implements Gamma_MC(r) = sum_s (m_e / m_s) rho_s^(1)(r) >= 0 (the Gamma density and its inverse-mass weights are those of
 * the multicomponent theory of Goli and Shahbazian) with explicit species
 * metadata, exchange statistics, mass factors, input RDM normalization, and per-species
 * kinetic/basin results kept strictly distinct from aim_atom_result. Densities are used as
 * supplied. Borrowed electronic wavefunctions retain their orbital occupations in either convention.
 * Note: "gamma_MC" carries AIM_TIER_RED (best-case GREEN) in the First Principles
 * selector registry (aim_selector_find("gamma_MC")), reported on every result.
 */
#define AIM_MC_MAX_SPECIES 16

enum aim_mc_stats {
    AIM_MC_FERMION         = 1,
    AIM_MC_BOSON           = 2,
    AIM_MC_DISTINGUISHABLE = 3
};

enum aim_mc_rdm_norm {
    AIM_MC_NORM_PARTICLE_COUNTING = 1,
    AIM_MC_NORM_UNIT              = 2
};

/* What the electron slot of a state holds. It decides which field the state partitions:
 *   RHO          the nonrelativistic (or Levy-Leblond) number density: the field is Gamma_MC = sum_s (m_e/m_s) rho_s;
 *   J0           J_e^0 = psi^dagger psi of the Dirac picture, large and small components: the field is
 *                Gamma_MC^rel = sum_s (m_e/m_s) J_s^0, which with nonrelativistic quantum nuclei is
 *                J_e^0 + sum_s (m_e/m_s) rho_s, reduces to J_e^0 for one species and to Gamma_MC for c -> infinity;
 *   2C_PICTURE   the density of an effective two-component picture (X2C): not J^0, never labelled gamma_mc_rel;
 *   UNSPECIFIED  a callback source whose picture the caller did not declare (aim_mc_state_set_electron_field).
 * Gamma_MC^rel puts J_s^0 in the place of rho_s of the Gamma density of Goli and Shahbazian. It was adopted on 2026-12-23 and
 * carries the registry status of gamma_MC (aim_selector_find("gamma_mc_rel"): RED, verdict open): a basin result of it is a
 * diagnostic. */
enum aim_mc_electron_field {
    AIM_MC_ELECTRON_FIELD_UNSPECIFIED = 0,
    AIM_MC_ELECTRON_FIELD_RHO         = 1,
    AIM_MC_ELECTRON_FIELD_J0          = 2,
    AIM_MC_ELECTRON_FIELD_2C_PICTURE  = 3
};

typedef struct aim_mc_state aim_mc_state;

typedef struct aim_mc_state_info {
    char    coordinate_frame[64];
    int32_t rdm_norm;             /* enum aim_mc_rdm_norm */
    int32_t selector_tier;        /* AIM_TIER_RED from aim_selector_find("gamma_MC") */
    int32_t has_electrons;
    int32_t n_quantum_species;    /* non-electronic quantum species count */
    int32_t total_species;        /* (has_electrons ? 1 : 0) + n_quantum_species */
    double  n_electrons;
    double  tr_gamma_mc;          /* analytic sum_s (m_e / m_s) tr_s */
    int32_t electron_field;       /* enum aim_mc_electron_field */
    char    field_label[32];      /* the field the state partitions: "gamma_mc_rel", "gamma_mc_2c_picture" or "gamma_mc" */
} aim_mc_state_info;

typedef struct aim_mc_species_info {
    char    symbol[32];
    double  mass_me;              /* M_s / m_e > 0 */
    double  charge;               /* Z_s */
    double  spin;                 /* I_s >= 0 */
    int32_t statistics;           /* enum aim_mc_stats */
    int32_t is_callback;          /* 1 when supplied via aim_density_source callback, 0 for GTO */
    int32_t n_prims;
    int32_t n_orb;
    double  n_particles;
    double  tr_rdm1;              /* GTO overlap trace, or declared callback trace (N_s for counting, 1 for a populated unit-normalized species) */
    int32_t has_ea_2rdm;
    int32_t ea_n_e_orb;
    int32_t ea_n_sp_orb;
    double  tr_ea_2rdm;           /* analytic trace when electron-species pair 2-RDM is attached */
} aim_mc_species_info;

typedef struct aim_mc_species_basin {
    char    symbol[32];
    double  mass_weight;          /* m_e / m_s */
    double  N_s;                  /* raw int_{Omega} rho_s^(1)(r) d^3r (never rescaled) */
    double  Gamma_N_s;            /* (m_e / m_s) * N_s contribution to Gamma_N */
    double  G_s;                  /* int_{Omega} G_s(r) d^3r (NAN if no kinetic callback) */
    double  K_s;                  /* int_{Omega} K_s(r) d^3r (NAN if no kinetic callback) */
    double  L_s;                  /* K_s - G_s = -(1/(4 m_s)) int_{Omega} Delta rho_s^(1) d^3r */
} aim_mc_species_basin;

typedef struct aim_mc_basin_result {
    int32_t attractor_index;
    int32_t atom_index;
    int32_t converged;
    int32_t selector_tier;        /* AIM_TIER_RED */
    double  attractor_xyz[3];
    double  Gamma_N;              /* raw int_{Omega} Gamma_MC(r) d^3r */
    double  volume;               /* int_{Omega, rho>=cutoff} d^3r */
    double  G_mc;                 /* sum_s G_s */
    double  K_mc;                 /* sum_s K_s */
    double  L_mc;                 /* K_mc - G_mc */
    double  component_sum_N_diff; /* (sum_s Gamma_N_s) - Gamma_N; independent cubatures leave a finite tolerance-level residual */
    /* AIM_MC_DIAG_SMALL_COMPONENT_FLUX, four-component electrons only (NaN when not requested). rho_S = psi_S^dagger psi_S is the
     * density of the small components, J^0 = psi^dagger psi = rho_L + rho_S the selector density, and psibar psi = rho_L - rho_S
     * the scalar density, which is never a selector. The amplitude boundary term of the second-order Dirac action, on a surface
     * with outward normal n, is -(eps/2) sum_s m_s^-1 d_n(psibar psi)_s. On the zero-flux surface of Gamma_MC^rel = sum_s
     * (m_e/m_s) J_s^0, where sum_s m_s^-1 d_n J^0_s vanishes and J^0 = psibar psi + 2 rho_S, it equals
     * +eps sum_s m_s^-1 d_n rho_S,s: the boundary term that the zero-flux surface of the J^0 selector leaves in the
     * second-order representative, a property of that representative and not of K3 (it is absent for the slice representative
     * L_J that K3 names; CONVENTIONS.md section 6 item 6). It is reported, never
     * subtracted from the field and never rescaled. The nonrelativistic nuclei have rho_S = 0, so only the electron term
     * m_e^-1 d_n rho_S,e remains. Atomic units; the three numbers below are the eps = 1 moment over the whole closed boundary
     * of a basin, computed through the divergence theorem on the sampled basin. */
    double  small_component_N;             /* int_Omega rho_S d^3r: the small-component population of the basin */
    double  small_component_boundary_flux; /* oint_{dOmega} sum_s m_s^-1 d_n rho_S,s dS = int_Omega sum_s m_s^-1 Laplacian rho_S,s d^3r.
                                              A basin with several interatomic surfaces is not decomposed over them, and a defect
                                              that changes sign on a surface can integrate to zero while it does not vanish */
    double  total_field_boundary_flux;     /* oint_{dOmega} d_n Gamma dS = int_Omega Laplacian Gamma d^3r, zero for an exact
                                              zero-flux basin: a control of the partition of the whole field. It carries the cubature
                                              floor of the Laplacian of the whole field (about 1e-7 per basin for two electrons, the
                                              same for a Levy-Leblond state), which is not the error of the two numbers above, whose
                                              integrands are smaller by about N_S / N_e */
    int32_t n_species;
    aim_mc_species_basin species[AIM_MC_MAX_SPECIES];
} aim_mc_basin_result;

typedef struct aim_mc_report {
    int32_t selector_tier;        /* AIM_TIER_RED (the registry tier of the field named in field_label) */
    int32_t electron_field;       /* enum aim_mc_electron_field */
    char    field_label[32];      /* "gamma_mc_rel", "gamma_mc_2c_picture" or "gamma_mc" */
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t n_species;
    int32_t n_sample_points;
    uint32_t diagnostics;         /* the diagnostics that were computed: AIM_MC_DIAG_* bits */
    double  sum_small_component_N;             /* sum over the basins of small_component_N: the small-component population of the
                                                  state (NaN when not computed) */
    double  sum_small_component_boundary_flux; /* sum over the basins of small_component_boundary_flux: zero in exact arithmetic,
                                                  since each interface enters twice with opposite normals, so its size is the
                                                  quadrature error of the total; misassignment between two basins cancels in it
                                                  (NaN when not computed) */
    double  sum_total_field_boundary_flux;     /* the same sum of total_field_boundary_flux (NaN when not computed) */
    double  sum_Gamma_N;
    double  ref_Gamma_N;
    double  closure_residual_Gamma_N;
    double  sum_N_species[AIM_MC_MAX_SPECIES];
    double  ref_N_species[AIM_MC_MAX_SPECIES];
    double  sum_L_species[AIM_MC_MAX_SPECIES];
    double  sum_L_mc;
    aim_density_basins_report bk_report;
} aim_mc_report;

AIM_API aim_mc_state *aim_mc_state_create(
    const char *coordinate_frame,
    int32_t rdm_norm,
    int32_t *status_out);

/* Parse a .wfx file / memory buffer containing optional electronic orbitals and
 * <Non-BO Quantum Species> ... </Non-BO Quantum Species>. */
AIM_API aim_mc_state *aim_mc_state_load_file(
    const char *wfx_path,
    int32_t *status_out);

AIM_API aim_mc_state *aim_mc_state_load_buffer(
    const char *buf,
    size_t len,
    int32_t *status_out);

AIM_API void aim_mc_state_destroy(aim_mc_state *mc);

/* Attach an external borrowed electronic aim_wfn* (caller keeps ownership and must outlive mc),
 * or an arbitrary density/kinetic callback source (including 4-component aim_wfx_4c_density). */
AIM_API int32_t aim_mc_state_attach_electrons_wfn(
    aim_mc_state *mc,
    const aim_wfn *wfn_borrowed);

AIM_API int32_t aim_mc_state_attach_electrons_source(
    aim_mc_state *mc,
    const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval,
    void *kinetic_user,
    aim_int kinetic_n_scratch,
    double n_electrons);

/* Diagnostics of aim_mc_integrate_basins, off by default because they add a pass over the sample points.
 * AIM_MC_DIAG_SMALL_COMPONENT_FLUX requests small_component_N, small_component_boundary_flux and total_field_boundary_flux
 * of aim_mc_basin_result, for a state whose electron slot is a four-component density with small-component functions. */
#define AIM_MC_DIAG_SMALL_COMPONENT_FLUX 1u

/* Attach the four-component electrons of a loaded state (aim_wfx_4c_density_load_* ): the electron slot then holds
 * J_e^0 = psi^dagger psi, large and small components, with the local Dirac kinetic density when the state has small
 * components. The caller keeps ownership and must keep the density alive as long as mc. The field is J0 for a four-component
 * Hamiltonian (4C-DC, 4C-DCG, 4C-DCB) with small components, and 2C_PICTURE for a state without them.
 * AIM_ERR_UNSUPPORTED when the state is a response density or holds fewer electrons than it declares. */
AIM_API int32_t aim_mc_state_attach_electrons_4c(aim_mc_state *mc, const aim_wfx_4c_density *density);

/* Declare the picture of the electron slot of a callback source or of a wavefunction that holds a density other than the
 * nonrelativistic one (enum aim_mc_electron_field): the relativistic NEO-FCI declares the J^0 marginals of its Dirac
 * spinors this way. AIM_ERR_ARG for a value that is not one of the four, AIM_ERR_UNSUPPORTED when the slot holds a
 * four-component state, which declares its own picture, or no electrons. */
AIM_API int32_t aim_mc_state_set_electron_field(aim_mc_state *mc, int32_t field);

/* Request diagnostics (AIM_MC_DIAG_* bits; 0 clears them) for the following aim_mc_integrate_basins. AIM_ERR_ARG for an
 * unknown bit, AIM_ERR_UNSUPPORTED when AIM_MC_DIAG_SMALL_COMPONENT_FLUX is requested and the electron slot is not a
 * four-component density with small-component functions (a scalar, Levy-Leblond or two-component-picture electron state has no
 * rho_S). Attaching another electron source clears the request. */
AIM_API int32_t aim_mc_state_set_diagnostics(aim_mc_state *mc, uint32_t flags);

/* Drop every quantum species and keep the electron slot: the state then partitions the electron field alone (J_e^0 for
 * four-component electrons, rho_e for a scalar wavefunction). The comparison of that partition with the one of the
 * whole state is the one-species limit of the adopted field. */
AIM_API int32_t aim_mc_state_remove_species(aim_mc_state *mc);

/* Add a quantum nuclear / exotic species in Cartesian GTO basis with natural-orbital (occ, mo_C)
 * OR full primitive-basis symmetric 1-RDM (gamma_prim [n_prims * n_prims]). One of {mo_occ/mo_C, gamma_prim}
 * must be non-NULL; both are NOT supplied simultaneously. */
AIM_API int32_t aim_mc_state_add_species_gto(
    aim_mc_state *mc,
    const char *symbol,
    double mass_me,
    double charge,
    double spin,
    int32_t statistics,
    double n_particles,
    int32_t n_prims,
    const double *center_xyz,     /* [3 * n_prims] */
    const int32_t *prim_type,     /* [n_prims], Keith 1..84 */
    const double *prim_exp,       /* [n_prims], > 0 */
    int32_t n_orb,                /* 0 when using gamma_prim directly */
    const double *mo_occ,         /* [n_orb], nullable */
    const double *mo_C,           /* [n_orb * n_prims], nullable */
    const double *gamma_prim);    /* [n_prims * n_prims], nullable */

/* Add an arbitrary quantum species backed by a user aim_density_source + optional kinetic callback. */
AIM_API int32_t aim_mc_state_add_species_source(
    aim_mc_state *mc,
    const char *symbol,
    double mass_me,
    double charge,
    double spin,
    int32_t statistics,
    double n_particles,
    const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval,
    void *kinetic_user,
    aim_int kinetic_n_scratch);

/* Attach a real mixed electron-species pair tensor in canonical axis order
 * Gamma[i_e, a_s, j_e, b_s], flattened row-major as [i_e, a_s, j_e, b_s].
 * Both species must have explicit, fixed integer particle counts and the state
 * must use PARTICLE_COUNTING normalization. The tensor's orbital axes must be
 * the orthonormal MO order of the attached electronic aim_wfn and the selected
 * GTO species' MO arrays (n_e_orb == wfn orbital count; n_sp_orb == species
 * MO count). Active-space-only axes are not accepted. The setter checks pair
 * Hermiticity, Tr(Gamma) == N_e N_s, and
 * sum_a Gamma[i,a,j,a] == N_s gamma_e[i,j] and
 * sum_i Gamma[i,a,i,b] == N_e gamma_s[a,b]. It returns AIM_ERR_UNSUPPORTED
 * when those basis or normalization conditions cannot be verified.
 * These algebraic checks cannot establish state provenance: callers must bind
 * the pair tensor and both 1-RDMs to the same selected state. The legacy MC
 * record has no explicit state or basis IDs. quantum_species_idx is zero-based
 * among non-electronic quantum species. */
AIM_API int32_t aim_mc_state_set_species_ea_2rdm(
    aim_mc_state *mc,
    int32_t quantum_species_idx,
    int32_t n_e_orb,
    int32_t n_sp_orb,
    const double *gamma_ea);

AIM_API int32_t aim_mc_state_get_info(
    const aim_mc_state *mc,
    aim_mc_state_info *info_out);

AIM_API int32_t aim_mc_state_get_species_info(
    const aim_mc_state *mc,
    int32_t total_species_idx,
    aim_mc_species_info *info_out);

/* Copy an attached mixed pair tensor. With gamma_ea_out == NULL and capacity
 * == 0, query species_info_out (including symbol and dimensions) and
 * *n_values_out. Otherwise capacity must cover the full tensor; short buffers
 * return AIM_ERR_RANGE without copying any tensor elements. The returned data
 * are independent of the MC state. */
AIM_API int32_t aim_mc_state_get_species_ea_2rdm(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    aim_mc_species_info *species_info_out,
    size_t capacity,
    double *gamma_ea_out,
    size_t *n_values_out);

/* Evaluate the mixed particle-counting density rho_es(r_e,r_s) in bohr^-6
 * by contracting the attached real tensor with the electron and species
 * orbital products at their respective Cartesian coordinates in bohr. Its
 * integral is N_e N_s. This density contains no charge or Coulomb factor.
 * The output is left unchanged on error. */
AIM_API int32_t aim_mc_state_eval_species_ea_pair_density(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    const double electron_xyz[3],
    const double species_xyz[3],
    double *pair_density_out);

/* Exact molecular Coulomb expectation <q_e q_s / |r_e-r_s|> (Hartree) for
 * the selected electron/species state. Contracts every ordered element of
 * the verified real mixed tensor Gamma[i_e,a_s,j_e,b_s] once, with q_e=-1
 * and the signed species charge q_s; there is no 1/2 factor for a mixed pair.
 * Requires the complete particle-counting tensor accepted by
 * aim_mc_state_set_species_ea_2rdm, the matching real electron and GTO-species
 * orbital bases, and the caller's assurance that both 1-RDMs and the pair
 * tensor describe the same selected state. The legacy record has no explicit
 * state IDs, so AIM can verify basis dimensions, orthonormality, traces and
 * marginals, but cannot prove producer-side state identity. Unsupported or
 * failed contractions leave energy_out unchanged. */
AIM_API int32_t aim_mc_state_eval_species_ea_coulomb(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    double *energy_out);

/* Expose Gamma_MC = sum_s (m_e/m_s) rho_s^(1) and total mass-weighted kinetic (G_mc, K_mc)
 * as standard thread-safe AIM callbacks for CP search, BK flow, and multipole approx density.
 * The source and the kinetic callback are views of mc, not copies: the user pointer of the source is mc, its center_xyz is
 * the state's own array and its n_scratch is the state's scratch size. A call that changes the state
 * (aim_mc_state_attach_electrons_wfn, aim_mc_state_attach_electrons_source, aim_mc_state_add_species_gto,
 * aim_mc_state_add_species_source) frees that array and builds it again, and may change the scratch size: take the source
 * and the scratch size of the kinetic callback again after such a call, and do not read the old ones. The same holds
 * after aim_mc_state_destroy, which frees the array for good. */
AIM_API int32_t aim_mc_state_as_density_source(
    const aim_mc_state *mc,
    aim_density_source *source_out);

AIM_API int32_t aim_mc_state_as_kinetic_source(
    const aim_mc_state *mc,
    aim_kinetic_eval_fn *eval_out,
    aim_int *n_scratch_out);

/* Evaluate total Gamma_MC jet and per-species breakdown at xyz. Out buffers are nullable;
 * when non-NULL, rho_species_out/G_species_out/K_species_out hold info.total_species doubles. */
AIM_API int32_t aim_mc_state_eval_point(
    const aim_mc_state *mc,
    const double xyz[3],
    double *gamma_mc_out,
    double grad_out[3],
    double hess_out[9],
    double *rho_species_out,
    double *G_species_out,
    double *K_species_out);

/* Integrate zero-flux basins defined by grad Gamma_MC . n = 0 using Biegler-Koenig flow
 * and accumulate every species' raw N_s, G_s, K_s, L_s over the shared Gamma_MC partition. */
AIM_API int32_t aim_mc_integrate_basins(
    aim_ctx *ctx,
    const aim_mc_state *mc,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_mc_basin_result *basins_out,
    aim_mc_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_GA_LCHEM_H */
