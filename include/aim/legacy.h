/*
 * aim/legacy.h — Quarantined Legacy Literature Comparison Wall & Generous Reconciliations
 *
 * Isolates historical regional-virial energy estimates, Oviedo pairwise IQA splits,
 * Shahbazian's multicomponent MC-IQA split, and Keith-Bader origin-dependent
 * response/dipole decompositions strictly behind AIM_ENABLE_LEGACY_LITERATURE and
 * explicit caller opt-in.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_LEGACY_H
#define AIM_LEGACY_H

#include "aim/h5.h"
#include "aim/fci.h"
#include "aim/ga_lchem.h"
#include "aim/observables.h"

#ifdef AIM_ENABLE_LEGACY_LITERATURE

#ifdef __cplusplus
extern "C" {
#endif

enum aim_legacy_wall_bits {
    AIM_LEGACY_WALL_BADER_VIRIAL   = 1,
    AIM_LEGACY_WALL_OVIEDO_IQA     = 2,
    AIM_LEGACY_WALL_KEITH_RESPONSE = 4,
    AIM_LEGACY_WALL_MC_IQA         = 8,
    AIM_LEGACY_WALL_ALL            = 15
};

/* ========================================================================================================================
 * Shahbazian's MC-IQA (S. Shahbazian, arXiv:2611.23159, a preprint of 2026 on the multicomponent theory of atoms in molecules,
 * Section 3.3, Eqs. 13-18): the real-space dissection of the one- and two-particle terms of the nonrelativistic multicomponent Coulomb
 * Hamiltonian over the zero-flux basins of Gamma^(M) = sum_k (m_e / m_k) rho_k, which is AIM's Gamma_MC. The basins are the ones
 * AIM's own multicomponent partition uses (the Biegler-Koenig flow of aim_mc_integrate_basins); no basin is recomputed in a
 * different way. Nothing here is a prediction of AIM; it exists so that the literature scheme can be compared with the basin
 * interaction energies of the same state on the same basins.
 *
 *   E = sum_p E_intra(p) + sum_p sum_{q != p} E_inter(p, q),
 *   E_intra(p) = T(p) + V_ext(p, p) + V_nn(p, p) + V_int^cl(p, p) + V_int^xc(p, p),
 *   E_inter(p, q) = V_elec(p, q) + V_int^xc(p, q),   V_elec = V_ext + V_nn + V_int^cl,
 *
 * with the sector integrals stored directed in sector_V_cl_ha / sector_V_xc_ha (the first component of each sector in basin p,
 * the second in basin q), and inter-component (k != l) contributions symmetrized into pairs[p, q].V_{cl,xc}_inter_component_ha
 * as 0.5 * (M[p, q] + M[q, p]) so that E_inter(p, q) and E_inter_row_ha(p) are invariant under species permutation:
 *   T(p) = sum_k (-1 / 2 m_k) int_p nabla^2 rho^(1)_k(r', r)|_{r' = r}                        (the Laplacian form, Eq. 13)
 *   V_ext(p, q) = sum_k q_k sum_{C in q} Z_C int_p rho_k(r) / |r - R_C|                      (classical point charges C)
 *   V_int^cl(p, q) = (1/2) sum_k q_k^2 int_p int_q rho_k rho_k / r + sum_{k<l} q_k q_l int_p int_q rho_k rho_l / r
 *   V_int^xc(p, q) = (1/2) sum_k q_k^2 int_p int_q rho_xc,k / r + sum_{k<l} q_k q_l int_p int_q rho_c,kl / r
 *
 * rho^(2)_kk = (1/2)(rho_k rho_k + rho_xc,k) and rho^(2)_kl = rho_k rho_l + rho_c,kl are exact identities that define the
 * exchange-correlation and the correlation parts of the pair density the state has: the comparator takes the pair
 * densities from the state (the attached electron-species and species-species pair tensors, the exchange of the occupied
 * orbitals of a determinant of electrons) and never assumes that a component is a fermion. A Hartree product of distinguishable
 * nuclei has rho_c,kl = 0 and no same-component exchange between its one-particle species; it is taken as such only when the
 * caller declares it (declare_hartree_product), and the report says so per sector. A state of one particle of a species has
 * rho^(2)_kk = 0, so that rho_xc,k = -rho_k rho_k removes its own Coulomb self-interaction.
 *
 * The six differences from AIM's basin interaction energies (CONVENTIONS.md, the legacy-comparator entry): (1) the
 * interactions are six-dimensional pair integrals over two basins here, local three-dimensional field-energy densities in
 * BIE: the totals agree, the basin-by-basin rows need not; (2) Coulomb only: no Gaunt or Breit channel, no J^0; (3) a
 * species-resolved kinetic energy depends on its form (the Laplacian form here, the gradient form of AIM), only the sum over
 * the species is the same on a Gamma_MC basin; (4) statistics: the source assumes fermions; (5) a body frame on a named
 * slice, no joint-manifold search; (6) the CT-reorganization energy needs free-component references, BIE needs none.
 *
 * The reconciliation with AIM's canonical partition is by exact sum closure. aim_mc_integrate_bie (punctured_maxwell_mc_field,
 * CONVENTIONS.md, Section 3) runs on the same attractors, and its row E_bie of each basin stands beside the effective energy
 * E_eff(p) = E_intra(p) + (1/2) sum_{q != p} (E_inter(p, q) + E_inter(q, p)) that MC-IQA assigns it. E_eff locates the potential
 * energy of every pair at the particles, u_pot = (1/2)(sigma_a phi_b + sigma_b phi_a); the canonical row locates it as the field
 * energy u_field = (1/4 pi) E_a . E_b (or (1/8 pi) E_k^2 + (1/8 pi) sum_nu lambda_nu^k E[g_nu^k]^2 for same-species k == l
 * sectors). Since u_field - u_pot = (1/8 pi) nabla^2 (phi_k phi_l) for distinct k < l and (1/16 pi) nabla^2 (phi_k^2 +
 * sum_nu lambda_nu^k phi[g_nu^k]^2) for same-species k == l, E_eff(p) - E_bie(p) is minus the outward surface flux of the
 * corresponding gradient summed over all pairs through the zero-flux surface of the basin (the surface term of
 * aim_legacy_reconcile_oviedo for one component). Under localized L^1 decay and an exhaustive partition as R -> infinity,
 * its sum over the basins vanishes: both rows add up to the energy of the state. Each total is reported against the analytic
 * energy of the state with its own residual, raw (the six-dimensional sums are as good as the cloud's quadrature, the field
 * route as its cubature), and no row is ever replaced by the other: when the canonical route refuses the state or leaves any
 * basin unconverged, its columns are NaN and bie_status_code holds its status code.
 *
 * A relativistic state (a Dirac density J^0, Gamma_MC^rel = sum_s (m_e / m_s) J_s^0, a spinor or a declared relativistic
 * Hamiltonian, an electron source that is a callback density) is refused by name: the scheme has no Gaunt or Breit channel and
 * the source does not define a Coulomb dissection of a Dirac state. (Levy-Leblond electrons have the nonrelativistic Coulomb
 * operator and are not refused.)
 * ======================================================================================================================== */
#define AIM_LEGACY_MC_IQA_MAX_COMPONENTS 8   /* the electrons and up to seven quantum species */
#define AIM_LEGACY_MC_IQA_MAX_BASINS     16
#define AIM_LEGACY_MC_IQA_MAX_SECTORS    36  /* pairs k <= l of the components */

enum aim_legacy_mc_iqa_field {
    AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC     = 0, /* sum_s (m_e / m_s) rho_s: the nonrelativistic field */
    AIM_LEGACY_MC_IQA_FIELD_J0           = 1, /* refused: relativistic */
    AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC_REL = 2  /* refused: relativistic */
};

/* Where the pair density of a sector comes from. */
enum aim_legacy_mc_iqa_pair_source {
    AIM_LEGACY_MC_IQA_PAIR_ZERO_BY_COUNT   = 1, /* same-component sector of one particle: rho^(2)_kk = 0, rho_xc,k = -rho_k rho_k */
    AIM_LEGACY_MC_IQA_PAIR_EXACT_TENSOR    = 2, /* the exact pair 2-RDM of the state, as attached to it */
    AIM_LEGACY_MC_IQA_PAIR_HARTREE_PRODUCT = 3, /* declared by the caller: rho_c,kl = 0 (NEO-HF, distinguishable nuclei) */
    AIM_LEGACY_MC_IQA_PAIR_DETERMINANT     = 4  /* same-component exchange of the occupied orbitals of one determinant */
};

typedef struct aim_legacy_mc_iqa_options {
    int32_t field;                        /* enum aim_legacy_mc_iqa_field; the zero default is Gamma_MC */
    const aim_cp_search_options *cp_options;     /* nullable */
    const aim_basin_flow_options *flow_options;  /* the quadrature of the one-body integrals (streamed, not stored); NULL: library defaults */
    const aim_basin_flow_options *pair_flow_options; /* the cloud of the six-dimensional sums (stored); NULL: population tolerance 1e-4 */
    int32_t max_basins;                   /* <= 0: 8, at most AIM_LEGACY_MC_IQA_MAX_BASINS */
    int64_t max_pair_points;              /* cap of the stored cloud; <= 0: 4000000 */
    int32_t declare_hartree_product;      /* 1: a pair sector the state has no tensor for is a Hartree product (rho_c,kl = 0) */
    int32_t n_classical;                  /* classical point charges (clamped nuclei); 0 derives them via aim_mc_bie_classical_charges */
    const double *classical_charge;       /* [n_classical] */
    const double *classical_xyz;          /* [3 n_classical], bohr */
    int32_t multipole_order;              /* of the pair sums: 1 .. 8; <= 0: 5 */
    double  opening_angle;                /* 0 < theta < 1; <= 0: 0.6 */
    int32_t has_reference_energy;         /* 1: reference_energy_ha is the total energy of the state in the host's or the caller's own evaluation */
    double  reference_energy_ha;
    const aim_mc_bie_options *bie_options; /* the canonical basin interaction energies of the same state (aim_mc_integrate_bie), run on the same attractors;
                                            * NULL: its options at an energy budget of 1e-2 hartree and a population budget of 1e-3 electrons, with the Hartree
                                            * product declared as for this comparator */
    int32_t skip_bie;                     /* 1: do not run the canonical route: its columns are NaN and bie_status_code says why */
    int32_t n_bie;                        /* rows of bie_energy_ha: canonical basin energies of the same basins that the caller already has (for one component, the
                                           * rows of aim_integrate_atom_adaptive): reported beside the route's own, used for nothing else */
    const double *bie_energy_ha;
    const char *provenance_program;       /* source program of the state, method, file and its SHA-256: carried to the JSON and the H5 */
    const char *provenance_method;
    const char *provenance_file;
    const char *provenance_sha256;
} aim_legacy_mc_iqa_options;

typedef struct aim_legacy_mc_iqa_component {
    char    symbol[32];
    char    role[16];                     /* "electron" or "quantum_species" */
    double  mass_me, charge, n_particles;
    int32_t statistics_declared;          /* enum aim_mc_stats, as the state declares it */
    char    statistics_used[128];         /* the exchange structure the comparator used for the pairs of this component */
    double  N_sum;                        /* raw population over the basins */
    double  T_laplacian_sum_ha, T_gradient_sum_ha;
    double  T_reference_ha;               /* analytic molecular kinetic energy of the component; NaN when not evaluated */
} aim_legacy_mc_iqa_component;

typedef struct aim_legacy_mc_iqa_sector {
    int32_t k, l;                         /* components; k == l is an intra-component sector */
    int32_t pair_source;                  /* enum aim_legacy_mc_iqa_pair_source */
    char    label[96];
    double  V_cl_ha, V_xc_ha;             /* sum over every ordered basin pair of the directed integrals */
    double  V_reference_ha;               /* analytic molecular value of V_cl + V_xc; NaN when not evaluated */
} aim_legacy_mc_iqa_sector;

typedef struct aim_legacy_mc_iqa_basin {
    int32_t basin_index, atom_index, converged;
    double  attractor_xyz[3];
    double  N[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];                 /* raw population of each component */
    double  T_laplacian[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];       /* -(1/2 m_k) int_p nabla^2 rho_k(r', r)|_{r' = r} */
    double  T_gradient[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];        /* (1 / 2 m_k) sum_i n_i int_p |nabla phi_i|^2 */
    double  T_form_difference[AIM_LEGACY_MC_IQA_MAX_COMPONENTS]; /* T_gradient - T_laplacian = (1 / 4 m_k) oint nabla rho_k . n */
    double  T_laplacian_sum_ha, T_gradient_sum_ha;
    double  T_sum_rule_residual_ha;       /* T_gradient_sum - T_laplacian_sum: zero on a Gamma_MC basin */
    double  V_ext_intra_ha, V_nuclear_intra_ha;
    double  V_cl_intra_component_ha, V_cl_inter_component_ha, V_xc_intra_component_ha, V_xc_inter_component_ha;
    double  E_intra_ha;                   /* with the Laplacian form of the kinetic energy */
    double  E_intra_gradient_form_ha;
    double  E_inter_row_ha;               /* sum over q != p of E_inter(p, q) */
    double  E_effective_ha;               /* E_intra + 1/2 sum_{q != p} (E_inter(p, q) + E_inter(q, p)) */
    double  E_bie_ha;                     /* the canonical basin interaction energy of the same basin (bie_partition of the result); NaN when the route did not run */
    double  E_bie_error_ha;               /* the cubature estimate of that row (it is not a bound; see CONVENTIONS.md, Section 3) */
    int32_t bie_basin_index;              /* the basin of the canonical route that this basin's attractor was matched to, -1 when none */
    double  E_effective_minus_bie_ha;     /* E_effective - E_bie: the surface term of the two assignments of the same energy; the sum over the basins is zero */
    double  E_bie_supplied_ha;            /* the caller's canonical row when one was given, else NaN */
    double  E_effective_minus_bie_supplied_ha; /* E_effective - E_bie_supplied: for one component, AIM's dV_surf of aim_legacy_reconcile_oviedo */
} aim_legacy_mc_iqa_basin;

typedef struct aim_legacy_mc_iqa_pair {
    int32_t p, q;                         /* ordered: the first component of every sector in p, the second in q; p == q holds the same-basin sums */
    double  V_ext_ha, V_nuclear_ha;
    double  V_cl_intra_component_ha, V_cl_inter_component_ha, V_xc_intra_component_ha, V_xc_inter_component_ha;
    double  V_elec_ha;                    /* V_ext + V_nuclear + V_cl_intra + V_cl_inter */
    double  V_xc_ha;                      /* V_xc_intra + V_xc_inter */
    double  E_inter_ha;                   /* V_elec + V_xc: Eq. 18 */
    double  E_inter_symmetric_ha;         /* E_inter(p, q) + E_inter(q, p) */
} aim_legacy_mc_iqa_pair;

typedef struct aim_legacy_mc_iqa_result {
    int32_t status;                       /* AIM_OK, or the status the refusal returned */
    char    refusal_code[96];             /* empty when the comparator ran */
    char    refusal_reason[256];
    int32_t n_basins, n_components, n_sectors, n_classical;
    int32_t field;
    char    selector[32];                 /* "gamma_MC" */
    char    frame[64];
    char    partition_space[48];          /* "gamma_MC_3d_marginal": species basin products, not a joint manifold */
    char    bie_partition[48];            /* "punctured_maxwell_mc_field": the canonical partition of CONVENTIONS.md, Section 3 */
    char    bie_source[256];
    char    bie_status_code[48];          /* empty when the canonical route ran on these basins; else the refusal code it gave or why it did not run: no row is substituted */
    char    bie_supplied_source[160];     /* what the caller's canonical rows are, when it gave them */
    aim_legacy_mc_iqa_component components[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];
    aim_legacy_mc_iqa_sector    sectors[AIM_LEGACY_MC_IQA_MAX_SECTORS];
    aim_legacy_mc_iqa_basin    *basins;   /* [n_basins] */
    aim_legacy_mc_iqa_pair     *pairs;    /* [n_basins * n_basins], row p, column q */
    double *sector_V_cl_ha;               /* [n_sectors * n_basins * n_basins] directed, per sector */
    double *sector_V_xc_ha;
    /* closure: raw sums, never rescaled */
    double  E_total_ha;                   /* sum_p E_intra + sum_{p != q} E_inter */
    double  E_total_effective_ha;         /* sum_p E_effective, the same number by construction */
    double  E_reference_ha;               /* the independent total energy: the caller's, else the analytic molecular sum; NaN when neither */
    double  E_reference_analytic_ha;      /* the analytic molecular sum of the one-body and pair integrals of the state; NaN when not evaluated */
    char    reference_source[96];
    double  closure_residual_ha;          /* E_total - E_reference */
    double  E_bie_total_ha;               /* sum_p E_bie: the canonical partition's own total */
    double  bie_reference_ha;             /* the analytic energy of the state in the canonical route's references (independent of this comparator's) */
    double  bie_closure_residual_ha;      /* E_bie_total - bie_reference, raw */
    double  bie_estimate_ha;              /* the cubature estimate of the canonical route */
    int32_t bie_n_unconverged;
    double  bie_sum_difference_ha;        /* sum_p (E_effective - E_bie): zero when the two partitions close to the same energy, to the sum of their two residuals */
    double  T_sum_rule_max_abs_residual_ha;
    double  population_residual[AIM_LEGACY_MC_IQA_MAX_COMPONENTS]; /* sum over the basins of N_k minus the particle count */
    double  pair_cloud_population_residual[AIM_LEGACY_MC_IQA_MAX_COMPONENTS]; /* the pair cloud's own integral of each density minus the particle count */
    double  one_body_closure_residual_ha; /* kinetic and external terms: the cloud sum against the analytic molecular value */
    double  pair_closure_residual_ha;     /* the six-dimensional sums against the analytic molecular pair energies */
    /* the cloud of the six-dimensional sums */
    int64_t pair_cloud_points;
    int32_t pair_multipole_order;
    double  pair_opening_angle;
    double  pair_flow_population_tolerance;
    char    same_basins_check[96];        /* how the basins of the pair cloud were matched to those of the one-body pass */
    char    provenance_program[96], provenance_method[96], provenance_file[512], provenance_sha256[72];
} aim_legacy_mc_iqa_result;

AIM_API void aim_legacy_mc_iqa_result_free(aim_legacy_mc_iqa_result *result);

/* Run the comparator on a nonrelativistic multicomponent state. Returns AIM_ERR_LEGACY_WALLED without the opt-in, AIM_OK when it
 * ran (the closure residuals are reported, not enforced), and otherwise a refusal: AIM_ERR_UNSUPPORTED with result->refusal_code
 * naming why ("mc_iqa_refused_relativistic_j0", "mc_iqa_refused_relativistic_gamma_mc_rel", "mc_iqa_refused_relativistic_state",
 * "mc_iqa_pair_sector_absent" (the reason names the pair), ...). The result is filled whether or not the comparator ran and must be released with
 * aim_legacy_mc_iqa_result_free. */
AIM_API int32_t aim_legacy_reconcile_mc_iqa(
    int32_t legacy_opt_in,
    aim_ctx *ctx,
    const aim_mc_state *mc,
    const aim_legacy_mc_iqa_options *options,
    aim_legacy_mc_iqa_result *result);

/* The tables of a result as JSON (every field named as in the structs above) and in the legacy group of an AIM-H5 file, under
 * /aim/legacy_literature/shahbazian_mc_iqa. */
AIM_API int32_t aim_legacy_mc_iqa_write_json(int32_t legacy_opt_in, const char *json_path, const aim_legacy_mc_iqa_result *result);
AIM_API int32_t aim_legacy_write_mc_iqa_h5(int32_t legacy_opt_in, const char *h5_path, const aim_legacy_mc_iqa_result *result);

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
