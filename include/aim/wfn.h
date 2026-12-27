/*
 * aim/wfn.h — Wavefunctions, WFN/WFX/4C-spinor loaders, EM/freq/frames, state checks & selectors
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_WFN_H
#define AIM_WFN_H

#include "aim/ctx.h"

#ifdef __cplusplus
extern "C" {
#endif

AIM_API aim_wfn *aim_wfn_create_gto(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t n_shells,
    const int32_t *shell_atom,
    const int32_t *shell_l,
    const int32_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int32_t is_cartesian,
    int32_t coeffs_are_norm,
    int32_t n_orbitals,
    const double *orbital_occupations,
    const double *orbital_coeffs);

/* Optional source-basis archive carried beside the canonical unrolled primitive basis.
 * Each entry is one contraction vector. Multiple entries may share group_index when they
 * are separate contractions of one native shell; entries in a group must have identical
 * center, angular momentum, Cartesian/spherical form, primitive exponents, and normalization
 * convention. primitive_offsets has n_shells + 1 entries and indexes exponents and
 * contraction_coefficients. All center indices and offsets are zero-based. The data are
 * descriptive: they do not alter the wavefunction or its density. WFX-3 and AIM HDF5 store
 * this archive independently from their required unrolled primitive representation. */
typedef struct aim_wfn_basis_shells {
    int32_t n_shells;
    int32_t n_primitives;
    const int32_t *center_index;                 /* [n_shells] */
    const int32_t *angular_momentum;             /* [n_shells] */
    const int32_t *is_cartesian;                 /* [n_shells], 0 spherical, 1 Cartesian */
    const int32_t *group_index;                  /* [n_shells], native shell identity */
    const int32_t *coefficients_are_normalized;  /* [n_shells], 0 or 1 */
    const int32_t *primitive_offsets;            /* [n_shells + 1] */
    const double *exponents;                     /* [n_primitives] */
    const double *contraction_coefficients;      /* [n_primitives] */
} aim_wfn_basis_shells;

/* The view borrows storage from wfn and remains valid until the handle is changed or destroyed.
 * With no retained source scheme, returns AIM_OK with n_shells == n_primitives == 0 and all
 * pointers NULL. Setting an empty view clears an existing archive. Invalid data leave wfn as-is. */
AIM_API int32_t aim_wfn_get_basis_shells(const aim_wfn *wfn, aim_wfn_basis_shells *view_out);
AIM_API int32_t aim_wfn_set_basis_shells(aim_wfn *wfn, const aim_wfn_basis_shells *basis);

/* Direct in-memory raw-primitive constructor for host quantum-chemistry packages
 * (DIRAC, Dalton, OpenMolcas, PySCF) — produces the exact same aim_wfn handle as
 * exporting AIM-WFX-3.0 without touching disk:
 *   prim_center_0based : [n_prims] 0-based atom index (0 .. n_atoms - 1)
 *   prim_keith_type    : [n_prims] Keith primitive type 1..84 (ignored if prim_lxyz_explicit != NULL)
 *   prim_lxyz_explicit : nullable [3 * n_prims] explicit (lx, ly, lz) triples, used instead of prim_keith_type
 *   prim_exponents     : [n_prims] Gaussian exponents alpha_p
 *   mo_occ             : [n_mo] spin-summed orbital/channel occupations
 *   mo_prim_coeffs     : [n_mo * n_prims] row-major unnormalized primitive coefficients
 *   rdm1_mo_optional   : nullable [n_mo * n_mo] non-diagonal 1-RDM (e.g. ZVEC_RELAXED / CI_UNRELAXED / CC_LAMBDA_UNRELAXED)
 *   check_unit_mos     : 1 checks scalar MO orthonormality and allows construction of a determinant exchange
 *                        cumulant when the occupation and overlap checks pass. Use 1 only for a host-certified
 *                        determinant; orthonormal KS orbitals and natural orbitals alone do not determine its pair
 *                        density. Use 0 for other multi-electron states, including split spinor channels, which
 *                        start at AIM_XC_UNAVAILABLE. With 0, ortho_err_out reports the population trace residual
 *                        rather than an orbital orthonormality error. Validate the host metric separately and
 *                        attach an actual state-bound pair tensor when available. One electron has an exact zero pair.
 * Angular momentum: shells and primitives of total lx + ly + lz <= AIM_MAX_ANGULAR_MOMENTUM (16) are
 * supported across occupied orbitals, cumulants, active 2-RDMs, AIM-WFX-3.0, and .aimh5. A negative lx,
 * ly or lz gives AIM_ERR_ARG; a total above AIM_MAX_ANGULAR_MOMENTUM gives AIM_ERR_UNSUPPORTED. Classic
 * and wide .wfn integer TYPE ASSIGNMENTS remain restricted to Keith types 1..84 (l <= 6). With rdm1_mo_optional
 * the angular-momentum bound is validated uniformly on the stored primitives.
 * aim_wfn_set_cumulant_modes and aim_wfn_set_active_2rdm validate that every active primitive satisfies
 * lx + ly + lz <= AIM_MAX_ANGULAR_MOMENTUM (16) and otherwise return AIM_ERR_UNSUPPORTED.
 * Numbers: every Gaussian exponent must be finite and within [1e-30, 1e30], and every charge, coordinate, occupation,
 * coefficient and 1-RDM element finite, and no coordinate beyond 1e6 bohr; otherwise the result is NULL with
 * AIM_ERR_ARG (a file with such a coordinate: AIM_ERR_PARSE). The Wolfram mirror and bridge do not apply the
 * 1e6 bohr bound themselves. At most 46340 primitives
 * and orbitals (AIM_ERR_RANGE). aim_wfn_create_gto applies the same rules to its numbers, takes at most 46340
 * orbitals and AO functions, and returns NULL otherwise.
 * aim_wfn_set_edf_primitives and aim_wfn_set_cumulant_modes return AIM_ERR_ARG for such values and leave the
 * handle as it was. */
AIM_API aim_wfn *aim_wfn_create_raw_prims(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t n_prims,
    const int32_t *prim_center_0based,
    const int32_t *prim_keith_type,
    const int32_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int32_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int32_t check_unit_mos,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

/* Native 64-bit integer (ILP64 / INTEGER*8 / Julia Int64) host wavefunction constructors.
 * Every count/index is range-checked to valid runtime bounds (returning NULL + AIM_ERR_RANGE on overflow). */
AIM_API aim_wfn *aim_wfn_create_gto_i64(
    int64_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int64_t n_shells,
    const int64_t *shell_atom,
    const int64_t *shell_l,
    const int64_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int64_t is_cartesian,
    int64_t coeffs_are_norm,
    int64_t n_orbitals,
    const double *orbital_occupations,
    const double *orbital_coeffs);

AIM_API aim_wfn *aim_wfn_create_raw_prims_i64(
    int64_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int64_t n_prims,
    const int64_t *prim_center_0based,
    const int64_t *prim_keith_type,
    const int64_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int64_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int64_t check_unit_mos,
    double *ortho_err_out,
    int64_t *perm_repaired_out,
    int64_t *status_out);

/* Auto mode for molecules (d = 0).
 * Given ONLY atomic charges Z[n_atoms] and Cartesian coordinates atom_xyz[3*n_atoms] in bohr
 * (with net_charge = 0 and multiplicity = 0 selecting neutral lowest spin automatically),
 * builds a tight-nucleus Spherical-Harmonic GTO basis, evaluates analytical McMurchie-Davidson
 * 1e/2e integrals, solves RHF/ROHF SCF with direct J/K (no nao^4 storage; exact 1e for N_e = 1), and returns
 * aim_wfn*, or NULL if the SCF did not converge or converged to a state that is not aufbau (an occupied orbital above a virtual
 * one of the effective Fock operator by more than 1e-5 Ha); aim_last_error_detail() says which.
 *
 * A closed-shell state whose density occupies the members of a degenerate shell of the core Hamiltonian unlike one another is
 * a broken-symmetry candidate. Auto mode compares the symmetric configurations of its shell (the shell completed, the shell
 * emptied, each with whole degenerate levels) and returns the broken state only when that comparison is certified. If a
 * split-shell branch cannot be resolved or certified, the call returns NULL with the reason in aim_last_error_detail().
 * Setting sym.mode=off requests a C1 calculation; it can return the lower broken-symmetry state without an automatic
 * symmetry-breaking flag. When a branch is certified as broken, aim_wfn_scf_flag(wfn) and, right after the call,
 * aim_last_error_detail() give the words ("symmetry-broken solution: the shell of 2 degenerate orbitals ... the symmetric
 * configurations are not lower (the shell filled: higher by 0.79 Ha; ...): genuine broken symmetry; the symmetric
 * multiconfigurational state is available through GASSCF"); a state whose density breaks the axial symmetry of a linear
 * molecule without splitting such a shell says so; so does a closed-shell state whose density keeps fewer of the operations of
 * the point group of the integrals than they have, with neither of those causes (the lowest closed shell of the planar rectangle
 * of [4]annulene in the compact basis keeps 4 of the 8 operations of D2h): its symmetric configuration is not compared, and it
 * is flagged whatever sym.mode is, the group being built for the comparison; "" when nothing is flagged.
 *
 * A stationary state with a certified negative orbital-Hessian mode (a saddle: the dense inertia up to 64 rotations, a
 * negative-mode search up to 400 rotations and 120 AOs) is never returned; the call follows the mode to the lower state. A
 * state that breaks the continuous axial symmetry of a linear molecule is one of a continuous orbit of equal states (the
 * rotations about the axis) and is returned polished and, when a verified rotation fixes it, in one canonical orientation, so
 * that the molecule translated or computed with and without symmetry has the same density matrix (the flag says when the
 * orientation could not be fixed).
 *
 * The basis is a code-test basis (CONVENTIONS.md, Section 5, Molecular Auto Mode): use the result to partition a density
 * and to exercise the code, not for energies, states or response properties; the lowest RHF state of HF, OH-, HNC, and of CO,
 * N2, HCN, CN-, HCO+ and other linear molecules that CONVENTIONS.md lists (whose cylindrical state is a saddle), is a
 * symmetry-broken one. Use a host-computed wavefunction for chemistry. */
AIM_API aim_wfn *aim_wfn_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out);

/* The flag that the native SCF left on a wavefunction (see aim_wfn_from_geometry), "" if there is none or the wavefunction did not
 * come from the native SCF. The string belongs to the wavefunction. */
AIM_API const char *aim_wfn_scf_flag(const aim_wfn *wfn);

/* Native real RHF/ROHF refinement report. Stability is classified only when the exact orbital Hessian
 * inertia was checked; a large space may be stationary with stability left unclassified. */
#define AIM_SCF_STABILITY_UNCLASSIFIED 0
#define AIM_SCF_STABILITY_STABLE       1
#define AIM_SCF_STABILITY_UNSTABLE     2
typedef struct aim_scf_solve_report {
    int32_t status;                 /* AIM_OK, AIM_ERR_CONVERGE, or setup/integral error */
    int32_t converged;              /* the recomputed current-Hamiltonian orbital gradient met tolerance */
    int32_t stationary;             /* 1 only after energy, S-orthogonality, and projected gradient checks */
    int32_t stability_status;       /* AIM_SCF_STABILITY_*; stable means positive exact Hessian on this tangent */
    int32_t iterations;             /* accepted or rejected trust-region trials */
    int32_t n_rotations;            /* nonredundant occupation-changing orbital rotations */
    int32_t symmetry_ops_used;      /* operations in final reduced J/K build; 1 means C1, including when a nontrivial
                                     * density stabilizer moves no shell */
    int32_t symmetry_builds;        /* all base/trial J/K builds in this solve */
    int32_t symmetry_builds_reduced;/* builds that used a certified non-C1 group */
    int32_t symmetry_builds_full;   /* builds that used every verified operation */
    int64_t symmetry_quartets_computed;
    int64_t symmetry_quartets_equivalent;
    double  energy_ha;              /* total electronic plus nuclear energy for the Hamiltonian actually solved */
    double  orbital_gradient_max;   /* largest absolute unscaled nonredundant gradient component, hartree */
    double  overlap_defect;         /* largest |C^T S C - I| of the returned occupied orbitals */
    double  seed_overlap_defect;    /* same check on the incoming occupied orbitals; NaN for geometry guesses */
    double  hessian_min_eigenvalue; /* hartree; NaN when stability_status is unclassified */
    double  hessian_symmetry_error; /* relative dense HVP transpose mismatch; NaN when inertia was not checked */
    double  hvp_linearity_error;    /* relative H(a + 2b) - H(a) - 2H(b) residual from the exact integral handle */
    char    symmetry_group[16];     /* certified integral group available to density selection; it can be non-C1 when
                                     * the final J/K build is C1 */
    char    integral_provider[40];  /* "internal" or the explicit provider name/version */
    char    detail[200];            /* empty on success, otherwise the reason in words */
} aim_scf_solve_report;

/* Native unrestricted-HF report. The nested SCF report contains convergence,
 * exact joint alpha/beta tangent stability, HVP and aggregate diagnostics.
 * The additional fields retain the two spin-channel gradient and metric
 * diagnostics separately. */
typedef struct aim_uhf_solve_report {
    aim_scf_solve_report scf;
    int32_t n_alpha;
    int32_t n_beta;
    int32_t n_alpha_rotations;
    int32_t n_beta_rotations;
    double alpha_orbital_gradient_max;
    double beta_orbital_gradient_max;
    double alpha_overlap_defect;
    double beta_overlap_defect;
    double alpha_seed_overlap_defect;
    double beta_seed_overlap_defect;
    int32_t alpha_aufbau_ok;
    int32_t beta_aufbau_ok;
    double alpha_aufbau_gap;
    double beta_aufbau_gap;
} aim_uhf_solve_report;

/* Experimental preview for 0.0.4: refine a supported scalar determinant in the Hamiltonian and exact AO basis carried by seed_wfn.
 * The seed is immutable; the returned wavefunction is independently owned. multiplicity = 0 infers
 * the seed's high-spin ROHF target (or closed-shell RHF); positive values select that target and must
 * match the seed's integer occupations. For an unrolled WFX basis, the exact archived shell basis is
 * reconstructed and checked against every stored orbital; a missing or inconsistent archive is refused.
 * The solver recomputes overlap, one-electron Hamiltonian, direct J/K, total energy, orbital stationarity
 * and overlap orthonormality. Unsupported operators, complex, correlated, magnetic, or time-dependent
 * states are refused. An attached state/RDM archive is refused until refinement can emit a freshly bound
 * archive for the reoptimized determinant. WFX field or response metadata that the refinement route cannot
 * preserve is also refused. A stationary seed is a root request: the returned energy and separate
 * alpha/beta occupied projectors must match it, and a certified unstable stationary seed is refused
 * rather than followed through an instability escape. A nonstationary seed continues from its fixed
 * occupied spin blocks and need not match the endpoint. Mixed-spin/UHF occupation patterns are not
 * supported by this entry point. Ordinary LOWEST geometry entry points try analytic
 * Newton from core-Hamiltonian and density-derived effective-Fock orbitals.
 * Ambiguous occupation, root, stability, or convergence cases use the
 * established multistart selection as an initializer; a legacy result is not
 * returned unless analytic Newton verifies the same stationary state. */
AIM_API aim_wfn *aim_wfn_run_scf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    int32_t multiplicity,
    aim_scf_solve_report *report_out);

/* Explicit real scalar UHF refinement. n_alpha/n_beta are integer electron
 * counts carried through two independent spatial-orbital frames. The exact
 * analytic Newton Hessian includes cross-spin Coulomb response and separate
 * same-spin exchange response. The full joint tangent inertia is reported for
 * spaces of at most 64 rotations; larger spaces remain unclassified. This
 * entry point accepts supported scalar determinant seeds. An initially
 * stationary unstable seed is refused as a root-preserving request. State-
 * specific WFX identity and attached state/RDM archives are refused because
 * the newly optimized determinant has a different state identity and no
 * matching source archive. */
AIM_API aim_wfn *aim_wfn_run_uhf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    int32_t n_alpha,
    int32_t n_beta,
    aim_uhf_solve_report *report_out);

/* Test-basis geometry convenience entry for explicit UHF spin populations.
 * The returned determinant is computed with the native code-test Gaussian
 * basis described for aim_wfn_from_geometry; it is suitable for code and
 * density exercises, not chemistry-quality energy claims. */
AIM_API aim_wfn *aim_wfn_from_geometry_uhf(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t n_alpha,
    int32_t n_beta,
    double *scf_energy_out,
    aim_uhf_solve_report *report_out);

/* Uniform electric field in atomic units (NULL for zero). The total SCF energy includes the
 * electronic +E.r and nuclear -sum_A Z_A E.R_A terms about the coordinate origin. */
AIM_API aim_wfn *aim_wfn_from_geometry_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const double electric_field_xyz[3],
    double *scf_energy_out);

/* Explicit target for named- and explicit-basis native geometry SCF entry
 * points below. LOWEST retains the ordinary lowest-Aufbau stationary-state
 * policy. FULL_GROUP requests a stationary determinant whose alpha and beta
 * densities each preserve the certified full finite or continuous axial group;
 * it returns NULL when that state cannot be initialized, converged, or
 * certified, without falling back to LOWEST. The target may lie above a
 * separate lower symmetry-broken stationary state. Its unrestricted stability
 * and symmetry-preserving tangent stability are reported independently. The
 * FULL_GROUP Newton route remains an experimental preview; LOWEST uses the
 * ordinary analytic-Newton route and root-selection policy. */
typedef enum aim_scf_state_target {
    AIM_SCF_TARGET_LOWEST = 0,
    AIM_SCF_TARGET_FULL_GROUP = 1
} aim_scf_state_target;

/* The compact built-in basis of aim_wfn_from_geometry with an explicit SCF target. AIM_SCF_TARGET_FULL_GROUP is the stationary
 * determinant that keeps the whole certified group of the geometry (the cylindrical state of a linear molecule), which can be a
 * saddle above a lower symmetry-broken one (HF and CO in this basis); it returns NULL where that state cannot be certified. The
 * seed of a symmetric GASSCF ground state (aim_gasscf_ensemble_spec_create_symmetric_ground) is this determinant. */
AIM_API aim_wfn *aim_wfn_from_geometry_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    double *scf_energy_out);

/* Native nonrelativistic point-nucleus scalar RHF/ROHF from a named Gaussian basis. The
 * built-in contracted names are sto-3g, cc-pvdz, aug-cc-pvdz, 6-31g**, epr-ii, and
 * epr-iii, with catalog-specific element coverage. The uncontracted dyall-v2z basis
 * is available for H through Og. Unlike
 * aim_wfn_from_geometry[_field], this entry does not select the compact
 * code-test basis. The exact contracted shell data and determinant are
 * retained on the returned wavefunction; multiplicity zero selects the
 * lowest-spin value compatible with the electron count. */
AIM_API aim_wfn *aim_wfn_from_geometry_basis_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const char *basis_name,
    const double electric_field_xyz[3],
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_basis(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const char *basis_name,
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_basis_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const char *basis_name,
    const double electric_field_xyz[3],
    double *scf_energy_out);

/* Field-free convenience for the same strict target policy. */
AIM_API aim_wfn *aim_wfn_from_geometry_basis_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const char *basis_name,
    double *scf_energy_out);

/* Native nonrelativistic point-nucleus scalar RHF/ROHF from explicit contracted Gaussian shells. Shell
 * records with l >= 2 must use one common spherical/Cartesian convention; s and p
 * shell labels are equivalent. All shells must use one common
 * primitive-normalization convention, as required by the current analytic
 * integral core. The input is copied and retained as the exact source-basis
 * archive; group_index may bind multiple contractions of one native shell.
 * Multiplicity zero selects the lowest-spin value compatible with the
 * electron count. */
AIM_API aim_wfn *aim_wfn_from_geometry_shells_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_wfn_basis_shells *basis,
    const double electric_field_xyz[3],
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_shells(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_wfn_basis_shells *basis,
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_shells_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const aim_wfn_basis_shells *basis,
    const double electric_field_xyz[3],
    double *scf_energy_out);

/* Field-free convenience for the same strict target policy. */
AIM_API aim_wfn *aim_wfn_from_geometry_shells_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const aim_wfn_basis_shells *basis,
    double *scf_energy_out);

/* Attach AIMAll / ECP <EDF> core electron density primitives:
 * rho_EDF(r) = sum_k edf_coeff[k] * |r - R_{edf_atom[k]}|^0 * x^lx y^ly z^lz exp(-edf_exp[k] |r - R|^2) */
AIM_API int32_t aim_wfn_set_edf_primitives(
    aim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff);

/* Nuclear charge model of the Hamiltonian the handle was solved with. zeta[a] = 0 is a point nucleus (the default);
 * zeta[a] > 0 is the Gaussian charge density (zeta/pi)^(3/2) exp(-zeta r^2) of nucleus a, in bohr^-2 (the
 * Visscher-Dyall model of AIM-WFX <Nuclear Gaussian Exponents>), whose potential is Z erf(sqrt(zeta) r)/r. The model
 * enters the nuclear attraction integrals, the molecular energy and the nuclear potential and field of the regional
 * (basin) energies; the nuclear repulsion stays Z_A Z_B / R_AB for distinct centres. A NULL zeta, or one that is zero
 * everywhere, restores point nuclei. Entries must be finite and not negative; a refused call changes nothing. Set the
 * model before computing anything from the handle: integral handles created earlier no longer match it
 * (aim_ints_create_with_provider refuses a handle whose model has a Gaussian nucleus, for the provider ABI carries only
 * point charges). aim_wfn_get_nuclear_gaussian_exponents writes min(n_atoms, capacity) values (zeros for point
 * nuclei) and returns the number of atoms in *n_out (nullable). */
AIM_API int32_t aim_wfn_set_nuclear_gaussian_exponents(aim_wfn *wfn, const double *zeta);
AIM_API int32_t aim_wfn_get_nuclear_gaussian_exponents(
    const aim_wfn *wfn, int32_t capacity, double *zeta_out, int32_t *n_out);

/* The one-electron Hamiltonian a state file declares (AIM-WFX <Relativistic Hamiltonian>, first word in upper case,
 * and <Model>); both empty for a handle that declares none (an API-built or plain scalar handle). AIM evaluates the
 * nonrelativistic kinetic energy and nuclear attraction, so it evaluates the one-electron term of a host energy only
 * when no Hamiltonian is declared or the declared one is the Levy-Leblond nonrelativistic limit (LEVY-LEBLOND or
 * LEVY_LEBLOND). Any other declared Hamiltonian (SF-X2C, 2C-X2C, DKH, ZORA, 2C-ECP, ... or an unknown label), and a
 * model naming one when no Hamiltonian is declared, has a one-electron operator AIM does not evaluate: the functions
 * return 0 and write host_one_electron_operator_<family>_not_evaluated (family x2c, dkh, zora, bss, ecp, 4c, or the
 * declared label in lower case) to reason_out (nullable); they return 1 when the operator is evaluated, a negative
 * status for bad arguments. A comparison with a host term must not read a mismatch in a term AIM does not evaluate
 * as a failure, nor a match as a pass (CONVENTIONS.md 4.4). */
AIM_API int32_t aim_hamiltonian_one_electron_evaluated(
    const char *label, const char *model, char *reason_out, size_t reason_cap);
AIM_API int32_t aim_wfn_get_hamiltonian(
    const aim_wfn *wfn, char *label_out, size_t label_cap, char *model_out, size_t model_cap);
AIM_API int32_t aim_wfn_one_electron_operator_evaluated(const aim_wfn *wfn, char *reason_out, size_t reason_cap);

/* Role of a centre in the energy accounting. A centre without charge is a ghost, whether or not it carries basis
 * functions. A centre with charge and no function centred on it (no basis function, large or small component, and
 * no <EDF> primitive) is an external point charge, as the centres DIRAC marks NOORBT (.NUCLEUS ... NOBASIS, the
 * *.PC centres of an embedding): its attraction of the electrons and its repulsion with the nuclei are part of the
 * Hamiltonian, but the repulsion among external point charges is not, in the energy of the host and in AIM's molecular
 * and basin energies alike (CONVENTIONS.md 4.2). Every other charged centre is a nucleus. A handle assigns the roles
 * when its functions are known; aim_wfn_center_role returns the role (AIM_CENTER_*) or a negative status for a bad
 * handle or index. aim_wfn_external_charge_self_energy returns the omitted repulsion, the signed sum over pairs of
 * external charges of q_k q_l / R_kl (negative for a solvent of opposite charges), and the number of such centres
 * (nullable); zero for none. */
#define AIM_CENTER_NUCLEUS 0
#define AIM_CENTER_GHOST 1
#define AIM_CENTER_EXTERNAL_CHARGE 2
AIM_API int32_t aim_wfn_center_role(const aim_wfn *wfn, int32_t atom);
AIM_API int32_t aim_wfn_external_charge_self_energy(const aim_wfn *wfn, double *energy_out, int32_t *n_external_out);

AIM_API int32_t aim_wfn_set_cumulant_modes(
    aim_wfn *wfn,
    int32_t n_modes,
    const double *mode_lambdas,
    const double *mode_ao_mats);

AIM_API int32_t aim_wfn_set_1e_exact_cumulant(aim_wfn *wfn);
/* Exchange cumulant -sum_spin |gamma_spin(r1, r2)|^2 of the single determinant fixed by the occupations (and, for
 * handles from a spin-labelled .wfx or aim_wfn_from_geometry, the orbital spins): occupations 0 or 2 (within 1e-6), at most one
 * singly occupied orbital without a spin label, or spin-labelled orbitals of occupation 0 or 1. Anything else
 * (fractional occupations, several unlabelled singly occupied orbitals) returns AIM_ERR_UNSUPPORTED and leaves
 * the handle at AIM_XC_UNAVAILABLE. The orbitals must be orthonormal within each spin; this call does not test it.
 * A handle withheld for a reason the occupations do not show (spin-orbit spinors, spinor channel rows,
 * non-orthonormal orbitals, unreadable pair data in the file) refuses this call as well. A refused call leaves a
 * handle with an exact 2-RDM unchanged. aim_wfn_set_1e_exact_cumulant refuses more than one electron.
 * aim_wfn_set_cumulant_modes is taken at the caller's word; with n_modes = 0 it asks for Hartree only.
 * While a handle is unavailable, aim_wfn_xc_info reports AIM_XC_UNAVAILABLE and every BIE request returns
 * AIM_ERR_UNSUPPORTED; explicit aim_wfn_set_cumulant_modes or aim_wfn_set_active_2rdm supply a pair density.
 * A handle from aim_wfn_create_gto with more than one electron carries no cumulant (AIM_XC_NONE, Hartree only)
 * until one is set. */
AIM_API int32_t aim_wfn_set_rhf_exchange_cumulant(aim_wfn *wfn);

/* Attach correlated active-space 1-RDM & chemist 2-RDM P2[p,q,r,s] (e.g. KS-SA-GASSCF / CASSCF / FCI):
 *   n_inact       : number of doubly-occupied inactive core MOs
 *   inact_mo_idx  : nullable [n_inact] 0-based MO indices (NULL => 0 .. n_inact - 1)
 *   n_act         : number of correlated active MOs
 *   act_mo_idx    : nullable [n_act] 0-based MO indices (NULL => n_inact .. n_inact + n_act - 1)
 *   ref_mo_C      : nullable [n_ref_mo * nao] reference MO matrix if wfn->no_C was rotated to NOs
 *   rdm1_act      : [n_act * n_act] spin-summed active 1-RDM (trace = N_act)
 *   rdm2_act_chem : [n_act^4] chemist (pq|rs) spin-summed active 2-RDM (trace P2[p,p,r,r] = N_act*(N_act-1);
 *                   0.5*N_act*(N_act-1) PV-scaled tensors are auto-detected and normalized)
 * Active and inactive indices must identify distinct orthonormal reference MOs. The real RDMs must be finite and
 * Hermitian. P2 obeys particle exchange and, after normalization, sums over its last two equal indices to
 * (N_act - 1) * rdm1_act. The trace and contraction checks use 1e-6 times the larger of 1 and the expected magnitude.
 * An inconsistent tensor or a total electron count differing from the handle by more than 1e-3 is refused with
 * AIM_ERR_UNSUPPORTED. A handle without an earlier exact 2-RDM is then unavailable. */
AIM_API int32_t aim_wfn_set_active_2rdm(
    aim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem);

/* Attach or query a correlated spin-density 1-RDM D_spin = D_alpha - D_beta [nao * nao]
 * in the AO basis (symmetric, Tr(S * D_spin) == two_spin_S within 1e-4) and exact <S^2>
 * metadata (e.g. from spin-pure GASSCF/CASSCF or external multiconfigurational hosts). */
AIM_API int32_t aim_wfn_set_spin_1rdm(
    aim_wfn *wfn,
    int32_t two_spin_S,
    double s2_expectation,
    const double *dm_spin_ao);
AIM_API int32_t aim_wfn_get_spin_1rdm(
    const aim_wfn *wfn,
    int32_t *two_spin_S_out,
    double *s2_expectation_out,
    int32_t capacity,
    double *dm_spin_ao_out);

/* Unified loader for classic .wfn, arbitrary-width free-form Wide-WFN, .wfx / AIM-WFX-3.0 and Molden files:
 * automatically computes analytic primitive overlap S and verifies MO/NO orthonormality
 * (detecting and repairing third-party f/g/h shell permutations when present).
 * A Molden file (a path ending .molden or .molden.input, or any file whose first line is [Molden Format]) is
 * read by the Molden import below: format_out is AIM_FMT_MOLDEN, ortho_err_out the orthonormality error of the
 * orbitals under the convention that the import used, perm_repaired_out 1 when that is not the format's own
 * (aim_wfn_get_import_record says which one and what the error was under the standard one). A Molden file names no
 * method, so its pair density is unavailable (aim_molden_options declares a determinant); a refused file returns
 * NULL with AIM_ERR_UNSUPPORTED (what the import cannot represent) or AIM_ERR_PARSE (a file that contradicts itself)
 * and a named reason in aim_last_error_detail().
 * Files with small-component (four-component) spinor blocks are refused with AIM_ERR_UNSUPPORTED: the scalar
 * orbitals hold the large component only. Two-component spinor files load (density and kinetic energy), but unless
 * the Hamiltonian is spin free and the shells are closed (or a spin-free file carries <Active 2-RDMs>) the handle is
 * AIM_XC_UNAVAILABLE. So is any file whose occupations, <Molecular Orbital Spin Types>, alpha/beta electron
 * counts and <Active 2-RDMs> do not determine the pair density (see aim_wfn_set_rhf_exchange_cumulant); an
 * <Active 2-RDMs> section with values missing, non-finite or inconsistent is such a case.
 * A <2RDM Block> is used only with the unrelaxed (CI_UNRELAXED) 1-RDM of the same state ordinal, or with the
 * coupled-cluster 1-RDM of that ordinal whose host wrote the pair (a coupled-cluster pair is the Hermitian part of the
 * host's raw density, CONVENTIONS.md 4.9; a file that does not declare it has none, and none is inferred). When the
 * selected 1-RDM is ZVEC_RELAXED (a plain load prefers it) or a coupled-cluster kind without a pair of its own, or the
 * ordinals differ, the file's pair density is not used: the
 * load succeeds, the handle is AIM_XC_UNAVAILABLE (aim_wfn_xc_info), and BIE requests return
 * AIM_ERR_UNSUPPORTED, while the density, its derivatives and the basins stay available.
 * Incomplete one-particle data are refused with AIM_ERR_PARSE: a block with too few or too many or non-finite
 * values, a block opened and not closed, a .wfn without END DATA, an extended .wfx without <End of WFX File>, or a
 * handle whose electron count differs from <Number of Electrons> by more than 1e-3. A file without the optional
 * markers that is cut exactly between blocks cannot be recognised. In spin-free X2C files the orbitals give the
 * determinant and its exchange, but G and E_BIE use non-relativistic operators: E_BIE is not the source energy.
 * Known limits: a self-consistent .wfx that stores a density as non-orthonormal rows (for instance a picture-change
 * corrected density) is refused with AIM_ERR_PARSE, because the electron count is compared with the sum of the row
 * occupations. In a .wfn the mark of an unavailable pair density is the line after END DATA: a file cut there, or
 * rewritten by a tool that stops at END DATA, loads with exchange if its occupations look like a determinant.
 * Orthonormality is judged to 1e-3. */
AIM_API aim_wfn *aim_wfn_load_file(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

AIM_API aim_wfn *aim_wfn_load_wfx(const char *wfx_path, int32_t *status_out);

/* The density kinds of a state-specific one-particle density (CONVENTIONS.md 4.9, "Density kinds"). The tokens are
 * PRIMARY_ORBITALS (the file's primary orbital payload; SCF and DHF name the same selection),
 * CI_UNRELAXED (expectation value of a variational wavefunction, no orbital response),
 * ZVEC_RELAXED (response density with orbital relaxation),
 * CC_LAMBDA_UNRELAXED (a coupled-cluster ground state from its Lambda and T amplitudes, no orbital response) and
 * EOM_CC_UNRELAXED (an EOM-CC state from its left and right vectors, no orbital response).
 * The two coupled-cluster kinds store the Hermitian part of a density that is not Hermitian and need not be
 * N-representable: its natural occupations may leave [0, 1] (spin orbitals) or [0, 2] (spatial orbitals), and AIM keeps
 * them as stored. No pair density follows from them: it is unavailable unless the producer states a pair of its own, of the
 * same kind and the same state (aim_cc_pair_report_load says what that pair is and what its Hermitian part dropped). */
typedef enum {
    AIM_WFX_DEFAULT_ORBITALS = 0,
    AIM_WFX_CI_UNRELAXED = 1,
    AIM_WFX_ZVEC_RELAXED = 2,
    AIM_WFX_CC_LAMBDA_UNRELAXED = 3,
    AIM_WFX_EOM_CC_UNRELAXED = 4
} aim_wfx_density_kind;

/* The token of a density kind in WFX and AIM-H5 files (exact, case-sensitive; PRIMARY_ORBITALS for
 * AIM_WFX_DEFAULT_ORBITALS), NULL for a value that is no kind. */
AIM_API const char *aim_wfx_density_kind_token(int32_t density_kind);
/* The kind a token names, -1 for any other text. PRIMARY_ORBITALS, SCF and DHF name AIM_WFX_DEFAULT_ORBITALS. */
AIM_API int32_t aim_wfx_density_kind_from_token(const char *token);
/* 1 for a kind that names a state-specific 1-RDM block (every kind but AIM_WFX_DEFAULT_ORBITALS), 0 otherwise. */
AIM_API int32_t aim_wfx_density_kind_is_state_rdm(int32_t density_kind);
/* 1 when no pair density follows from a 1-RDM of this kind: a response density (ZVEC_RELAXED). A coupled-cluster 1-RDM
 * has a pair density only where its host wrote one of the same kind (aim_wfx_density_kind_is_coupled_cluster). 0 for the
 * others. */
AIM_API int32_t aim_wfx_density_kind_has_no_pair_density(int32_t density_kind);
/* 1 for the two coupled-cluster kinds (AIM_WFX_CC_LAMBDA_UNRELAXED, AIM_WFX_EOM_CC_UNRELAXED), 0 for the others. Their pair
 * density is the one their host wrote for the same state and kind, never an inferred one. */
AIM_API int32_t aim_wfx_density_kind_is_coupled_cluster(int32_t density_kind);

typedef enum {
    AIM_WFX_SELECT_STATE_ID = 1,
    AIM_WFX_SELECT_NATIVE_ROOT = 2
} aim_wfx_state_selector_mode;

#define AIM_WFX_STATE_TEXT_CAP 128

/* Exact WFX or AIM-H5 state selector. state_id is a file-local, zero-based int64 ID. Native-root selection requires the
 * producer's root number, its explicit 0/1 index base, and an exact symmetry token. density_kind distinguishes an
 * expectation 1-RDM, a relaxed response 1-RDM, or the file's primary orbital density. A missing or ambiguous match
 * is rejected; it never falls back to a file ordinal. */
typedef struct aim_wfx_state_selector {
    int32_t mode;                    /* enum aim_wfx_state_selector_mode */
    int32_t density_kind;            /* enum aim_wfx_density_kind */
    int64_t state_id;                /* used by AIM_WFX_SELECT_STATE_ID */
    int64_t native_root;             /* used by AIM_WFX_SELECT_NATIVE_ROOT */
    int32_t native_root_index_base;  /* 0 or 1, used by AIM_WFX_SELECT_NATIVE_ROOT */
    const char *symmetry;            /* exact, case-sensitive irrep; required for native-root selection */
} aim_wfx_state_selector;

/* Identity of the selected WFX or AIM-H5 state. state_id and native_root are -1 when unavailable; native_root_resolved
 * is then zero and native_root_index_base is -1. wfx_state and density_kind retain the selected source 1-RDM identity.
 * In a rewritten WFX, that source ordinal can refer to a block in the input file which is absent from the output; it is
 * provenance and does not select an RDM block in the output file. */
typedef struct aim_wfx_state_identity {
    int64_t state_id;
    int64_t native_root;
    int32_t native_root_index_base;
    int32_t native_root_resolved;
    int32_t wfx_state;
    int32_t density_kind;
    int32_t identity_record_present;
    int32_t solved;
    int32_t converged;
    int32_t selected;
    int32_t has_native_root;
    int32_t has_energy;
    double energy_hartree;
    int32_t has_multiplicity;
    int32_t multiplicity;
    int32_t has_spin_projection;
    double spin_projection;
    int32_t has_ensemble_id;
    int64_t ensemble_id;
    char ensemble_label[AIM_WFX_STATE_TEXT_CAP];
    int32_t has_ensemble_member;
    int32_t ensemble_member;
    int32_t has_ensemble_weight;
    double ensemble_weight;
    char producer[AIM_WFX_STATE_TEXT_CAP];
    char method[AIM_WFX_STATE_TEXT_CAP];
    char symmetry[AIM_WFX_STATE_TEXT_CAP];
    char spin_sector[AIM_WFX_STATE_TEXT_CAP];
    char state_label[AIM_WFX_STATE_TEXT_CAP];
    char data_status[AIM_WFX_STATE_TEXT_CAP];
} aim_wfx_state_identity;

/* Select one <State Specific 1-RDMs> block of a scalar or supported two-component WFX.
 * wfx_state is the positive file-local ordinal in the RDM block header. Solver root and symmetry belong to
 * the producer's state metadata. AIM_ERR_UNSUPPORTED means the requested state/kind is absent or the file
 * representation is unsupported. AIM_ERR_PARSE means the records are malformed or the selection is duplicated.
 * The ordinary loader continues to prefer the first ZVEC_RELAXED block, followed by the first CI_UNRELAXED block and
 * then the first coupled-cluster block (CC_LAMBDA_UNRELAXED or EOM_CC_UNRELAXED, whichever comes first). */
AIM_API aim_wfn *aim_wfn_load_wfx_state(const char *path, int32_t wfx_state, int32_t density_kind,
                                             int32_t *status_out);

/* Report the selected 1-RDM source. Both outputs are required. A rewritten WFX can retain this source as provenance
 * while carrying its numerical density in primary orbitals; the reported source ordinal need not name a block in that
 * rewritten file and never causes a missing block to be selected. When neither a selected source nor its provenance is
 * present, both outputs are zero and the function returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_wfn_get_wfx_state(const aim_wfn *wfn, int32_t *wfx_state_out, int32_t *density_kind_out);

/* Select by `<AIM RDM State Catalog>` identity. The returned handle retains native identity and reports the
 * one-based catalog ordinal separately from density kind and native root. State IDs are file-local zero-based
 * int64 values; root selection requires exact symmetry and the recorded root index base. Legacy files without
 * identity records remain loadable by the ordinal API above; this exact-identity API returns AIM_ERR_UNSUPPORTED
 * when the requested mapping is absent. */
AIM_API aim_wfn *aim_wfn_load_wfx_state_identity(
    const char *path, const aim_wfx_state_selector *selector, int32_t *status_out);
/* Returns AIM_OK for any valid handle; absent catalog identity is reported with identity_record_present == 0 and
 * state_id/native_root == -1 while retaining the legacy WFX ordinal and density kind when known. */
AIM_API int32_t aim_wfn_get_wfx_state_identity(
    const aim_wfn *wfn, aim_wfx_state_identity *identity_out);

/* Load one explicitly selected state-specific 1-RDM from a four-component WFX as a density-only J^0 field.
 * This returns a distinct handle, never aim_wfn: its scalar output is J^0 = psi^dagger psi, formed from both
 * large and small components. wfx_state is a positive file-local <KRDM Block> ordinal; density_kind is the exact,
 * case-sensitive token in that block. There is no implicit first-block or occupation-only selection. The handle
 * retains that identity; source root/symmetry are reported only when the WFX contains matching COSCI provenance.
 * The direct field API provides rho and analytic Cartesian derivatives through order two. It does not supply the
 * relativistic kinetic operator, G/K, exchange, BIE energy, or source-solver energy. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state(
    const char *wfx_path, int32_t wfx_state, const char *density_kind, int32_t *status_out);
/* Load a 4c density while selecting its matching active 2-RDM independently. wfx_state is positive
 * and local to the KRDM sequence; pair_wfx_state is zero or a positive ordinal local to the K2RDM
 * sequence. Zero selects no stored K2RDM; ordinary determinant inference remains available when
 * the selected 1-RDM determines the pair. The legacy load_state API retains same-ordinal behavior. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state_pair(
    const char *wfx_path, int32_t wfx_state, const char *density_kind,
    int32_t pair_wfx_state, int32_t *status_out);
/* Resolve the exact catalog state in a WFX or AIM-H5 file on frame zero.
 * The matching electronic 1-RDM and 2-RDM have independent WFX ordinals.
 * An absent or ambiguous binding returns an error rather than selecting another
 * state. identity_out is optional and receives the selected identity on success. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state_identity(
    const char *path, const aim_wfx_state_selector *selector,
    aim_wfx_state_identity *identity_out, int32_t *status_out);
/* Choose the state used by project integration on frame zero. Honor the catalog's
 * explicit selected state when present. For legacy files without a selection,
 * prefer state 1 CI_UNRELAXED with an active 2-RDM, then state 1 ZVEC_RELAXED,
 * then state 1 CI_UNRELAXED, then the first block or explicit DHF occupations. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_project_state(const char *path, int32_t *status_out);
AIM_API void aim_wfx_4c_density_destroy(aim_wfx_4c_density *density);
/* Borrow the charges of the real nuclear centres, in the same order as
 * aim_wfx_4c_density_as_source(). The array is valid for the handle lifetime. */
AIM_API int32_t aim_wfx_4c_density_get_real_nuclear_charges(
    const aim_wfx_4c_density *density, int32_t *n_centers_out, const double **charges_out);
/* The omitted repulsion among external point charges of a four-component density: as
 * aim_wfn_external_charge_self_energy (the roles are those of aim_wfn_center_role). */
AIM_API int32_t aim_wfx_4c_density_external_charge_self_energy(
    const aim_wfx_4c_density *density, double *energy_out, int32_t *n_external_out);
/* Return the catalog identity of the density actually loaded. Legacy selection
 * reports identity_record_present == 0 and retains the file ordinal and kind. */
AIM_API int32_t aim_wfx_4c_density_get_state_identity(
    const aim_wfx_4c_density *density, aim_wfx_state_identity *identity_out);
AIM_API int32_t aim_wfx_4c_density_get_state(
    const aim_wfx_4c_density *density,
    int32_t *wfx_state_out,
    char *density_kind_out,
    int32_t density_kind_capacity,
    int32_t *source_root_out,
    int32_t *source_symmetry_out,
    double *electron_count_out,
    double *rdm_trace_out);

/* Copy the selected state's spinor 1-RDM exactly as the loader read it: element (i, j) of the file's <Real Part> and
 * <Imag Part> goes to re_out[i * n + j] and im_out[i * n + j], with spinors in the file's order. n_spinors_out is
 * required and receives n. Pass both arrays NULL to query n; otherwise both are required, and capacity, the length of
 * each, must be at least n * n (AIM_ERR_RANGE if not). */
AIM_API int32_t aim_wfx_4c_density_get_rdm(
    const aim_wfx_4c_density *density,
    int32_t *n_spinors_out,
    int32_t capacity,
    double *re_out,  /* nullable together with im_out: [n * n] */
    double *im_out); /* nullable together with re_out: [n * n] */

AIM_API int32_t aim_wfx_4c_density_xc_info(
    const aim_wfx_4c_density *density,
    int32_t *xc_tier_out,
    double *trunc_residual_out,
    double *lambda_c_out);

AIM_API int32_t aim_wfx_4c_density_eval_pair_density(
    const aim_wfx_4c_density *density,
    aim_int n_pts,
    const double *r1_xyz_bohr,
    const double *r2_xyz_bohr,
    double *rho2_out,
    double *rho2_hartree_out,
    double *rho2_xc_out);

/* -------------------------------------------------------------------------
 * State checks: an exported state against the source program's own data
 * ------------------------------------------------------------------------- */
/* These functions compare arrays the caller supplies; reading the source program's files is the caller's task.
 * Complex matrices are row-major, with real and imaginary parts in separate arrays, and a modulus is hypot(re, im).
 * Each function returns AIM_OK whenever its inputs are valid, whatever the verdict, which is in the report; invalid
 * or non-finite inputs give AIM_ERR_ARG. */

/* The source matrix N is given in the WFX spinor order (n x n), */
#define AIM_STATE_NATIVE_SPINOR 1
/* or as a real (n/2) x (n/2) Kramers-pair matrix P, expanded to N(2p, 2q) = N(2p+1, 2q+1) = P(p, q)/2 and zero
 * elsewhere: spinors 2p and 2p+1 form pair p (a spin-free density summed over spin, as for MP2 with nz = 1). */
#define AIM_STATE_NATIVE_KRAMERS_PAIR 2

typedef struct aim_state_rdm_report {
    int32_t n_spinors;
    int32_t matches;                    /* max_abs_difference <= tolerance */
    int32_t control_supplied;
    int32_t control_rejected;           /* a control was supplied and its difference exceeds the tolerance */
    double  max_abs_difference;         /* max over i, j of |W(i,j) - N(i,j)| */
    double  control_max_abs_difference; /* the same for the control; 0 when none was supplied */
    double  wfx_hermiticity;            /* max over i, j of |W(i,j) - conj(W(j,i))| */
    double  native_hermiticity;         /* the same for N */
    double  wfx_trace_re, wfx_trace_im;
    double  native_trace_re, native_trace_im;
} aim_state_rdm_report;

/* Spinor 1-RDM check, for any route that exports one selected state (MP2, CCSDG, COSCI, LUCIAREL): compares the WFX
 * matrix W (n x n; from aim_wfx_4c_density_get_rdm, for instance) with the source program's matrix N, given in
 * native_form. An optional control, a deliberately wrong matrix in the same form, must be rejected. native_im and
 * control_im may be NULL for a real matrix and must be NULL in the Kramers-pair form; control_re NULL means no
 * control. tolerance must be positive. */
AIM_API int32_t aim_state_check_rdm(
    int32_t n_spinors,
    const double *wfx_re,
    const double *wfx_im,
    int32_t native_form,
    const double *native_re,
    const double *native_im,  /* nullable */
    const double *control_re, /* nullable */
    const double *control_im, /* nullable */
    double tolerance,
    aim_state_rdm_report *report_out);

typedef struct aim_state_spectral_report {
    int32_t n_negative_occupations;
    int32_t occupations_admissible; /* negative_occupation_l1 and -occupation_min are <= occupation_bound */
    int32_t within_bound;           /* residual_max and residual_frobenius <= residual_bound */
    int32_t n_negative_weights;
    double  occupation_min, occupation_max;
    double  negative_occupation_l1; /* minus the sum of the negative occupations */
    double  residual_max;           /* max over i, j of |R(i,j) - D(i,j)|, with R = V diag(occupations) V^H */
    double  residual_frobenius;     /* Frobenius norm of R - D */
    double  residual_bound;         /* 100 DBL_EPSILON n max(1, max over i, j of |D(i,j)|) */
    double  negative_weight_sum;    /* sum of the negative channel weights */
} aim_state_spectral_report;

/* Spectral check (COSCI): the recorded natural occupations and natural spinors must rebuild the source 1-RDM D
 * (n x n). V is n x n_support, row-major (V(i,k) at v[i * n_support + k]), with 1 <= n_support <= n. weights are the
 * signed channel weights (n_weights >= 0, NULL when n_weights is 0); their negative entries are counted and summed.
 * occupation_bound must be positive. */
AIM_API int32_t aim_state_check_spectral(
    int32_t n,
    int32_t n_support,
    const double *d_re,
    const double *d_im,
    const double *v_re,
    const double *v_im,
    const double *occupations,
    double occupation_bound,
    int32_t n_weights,
    const double *weights, /* nullable when n_weights is 0 */
    aim_state_spectral_report *report_out);

/* Tolerances of the SCF reference check. A scaled comparison of two numbers a and b has the value
 * |a - b| / (atol + rtol max(|a|, |b|)) and passes when the maximum of its values is <= 1. The fifth tolerance bounds
 * a relative Frobenius difference directly. The numbers in brackets are the published bounds, which a NULL pointer
 * selects; a tolerance that is supplied must be finite and positive. */
typedef struct aim_state_scf_tolerances {
    double occupation_atol, occupation_rtol; /* pair occupations (1e-13, 1e-13) */
    double energy_atol, energy_rtol;         /* pair energies (1e-10, 1e-12) */
    double rdm_relative_frobenius;           /* primitive 1-RDMs, large and small component each (1e-12) */
    double density_atol, density_rtol;       /* density at the probe points (2e-10, 2e-11) */
} aim_state_scf_tolerances;

/* Every difference is the WFX side minus the native side, and the report gives its absolute value. A "_scaled" field is
 * the maximum of the scaled differences described at aim_state_scf_tolerances. */
typedef struct aim_state_scf_report {
    int32_t n_pairs;
    int32_t n_probes;
    int32_t occupations_match;  /* occupation_max_scaled <= 1 */
    int32_t energies_match;     /* energy_max_scaled <= 1 */
    int32_t rdm_match;          /* large_relative_frobenius and small_relative_frobenius <= rdm_relative_frobenius */
    int32_t density_match;      /* density_max_scaled <= 1 */
    double  occupation_max_abs, occupation_max_scaled; /* over the pairs k: |WFX n_k - native n_k| */
    double  energy_max_abs, energy_max_scaled;         /* over the pairs k: |WFX energy - native energy| */
    double  large_max_abs;                             /* max over p, q of |D_WFX(p, q) - D_native(p, q)|, large */
    double  large_relative_frobenius;                  /* ||D_WFX - D_native||_F / max(1, ||D_WFX||_F, ||D_native||_F) */
    double  small_max_abs;                             /* the same two numbers for the small component */
    double  small_relative_frobenius;
    double  density_max_abs, density_max_scaled;       /* over the probes j: |rho_WFX(j) - rho_native(j)| */
    double  wfx_electrons, native_electrons;           /* the sums of the WFX and of the native pair occupations */
} aim_state_scf_report;

/* SCF reference check, for a Kramers-restricted four-component SCF reference exported as Kramers pairs: compares the
 * pair occupations, the pair energies, the spin-summed primitive 1-RDMs and the density at fixed probe points of the
 * WFX with those of the source program's own orbitals.
 *
 * n_large and n_small are the numbers of primitives of the large and the small component, one shared primitive basis
 * for both sides. The caller has already unfolded the source program's contracted orbitals onto the WFX primitives, so
 * that wfx_large and native_large (and wfx_small and native_small) have the same shape [n_pairs][n_prim][4] and refer
 * to the same primitives in the same order; large_values and small_values are the primitives themselves, evaluated at
 * the probe points, [n_probes][n_prim] (the caller fixes the points). This function does no unfolding and reads no
 * files. All arrays are row-major; the four numbers of a primitive are the quaternion components Q0 to Q3 of one pair.
 * The pairs are the electronic Kramers pairs, in the same order on both sides. Occupations are in electrons (2 for a
 * filled pair), so that they sum to the electron count.
 *
 * For each side and for each component the primitive 1-RDM is D(p, q) = sum over the pairs k of n_k times the sum over
 * c = 0..3 of Q[k][p][c] Q[k][q][c], with n_k the occupation of that side's pair k. It does not change when the
 * quaternion components of a pair are rotated by a phase, (Q0, Q1) and (Q2, Q3) each as a plane rotation by that
 * phase, so the arbitrary phase of each pair cannot make a correct export fail. The density at probe j is
 * rho(j) = sum over p, q of chi_L[j][p] D_L(p, q) chi_L[j][q] plus the same sum for the small component.
 *
 * tolerances is nullable: NULL selects the published bounds named in aim_state_scf_tolerances, which are, for the
 * occupations 1e-13 absolute and 1e-13 relative, for the energies 1e-10 absolute and 1e-12 relative, for the
 * primitive 1-RDM relative Frobenius difference 1e-12, and for the density 2e-10 absolute and 2e-11 relative. Each
 * scaled difference is |a - b| / (atol + rtol max(|a|, |b|)) and passes when its maximum is <= 1, with the comparison
 * done on the doubles themselves.
 *
 * Every sum runs in a fixed serial order (pairs, then primitives, then probes, each in ascending index), so repeated
 * calls agree bit for bit. Memory beyond the inputs is O(n_large + n_small + n_probes): the 1-RDMs are built one row at
 * a time. The function returns AIM_OK for valid input, whatever the verdicts, which are in the report; a null
 * pointer, a count below 1, a size that overflows, a non-finite input or an invalid tolerance gives AIM_ERR_ARG, and
 * a failed allocation AIM_ERR_NOMEM. */
AIM_API int32_t aim_state_check_scf(
    int32_t n_pairs,
    int32_t n_large,
    int32_t n_small,
    int32_t n_probes,
    const double *wfx_occupations,    /* [n_pairs] */
    const double *native_occupations, /* [n_pairs] */
    const double *wfx_energies,       /* [n_pairs] */
    const double *native_energies,    /* [n_pairs] */
    const double *wfx_large,          /* [n_pairs][n_large][4] */
    const double *native_large,       /* [n_pairs][n_large][4] */
    const double *wfx_small,          /* [n_pairs][n_small][4] */
    const double *native_small,       /* [n_pairs][n_small][4] */
    const double *large_values,       /* [n_probes][n_large] */
    const double *small_values,       /* [n_probes][n_small] */
    const aim_state_scf_tolerances *tolerances, /* nullable: the published bounds */
    aim_state_scf_report *report_out);

/* ---- The registry of candidate selector fields (First Principles page, section 9) -----------------------------------
 * A selector is the scalar field whose gradient flow defines the atoms. A candidate is scored by five marks:
 * M1 its boundary term is the one a deformation class of the axioms produces; M2 the regional kinetic and virial
 * energies close without anomaly; M3 it is nonnegative; M4 its basins partition space and are fixed by their peaks;
 * M5 charge may cross its boundary. A mark counts when it is shown to hold or does not apply to the field;
 * an open or failed mark does not count. Five marks: green (an admissible
 * selector); four: yellow (provisional: use it only with the failed mark reported on every result); three or fewer: red
 * (a diagnostic, never an atom definition). best_case_tier is the tier if every open mark were shown. The data is
 * site/first-principles/selectors.json and the table is generated from it; the functions evaluate no field. All
 * strings are static and owned by the library. */
enum { AIM_MARK_NO = 0, AIM_MARK_YES = 1, AIM_MARK_NA = 2, AIM_MARK_OPEN = 3 };
enum { AIM_TIER_RED = 0, AIM_TIER_YELLOW = 1, AIM_TIER_GREEN = 2 };

typedef struct aim_selector_info {
    const char *id;           /* short identifier, for example "rho" or "rho_u" */
    const char *alias;        /* the project's other name for the field, or "" */
    const char *field;        /* the field in words and symbols */
    const char *slice;        /* the slice it needs: "none", "named u", "body frame" or "laboratory frame" */
    int32_t     marks[5];     /* M1..M5: AIM_MARK_NO, _YES, _NA or _OPEN */
    int32_t     marks_met;    /* the number of marks equal to AIM_MARK_YES or AIM_MARK_NA */
    int32_t     tier;         /* AIM_TIER_GREEN, _YELLOW or _RED, from marks_met */
    int32_t     best_case_tier; /* the tier if every open mark were shown to hold */
    const char *verdict;      /* "admissible", "provisional", "diagnostic" or "open" */
    const char *note;         /* a remark, or "" */
} aim_selector_info;

AIM_API int32_t aim_selector_count(void);
/* Copy entry `index` (0 .. count-1) into *out. AIM_OK, or AIM_ERR_ARG for a null pointer or a bad index. */
AIM_API int32_t aim_selector_get(int32_t index, aim_selector_info *out);
/* The index of the entry with this id, or -1 if there is none. */
AIM_API int32_t aim_selector_find(const char *id);
/* The tier that five marks give under the rule above (a pure function of the marks), or AIM_ERR_ARG for null. */
AIM_API int32_t aim_selector_tier_of_marks(const int32_t marks[5]);

/* Export atom-centered primitives. Floating centers return AIM_ERR_UNSUPPORTED.
 * Wide-WFN holds real orbitals of Keith types 1..84. An imaginary coefficient,
 * higher Cartesian power, or EDF core density requires AIM-WFX-3.0. */
AIM_API int32_t aim_wfn_write_wide_wfn(const aim_wfn *wfn, const char *path);
AIM_API int32_t aim_wfn_write_wfx3(const aim_wfn *wfn, const char *path);

/* AIM-WFX-3.0 Electromagnetic Fields, Pulses, Frequency Response RDMs & Trajectory Frames */
enum aim_em_envelope {
    AIM_EM_ENV_STATIC      = 0,
    AIM_EM_ENV_CW          = 1, /* A * cos(omega*(t - t0) + phase) */
    AIM_EM_ENV_GAUSSIAN    = 2, /* A * exp(-0.5*((t - t0)/sigma)^2) * cos(...) */
    AIM_EM_ENV_SIN2        = 3, /* A * sin^2(pi*(t - t0)/dur) * cos(...) inside [t0, t0+dur] */
    AIM_EM_ENV_TRAPEZOIDAL = 4  /* 10% ramp-up, 80% flat-top, 10% ramp-down over [t0, t0+dur] */
};

typedef struct aim_em_pulse_mode {
    int32_t envelope;        /* enum aim_em_envelope */
    double  omega_au;
    double  damping_au;
    double  t0_au;
    double  duration_au;     /* sigma (GAUSSIAN) or full pulse width (SIN2 / TRAPEZOIDAL) */
    double  phase_rad;
    double  e_re[3];
    double  e_im[3];
    double  b_re[3];
    double  b_im[3];
    double  a_re[3];
    double  a_im[3];
} aim_em_pulse_mode;

/* A state with london_giao set and a nonzero bfield has London orbitals: each basis function carries the phase
 * exp(-(i/2) (B x (R - O)) . r) of its centre R, O the gauge origin (the origin of the frame without one), and its kinetic
 * energy is that of the mechanical momentum -i grad + (1/2) B x (r - O) (CONVENTIONS.md Section 4.12). aim_wfn_set_em_field
 * then takes the electron count and the orthonormality of the state from the London overlap and withholds its pair density. */
typedef struct aim_em_field_spec {
    double   efield[3];
    double   bfield[3];
    double   gauge_origin[3];
    int32_t  has_gauge_origin;
    double   vec_potential[3];
    int32_t  has_vec_potential;
    int32_t  london_giao;
    double   time_au;
    int32_t  time_step_index;
    int32_t  n_pulse_modes;
} aim_em_field_spec;

typedef struct aim_freq_response_meta {
    int32_t block_index;
    char    label[64];
    double  omega_au;
    double  damping_au;
    int32_t is_4c;
    int32_t dim;
} aim_freq_response_meta;

typedef struct aim_wfx_frame_meta {
    int32_t frame_index;
    int32_t time_step_index;
    double  time_au;
    int32_t has_nuclear_velocities;
    int32_t has_external_field;
} aim_wfx_frame_meta;

AIM_API int32_t aim_wfn_get_em_field(const aim_wfn *wfn, aim_em_field_spec *spec_out);
AIM_API int32_t aim_wfn_set_em_field(aim_wfn *wfn, const aim_em_field_spec *spec);
AIM_API int32_t aim_wfn_get_em_pulse_modes(
    const aim_wfn *wfn, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out);
AIM_API int32_t aim_wfn_set_em_pulse_modes(
    aim_wfn *wfn, int32_t n_modes, const aim_em_pulse_mode *modes);

AIM_API int32_t aim_wfx_4c_density_get_em_field(
    const aim_wfx_4c_density *density, aim_em_field_spec *spec_out);
AIM_API int32_t aim_wfx_4c_density_get_em_pulse_modes(
    const aim_wfx_4c_density *density, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out);

AIM_API int32_t aim_em_field_eval_point(
    const aim_em_field_spec *spec,
    int32_t n_modes,
    const aim_em_pulse_mode *modes,
    double time_au,
    const double xyz_bohr[3],
    double e_out3[3],
    double b_out3[3],
    double a_out3[3]);

AIM_API int32_t aim_wfn_freq_response_1rdm_count(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_get_freq_response_1rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);
AIM_API int32_t aim_wfn_freq_response_2rdm_count(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_get_freq_response_2rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);

AIM_API int32_t aim_wfx_4c_density_freq_response_1rdm_count(const aim_wfx_4c_density *density);
AIM_API int32_t aim_wfx_4c_density_get_freq_response_1rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);
AIM_API int32_t aim_wfx_4c_density_freq_response_2rdm_count(const aim_wfx_4c_density *density);
AIM_API int32_t aim_wfx_4c_density_get_freq_response_2rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);

AIM_API int32_t aim_wfx_frame_count(const char *wfx_path, int32_t *status_out);
AIM_API aim_wfn *aim_wfx_load_frame(
    const char *wfx_path, int32_t frame_index, aim_wfx_frame_meta *meta_out, int32_t *status_out);
AIM_API int32_t aim_wfn_get_frame_meta(
    const aim_wfn *wfn, aim_wfx_frame_meta *meta_out, double *vel_out3n);
AIM_API int32_t aim_wfn_set_nuclear_velocities(aim_wfn *wfn, const double *vel_3n);
AIM_API int32_t aim_wfx_4c_frame_count(const char *wfx_path, int32_t *status_out);
AIM_API aim_wfx_4c_density *aim_wfx_4c_load_frame(
    const char *wfx_path, int32_t frame_index, int32_t wfx_state, const char *density_kind,
    aim_wfx_frame_meta *meta_out, int32_t *status_out);
/* Create a scalar WFX trajectory or append a complete scalar frame. An existing standalone WFX is
 * frame zero. Nuclear coordinates, orbital count and occupations may vary. Nuclear charges and
 * ordered primitive center indices, Cartesian powers and exponents must match frame zero
 * (AIM_ERR_ARG for a mismatch). A failed append preserves the previous file. */
AIM_API int32_t aim_wfx_append_frame(
    const char *wfx_path, const aim_wfn *frame_wfn, const aim_wfx_frame_meta *meta);

AIM_API int32_t aim_wfn_nao(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_natoms(const aim_wfn *wfn);

/* The speed of light, in atomic units, that the state is evaluated with: the value that the state declares (the second
 * field of <Relativistic Hamiltonian>, <Speed of Light au>, /system/c_au of an aimh5, or a model c of aim's own
 * calculation) and AIM_C_AU for one that declares none. 0.0 for a NULL handle. Never replaced by AIM_C_AU inside aim
 * when the state declares another value (CONVENTIONS.md Section 3.2). */
AIM_API double aim_wfn_speed_of_light(const aim_wfn *wfn);

/* The speed of light that a wavefunction file declares, for a program that tells its user which value is assumed.
 * wfx_path is a .wfx, an .aimh5 (which always records /system/c_au) or a .json container. relativistic_out: 1 if the
 * file has spinor (two- or four-component) blocks. declared_out: 1 if it states c (the second field of
 * <Relativistic Hamiltonian>, <Speed of Light au>, or the aimh5 record), 0 if aim substitutes AIM_C_AU. c_au_out: the
 * value aim evaluates the file with. Any output may be NULL. AIM_OK, AIM_ERR_ARG, AIM_ERR_IO, AIM_ERR_PARSE (a
 * declaration that is not a positive number or contradicts another, as when loading). */
AIM_API int32_t aim_wfx_speed_of_light(
    const char *wfx_path, int32_t *relativistic_out, int32_t *declared_out, double *c_au_out);
AIM_API double  aim_wfn_nelec(const aim_wfn *wfn);

/* Whether the pair density of the handle is unavailable, and why: 1 when it is (every BIE request then returns
 * AIM_ERR_UNSUPPORTED), 0 when the handle carries a pair density, or needs none (one electron). reason_out (nullable)
 * receives a short name when the loader knows one, "" otherwise. For a one-electron state the pair channel is exact only
 * for a one-electron Hamiltonian with no exchange-correlation functional and an all-electron potential: the loader names
 * exchange_correlation_functional (a declared functional other than Hartree-Fock, or a Kohn-Sham model),
 * pseudopotential (<AIM Potential Family> other than ALL or GHOST), effective_core_potential (an <EDF> core or an ECP
 * label) and declared_by_host (<AIM Pair Density Unavailable>), CONVENTIONS 4.2. Negative on a null handle. */
AIM_API int32_t aim_wfn_pair_density_unavailable(const aim_wfn *wfn, char *reason_out, size_t cap);
AIM_API void    aim_wfn_destroy(aim_wfn *wfn);

/* ---- Foreign-format import: the Molden reader (CONVENTIONS.md, "Molden Import and Its Convention Guard") -------------------
 * A Molden file holds the basis shells, the orbitals and their occupations, and nothing of the method, the charge or the
 * multiplicity. The import turns it into the raw Cartesian-primitive handle that a WFX file gives, with the spin labels of
 * its Alpha and Beta orbitals, the contracted-shell archive, and a record of what it did (aim_import_record).
 * Supported: [Atoms] (AU or Angs), [GTO] with s, p, d, f, g, h and sp shells, [MO] with Sym=, Ene=, Spin= and Occup=
 * (restricted, unrestricted and natural-orbital files), and the shell-type keywords [5D], [5D7F], [5D10F], [7F], [9G]
 * and the explicit [6D], [10F], [15G] (a keyword that is absent means Cartesian d, f and g, as the format says). The h
 * shell is spherical when [9G] is given. The orbitals are first read in the convention of the format's page (normalized
 * contracted functions, Cartesian d, f, g in the order listed there, spherical functions in the order m = 0, +1, -1, +2, -2,
 * ... with no sign change). If their overlap matrix is not the unit matrix (largest deviation above 1e-6), the
 * convention guard tries the listed variants of the normalization, of the Cartesian order and of the spherical signs
 * (CONVENTIONS.md lists them, and which of them a real exporter file has verified), over every orbital of the file,
 * virtual ones included. It takes the variant that restores orthonormality when exactly one density results; when none
 * does, or several give different densities, the file is refused by name.
 * Refused by name (aim_last_error_detail begins "molden refused [<code>]"): ecp_section, ecp_charge_column,
 * ecp_core_basis (a [Pseudo], [Core] or [Nval] section, an [Atoms] charge column that differs from the element's, an atom of
 * Z >= 3 whose basis has no s function tight enough for its 1s core), charge_out_of_range, non_integer_electrons,
 * sto_basis, unsupported_shell, cartesian_h, missing_section, ao_count, orthonormality, ambiguous_convention,
 * declaration_refused. */
#define AIM_IMPORT_TEXT_CAP 128

/* What an import did. present is 0 for a handle that did not come from a foreign format (every other field is then zero or
 * empty). The record is kept in the WFX (<AIM Import Record>) and AIM-H5 (/system/import_record) the import writes. */
typedef struct aim_import_record {
    int32_t present;
    char    source_format[24];   /* "molden" */
    char    program[64];         /* the exporter the file names ([Program] or a recognized title line); "" if it names none */
    char    dialect[24];         /* "standard": the format's own convention; "variant": another convention of the guard's list */
    char    normalization[AIM_IMPORT_TEXT_CAP]; /* primitives=normalized|unnormalized contraction=unit|as-given cartesian=unit|axial|unity */
    char    ordering[AIM_IMPORT_TEXT_CAP];      /* e.g. "cartesian d,f,g=molden,molden,molden spherical signs=molden" */
    double  ortho_error_before;  /* eps_ovlp of the standard convention: max |<i|j> - delta_ij| over the orbitals of each spin */
    double  ortho_error_after;   /* eps_ovlp of the convention used (equal to ortho_error_before when dialect is standard) */
    int32_t repaired;            /* 1 when the convention used is not the standard one */
    double  implied_charge;      /* sum of the nuclear charges minus the sum of the occupations */
    int32_t n_orbitals_file;     /* orbitals in the file, occupied or not */
    int32_t declared_determinant;/* 1: the caller declared the state a single Hartree-Fock determinant and the occupations are
                                  * integers: the pair density is that determinant's ("pair density from a user-declared single
                                  * determinant"); 0: the file names no method and the pair density is unavailable */
} aim_import_record;

enum aim_molden_declaration {
    AIM_MOLDEN_DECLARE_NONE = 0, /* the pair density of the state is unavailable (reason molden_no_method_record) */
    AIM_MOLDEN_DECLARE_HF   = 1  /* the state is one Hartree-Fock determinant: closed shell (occupations 0 and 2, at most one 1)
                                  * or spin-labelled (Alpha and Beta orbitals, occupations 0 and 1). Anything else, fractional
                                  * occupations included, is refused with AIM_ERR_UNSUPPORTED (declaration_refused) */
};

typedef struct aim_molden_options {
    int32_t declare_determinant; /* enum aim_molden_declaration */
} aim_molden_options;

/* 1 when the file is a Molden file: its name ends in .molden or .molden.input (any case), or its first non-blank line is
 * [Molden Format]. 0 for anything else, a missing file included. The test reads at most the first kilobyte. */
AIM_API int32_t aim_is_molden_file(const char *path);

/* Read a Molden file and write the AIM-WFX-3.0 file that aim_wfn_load_file reads from it (the same text that every
 * command that takes a .molden path works on). options may be NULL (no declaration). record_out (nullable) receives the
 * import record. AIM_OK, or AIM_ERR_ARG, AIM_ERR_IO, AIM_ERR_PARSE, AIM_ERR_UNSUPPORTED (refused by name: see above). */
AIM_API int32_t aim_molden_to_wfx(
    const char *molden_path, const char *wfx_path, const aim_molden_options *options, aim_import_record *record_out);

/* The record of the import that made the handle (from a .molden, or a WFX or AIM-H5 that the import wrote). AIM_OK with
 * present 0 for a handle that has none; AIM_ERR_ARG for a null argument. */
AIM_API int32_t aim_wfn_get_import_record(const aim_wfn *wfn, aim_import_record *record_out);

/* Flexible .xyz Parser (0, 1, 2, or arbitrary comment/header lines; Angstrom default or Bohr keyword) */
typedef struct aim_xyz_geometry {
    char    title[256];
    int32_t n_atoms;
    int32_t net_charge;
    int32_t multiplicity;      /* 0 when unspecified; use the lowest spin compatible with the electron count */
    int32_t units_were_bohr;
    int32_t n_header_lines;
    double *atomic_Z;         /* [n_atoms] */
    double *nuclear_mass_au;  /* [n_atoms], H/D/T nuclear mass, zero for ghost, NaN for unspecified heavier isotope */
    double *atom_xyz_bohr;    /* [3 * n_atoms] */
} aim_xyz_geometry;

AIM_API void aim_xyz_geometry_free(aim_xyz_geometry *g);
AIM_API int32_t aim_xyz_parse_buffer(
    const char *buf,
    size_t len,
    int32_t frame_index,
    aim_xyz_geometry *out);
AIM_API int32_t aim_xyz_parse_file(
    const char *path,
    int32_t frame_index,
    aim_xyz_geometry *out);
AIM_API aim_wfn *aim_wfn_from_xyz_file(
    aim_ctx *ctx,
    const char *xyz_path,
    int32_t charge_override_opt,
    int32_t has_charge_override,
    int32_t mult_override,
    double *scf_energy_out,
    int32_t *status_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_WFN_H */
