/*
 * gasscf_magnetic.h — static magnetic response of a state-averaged GAS state (CP-SA-GASSCF, London orbitals)
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_MAGNETIC_H_PUBLIC
#define AIM_GASSCF_MAGNETIC_H_PUBLIC

#include "aim/gasscf_ensemble.h"
#include "aim/observables.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The first-order response of a converged state-averaged GAS state to a uniform magnetic field B (atomic units, B = b;
 * the Hamiltonian is H(0) + A.p + A^2/2 with A = B x (r - O) / 2, nonrelativistic, spin-free orbital Zeeman term) is
 * purely imaginary. Its variables are the imaginary-symmetric orbital rotations i(E_pq + E_qp) of the non-redundant
 * orbital pairs and one imaginary CI tangent per root; with London (GIAO) orbitals the field moves every basis function
 * by the phase exp(i b k.(r - R)), k = (R - O) x e_b / 2 (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF). The solution gives the first-order
 * density D1 of every state and of the average, which aim_eval_magnetic_response then uses exactly as it uses the
 * coupled-perturbed Hartree-Fock density: induced current, shielding, the current-moment magnetizability (London) and their
 * basin partition. A single determinant that is a minimum (a CAS(2,1) of a closed shell) reproduces the CPHF response of
 * aim_eval_magnetic_response to rounding.
 *
 * The magnetizability that comes out is always the current-moment magnetizability (London): chi_ab = (1/2c) int (r - R_charge) x
 * j^(b) d3r, the moment of the induced current of the first-order density about the centre of nuclear charge R_charge, whatever
 * the gauge origin O (the aim definition). The induced current is a property of the state, but its integral does not vanish in a
 * finite basis, so a moment about O would follow O: O enters the London phases, the Zeeman term and the diamagnetic term of the
 * current only, and chi, the flux term of the Keith-Bader partition (its lever arm is about R_charge) and every shielding are the
 * same for every O. When london = 0 (common gauge origin), the moment is taken about the gauge origin O so it equals the
 * energy-curvature magnetizability -d2E/dB2 about O. In a finite London basis chi is not -d2E/dB2, which adds the field dependence
 * of the basis (dE/dB = -m + P with a Pulay-type term P; its derivative holds second-order London integrals and the first-order
 * London tensors contracted with the Zeeman term and the first-order density). The two are equal when the basis does not move
 * and the moments are about one point: for the field along the axis of a linear molecule when every centre and O are on the axis
 * and the state keeps the axial symmetry (the London phases vanish for collinear centres in an axial field); and, without London
 * orbitals, for the common gauge origin O. They differ otherwise, perpendicular to the axis with London orbitals (CONVENTIONS.md,
 * Section 9, Magnetic coupled-perturbed state-averaged GASSCF, and the manual give H2, CO and HF against Dalton 2026.0-dev). The
 * energy curvature comes with stream 7b.
 *
 * Degenerate multiplets of the ensemble follow the electric response: equal-weight complete multiplets are analytic, a
 * multiplet with unequal weights (status AIM_ERR_PRECISION, detail "degenerate_cluster_unequal_weights") or with a partner
 * outside the ensemble ("degenerate_partner_outside_ensemble") is refused, as is a singular Schur complement
 * ("mag_null_orbital_mode"). */

typedef struct aim_gasscf_magnetic_options {
    int32_t london;                 /* 1: London (GIAO) orbitals; 0: one common gauge origin. Default 1 */
    int32_t use_gauge_origin;       /* 0: the centre of nuclear charge; 1: gauge_origin (frame of the seed): the origin O of the vector
                                       potential and the London phases; with london=1 the moment stays about R_charge, with london=0 about O */
    double  gauge_origin[3];
    double  degeneracy_tolerance;   /* hartree; <= 0 selects 1e-8 */
    size_t  max_bytes;              /* limit of the dense integral tensor of the extended basis; 0 selects 6 GiB */
    int32_t resolvent;              /* 0: dense up to 1024 determinants, matrix-free above; 1: dense; 2: matrix-free */
    int32_t reserved[7];
} aim_gasscf_magnetic_options;

/* Fill `options` with the defaults: London orbitals (london = 1), the gauge origin at the centre of nuclear charge
 * (use_gauge_origin = 0), degeneracy_tolerance 1e-8 hartree, a 6 GiB limit of the dense extended-basis integral tensor and the
 * resolvent chosen by size (0). A null pointer is ignored. */
AIM_API void aim_gasscf_magnetic_options_default(aim_gasscf_magnetic_options *options);

typedef struct aim_gasscf_magnetic_report {
    int32_t status;
    size_t  n_states;
    int32_t n_orbital_pairs;
    int32_t negative_orbital_curvatures;     /* negative eigenvalues of the Schur-complemented Hessian */
    double  minimum_abs_orbital_curvature;   /* NaN without pairs */
    double  maximum_abs_orbital_curvature;
    int32_t n_multiplets;                    /* degenerate equal-weight multiplets inside the ensemble */
    int32_t diagnostics;                     /* bit 0: negative curvature; 1: mag_small_gap_unequal_weights;
                                                2: mag_quasi_degenerate_multiplet; 3: mag_small_gap_outside_ensemble */
    double  max_equation_residual;           /* orbital equation with the final CI response */
    double  max_ci_residual;                 /* the larger of (a) the residual max|H c - E c| of the CI vectors of the roots (refused
                                                above 1e-6) and (b) the residual of the resolvent equations: absolute (max-norm) with
                                                the dense resolvent; relative to the source, in the norm that MINRES minimizes, with the
                                                matrix-free one (refused above 1e-9) */
    double  orbital_gradient_max;            /* stationarity of the accepted point, all non-redundant pairs */
    double  max_integral_defect;             /* MO integrals of this engine against the solver's active integrals */
    double  max_density_defect;              /* D0 from the orbitals and RDMs against the wavefunction density */
    double  hessian_asymmetry;               /* largest |A_kl - A_lk|: the gradient of the point, not noise */
    double  chi_current_moment_au[9];        /* current-moment magnetizability (London) of the average, Gaussian atomic units,
                                                entry 3 a + b = d m_a / d B_b; not the energy curvature (see above) */
    double  gauge_origin[3];
    int32_t london;
    double  moment_origin[3];                /* origin of the current moment: R_charge for london=1, gauge_origin for london=0 */
    double  min_unequal_weight_gap;          /* smallest gap between ensemble roots of unequal weight, NaN if none */
    double  min_weight_difference_at_gap;    /* weight difference at that gap */
    double  quasi_degenerate_ratio;          /* largest |M_ij| / gap for tol < gap < 1e-4 Ha inside the ensemble */
    double  outside_min_gap;                 /* smallest gap in (tol, 1e-4 Ha) to an outside sector eigenstate, NaN if none */
    double  max_multiplet_zeeman_norm;       /* largest Frobenius norm of a multiplet Zeeman matrix */
    int32_t max_two_spin_S;                  /* largest 2S among weighted roots */
    int32_t orbital_only;                    /* 1 when max_two_spin_S > 0: spin-Zeeman and spin currents are excluded */
    char    detail[200];
} aim_gasscf_magnetic_report;

/* Run the state-averaged optimization of `spec` once and solve the magnetic response before the converged integral and
 * determinant workspaces are released. On success every state WFN and the aggregate WFN of the result carry their
 * response (state-specific and state-averaged D1), which aim_eval_magnetic_response(ctx, wfn, ...) uses in place of the
 * Hartree-Fock one. A NULL result means the optimization or the response failed; magnetic_out->status and report_out
 * say which. */
AIM_API aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble_magnetic(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_magnetic_options *options,
    aim_gasscf_magnetic_report *magnetic_out, aim_gasscf_ensemble_report *report_out);

/* Persistence in aim_h5 (/response/magnetic of the molecule group, schema "aim.magnetic_response.v1"). Write the response that a
 * GASSCF run attached to `wfn` (its first-order density in the extended London basis, the gauge origin, c, the curvature statistics
 * and the convention string), and, when n_atoms > 0, the basin tables of aim_eval_magnetic_response for it: `atoms` (n_atoms
 * entries), the target-by-source shielding matrix `basin_matrix_ppm` (n_atoms x n_atoms, nullable) and the molecular `report`
 * (nullable). Every chi of the record is the current-moment magnetizability (London) and is named so (datasets
 * chi_current_moment_*, with the definition in the dataset chi_definition). An earlier record is replaced. The file must exist (aim_h5_project_create with aim_h5_add_wfn_molecule, or any aim_h5
 * file); "path#mol_id" addresses one molecule. AIM_ERR_ARG without a response on wfn; AIM_ERR_UNSUPPORTED without HDF5.
 *
 * aim_h5_read_magnetic_response reads it back. With a wavefunction it attaches the response to it (replacing one it holds), after
 * checking the AO count (AIM_ERR_RANGE if the response belongs to another basis); aim_eval_magnetic_response then uses it. The
 * tables are copied into atoms_out and basin_matrix_ppm_out (each nullable; the capacity in atoms is atoms_capacity, AIM_ERR_RANGE
 * if the file holds more) and *n_atoms_out is the number stored (0 when the file has the density only). AIM_ERR_UNSUPPORTED
 * when no response is recorded, AIM_ERR_PARSE for a record of another schema or one that disagrees with itself. */
AIM_API int32_t aim_h5_write_magnetic_response(
    const char *h5_path, const aim_wfn *wfn, int32_t n_atoms, const aim_magnetic_atom_result *atoms,
    const double *basin_matrix_ppm, const aim_magnetic_response_report *report);
AIM_API int32_t aim_h5_read_magnetic_response(
    const char *h5_path, aim_wfn *wfn, int32_t atoms_capacity, aim_magnetic_atom_result *atoms_out,
    double *basin_matrix_ppm_out, int32_t *n_atoms_out, aim_magnetic_response_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_GASSCF_MAGNETIC_H_PUBLIC */
