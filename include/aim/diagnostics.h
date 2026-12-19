/*
 * aim/diagnostics.h — Explicit probability-current and force diagnostics
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_DIAGNOSTICS_H
#define AIM_DIAGNOSTICS_H

#include "aim/basin.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Non-owning Cartesian IAS patch in bohr. The ordered vertex indices
 * of each triangle define its signed normal by the right-hand rule. This is an
 * input winding convention, not a certificate that the surface is outward,
 * closed, or complete for any physical basin. A scene IAS mesh is an open patch.
 *
 * For a moving boundary, provide vertex_velocity_bohr_per_au as [3*n_vertices]
 * and select AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY. Velocities are linearly
 * interpolated over each triangle. Otherwise explicitly select a stationary
 * boundary or leave the boundary motion unspecified; a single field frame does
 * not imply a stationary boundary. */
typedef struct aim_diagnostic_surface {
    int32_t n_vertices;
    int32_t n_triangles;
    const double *vertices_xyz_bohr;          /* [3*n_vertices] */
    const int32_t *triangles_idx;             /* [3*n_triangles], ordered winding */
    const double *vertex_velocity_bohr_per_au;/* optional [3*n_vertices] */
    int32_t surface_kind;                     /* enum aim_diagnostic_surface_kind */
    int32_t boundary_motion;                  /* enum aim_diagnostic_boundary_motion */
} aim_diagnostic_surface;

enum aim_diagnostic_surface_kind {
    AIM_DIAGNOSTIC_SURFACE_IAS_PATCH = 1
};

enum aim_diagnostic_boundary_motion {
    AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED = 0,
    AIM_DIAGNOSTIC_BOUNDARY_STATIONARY = 1,       /* explicit caller assertion v_surface = 0 */
    AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY = 2   /* use supplied vertex velocities */
};

enum aim_diagnostic_density_time_mode {
    AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE = 0,
    AIM_DIAGNOSTIC_DENSITY_TIME_STATIONARY = 1,   /* explicit caller assertion d_t rho = 0 */
    AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK = 2      /* callback supplies d_t rho in atomic units */
};

enum aim_diagnostic_current_operator {
    AIM_DIAGNOSTIC_CURRENT_OPERATOR_SCALAR_PROBABILITY = 1,
    AIM_DIAGNOSTIC_CURRENT_OPERATOR_DIRAC_PROBABILITY = 2
};

enum aim_diagnostic_current_frame {
    AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE = 1
};

/* Callback for d(rho)/dt in electrons / (bohr^3 atomic-time). It is required
 * only when density_time_mode is AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK. */
typedef int32_t (*aim_diagnostic_density_dt_fn)(
    void *user, double time_au, const double xyz_bohr[3], double *d_rho_dt_out);

typedef struct aim_diagnostic_current_options {
    double time_au; /* explicit field evaluation time; no time-independent assumption is made */
    int32_t density_time_mode; /* enum aim_diagnostic_density_time_mode */
    aim_diagnostic_density_dt_fn density_dt_eval; /* nullable except in CALLBACK mode */
    void *density_dt_user;
    double absolute_flux_tolerance_e_per_au; /* <= 0 selects 1e-8 electrons/au */
    double absolute_continuity_tolerance_e_per_bohr_au; /* <= 0 selects 1e-8 electrons/(bohr au) */
    double relative_tolerance; /* <= 0 selects 1e-6 */
    int32_t max_refinement_depth; /* <= 0 selects 4 bounded four-way refinement levels */
} aim_diagnostic_current_options;

typedef struct aim_diagnostic_current_result {
    int32_t current_operator; /* enum aim_diagnostic_current_operator */
    int32_t frame_convention; /* enum aim_diagnostic_current_frame; 3D Cartesian slice */
    int32_t boundary_motion; /* enum aim_diagnostic_boundary_motion */
    int32_t density_time_mode; /* enum aim_diagnostic_density_time_mode */
    double time_au;
    double signed_lab_flux_e_per_au;       /* integral j . n dS; sign follows triangle winding */
    double boundary_transport_e_per_au;    /* integral rho v_surface . n dS */
    double signed_relative_flux_e_per_au;  /* lab flux - boundary transport, NaN if unavailable */
    double continuity_surface_rms_e_bohr3_au; /* area-weighted RMS of d_t rho + div(j) sampled on surface */
    double continuity_surface_l1_e_per_bohr_au; /* integral |d_t rho + div(j)| dS over this mesh */
    double lab_flux_error_estimate_e_per_au; /* sum of embedded area-integral differences, not a rigorous bound */
    double boundary_transport_error_estimate_e_per_au; /* NaN if boundary motion is unspecified */
    double continuity_l1_error_estimate_e_per_bohr_au; /* NaN if continuity control is unavailable */
    double mesh_area_bohr2;                /* total area of successfully integrated triangles */
    double absolute_flux_tolerance_e_per_au;
    double absolute_continuity_tolerance_e_per_bohr_au;
    double relative_tolerance;
    int32_t max_refinement_depth;
    int32_t n_triangles_total;
    int32_t n_triangles_integrated;
    int32_t quadrature_converged; /* embedded estimate met all requested tolerances within the depth bound */
    int32_t quadrature_max_depth_reached; /* 1 if any cell reached the configured maximum level */
    int32_t relative_flux_available;
    int32_t continuity_control_available;
    int32_t orientation_is_supplied_winding; /* always 1 on success; outward direction is not certified */
    int32_t outward_orientation_certified;    /* 0 for this open-mesh diagnostic */
    int32_t physical_boundary_coverage_available; /* 0: mesh coverage is not basin-boundary coverage */
    int32_t closed_basin_balance_available;      /* 0: this API does not infer basin closure */
} aim_diagnostic_current_result;

/* Integrate the scalar wavefunction probability current
 * j = Im sum_i n_i psi_i^* grad(psi_i) + rho A/c, or the 4c Dirac probability
 * current j = c psi^dagger alpha psi, over the supplied IAS triangle patch.
 * Only AIM IAS patches are accepted. Each triangle is integrated by a symmetric
 * three-point rule, compared with the four child-triangle rules, and recursively
 * subdivided only when the embedded area-integral difference exceeds tolerance.
 * Defaults are 1e-8 electrons/au absolute flux tolerance, 1e-8 electrons/(bohr au)
 * absolute continuity tolerance, 1e-6 relative tolerance, and four refinement
 * levels. Error estimates are accumulated raw absolute coarse/fine differences;
 * they are not rigorous enclosures and do not measure mesh-geometry error.
 * AIM_ERR_CONVERGE returns the computed result with quadrature_converged=0.
 * Results identify whether the scalar or Dirac probability-current operator
 * was used and record the 3D WFN-Cartesian slice and supplied time in atomic
 * units. A NULL options pointer uses the input state's stored frame time and
 * makes neither a stationary-boundary nor stationary-density assertion.
 * Optional vertex_current_xyz_au_out
 * receives j at each input vertex as [3*n_vertices], in electrons/(bohr^2 au).
 * Fluxes are in electrons/au; continuity surface RMS and L1 use the units in
 * their field names. The output describes only the supplied mesh: no zero-flux
 * closure, basin population balance, or physical surface coverage is inferred.
 *
 * Relative flux is computed only for an explicitly stationary boundary or for
 * supplied vertex velocities. The continuity control is computed only when
 * d(rho)/dt is supplied or the caller explicitly asserts stationary density;
 * it is a surface-sampled local residual, not a closed-volume balance. */
AIM_API int32_t aim_diagnostic_current_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options,
    double *vertex_current_xyz_au_out, /* optional [3*n_vertices] */
    aim_diagnostic_current_result *result_out);

AIM_API int32_t aim_diagnostic_current_4c(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options,
    double *vertex_current_xyz_au_out, /* optional [3*n_vertices] */
    aim_diagnostic_current_result *result_out);

enum aim_diagnostic_force_stress_convention {
    AIM_DIAGNOSTIC_FORCE_STRESS_BADER_1990_EQ_6_26 = 1
};

enum aim_diagnostic_force_boundary_convention {
    AIM_DIAGNOSTIC_FORCE_BOUNDARY_INSTANTANEOUS_RHO_ZERO_FLUX = 1
};

enum aim_diagnostic_force_balance_law {
    AIM_DIAGNOSTIC_FORCE_BALANCE_WHOLE_SPACE_STRESS_DECAY = 1
};

enum aim_diagnostic_force_frame_convention {
    AIM_DIAGNOSTIC_FORCE_FRAME_WFN_CARTESIAN_SNAPSHOT = 1
};

/* One raw regional volume integral of the point field F_a = -d_b sigma_ab.
 * force_au is in atomic units of force (hartree/bohr); no factor of 1/2 or
 * boundary rescaling is applied. The basin index follows the Biegler–König
 * result ordering: nuclear basins in atom order, then non-nuclear attractors. */
typedef struct aim_ehrenfest_force_basin {
    int32_t attractor_index;
    int32_t atom_index; /* -1 for a non-nuclear attractor */
    int32_t flow_status;
    int32_t converged;
    int64_t n_quadrature_points;
    double attractor_xyz[3]; /* Cartesian bohr; permits exact mapping to stored topology */
    double force_au[3];
} aim_ehrenfest_force_basin;

typedef struct aim_ehrenfest_force_report {
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t flow_status;
    int32_t stress_convention; /* enum aim_diagnostic_force_stress_convention */
    int32_t boundary_convention; /* enum aim_diagnostic_force_boundary_convention */
    int32_t balance_law; /* enum aim_diagnostic_force_balance_law */
    int32_t frame_convention; /* enum aim_diagnostic_force_frame_convention */
    int32_t independent_molecular_balance_available;
    int32_t force_quadrature_error_available; /* 0: the BK estimator does not estimate this observable */
    int32_t moving_boundary_terms_available; /* 0: this is a volume force on one instantaneous slice */
    int64_t n_quadrature_points;
    double electron_population_residual; /* sum of rho-basin populations minus wfn electron count */
    double basin_sum_au[3]; /* deterministic sum of the unmodified regional force integrals */
    double molecular_reference_au[3]; /* analytic whole-space integral; zero by stress decay at infinity */
    double balance_residual_au[3]; /* basin_sum_au - molecular_reference_au */
} aim_ehrenfest_force_report;

/* Integrate the existing scalar rho-basins' sampled quadrature nodes against
 * the pointwise Bader quantum-stress force F_a = -sum_b d_b sigma_ab. The
 * stress convention is sigma_ab = (1/2) sum_i n_i Re[psi_i* d_ab psi_i -
 * (d_a psi_i)* d_b psi_i], using ordinary Cartesian derivatives as in
 * aim_eval_observables_batch. sigma is in hartree/bohr^3, F in
 * hartree/bohr^4, and each regional force integral in hartree/bohr. Frame is
 * the WFN Cartesian snapshot, with coordinates in bohr.
 *
 * The partition is the instantaneous scalar rho zero-flux partition
 * (grad(rho).n = 0). No moving-boundary term is included or implied. The
 * independent molecular balance is the exact whole-space divergence law
 * integral(-div sigma) = -lim_(R->infinity) integral_(S_R) sigma.n dS = 0;
 * finite Gaussian scalar states without EDF or external electromagnetic/gauge
 * data have vanishing stress at infinity. Raw regional values are retained,
 * including on AIM_ERR_CONVERGE. The BK error estimator does not control this
 * force observable, so no force-specific regional error bound is claimed.
 *
 * Real and complex scalar orbitals are evaluated by the existing point API.
 * EDF, external field/gauge frames, and 2c/4c spinor stress operators are not
 * represented by that scalar stress and return AIM_ERR_UNSUPPORTED. `ctx` may
 * be NULL for serial basin integration. cp_options and flow_options may be
 * NULL to select the existing defaults. `max_basins` is the output capacity;
 * results use the Biegler–König order documented above. */
AIM_API int32_t aim_diagnostic_ehrenfest_force_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_ehrenfest_force_basin *basins_out,
    aim_ehrenfest_force_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_DIAGNOSTICS_H */
