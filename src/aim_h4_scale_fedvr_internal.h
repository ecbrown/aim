/*
 * aim_h4_scale_fedvr_internal.h — one-dimensional scaled nuclear FE-DVR kernel
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_H4_SCALE_FEDVR_INTERNAL_H
#define AIM_H4_SCALE_FEDVR_INTERNAL_H

#include <stddef.h>
#include <stdint.h>

/* The first implementation is the equal-proton, fixed-T_d Born-Huang channel
 * model. It propagates only collective scale a at fixed tetrahedral shape; it
 * does not represent unrestricted nuclear shape motion or correlated joint
 * electron-nuclear coordinates. Electronic channel matrices are supplied by
 * the independent y-space Galerkin layer. The scale coordinate has a finite
 * Dirichlet box; CONTINUUM means a sequence of such boxes with a_max extension
 * and tail convergence, not an absorbing or outgoing boundary condition. */
enum aim_h4_scale_boundary {
    AIM_H4_SCALE_DIRICHLET_BOX = 1,
    AIM_H4_SCALE_CONTINUUM_LIMIT = 2
};

enum aim_h4_scale_electronic_model {
    AIM_H4_SCALE_BO_BORN_HUANG = 1
};

enum aim_h4_scale_time_mode {
    AIM_H4_SCALE_REAL_TIME = 1,
    AIM_H4_SCALE_IMAGINARY_TIME = 2
};

typedef struct aim_h4_scale_mesh aim_h4_scale_mesh;
typedef struct aim_h4_scale_operator aim_h4_scale_operator;
struct aim_h4_fedvr_space;

typedef struct aim_h4_scale_assembly_report {
    size_t n_scale_dof;
    size_t n_channel;
    size_t dimension;
    double quadrature_error; /* 0: analytic polynomial/rational moments; no quadrature was used */
    double symmetry_error;
    double metric_cholesky_min_pivot;
    double nuclear_mass_me;
    double electronic_mass_me;
    double nuclear_charge_coefficient;
    int32_t boundary;
    int32_t electronic_model;
} aim_h4_scale_assembly_report;

typedef struct aim_h4_scale_propagation_options {
    int32_t mode;
    double final_time_au;
    double initial_step_au;
    double min_step_au;
    double max_step_au;
    double absolute_state_tolerance;
    double relative_state_tolerance;
    double imaginary_energy_shift_ha; /* NaN chooses the initial Rayleigh quotient. */
    int32_t max_accepted_steps;
    int32_t max_rejected_steps;
} aim_h4_scale_propagation_options;

typedef struct aim_h4_scale_propagation_report {
    int32_t accepted_steps;
    int32_t rejected_steps;
    double reached_time_au;
    double max_step_error;
    double initial_norm;
    double final_norm;
    double initial_energy_ha;
    double final_energy_ha;
    double max_real_time_energy_drift_ha;
} aim_h4_scale_propagation_report;

typedef struct aim_h4_scale_error_report {
    size_t n_elements;
    double *element_error;       /* caller-owned output, one spatial residual estimate per scale element */
    double *modal_tail_ratio;    /* caller-owned output, last-two-Chebyshev-mode fraction per element */
    double left_boundary_population;
    double right_boundary_population;
    double total_norm;
    double energy_ha;
    double max_residual;
    double quadrature_error_estimate; /* summed componentwise estimates normalized by max(1, |integral|) */
} aim_h4_scale_error_report;

typedef struct aim_h4_scale_refine_options {
    double element_error_tolerance;
    double boundary_population_tolerance;
    double smooth_modal_tail_threshold;
    double domain_extension_factor;
    int32_t max_order;
    size_t max_elements;
    size_t max_scale_dof;
} aim_h4_scale_refine_options;

typedef struct aim_h4_scale_refine_report {
    size_t h_refinements;
    size_t p_refinements;
    int32_t extended_left;
    int32_t extended_right;
    int32_t changed;
} aim_h4_scale_refine_report;

typedef struct aim_h4_scale_projection_report {
    double norm_before;
    double projected_norm_before_rescale;
    double norm_after;
    double rescale_factor;
    double orthogonal_projection_error;
    double norm_correction;
} aim_h4_scale_projection_report;

typedef struct aim_h4_scale_convergence_options {
    double norm_tolerance;
    double energy_tolerance_ha;
    double observable_tolerance;
    double phase_tolerance_rad;
    double state_tolerance;
} aim_h4_scale_convergence_options;

typedef struct aim_h4_scale_convergence_report {
    double norm_error;
    double energy_error_ha;
    double observable_max_error;
    double phase_error_rad;
    double state_error;
    double remesh_projection_error;
    int32_t converged;
} aim_h4_scale_convergence_report;

/* Called only at the end of an independently propagated mesh/time level. The
 * callback evaluates the requested physical observables from the actual
 * spatial channel model and the scale-channel state; it must fill all values
 * and return AIM_OK. It is never asked to infer observables from orbital
 * energies or from the scale envelope alone. */
typedef int32_t (*aim_h4_scale_observable_callback)(
    const aim_h4_scale_operator *op, const double *state_re, const double *state_im,
    size_t n_observables, double *values, void *user_data);

typedef struct aim_h4_scale_adaptive_options {
    const aim_h4_scale_mesh *initial_mesh;
    size_t n_channel;
    const double *channel_s;
    const double *channel_t_y;
    const double *channel_v_y;
    const double *channel_d;
    const double *channel_q;
    double nuclear_mass_me;
    int32_t electronic_model;
    const double *initial_state_re;
    const double *initial_state_im;
    aim_h4_scale_propagation_options propagation;
    aim_h4_scale_refine_options refinement;
    aim_h4_scale_convergence_options convergence;
    double quadrature_error_tolerance; /* maximum summed adaptive residual/edge integral estimate */
    int32_t max_mesh_levels;       /* includes the initial mesh; at least two */
    int32_t max_time_refinements;  /* additional, successively halved time levels */
    size_t n_observables;
    aim_h4_scale_observable_callback observable;
    void *observable_user_data;
} aim_h4_scale_adaptive_options;

typedef struct aim_h4_scale_adaptive_result {
    aim_h4_scale_operator *op;
    double *state_re;
    double *state_im;
    double *observables;
    double *element_error;
    double *modal_tail_ratio;
    size_t n_observables;
    int32_t mesh_levels;
    int32_t time_levels;
    aim_h4_scale_propagation_report propagation;
    aim_h4_scale_error_report error;
    aim_h4_scale_projection_report initial_projection;
    aim_h4_scale_convergence_report time_convergence;
    aim_h4_scale_convergence_report mesh_convergence;
    int32_t time_converged;
    int32_t mesh_converged;
    int32_t converged;
} aim_h4_scale_adaptive_result;

typedef struct aim_h4_scale_td_a1_options {
    const aim_h4_scale_mesh *initial_mesh;
    double nuclear_mass_me;
    double initial_scale_bohr;
    double initial_sigma_bohr;
    const double *initial_channel_re;
    const double *initial_channel_im;
    aim_h4_scale_propagation_options propagation;
    aim_h4_scale_refine_options refinement;
    aim_h4_scale_convergence_options convergence;
    double quadrature_error_tolerance;
    int32_t max_mesh_levels;
    int32_t max_time_refinements;
    size_t n_observables;
    aim_h4_scale_observable_callback observable;
    void *observable_user_data;
} aim_h4_scale_td_a1_options;

/* p is the polynomial degree on each element, 1 <= p <= 16.  The nodal basis
 * is Chebyshev-Lobatto and elements are C0-conforming.  Both physical endpoints
 * are Dirichlet and removed from the active basis.  edges must be strictly
 * increasing and strictly positive, since the operator contains 1/a and 1/a^2. */
int32_t aim_h4_scale_mesh_create(const double *edges, const int32_t *orders, size_t n_elements,
                                 int32_t boundary, aim_h4_scale_mesh **mesh_out);
aim_h4_scale_mesh *aim_h4_scale_mesh_clone(const aim_h4_scale_mesh *mesh);
void aim_h4_scale_mesh_free(aim_h4_scale_mesh *mesh);
size_t aim_h4_scale_mesh_n_elements(const aim_h4_scale_mesh *mesh);
size_t aim_h4_scale_mesh_n_dof(const aim_h4_scale_mesh *mesh);
int32_t aim_h4_scale_mesh_boundary(const aim_h4_scale_mesh *mesh);
const double *aim_h4_scale_mesh_edges(const aim_h4_scale_mesh *mesh);
const int32_t *aim_h4_scale_mesh_orders(const aim_h4_scale_mesh *mesh);

/* The normalized scaled state is Phi(a,y)=a^(3/2) Psi(a,r=a y), so its measure
 * is da d^3y.  Channel matrices use dense row-major n_channel x n_channel storage:
 * S=<phi_i|phi_j>, T_y=<grad phi_i|grad phi_j>/2, V_y is the negative
 * electron-proton Coulomb matrix on the unit tetrahedral shape,
 * D=<phi_i|(y.grad+3/2)|phi_j>, Q=<G phi_i|G phi_j>.  Q is an independent
 * positive Gram matrix and must not be replaced by D^T D in a truncated space.
 * The Hamiltonian is the clamped-electron Born-Huang model (m_e=1):
 * T_y/a^2 +(V_y+6 S)/a plus the positive weak nuclear form with
 * (1/(2M))*|| (partial_a-G/a) Phi ||^2, with M=3 m_p/2 for equal-proton fixed-T_d
 * breathing.  No electron-COM reduced
 * mass or cross-mass correction is implied by this model. */
int32_t aim_h4_scale_operator_create(const aim_h4_scale_mesh *mesh, size_t n_channel,
                                     const double *S, const double *T_y, const double *V_y,
                                     const double *D, const double *Q,
                                     double nuclear_mass_me, int32_t electronic_model,
                                     aim_h4_scale_operator **operator_out,
                                     aim_h4_scale_assembly_report *report_out);
void aim_h4_scale_operator_free(aim_h4_scale_operator *op);
const aim_h4_scale_mesh *aim_h4_scale_operator_mesh(const aim_h4_scale_operator *op);
size_t aim_h4_scale_operator_dimension(const aim_h4_scale_operator *op);
size_t aim_h4_scale_operator_n_channel(const aim_h4_scale_operator *op);
const double *aim_h4_scale_operator_metric(const aim_h4_scale_operator *op);
const double *aim_h4_scale_operator_hamiltonian(const aim_h4_scale_operator *op);

/* Initialize a finite-box state from a supplied electronic channel amplitude
 * vector and the archived breathing Gaussian.  This is an envelope initializer,
 * not an electronic H4 state solver. */
int32_t aim_h4_scale_initial_gaussian(const aim_h4_scale_operator *op, double a0_bohr,
                                      double sigma_bohr, const double *channel_re,
                                      const double *channel_im, double *state_re,
                                      double *state_im, double *norm_out);

/* Generalized-metric real-time Cayley propagation and normalized imaginary-time
 * filtering.  The adaptive driver compares one full and two half steps; real-time
 * steps are metric-unitary, imaginary-time steps are normalized and rejected if
 * the Rayleigh energy rises beyond roundoff. */
int32_t aim_h4_scale_state_metrics(const aim_h4_scale_operator *op, const double *state_re,
                                   const double *state_im, double *norm_out,
                                   double *energy_ha_out);
int32_t aim_h4_scale_cayley_step(const aim_h4_scale_operator *op, int32_t mode,
                                 double step_au, double energy_shift_ha,
                                 const double *state_re, const double *state_im,
                                 double *next_re, double *next_im);
int32_t aim_h4_scale_time_derivative(const aim_h4_scale_operator *op, int32_t mode,
                                     double energy_shift_ha, const double *state_re,
                                     const double *state_im, double *derivative_re,
                                     double *derivative_im);
int32_t aim_h4_scale_propagate(const aim_h4_scale_operator *op,
                               const aim_h4_scale_propagation_options *options,
                               double *state_re, double *state_im,
                               aim_h4_scale_propagation_report *report_out);

/* Strong residual / endpoint tail indicators drive hp and continuum-box
 * refinement. time_derivative is d(state)/dt in the selected evolution mode. */
int32_t aim_h4_scale_estimate_error(const aim_h4_scale_operator *op, int32_t mode,
                                    double energy_shift_ha, const double *state_re,
                                    const double *state_im, const double *time_derivative_re,
                                    const double *time_derivative_im,
                                    double *element_error, double *modal_tail_ratio,
                                    aim_h4_scale_error_report *report_out);
int32_t aim_h4_scale_refine_mesh(const aim_h4_scale_mesh *mesh,
                                 const aim_h4_scale_error_report *error,
                                 const aim_h4_scale_refine_options *options,
                                 aim_h4_scale_mesh **refined_out,
                                 aim_h4_scale_refine_report *report_out);

/* L2-project between scale meshes with the unchanged channel metric, then
 * normalize to preserve the old metric norm.  The lost pre-rescale norm is the
 * orthogonal projection error; norm_correction records the explicit rescaling. */
int32_t aim_h4_scale_project_state(const aim_h4_scale_operator *old_op,
                                   const double *old_re, const double *old_im,
                                   const aim_h4_scale_operator *new_op,
                                   double *new_re, double *new_im,
                                   aim_h4_scale_projection_report *report_out);

/* Compare mesh refinements using caller-supplied physical observables (so the
 * spatial/electronic quadrature remains the responsibility of the actual solver).
 * The overlap is evaluated after the old state is projected into the new FE space;
 * global phase is reported and is not silently aligned away. */
int32_t aim_h4_scale_compare(const aim_h4_scale_operator *old_op,
                             const double *old_re, const double *old_im,
                             const double *old_observables, const aim_h4_scale_operator *new_op,
                             const double *new_re, const double *new_im,
                             const double *new_observables, size_t n_observables,
                             const aim_h4_scale_convergence_options *options,
                             aim_h4_scale_convergence_report *report_out);

/* Repeat from the supplied initial FE state on each mesh using its exact L2
 * projection, and rerun time propagation from that initial state at successively
 * halved time scales. A successful result requires (1) temporal state/phase,
 * norm, energy and callback-observable convergence; (2) the same comparison
 * across a controlled h/p-refined mesh pair; and (3) residual, boundary-tail,
 * and adaptive-quadrature error indicators below the declared thresholds. The
 * five channel matrices are the actual spatial Galerkin data; the driver does
 * not synthesize or fit them. Certification is within this supplied fixed-T_d
 * channel model. At least one physical observable callback is required. */
int32_t aim_h4_scale_adaptive_solve(const aim_h4_scale_adaptive_options *options,
                                    aim_h4_scale_adaptive_result *result_out);
/* Thin typed adapter from the verified spatial Td A1 Galerkin result. It checks
 * the builder's 24-operation geometry/mesh/projector certificate and adaptive
 * Coulomb status, uses its exact S/T_y/V_y/D_y/Q_y matrices, builds the initial
 * collective-scale Gaussian from the caller's S-positive A1 electronic vector,
 * and delegates all time/mesh comparisons to the generic adaptive driver. */
int32_t aim_h4_scale_adaptive_solve_td_a1(const struct aim_h4_fedvr_space *space,
                                          const aim_h4_scale_td_a1_options *options,
                                          aim_h4_scale_adaptive_result *result_out);
void aim_h4_scale_adaptive_result_free(aim_h4_scale_adaptive_result *result);

#endif
