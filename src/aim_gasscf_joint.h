/*
 * aim_gasscf_joint.h — Shared manifold Newton driver for GASSCF state layouts
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_JOINT_H
#define AIM_GASSCF_JOINT_H

#include "aim_internal.h"

enum aim_gasscf_joint_mode {
    AIM_GASSCF_JOINT_MINIMIZE = 1,
    AIM_GASSCF_JOINT_STATIONARY_ROOT = 2
};

/* Corrections of a rejected root trial before it is rejected (aim_newton_root_lanczos_correct; measured on the E multiplet of CH3, a
 * radius of 0.2 needs one and a radius of 0.4 two). */
#define AIM_GASSCF_JOINT_CORRECTION_PASSES 3

/* The solver of the linearized root equation in STATIONARY_ROOT mode. CGLS is cut where its path leaves the trust ball and
 * returns a different step for each radius; LANCZOS returns the exact minimizer of the linearized residual over the Krylov space
 * of the Hessian and the gradient at each radius, and keeps the space through the radii of a rejected trial (aim_newton.c). */
enum aim_gasscf_joint_root_solver {
    AIM_GASSCF_JOINT_ROOT_CGLS = 0,
    AIM_GASSCF_JOINT_ROOT_LANCZOS = 1
};

/* The caller owns the physical state and tangent packing. `evaluate` returns
 * the current physical objective and its exact tangent gradient (or the
 * stationarity residual for STATIONARY_ROOT). `retract` starts a trial from
 * the current state without changing the accepted state. The caller's
 * `commit` makes that candidate current; `rollback` discards it. The Hessian
 * callback is the exact symmetric derivative of the returned tangent field,
 * including mixed CI/orbital terms and chart curvature. State-dependent
 * Hamiltonians and transformed integrals are caller-owned and must be updated
 * analytically for each state; this driver caches none of them. A zero-weight
 * root must remain an exact tracked eigenvector through a separate CP response
 * in the caller's retraction and must be checked by `validate_stationary`; it
 * must never be assigned an artificial positive weight. */
typedef struct aim_gasscf_joint_callbacks {
    int32_t (*evaluate)(void *user, double *objective_out, double *gradient_out);
    int32_t (*retract)(void *user, int32_t n, const double *step);
    int32_t (*commit)(void *user);
    void (*rollback)(void *user);
    /* Optional. The sum of the magnitudes of the terms that were added to give the objective of the point evaluated last (hartree).
     * The rounding of the objective follows the size of its terms, which can be many times the size of the total. Without it, the
     * size of the objective itself is used. */
    double (*objective_scale)(void *user);
    /* Optional second stationarity residual (for example, tracked CI-root
     * eigenpair residuals). When the projected gradient meets its tolerance
     * but this residual does not, the driver continues coupled Newton steps
     * with a positive forcing tolerance below the current gradient norm. */
    int32_t (*stationarity_residual)(void *user, double *norm_out, double *tolerance_out);
    /* Required even for n==0. Check actual Hamiltonian energies, requested
     * root identities, spin/symmetry, and any caller-certified stability. */
    int32_t (*validate_stationary)(void *user, double objective, double tangent_gradient_norm);
    /* Optional positive diagonal of the current exact reduced-Hessian metric. When set for MINIMIZE mode it is
     * rebuilt once at each accepted current point, held fixed through that model's backtracks, and used only to
     * precondition PCG. `hvp_applications_out` reports any exact HVPs used for setup separately from the inner budget. */
    int32_t (*prepare_trust_preconditioner)(void *user, int32_t n, double *positive_diagonal_out,
                                            int32_t *hvp_applications_out);
    /* Optional. Called once before the first step (iteration 0) and after every accepted step, with the state of the solve: the
     * progress line of a long run. It must not change the state of the solve. */
    void (*progress)(void *user, int32_t iteration, int32_t accepted_steps, int32_t rejected_trials,
                     double objective, double gradient_norm, double trust_radius);
} aim_gasscf_joint_callbacks;

typedef struct aim_gasscf_joint_options {
    int32_t mode;                 /* enum aim_gasscf_joint_mode */
    int32_t max_iterations;       /* accepted-step attempts */
    int32_t max_backtracks;       /* trial retractions per Newton model */
    double initial_radius;        /* positive radius in caller-whitened coordinates */
    double maximum_radius;        /* positive cap for accepted trust-region growth */
    double minimum_radius;        /* positive refusal threshold after rejected trials */
    double gradient_tolerance;    /* projected outer-gradient norm */
    double curvature_tolerance;   /* minimizer Steihaug near-null threshold */
    double acceptance_ratio;      /* actual/predicted reduction threshold, in [0,1) */
    int32_t krylov_iterations;    /* positive matrix-free HVP budget per model */
    /* STATIONARY_ROOT only; zero for both is the plain CGLS root step with the fixed inner tolerance, which is what a caller that
     * does not set them gets. */
    int32_t root_solver;          /* enum aim_gasscf_joint_root_solver */
    int32_t root_forcing;         /* nonzero: the linearized residual that the root step has to reach is max(gradient_tolerance,
                                   * min(1/2, sqrt(g)) g) for the current projected gradient norm g (Eisenstat-Walker, superlinear),
                                   * not the final gradient tolerance itself; unchanged while a secondary residual is pending */
} aim_gasscf_joint_options;

typedef struct aim_gasscf_joint_report {
    int32_t status;
    int32_t converged;
    int32_t stationary_candidate;
    int32_t additional_stationarity_pending;
    int32_t iterations;
    int32_t accepted_steps;
    int32_t rejected_trials;
    int32_t noise_limited_steps; /* accepted steps whose predicted reduction was below the resolution of the objective and that were judged by the gradient */
    int32_t corrected_trials;    /* rejected root trials that were corrected in the stiff part of the kept Krylov space and judged again */
    int32_t corrected_accepted;  /* of those, the corrected steps that were accepted */
    int32_t last_boundary_hit;
    int32_t last_negative_curvature;
    int32_t last_linear_converged;
    int32_t last_inner_status;
    const char *last_inner_failure_stage; /* borrowed static trust-kernel diagnostic label, NULL for ordinary convergence */
    int32_t last_inner_iterations; /* exact HVP applications in the last trust subproblem; setup is separate */
    int32_t last_inner_candidate;
    int32_t last_retract_status;
    double initial_objective;
    double final_objective;
    double projected_gradient_norm;
    double additional_stationarity_residual_norm;
    double additional_stationarity_tolerance;
    double trust_radius;
    double last_actual_reduction;
    double last_predicted_reduction;
    double last_acceptance_ratio;
    double last_inner_residual_norm;
    double last_inner_step_norm;
    double last_inner_predicted_reduction;
    int32_t preconditioner_rebuilds; /* successful current-point metric constructions */
    int64_t preconditioner_hvp_applications; /* setup HVPs, excluded from each inner Krylov budget */
} aim_gasscf_joint_report;

/* `n == 0` is a valid zero-dimensional physical tangent. The caller must
 * still validate its requested root/state identity and spin/symmetry. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_joint_optimize(
    int32_t n,
    aim_newton_hvp_fn hessian_vector,
    aim_newton_project_fn project,
    void *user,
    const aim_gasscf_joint_callbacks *callbacks,
    const aim_gasscf_joint_options *options,
    aim_gasscf_joint_report *report_out);

#endif /* AIM_GASSCF_JOINT_H */
