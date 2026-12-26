/*
 * aim_gasscf_joint.c — Shared manifold Newton driver for GASSCF state layouts
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_joint.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* The resolution of the objective, in units of DBL_EPSILON times its size. The energy of a state is a sum of terms as large as, and
 * larger than, the total (the nuclear repulsion and the one- and two-electron energies of a molecule of 75 hartree), so the
 * difference of two energies of nearby states carries a few units of that rounding: 3.4 times 2.2e-16 times 75 hartree (5.7e-14) was the
 * largest difference seen in the full-valence water, whose steps below the resolution (a predicted reduction of 2e-16 at a gradient
 * of 5e-8) were rejected for lack of an energy decrease until the trust radius had collapsed. Sixteen units is above that by a
 * factor of almost five. The size is that of the terms where the caller gives it (objective_scale): the total of a larger molecule is a
 * smaller part of its terms, and in the [8]annulene of D4h (304 hartree) a difference of 2.8e-12 was above sixteen units of the
 * total and stopped the solve at a gradient of 5e-7. */
enum { AIM_GASSCF_JOINT_OBJECTIVE_NOISE_UNITS = 16 };

static int32_t aim_gasscf_joint_finite_vector(int32_t n, const double *v)
{
    for (int32_t i = 0; i < n; ++i) if (!isfinite(v[i])) return 0;
    return 1;
}

static int32_t aim_gasscf_joint_norm(int32_t n, const double *v, double *norm_out)
{
    if (n == 0) { *norm_out = 0.0; return AIM_OK; }
    int32_t rc = aim_dnrm2(n, v, norm_out);
    if (rc != AIM_OK) return rc;
    return isfinite(*norm_out) ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_gasscf_joint_project(
    int32_t n, aim_newton_project_fn project, void *user, double *v)
{
    int32_t rc = project ? project(user, n, v) : AIM_OK;
    if (rc != AIM_OK) return rc;
    return aim_gasscf_joint_finite_vector(n, v) ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_gasscf_joint_stationary_check(
    void *user,
    const aim_gasscf_joint_callbacks *callbacks,
    const aim_gasscf_joint_options *options,
    double objective,
    double gradient_norm,
    aim_gasscf_joint_report *report,
    int32_t *pending_out)
{
    if (!callbacks || !options || !report || !pending_out ||
        gradient_norm > options->gradient_tolerance) return AIM_ERR_ARG;
    *pending_out = 0;
    report->stationary_candidate = 1;
    report->additional_stationarity_pending = 0;
    if (callbacks->stationarity_residual) {
        double residual = 0.0, tolerance = 0.0;
        const int32_t rc = callbacks->stationarity_residual(user, &residual, &tolerance);
        if (rc != AIM_OK) return rc;
        if (!isfinite(residual) || residual < 0.0 || !isfinite(tolerance) || tolerance < 0.0)
            return AIM_ERR_PRECISION;
        report->additional_stationarity_residual_norm = residual;
        report->additional_stationarity_tolerance = tolerance;
        if (residual > tolerance) {
            report->additional_stationarity_pending = 1;
            *pending_out = 1;
            return AIM_OK;
        }
    }
    const int32_t rc = callbacks->validate_stationary(user, objective, gradient_norm);
    report->converged = (rc == AIM_OK);
    return rc;
}

static int32_t aim_gasscf_joint_forcing_tolerance(
    const aim_gasscf_joint_options *options,
    double gradient_norm,
    int32_t additional_stationarity_pending,
    double *tolerance_out)
{
    if (!options || !tolerance_out || !isfinite(gradient_norm) || gradient_norm < 0.0)
        return AIM_ERR_ARG;
    *tolerance_out = options->gradient_tolerance;
    if (!additional_stationarity_pending) {
        /* Far from the root the linear equation need not be solved to the final tolerance: a residual of min(1/2, sqrt(g)) g
         * (Eisenstat-Walker) keeps the superlinear rate of the Newton iteration and spends the products where they count.
         * Near a Ky-Fan minimum, tightening the inner linear residual below gradient_tolerance recovers the quadratic step
         * so exact-axial zero-curvature gauge modes are certified cleanly at the final point. */
        if (options->mode == AIM_GASSCF_JOINT_STATIONARY_ROOT && options->root_forcing && gradient_norm > 0.0) {
            const double forced = fmin(0.5, sqrt(gradient_norm)) * gradient_norm;
            if (isfinite(forced) && forced > *tolerance_out) *tolerance_out = forced;
        } else if (options->mode == AIM_GASSCF_JOINT_MINIMIZE && gradient_norm > 0.0) {
            const double forced = fmax(1e-12, fmin(0.1, sqrt(gradient_norm)) * gradient_norm);
            if (isfinite(forced) && forced < *tolerance_out) *tolerance_out = forced;
        }
        return AIM_OK;
    }
    if (!(gradient_norm > 0.0)) return AIM_ERR_CONVERGE;
    double tolerance = 0.5 * gradient_norm;
    if (!(tolerance > 0.0)) tolerance = nextafter(gradient_norm, 0.0);
    if (options->gradient_tolerance > 0.0 && options->gradient_tolerance < tolerance)
        tolerance = options->gradient_tolerance;
    if (!(tolerance > 0.0) || !(tolerance < gradient_norm) || !isfinite(tolerance))
        return AIM_ERR_CONVERGE;
    *tolerance_out = tolerance;
    return AIM_OK;
}

int32_t aim_gasscf_joint_optimize(
    int32_t n,
    aim_newton_hvp_fn hessian_vector,
    aim_newton_project_fn project,
    void *user,
    const aim_gasscf_joint_callbacks *callbacks,
    const aim_gasscf_joint_options *options,
    aim_gasscf_joint_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (n < 0 || !callbacks || !callbacks->evaluate || !callbacks->retract ||
        !callbacks->commit || !callbacks->rollback || !callbacks->validate_stationary ||
        !options || !report_out ||
        (options->mode != AIM_GASSCF_JOINT_MINIMIZE &&
         options->mode != AIM_GASSCF_JOINT_STATIONARY_ROOT) ||
        options->max_iterations < 1 || options->max_backtracks < 1 ||
        options->krylov_iterations < 1 ||
        (options->root_solver != AIM_GASSCF_JOINT_ROOT_CGLS && options->root_solver != AIM_GASSCF_JOINT_ROOT_LANCZOS) ||
        !(options->initial_radius > 0.0) ||
        !(options->maximum_radius >= options->initial_radius) ||
        !(options->minimum_radius > 0.0) || options->minimum_radius > options->initial_radius ||
        !isfinite(options->initial_radius) || !isfinite(options->maximum_radius) ||
        !isfinite(options->minimum_radius) || options->gradient_tolerance < 0.0 ||
        !isfinite(options->gradient_tolerance) || options->curvature_tolerance < 0.0 ||
        !isfinite(options->curvature_tolerance) || options->acceptance_ratio < 0.0 ||
        options->acceptance_ratio >= 1.0 || !isfinite(options->acceptance_ratio) ||
        (n > 0 && !hessian_vector)) {
        if (report_out) report_out->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    const int32_t use_preconditioner = options->mode == AIM_GASSCF_JOINT_MINIMIZE &&
        callbacks->prepare_trust_preconditioner != NULL;
    /* the Lanczos root step corrects a rejected trial in the stiff part of its kept space (the second-order correction below) */
    const int32_t use_correction = options->mode == AIM_GASSCF_JOINT_STATIONARY_ROOT &&
        options->root_solver == AIM_GASSCF_JOINT_ROOT_LANCZOS;
    const size_t work_vectors = (use_preconditioner ? 4u : 3u) + (use_correction ? 2u : 0u);
    if ((size_t)n > SIZE_MAX / (work_vectors * sizeof(double))) {
        report_out->status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }

    double objective = 0.0;
    double *work = n > 0 ? (double *)calloc(work_vectors * (size_t)n, sizeof(double)) : NULL;
    if (n > 0 && !work) {
        report_out->status = AIM_ERR_NOMEM;
        return AIM_ERR_NOMEM;
    }
    double *gradient = work;
    double *trial_gradient = work ? work + n : NULL;
    double *step = work ? work + 2 * (size_t)n : NULL;
    double *preconditioner = work && use_preconditioner
        ? work + 3 * (size_t)n : NULL;
    double *correction = work && use_correction ? work + (use_preconditioner ? 4 : 3) * (size_t)n : NULL;
    double *corrected_step = correction ? correction + (size_t)n : NULL;
    int32_t rc = callbacks->evaluate(user, &objective, gradient);
    if (rc != AIM_OK || !isfinite(objective) ||
        (n > 0 && !aim_gasscf_joint_finite_vector(n, gradient))) {
        if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
        report_out->status = rc;
        free(work);
        return rc;
    }
    const double initial_objective = objective;
    int32_t project_rc = n > 0 ? aim_gasscf_joint_project(n, project, user, gradient) : AIM_OK;
    double gradient_norm = 0.0;
    if (project_rc == AIM_OK) project_rc = aim_gasscf_joint_norm(n, gradient, &gradient_norm);
    if (project_rc != AIM_OK) {
        report_out->status = project_rc;
        free(work);
        return project_rc;
    }
    report_out->initial_objective = initial_objective;
    report_out->final_objective = objective;
    report_out->projected_gradient_norm = gradient_norm;
    report_out->trust_radius = options->initial_radius;
    if (callbacks->progress) callbacks->progress(user, 0, 0, 0, objective, gradient_norm, options->initial_radius);
    int32_t additional_stationarity_pending = 0;
    if (gradient_norm <= options->gradient_tolerance) {
        rc = aim_gasscf_joint_stationary_check(user, callbacks, options, objective,
            gradient_norm, report_out, &additional_stationarity_pending);
        if (rc != AIM_OK || !additional_stationarity_pending) {
            report_out->status = rc;
            free(work);
            return rc;
        }
        if (n == 0 || gradient_norm == 0.0) {
            report_out->status = AIM_ERR_CONVERGE;
            free(work);
            return AIM_ERR_CONVERGE;
        }
    }
    if (n == 0) {
        report_out->status = AIM_ERR_CONVERGE;
        free(work);
        return AIM_ERR_CONVERGE;
    }

    double radius = options->initial_radius;
    /* the Krylov space of the root step at the current point, kept through the radii of its rejected trials */
    aim_newton_root_lanczos *root_model = NULL;
    for (int32_t iteration = 0; iteration < options->max_iterations; ++iteration) {
        report_out->iterations = iteration + 1;
        int32_t accepted = 0;
        int32_t retry_outer_with_forcing = 0;
        aim_newton_root_lanczos_destroy(root_model);
        root_model = NULL;
        if (use_preconditioner) {
            if (!preconditioner) { rc = AIM_ERR_PRECISION; goto done; }
            memset(preconditioner, 0, (size_t)n * sizeof(double));
            int32_t setup_hvp_applications = 0;
            rc = callbacks->prepare_trust_preconditioner(user, n, preconditioner, &setup_hvp_applications);
            if (setup_hvp_applications < 0 ||
                report_out->preconditioner_hvp_applications > INT64_MAX - setup_hvp_applications) {
                rc = AIM_ERR_RANGE;
                goto done;
            }
            report_out->preconditioner_hvp_applications += setup_hvp_applications;
            if (rc != AIM_OK) goto done;
            for (int32_t k = 0; k < n; ++k) {
                if (!isfinite(preconditioner[k]) || !(preconditioner[k] > 0.0)) {
                    rc = AIM_ERR_PRECISION;
                    goto done;
                }
            }
            ++report_out->preconditioner_rebuilds;
        }
        for (int32_t attempt = 0; attempt < options->max_backtracks; ++attempt) {
            memset(step, 0, (size_t)n * sizeof(double));
            double predicted = 0.0;
            int32_t boundary_hit = 0, negative_curvature = 0, linear_converged = 0;
            if (options->mode == AIM_GASSCF_JOINT_MINIMIZE) {
                aim_newton_trust_options trust;
                aim_newton_trust_report newton;
                double inner_gradient_tolerance = 0.0;
                rc = aim_gasscf_joint_forcing_tolerance(options, gradient_norm,
                    additional_stationarity_pending, &inner_gradient_tolerance);
                if (rc != AIM_OK) goto done;
                trust.radius = radius;
                trust.gradient_tol = inner_gradient_tolerance;
                trust.curvature_tol = options->curvature_tolerance;
                trust.max_iterations = options->krylov_iterations;
                if (preconditioner) {
                    rc = aim_newton_trust_step_preconditioned(n, gradient, hessian_vector, project, user,
                        preconditioner, &trust, step, &newton);
                } else {
                    rc = aim_newton_trust_step(n, gradient, hessian_vector, project, user,
                                               &trust, step, &newton);
                }
                report_out->last_inner_status = newton.status;
                report_out->last_inner_failure_stage = newton.failure_stage;
                report_out->last_inner_iterations = newton.iterations;
                report_out->last_inner_candidate = newton.iteration_limited ||
                    (newton.status == AIM_OK && !newton.stationary_candidate);
                report_out->last_inner_residual_norm = newton.residual_norm;
                report_out->last_inner_step_norm = newton.step_norm;
                report_out->last_inner_predicted_reduction = newton.predicted_reduction;
                /* The trust kernel explicitly validates a finite bounded step
                 * and positive model decrease when it reaches its Krylov cap.
                 * Use that step only as a trial; the actual objective and
                 * acceptance ratio below remain the authority. */
                if (rc != AIM_OK && !(rc == AIM_ERR_CONVERGE && newton.iteration_limited &&
                    newton.step_norm > 0.0 && newton.predicted_reduction > 0.0)) goto done;
                if (rc != AIM_OK) rc = AIM_OK;
                if (newton.stationary_candidate) {
                    if (gradient_norm > options->gradient_tolerance) {
                        rc = AIM_ERR_CONVERGE;
                        goto done;
                    }
                    rc = aim_gasscf_joint_stationary_check(user, callbacks, options,
                        objective, gradient_norm, report_out, &additional_stationarity_pending);
                    if (rc != AIM_OK) goto done;
                    if (!additional_stationarity_pending) goto done;
                    if (n == 0 || gradient_norm == 0.0) { rc = AIM_ERR_CONVERGE; goto done; }
                    retry_outer_with_forcing = 1;
                    break;
                }
                predicted = newton.predicted_reduction;
                boundary_hit = newton.boundary_hit;
                negative_curvature = newton.negative_curvature;
                linear_converged = newton.linear_converged;
            } else {
                aim_newton_root_options root;
                aim_newton_root_report newton;
                double inner_stationarity_tolerance = 0.0;
                rc = aim_gasscf_joint_forcing_tolerance(options, gradient_norm,
                    additional_stationarity_pending, &inner_stationarity_tolerance);
                if (rc != AIM_OK) goto done;
                root.radius = radius;
                root.stationarity_tol = inner_stationarity_tolerance;
                root.max_iterations = options->krylov_iterations;
                if (options->root_solver == AIM_GASSCF_JOINT_ROOT_LANCZOS) {
                    if (!root_model) {
                        rc = aim_newton_root_lanczos_create(n, gradient, hessian_vector, project, user,
                                                            options->krylov_iterations, &root_model);
                        if (rc != AIM_OK) goto done;
                    }
                    rc = aim_newton_root_lanczos_step(root_model, &root, step, &newton);
                } else {
                    rc = aim_newton_root_step(n, gradient, hessian_vector, project, user,
                                              &root, step, &newton);
                }
                report_out->last_inner_status = newton.status;
                report_out->last_inner_iterations = newton.iterations;
                report_out->last_inner_candidate = newton.candidate_available;
                report_out->last_inner_residual_norm = newton.linearized_residual_norm;
                report_out->last_inner_step_norm = newton.step_norm;
                report_out->last_inner_predicted_reduction = newton.predicted_residual_reduction;
                if (rc != AIM_OK && !(rc == AIM_ERR_CONVERGE && newton.candidate_available &&
                    newton.step_norm > 0.0 && newton.predicted_residual_reduction > 0.0)) goto done;
                if (rc != AIM_OK) rc = AIM_OK;
                if (!newton.candidate_available) goto done;
                if (newton.stationary_candidate) {
                    if (gradient_norm > options->gradient_tolerance) {
                        rc = AIM_ERR_CONVERGE;
                        goto done;
                    }
                    rc = aim_gasscf_joint_stationary_check(user, callbacks, options,
                        objective, gradient_norm, report_out, &additional_stationarity_pending);
                    if (rc != AIM_OK) goto done;
                    if (!additional_stationarity_pending) goto done;
                    if (n == 0 || gradient_norm == 0.0) { rc = AIM_ERR_CONVERGE; goto done; }
                    retry_outer_with_forcing = 1;
                    break;
                }
                predicted = newton.predicted_residual_reduction;
                boundary_hit = newton.radius_limited;
                linear_converged = newton.linear_converged;
            }
            report_out->last_boundary_hit = boundary_hit;
            report_out->last_negative_curvature = negative_curvature;
            report_out->last_linear_converged = linear_converged;
            report_out->last_predicted_reduction = predicted;
            if (!(predicted > 0.0) || !isfinite(predicted)) {
                radius *= 0.25;
                ++report_out->rejected_trials;
                if (radius < options->minimum_radius) { rc = AIM_ERR_CONVERGE; goto done; }
                continue;
            }

            rc = aim_gasscf_joint_project(n, project, user, step);
            if (rc != AIM_OK) goto done;
            rc = callbacks->retract(user, n, step);
            report_out->last_retract_status = rc;
            if (rc != AIM_OK) {
                callbacks->rollback(user);
                if (rc == AIM_ERR_CONVERGE || rc == AIM_ERR_PRECISION) {
                    radius *= 0.25;
                    ++report_out->rejected_trials;
                    if (radius < options->minimum_radius) { rc = AIM_ERR_CONVERGE; goto done; }
                    continue;
                }
                goto done;
            }
            double trial_objective = 0.0;
            rc = callbacks->evaluate(user, &trial_objective, trial_gradient);
            if (rc != AIM_OK || !isfinite(trial_objective) ||
                !aim_gasscf_joint_finite_vector(n, trial_gradient)) {
                callbacks->rollback(user);
                if (rc != AIM_OK && rc != AIM_ERR_CONVERGE && rc != AIM_ERR_PRECISION) goto done;
                radius *= 0.25;
                ++report_out->rejected_trials;
                rc = AIM_OK;
                if (radius < options->minimum_radius) { rc = AIM_ERR_CONVERGE; goto done; }
                continue;
            }
            rc = aim_gasscf_joint_project(n, project, user, trial_gradient);
            double trial_norm = 0.0;
            if (rc == AIM_OK) rc = aim_gasscf_joint_norm(n, trial_gradient, &trial_norm);
            if (rc != AIM_OK) {
                callbacks->rollback(user);
                goto done;
            }
            double actual = options->mode == AIM_GASSCF_JOINT_MINIMIZE
                ? objective - trial_objective : gradient_norm - trial_norm;
            double ratio = actual / predicted;
            /* Second-order correction (the Maratos remedy). A step that the linear model predicts to lower the residual can raise it
             * by the second-order terms of the field in the stiff coordinates, which a step that moves along the soft modes of a
             * flat valley makes larger than the soft gain; the stiff terms are removed by a simplified Newton step with the model's
             * own stiff Ritz pairs, and the corrected step is judged instead (aim_newton_root_lanczos_correct). A correction leaves
             * the third-order terms, so a trial that is still rejected is corrected again, up to AIM_GASSCF_JOINT_CORRECTION_PASSES
             * times; every pass costs one retraction and one evaluation and no product. Only a trial that would be rejected is
             * corrected, so a step that is accepted without it is taken exactly as before. */
            if (correction) {
                memcpy(corrected_step, step, (size_t)n * sizeof(double));
                int32_t first_pass = 1;
                for (int32_t pass = 0; pass < AIM_GASSCF_JOINT_CORRECTION_PASSES &&
                     !(isfinite(ratio) && actual > 0.0 && ratio > options->acceptance_ratio); ++pass) {
                    double correction_norm = 0.0;
                    rc = aim_newton_root_lanczos_correct(root_model, trial_gradient, radius, correction);
                    if (rc == AIM_OK) rc = aim_gasscf_joint_norm(n, correction, &correction_norm);
                    if (rc != AIM_OK) {
                        callbacks->rollback(user);
                        goto done;
                    }
                    if (!(correction_norm > 0.0)) break;
                    callbacks->rollback(user);
                    for (int32_t i = 0; i < n; ++i) corrected_step[i] += correction[i];
                    rc = aim_gasscf_joint_project(n, project, user, corrected_step);
                    if (rc == AIM_OK) rc = callbacks->retract(user, n, corrected_step);
                    if (first_pass) ++report_out->corrected_trials;
                    first_pass = 0;
                    if (rc != AIM_OK) {
                        callbacks->rollback(user);
                        if (rc == AIM_ERR_CONVERGE || rc == AIM_ERR_PRECISION) {
                            radius *= 0.25;
                            ++report_out->rejected_trials;
                            rc = AIM_OK;
                            if (radius < options->minimum_radius) { rc = AIM_ERR_CONVERGE; goto done; }
                            goto next_attempt;
                        }
                        goto done;
                    }
                    rc = callbacks->evaluate(user, &trial_objective, trial_gradient);
                    if (rc != AIM_OK || !isfinite(trial_objective) ||
                        !aim_gasscf_joint_finite_vector(n, trial_gradient)) {
                        callbacks->rollback(user);
                        if (rc != AIM_OK && rc != AIM_ERR_CONVERGE && rc != AIM_ERR_PRECISION) goto done;
                        radius *= 0.25;
                        ++report_out->rejected_trials;
                        rc = AIM_OK;
                        if (radius < options->minimum_radius) { rc = AIM_ERR_CONVERGE; goto done; }
                        goto next_attempt;
                    }
                    rc = aim_gasscf_joint_project(n, project, user, trial_gradient);
                    if (rc == AIM_OK) rc = aim_gasscf_joint_norm(n, trial_gradient, &trial_norm);
                    if (rc != AIM_OK) {
                        callbacks->rollback(user);
                        goto done;
                    }
                    actual = gradient_norm - trial_norm;
                    ratio = actual / predicted;
                    if (isfinite(ratio) && actual > 0.0 && ratio > options->acceptance_ratio) ++report_out->corrected_accepted;
                }
            }
            report_out->last_actual_reduction = actual;
            report_out->last_acceptance_ratio = ratio;
            const int resolved_accept = isfinite(ratio) && actual > 0.0 && ratio > options->acceptance_ratio;
            /* A step whose predicted reduction is below the resolution of the objective cannot be judged by the objective: the
             * energy that it should lower is not resolved, and the ratio of two noises is not a measure of the model. It is
             * judged by the gradient, the quantity that the solve has to make small: it is accepted if the objective is not
             * worse than its own resolution and the projected gradient has fallen by the acceptance ratio. A step that the
             * objective accepts is accepted as before, and a step that lowers neither is rejected as before. */
            double objective_size = fmax(1.0, fmax(fabs(objective), fabs(trial_objective)));
            if (callbacks->objective_scale) {
                const double terms = callbacks->objective_scale(user);
                if (isfinite(terms) && terms > objective_size) objective_size = terms;
            }
            const double noise = options->mode == AIM_GASSCF_JOINT_MINIMIZE
                ? (double)AIM_GASSCF_JOINT_OBJECTIVE_NOISE_UNITS * DBL_EPSILON * objective_size : 0.0;
            const int noise_accept = !resolved_accept && noise > 0.0 && predicted <= noise && actual >= -noise &&
                trial_norm < (1.0 - options->acceptance_ratio) * gradient_norm;
            if (resolved_accept || noise_accept) {
                rc = callbacks->commit(user);
                if (rc != AIM_OK) {
                    callbacks->rollback(user);
                    goto done;
                }
                objective = trial_objective;
                gradient_norm = trial_norm;
                memcpy(gradient, trial_gradient, (size_t)n * sizeof(double));
                ++report_out->accepted_steps;
                accepted = 1;
                if (noise_accept) ++report_out->noise_limited_steps; /* the objective says nothing of the model: the radius stays */
                else if (ratio > 0.75 && boundary_hit)
                    radius = fmin(options->maximum_radius, 2.0 * radius);
                else if (ratio < 0.25) radius = fmax(options->minimum_radius, 0.25 * radius);
                report_out->final_objective = objective;
                report_out->projected_gradient_norm = gradient_norm;
                report_out->trust_radius = radius;
                if (callbacks->progress) callbacks->progress(user, report_out->iterations, report_out->accepted_steps,
                    report_out->rejected_trials, objective, gradient_norm, radius);
                if (gradient_norm <= options->gradient_tolerance) {
                    rc = aim_gasscf_joint_stationary_check(user, callbacks, options,
                        objective, gradient_norm, report_out, &additional_stationarity_pending);
                    if (rc != AIM_OK) goto done;
                    if (!additional_stationarity_pending) goto done;
                    if (n == 0 || gradient_norm == 0.0) { rc = AIM_ERR_CONVERGE; goto done; }
                    retry_outer_with_forcing = 1;
                    break;
                }
                report_out->stationary_candidate = 0;
                report_out->additional_stationarity_pending = 0;
                additional_stationarity_pending = 0;
                break;
            }
            callbacks->rollback(user);
            radius *= 0.25;
            ++report_out->rejected_trials;
            if (radius < options->minimum_radius) { rc = AIM_ERR_CONVERGE; goto done; }
        next_attempt:;
        }
        if (retry_outer_with_forcing) continue;
        if (!accepted) { rc = AIM_ERR_CONVERGE; goto done; }
    }
    rc = report_out->converged ? AIM_OK : AIM_ERR_CONVERGE;

done:
    aim_newton_root_lanczos_destroy(root_model);
    report_out->status = rc;
    report_out->final_objective = objective;
    report_out->projected_gradient_norm = gradient_norm;
    report_out->trust_radius = radius;
    if (rc == AIM_OK && !report_out->converged) rc = AIM_ERR_CONVERGE;
    report_out->status = rc;
    free(work);
    return rc;
}
