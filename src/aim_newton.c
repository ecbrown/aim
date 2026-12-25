/*
 * aim_newton.c — Matrix-free projected trust-region Newton steps
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static int32_t aim_newton_vector_finite(int32_t n, const double *x)
{
    for (int32_t i = 0; i < n; ++i) if (!isfinite(x[i])) return 0;
    return 1;
}

static int32_t aim_newton_project_checked(
    int32_t n, aim_newton_project_fn project, void *user, double *x)
{
    int32_t rc = project ? project(user, n, x) : AIM_OK;
    if (rc != AIM_OK) return rc;
    return aim_newton_vector_finite(n, x) ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_newton_dot(int32_t n, const double *x, const double *y, double *dot_out)
{
    int32_t rc = aim_ddot(n, x, y, dot_out);
    if (rc != AIM_OK) return rc;
    return isfinite(*dot_out) ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_newton_norm(int32_t n, const double *x, double *norm_out)
{
    int32_t rc = aim_dnrm2(n, x, norm_out);
    if (rc != AIM_OK) return rc;
    return isfinite(*norm_out) ? AIM_OK : AIM_ERR_PRECISION;
}

/* The roots of ||step + tau * direction|| = radius. The first expression avoids subtractive loss in one root; the
 * second follows from the product of roots. The caller starts strictly inside the ball, so the roots are distinct. */
static int32_t aim_newton_boundary_roots(
    int32_t n, const double *step, const double *direction, double radius, double *tau_a_out, double *tau_b_out)
{
    double dd = 0.0, sd = 0.0, ss = 0.0;
    int32_t rc = aim_newton_dot(n, direction, direction, &dd);
    if (rc == AIM_OK) rc = aim_newton_dot(n, step, direction, &sd);
    if (rc == AIM_OK) rc = aim_newton_dot(n, step, step, &ss);
    if (rc != AIM_OK) return rc;
    if (!(dd > 0.0)) return AIM_ERR_PRECISION;

    const double rr = radius * radius;
    const double cc = ss - rr;
    const double b2 = sd * sd;
    const double ac = dd * cc;
    double disc = b2 - ac;
    const double disc_tol = 64.0 * DBL_EPSILON * (fabs(b2) + fabs(ac) + rr * dd);
    if (disc < -disc_tol || !isfinite(disc)) return AIM_ERR_PRECISION;
    if (disc < 0.0) disc = 0.0;
    const double root = sqrt(disc);
    const double q = -sd - copysign(root, sd);
    if (q == 0.0) {
        if (root == 0.0) return AIM_ERR_PRECISION;
        *tau_a_out = (-sd + root) / dd;
        *tau_b_out = (-sd - root) / dd;
    } else {
        *tau_a_out = q / dd;
        *tau_b_out = cc / q;
    }
    if (!isfinite(*tau_a_out) || !isfinite(*tau_b_out)) return AIM_ERR_PRECISION;
    return AIM_OK;
}

static int32_t aim_newton_model_at_tau(
    int32_t n, const double *gradient, const double *step, const double *Hstep,
    const double *direction, const double *Hdirection, double tau, double *model_out)
{
    double gs = 0.0, sHs = 0.0, gd = 0.0, sHd = 0.0, dHs = 0.0, dHd = 0.0;
    int32_t rc = aim_newton_dot(n, gradient, step, &gs);
    if (rc == AIM_OK) rc = aim_newton_dot(n, step, Hstep, &sHs);
    if (rc == AIM_OK) rc = aim_newton_dot(n, gradient, direction, &gd);
    if (rc == AIM_OK) rc = aim_newton_dot(n, step, Hdirection, &sHd);
    if (rc == AIM_OK) rc = aim_newton_dot(n, direction, Hstep, &dHs);
    if (rc == AIM_OK) rc = aim_newton_dot(n, direction, Hdirection, &dHd);
    if (rc != AIM_OK) return rc;
    *model_out = gs + tau * gd + 0.5 * (sHs + tau * (sHd + dHs) + tau * tau * dHd);
    return isfinite(*model_out) ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_newton_set_report(
    int32_t rc, int32_t iterations, int32_t stationary, int32_t linear_converged,
    int32_t boundary_hit, int32_t negative_curvature, int32_t near_null_curvature,
    double gradient_norm, double residual_norm, int32_t n, const double *step,
    const double *gradient, const double *Hstep, aim_newton_trust_report *report_out)
{
    if (!report_out) return rc;
    report_out->status = rc;
    report_out->iterations = iterations;
    report_out->stationary_candidate = stationary;
    report_out->linear_converged = linear_converged;
    report_out->boundary_hit = boundary_hit;
    report_out->negative_curvature = negative_curvature;
    report_out->near_null_curvature = near_null_curvature;
    report_out->gradient_norm = gradient_norm;
    report_out->residual_norm = residual_norm;
    report_out->step_norm = 0.0;
    report_out->predicted_reduction = 0.0;
    if (rc != AIM_OK || !step || !gradient || !Hstep || n < 1) return rc;

    double sn = 0.0, gs = 0.0, sHs = 0.0;
    int32_t src = aim_newton_norm(n, step, &sn);
    if (src == AIM_OK) src = aim_newton_dot(n, gradient, step, &gs);
    if (src == AIM_OK) src = aim_newton_dot(n, step, Hstep, &sHs);
    if (src != AIM_OK) {
        report_out->status = src;
        return src;
    }
    report_out->step_norm = sn;
    report_out->predicted_reduction = -gs - 0.5 * sHs;
    const double decrease_tol = 64.0 * DBL_EPSILON * (fabs(gs) + fabs(sHs)) + DBL_MIN;
    if (!isfinite(report_out->predicted_reduction) || report_out->predicted_reduction < -decrease_tol) {
        report_out->status = AIM_ERR_PRECISION;
        return AIM_ERR_PRECISION;
    }
    if (report_out->predicted_reduction < 0.0) report_out->predicted_reduction = 0.0;
    if (sn > 0.0 && !(report_out->predicted_reduction > 0.0)) {
        report_out->status = AIM_ERR_PRECISION;
        return AIM_ERR_PRECISION;
    }
    return AIM_OK;
}

/* Keep the best explicitly checked model-decreasing iterate seen during CG.
 * The recurrence can lose conjugacy in an ill-conditioned tangent even when
 * each analytic HVP is finite. The outer trust ratio remains responsible for
 * accepting the corresponding physical trial. */
static int32_t aim_newton_consider_candidate(
    int32_t n, double radius, int32_t boundary_hit, int32_t negative_curvature,
    int32_t near_null_curvature, double gradient_norm, double residual_norm,
    const double *step, const double *gradient, const double *Hstep,
    double *best_step, double *best_Hstep, double *best_reduction,
    double *best_residual_norm,
    int32_t *best_boundary_hit, int32_t *best_negative_curvature,
    int32_t *best_near_null_curvature)
{
    aim_newton_trust_report candidate;
    memset(&candidate, 0, sizeof(candidate));
    int32_t rc = aim_newton_set_report(AIM_OK, 0, 0, 0, boundary_hit,
        negative_curvature, near_null_curvature, gradient_norm, residual_norm,
        n, step, gradient, Hstep, &candidate);
    if (rc == AIM_ERR_PRECISION) return AIM_OK;
    if (rc != AIM_OK) return rc;
    const double radius_tol = 128.0 * DBL_EPSILON * fmax(1.0, radius);
    if (candidate.step_norm > radius + radius_tol) return AIM_OK;
    if (candidate.predicted_reduction > *best_reduction) {
        memcpy(best_step, step, (size_t)n * sizeof(double));
        memcpy(best_Hstep, Hstep, (size_t)n * sizeof(double));
        *best_reduction = candidate.predicted_reduction;
        *best_residual_norm = residual_norm;
        *best_boundary_hit = boundary_hit;
        *best_negative_curvature = negative_curvature;
        *best_near_null_curvature = near_null_curvature;
    }
    return AIM_OK;
}

int32_t aim_newton_abs_diagonal_metric(
    int32_t n, const double *hessian_diagonal, double *positive_diagonal_out)
{
    if (n < 1 || !hessian_diagonal || !positive_diagonal_out) return AIM_ERR_ARG;
    double scale = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        if (!isfinite(hessian_diagonal[i])) return AIM_ERR_PRECISION;
        scale = fmax(scale, fabs(hessian_diagonal[i]));
    }
    const double floor = sqrt(DBL_EPSILON);
    for (int32_t i = 0; i < n; ++i) {
        const double value = scale > 0.0 ? fabs(hessian_diagonal[i]) / scale : 1.0;
        positive_diagonal_out[i] = value < floor ? floor : value;
    }
    return AIM_OK;
}

static int32_t aim_newton_trust_step_impl(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const double *positive_diagonal, const aim_newton_trust_options *options,
    double *step, aim_newton_trust_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (n > 0 && step && (size_t)n <= SIZE_MAX / sizeof(double)) memset(step, 0, (size_t)n * sizeof(double));
    if (n < 1 || !gradient || !hvp || !options || !step || !report_out ||
        !(options->radius > 0.0) || !isfinite(options->radius) ||
        options->gradient_tol < 0.0 || !isfinite(options->gradient_tol) ||
        options->curvature_tol < 0.0 || !isfinite(options->curvature_tol) ||
        options->max_iterations < 1) {
        if (report_out) report_out->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    const double radius2 = options->radius * options->radius;
    if (!(radius2 > 0.0) || !isfinite(radius2)) {
        if (report_out) report_out->status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }
    const size_t work_vectors = positive_diagonal ? 8u : 7u;
    if ((size_t)n > SIZE_MAX / (work_vectors * sizeof(double))) {
        if (report_out) report_out->status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }
    if (!aim_newton_vector_finite(n, gradient)) {
        if (report_out) report_out->status = AIM_ERR_PRECISION;
        return AIM_ERR_PRECISION;
    }
    if (positive_diagonal) for (int32_t i = 0; i < n; ++i) {
        if (!isfinite(positive_diagonal[i]) || !(positive_diagonal[i] > 0.0)) {
            if (report_out) report_out->status = AIM_ERR_ARG;
            return AIM_ERR_ARG;
        }
    }

    const size_t nn = (size_t)n;
    double *work = (double *)calloc(work_vectors * nn, sizeof(double));
    if (!work) {
        if (report_out) report_out->status = AIM_ERR_NOMEM;
        return AIM_ERR_NOMEM;
    }
    double *g = work;
    double *r = work + nn;
    double *d = work + 2u * nn;
    double *Hd = work + 3u * nn;
    double *Hstep = work + 4u * nn;
    double *best_step = work + 5u * nn;
    double *best_Hstep = work + 6u * nn;
    double *z = positive_diagonal ? work + 7u * nn : NULL;

    int32_t rc = aim_dcopy(n, gradient, g);
    if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, g);
    double gnorm = 0.0;
    if (rc == AIM_OK) rc = aim_newton_norm(n, g, &gnorm);
    if (rc != AIM_OK) {
        if (report_out) report_out->status = rc;
        free(work);
        return rc;
    }
    if (gnorm <= options->gradient_tol) {
        if (report_out) {
            report_out->status = AIM_OK;
            report_out->stationary_candidate = 1;
            report_out->linear_converged = 1;
            report_out->gradient_norm = gnorm;
            report_out->residual_norm = gnorm;
        }
        free(work);
        return AIM_OK;
    }

    rc = aim_dcopy(n, g, r);
    if (rc == AIM_OK) {
        if (positive_diagonal) {
            for (int32_t i = 0; i < n; ++i) z[i] = r[i] / positive_diagonal[i];
            rc = aim_newton_project_checked(n, project, user, z);
            if (rc == AIM_OK) rc = aim_dcopy(n, z, d);
        } else {
            rc = aim_dcopy(n, r, d);
        }
    }
    if (rc == AIM_OK) rc = aim_dscal(n, -1.0, d);
    if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, d);
    double rnorm = gnorm;
    double gamma = rnorm * rnorm;
    if (rc == AIM_OK && positive_diagonal) rc = aim_newton_dot(n, r, z, &gamma);
    int32_t iterations = 0, linear_converged = 0, boundary_hit = 0;
    int32_t negative_curvature = 0, near_null_curvature = 0, finished = 0, iteration_limited = 0;
    double best_reduction = 0.0, best_residual_norm = gnorm;
    int32_t best_boundary_hit = 0, best_negative_curvature = 0, best_near_null_curvature = 0;
    const char *failure_stage = "initial CG residual construction";
    if (rc != AIM_OK || !isfinite(gamma) || !(gamma > 0.0)) {
        rc = rc != AIM_OK ? rc : AIM_ERR_PRECISION;
        goto done;
    }

    for (int32_t it = 0; it < options->max_iterations && iterations < options->max_iterations; ++it) {
        double dnorm = 0.0, dnorm2 = 0.0;
        failure_stage = "CG search-direction norm";
        rc = aim_newton_norm(n, d, &dnorm);
        if (rc != AIM_OK || !(dnorm > 0.0)) {
            if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
            goto done;
        }
        dnorm2 = dnorm * dnorm;
        if (!isfinite(dnorm2) || !(dnorm2 > 0.0)) {
            failure_stage = "CG search-direction squared norm";
            rc = AIM_ERR_PRECISION;
            goto done;
        }

        memset(Hd, 0, nn * sizeof(double));
        failure_stage = "Hessian-vector product";
        rc = hvp(user, n, d, Hd);
        ++iterations;
        if (rc == AIM_OK) {
            failure_stage = "projected Hessian-vector product";
            rc = aim_newton_project_checked(n, project, user, Hd);
        }
        if (rc != AIM_OK) goto done;

        double curvature = 0.0;
        failure_stage = "CG directional curvature";
        rc = aim_newton_dot(n, d, Hd, &curvature);
        if (rc != AIM_OK) goto done;
        const double curvature_floor = options->curvature_tol * dnorm2;
        if (!isfinite(curvature_floor)) {
            failure_stage = "CG curvature threshold";
            rc = AIM_ERR_PRECISION;
            goto done;
        }

        if (curvature <= curvature_floor) {
            double tau_a = 0.0, tau_b = 0.0, model_a = 0.0, model_b = 0.0;
            failure_stage = "near-null curvature boundary intersection";
            rc = aim_newton_boundary_roots(n, step, d, options->radius, &tau_a, &tau_b);
            if (rc == AIM_OK) {
                failure_stage = "near-null curvature endpoint model";
                rc = aim_newton_model_at_tau(n, g, step, Hstep, d, Hd, tau_a, &model_a);
            }
            if (rc == AIM_OK) rc = aim_newton_model_at_tau(n, g, step, Hstep, d, Hd, tau_b, &model_b);
            if (rc != AIM_OK) goto done;
            const double tau = (model_a <= model_b) ? tau_a : tau_b;
            failure_stage = "near-null curvature trust step update";
            rc = aim_daxpy(n, tau, d, step);
            if (rc == AIM_OK) rc = aim_daxpy(n, tau, Hd, Hstep);
            if (rc == AIM_OK) rc = aim_daxpy(n, tau, Hd, r);
            if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, r);
            if (rc == AIM_OK) rc = aim_newton_norm(n, r, &rnorm);
            if (rc == AIM_OK) rc = aim_newton_consider_candidate(
                n, options->radius, 1, curvature < 0.0,
                fabs(curvature) <= curvature_floor, gnorm, rnorm, step, g, Hstep,
                best_step, best_Hstep, &best_reduction, &best_residual_norm,
                &best_boundary_hit, &best_negative_curvature, &best_near_null_curvature);
            if (rc != AIM_OK) goto done;
            boundary_hit = 1;
            negative_curvature = curvature < 0.0;
            near_null_curvature = fabs(curvature) <= curvature_floor;
            finished = 1;
            break;
        }

        const double alpha = gamma / curvature;
        if (!(alpha > 0.0) || !isfinite(alpha)) {
            failure_stage = "CG step-length division";
            rc = AIM_ERR_PRECISION;
            goto done;
        }
        double sd = 0.0, ss = 0.0;
        failure_stage = "CG trust-boundary norm products";
        rc = aim_newton_dot(n, step, d, &sd);
        if (rc == AIM_OK) rc = aim_newton_dot(n, step, step, &ss);
        if (rc != AIM_OK) goto done;
        const double trial_n2 = ss + 2.0 * alpha * sd + alpha * alpha * dnorm2;
        if (!isfinite(trial_n2)) {
            failure_stage = "CG trust-boundary trial norm";
            rc = AIM_ERR_PRECISION;
            goto done;
        }
        if (trial_n2 >= radius2) {
            double tau_a = 0.0, tau_b = 0.0;
            failure_stage = "positive-curvature trust-boundary intersection";
            rc = aim_newton_boundary_roots(n, step, d, options->radius, &tau_a, &tau_b);
            if (rc != AIM_OK) goto done;
            const double tau = fmax(tau_a, tau_b);
            if (!(tau >= 0.0) || !isfinite(tau)) {
                failure_stage = "positive-curvature boundary root validation";
                rc = AIM_ERR_PRECISION;
                goto done;
            }
            failure_stage = "positive-curvature trust step update";
            rc = aim_daxpy(n, tau, d, step);
            if (rc == AIM_OK) rc = aim_daxpy(n, tau, Hd, Hstep);
            if (rc == AIM_OK) rc = aim_daxpy(n, tau, Hd, r);
            if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, r);
            if (rc == AIM_OK) rc = aim_newton_norm(n, r, &rnorm);
            if (rc == AIM_OK) rc = aim_newton_consider_candidate(
                n, options->radius, 1, 0, 0, gnorm, rnorm, step, g, Hstep,
                best_step, best_Hstep, &best_reduction, &best_residual_norm,
                &best_boundary_hit, &best_negative_curvature, &best_near_null_curvature);
            if (rc != AIM_OK) goto done;
            boundary_hit = 1;
            finished = 1;
            break;
        }

        failure_stage = "CG iterate and residual update";
        rc = aim_daxpy(n, alpha, d, step);
        if (rc == AIM_OK) rc = aim_daxpy(n, alpha, Hd, Hstep);
        if (rc == AIM_OK) rc = aim_daxpy(n, alpha, Hd, r);
        if (rc == AIM_OK) {
            failure_stage = "projected CG residual update";
            rc = aim_newton_project_checked(n, project, user, r);
        }
        if (rc != AIM_OK) goto done;
        failure_stage = "CG residual norm";
        rc = aim_newton_norm(n, r, &rnorm);
        if (rc != AIM_OK) goto done;
        rc = aim_newton_consider_candidate(
            n, options->radius, 0, negative_curvature, near_null_curvature,
            gnorm, rnorm, step, g, Hstep, best_step, best_Hstep,
            &best_reduction, &best_residual_norm, &best_boundary_hit,
            &best_negative_curvature, &best_near_null_curvature);
        if (rc != AIM_OK) goto done;
        if (rnorm <= options->gradient_tol) {
            linear_converged = 1;
            finished = 1;
            break;
        }

        if (positive_diagonal) {
            for (int32_t i = 0; i < n; ++i) z[i] = r[i] / positive_diagonal[i];
            failure_stage = "projected preconditioned CG residual";
            rc = aim_newton_project_checked(n, project, user, z);
            if (rc != AIM_OK) goto done;
        }
        double gamma_new = rnorm * rnorm;
        if (positive_diagonal) {
            failure_stage = "preconditioned CG residual product";
            rc = aim_newton_dot(n, r, z, &gamma_new);
            if (rc != AIM_OK) goto done;
        }
        if (!(gamma_new > 0.0) || !isfinite(gamma_new)) {
            failure_stage = "CG residual-squared breakdown";
            rc = AIM_ERR_PRECISION;
            goto done;
        }
        const double beta = gamma_new / gamma;
        if (!(beta >= 0.0) || !isfinite(beta)) {
            failure_stage = "CG recurrence coefficient";
            rc = AIM_ERR_PRECISION;
            goto done;
        }
        failure_stage = "CG search-direction update";
        rc = aim_dscal(n, beta, d);
        if (rc == AIM_OK) rc = aim_daxpy(n, -1.0, positive_diagonal ? z : r, d);
        if (rc == AIM_OK) {
            failure_stage = "projected CG search-direction update";
            rc = aim_newton_project_checked(n, project, user, d);
        }
        if (rc != AIM_OK) goto done;
        gamma = gamma_new;

        /* Periodically refresh the accumulated product and restart CG from
         * the explicit residual. This limits recurrence drift in ill-
         * conditioned tangents while preserving one coupled trust solve. */
        if (((it + 1) % 16) == 0 && iterations < options->max_iterations) {
            memset(Hstep, 0, nn * sizeof(double));
            failure_stage = "periodic trust-step Hessian-vector product";
            rc = hvp(user, n, step, Hstep);
            ++iterations;
            if (rc == AIM_OK) {
                failure_stage = "periodic projected trust-step Hessian-vector product";
                rc = aim_newton_project_checked(n, project, user, Hstep);
            }
            if (rc != AIM_OK) goto done;
            rc = aim_dcopy(n, g, r);
            if (rc == AIM_OK) rc = aim_daxpy(n, 1.0, Hstep, r);
            if (rc == AIM_OK) {
                failure_stage = "periodic projected trust-step residual";
                rc = aim_newton_project_checked(n, project, user, r);
            }
            if (rc == AIM_OK) rc = aim_newton_norm(n, r, &rnorm);
            if (rc != AIM_OK) goto done;
            rc = aim_newton_consider_candidate(
                n, options->radius, boundary_hit, negative_curvature,
                near_null_curvature, gnorm, rnorm, step, g, Hstep,
                best_step, best_Hstep, &best_reduction, &best_residual_norm,
                &best_boundary_hit, &best_negative_curvature, &best_near_null_curvature);
            if (rc != AIM_OK) goto done;
            if (rnorm <= options->gradient_tol) {
                linear_converged = 1;
                finished = 1;
                break;
            }
            if (positive_diagonal) {
                for (int32_t i = 0; i < n; ++i) z[i] = r[i] / positive_diagonal[i];
                failure_stage = "periodic projected preconditioned residual";
                rc = aim_newton_project_checked(n, project, user, z);
                if (rc == AIM_OK) rc = aim_dcopy(n, z, d);
            } else {
                rc = aim_dcopy(n, r, d);
            }
            if (rc == AIM_OK) rc = aim_dscal(n, -1.0, d);
            if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, d);
            if (rc != AIM_OK) goto done;
            gamma = rnorm * rnorm;
            if (positive_diagonal) {
                failure_stage = "periodic preconditioned residual product";
                rc = aim_newton_dot(n, r, z, &gamma);
                if (rc != AIM_OK) goto done;
            }
            if (!(gamma > 0.0) || !isfinite(gamma)) {
                failure_stage = "periodic restarted CG residual square";
                rc = AIM_ERR_PRECISION;
                goto done;
            }
        }
    }
    if (!finished) {
        rc = AIM_ERR_CONVERGE;
        iteration_limited = 1;
    }

done:
    if (rc == AIM_OK) {
        failure_stage = "trust-step predicted model validation";
        rc = aim_newton_set_report(rc, iterations, 0, linear_converged, boundary_hit,
                                   negative_curvature, near_null_curvature, gnorm, rnorm,
                                   n, step, g, Hstep, report_out);
        if (rc != AIM_OK) {
            memset(step, 0, nn * sizeof(double));
            if (report_out) {
                report_out->status = rc;
                report_out->failure_stage = failure_stage;
                report_out->step_norm = 0.0;
                report_out->predicted_reduction = 0.0;
            }
        }
    } else if (rc == AIM_ERR_CONVERGE && iteration_limited) {
        /* Return the best independently model-validated iterate. A later
         * ill-conditioned CG recurrence can lose conjugacy and corrupt the
         * final model value even though an earlier bounded iterate was sound. */
        if (best_reduction > 0.0) {
            memcpy(step, best_step, nn * sizeof(double));
            memcpy(Hstep, best_Hstep, nn * sizeof(double));
            const int32_t saved_rc = rc;
            const int32_t model_rc = aim_newton_set_report(
                AIM_OK, iterations, 0, 0, best_boundary_hit,
                best_negative_curvature, best_near_null_curvature, gnorm,
                best_residual_norm, n, step, g, Hstep, report_out);
            rc = (model_rc == AIM_OK) ? saved_rc : model_rc;
            if (report_out) {
                report_out->status = rc;
                report_out->iteration_limited = (model_rc == AIM_OK);
                if (model_rc != AIM_OK) report_out->failure_stage = "iteration-limited trust model validation";
            }
        } else {
            memset(step, 0, nn * sizeof(double));
            if (report_out) {
                memset(report_out, 0, sizeof(*report_out));
                report_out->status = AIM_ERR_CONVERGE;
                report_out->iterations = iterations;
                report_out->gradient_norm = gnorm;
                report_out->residual_norm = rnorm;
                report_out->failure_stage = "iteration-limited trust model validation";
            }
        }
    } else {
        memset(step, 0, nn * sizeof(double));
        if (report_out) {
            memset(report_out, 0, sizeof(*report_out));
            report_out->status = rc;
            report_out->failure_stage = failure_stage;
            report_out->iterations = iterations;
            report_out->gradient_norm = gnorm;
            report_out->residual_norm = rnorm;
        }
    }
    free(work);
    return rc;
}

int32_t aim_newton_trust_step(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const aim_newton_trust_options *options, double *step, aim_newton_trust_report *report_out)
{
    return aim_newton_trust_step_impl(n, gradient, hvp, project, user, NULL, options, step, report_out);
}

int32_t aim_newton_trust_step_preconditioned(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const double *positive_diagonal, const aim_newton_trust_options *options,
    double *step, aim_newton_trust_report *report_out)
{
    if (!positive_diagonal) {
        if (report_out) memset(report_out, 0, sizeof(*report_out));
        if (n > 0 && step && (size_t)n <= SIZE_MAX / sizeof(double)) memset(step, 0, (size_t)n * sizeof(double));
        if (report_out) report_out->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    return aim_newton_trust_step_impl(n, gradient, hvp, project, user, positive_diagonal,
                                      options, step, report_out);
}

static int32_t aim_newton_root_apply(
    int32_t n, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const double *v, double *Hv, int32_t *hvp_applications)
{
    memset(Hv, 0, (size_t)n * sizeof(double));
    int32_t rc = hvp(user, n, v, Hv);
    ++*hvp_applications;
    if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, Hv);
    return rc;
}

static int32_t aim_newton_root_finish(
    int32_t status, int32_t n, double *step, const double *residual,
    double initial_norm, int32_t iterations, int32_t hvp_applications,
    int32_t stationary_candidate, int32_t linear_converged, int32_t least_squares_stationary,
    int32_t radius_limited, int32_t rank_deficient, aim_newton_root_report *report_out)
{
    double residual_norm = 0.0, step_norm = 0.0;
    int32_t rc = aim_newton_norm(n, residual, &residual_norm);
    if (rc == AIM_OK) rc = aim_newton_norm(n, step, &step_norm);
    if (rc != AIM_OK) {
        memset(step, 0, (size_t)n * sizeof(double));
        memset(report_out, 0, sizeof(*report_out));
        report_out->status = rc;
        return rc;
    }
    report_out->status = status;
    report_out->iterations = iterations;
    report_out->hvp_applications = hvp_applications;
    report_out->candidate_available = 1;
    report_out->stationary_candidate = stationary_candidate;
    report_out->linear_converged = linear_converged;
    report_out->least_squares_stationary = least_squares_stationary;
    report_out->radius_limited = radius_limited;
    report_out->rank_deficient = rank_deficient;
    report_out->initial_residual_norm = initial_norm;
    report_out->linearized_residual_norm = residual_norm;
    report_out->predicted_residual_reduction = initial_norm - residual_norm;
    report_out->step_norm = step_norm;
    return status;
}

int32_t aim_newton_root_step(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const aim_newton_root_options *options, double *step, aim_newton_root_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (n > 0 && step && (size_t)n <= SIZE_MAX / sizeof(double)) memset(step, 0, (size_t)n * sizeof(double));
    if (n < 1 || !gradient || !hvp || !options || !step || !report_out ||
        !(options->radius > 0.0) || !isfinite(options->radius) ||
        options->stationarity_tol < 0.0 || !isfinite(options->stationarity_tol) ||
        options->max_iterations < 1) {
        if (report_out) report_out->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    const double radius2 = options->radius * options->radius;
    if (options->max_iterations > (INT32_MAX - 1) / 2 || !(radius2 > 0.0) || !isfinite(radius2) ||
        (size_t)n > SIZE_MAX / (5u * sizeof(double))) {
        report_out->status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }
    if (!aim_newton_vector_finite(n, gradient)) {
        report_out->status = AIM_ERR_PRECISION;
        return AIM_ERR_PRECISION;
    }

    const size_t nn = (size_t)n;
    double *work = (double *)calloc(5u * nn, sizeof(double));
    if (!work) {
        report_out->status = AIM_ERR_NOMEM;
        return AIM_ERR_NOMEM;
    }
    double *g = work;
    double *residual = work + nn;
    double *normal_residual = work + 2u * nn;
    double *direction = work + 3u * nn;
    double *Hdirection = work + 4u * nn;

    int32_t rc = aim_dcopy(n, gradient, g);
    if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, g);
    double initial_norm = 0.0;
    if (rc == AIM_OK) rc = aim_newton_norm(n, g, &initial_norm);
    if (rc != AIM_OK) goto root_fail;
    rc = aim_dcopy(n, g, residual);
    if (rc != AIM_OK) goto root_fail;
    if (initial_norm <= options->stationarity_tol) {
        rc = aim_newton_root_finish(AIM_OK, n, step, residual, initial_norm, 0, 0,
                                    1, 1, 0, 0, 0, report_out);
        free(work);
        return rc;
    }

    int32_t iterations = 0, hvp_applications = 0;
    rc = aim_newton_root_apply(n, hvp, project, user, residual, normal_residual, &hvp_applications);
    if (rc != AIM_OK) goto root_fail_with_counts;
    double normal_norm = 0.0;
    rc = aim_newton_norm(n, normal_residual, &normal_norm);
    if (rc != AIM_OK) goto root_fail_with_counts;
    if (normal_norm == 0.0) {
        rc = aim_newton_root_finish(AIM_ERR_CONVERGE, n, step, residual, initial_norm, 0, hvp_applications,
                                    0, 0, 1, 0, 1, report_out);
        free(work);
        return rc;
    }
    rc = aim_dcopy(n, normal_residual, direction);
    if (rc == AIM_OK) rc = aim_dscal(n, -1.0, direction);
    if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, direction);
    if (rc != AIM_OK) goto root_fail_with_counts;
    const double initial_normal_norm = normal_norm;
    const double normal_roundoff_tol = 64.0 * DBL_EPSILON * initial_normal_norm;
    if (!isfinite(normal_roundoff_tol)) { rc = AIM_ERR_PRECISION; goto root_fail_with_counts; }

    int32_t radius_limited = 0, least_squares_stationary = 0, rank_deficient = 0, finished = 0;
    for (int32_t it = 0; it < options->max_iterations; ++it) {
        double direction_norm = 0.0;
        rc = aim_newton_norm(n, direction, &direction_norm);
        if (rc != AIM_OK) goto root_fail_with_counts;
        if (!(direction_norm > 0.0)) {
            least_squares_stationary = 1;
            rank_deficient = 1;
            rc = AIM_ERR_CONVERGE;
            finished = 1;
            break;
        }

        rc = aim_newton_root_apply(n, hvp, project, user, direction, Hdirection, &hvp_applications);
        ++iterations;
        if (rc != AIM_OK) goto root_fail_with_counts;
        double Hdirection_norm = 0.0;
        rc = aim_newton_norm(n, Hdirection, &Hdirection_norm);
        if (rc != AIM_OK) goto root_fail_with_counts;
        if (Hdirection_norm == 0.0) {
            least_squares_stationary = 1;
            rank_deficient = 1;
            rc = AIM_ERR_CONVERGE;
            finished = 1;
            break;
        }

        double tau_a = 0.0, tau_b = 0.0;
        rc = aim_newton_boundary_roots(n, step, direction, options->radius, &tau_a, &tau_b);
        if (rc != AIM_OK) goto root_fail_with_counts;
        const double tau = fmax(tau_a, tau_b);
        if (!(tau > 0.0) || !isfinite(tau)) { rc = AIM_ERR_PRECISION; goto root_fail_with_counts; }
        const double boundary_compare = sqrt(tau) * Hdirection_norm;
        if (normal_norm >= boundary_compare) {
            rc = aim_daxpy(n, tau, direction, step);
            if (rc == AIM_OK) rc = aim_daxpy(n, tau, Hdirection, residual);
            if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, step);
            if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, residual);
            if (rc != AIM_OK) goto root_fail_with_counts;
            radius_limited = 1;
            finished = 1;
            rc = aim_newton_norm(n, residual, &normal_norm);
            if (rc != AIM_OK) goto root_fail_with_counts;
            const int32_t linear_converged = normal_norm <= options->stationarity_tol;
            rc = aim_newton_root_finish(AIM_OK, n, step, residual, initial_norm, iterations, hvp_applications,
                                        0, linear_converged, 0, radius_limited, 0, report_out);
            free(work);
            return rc;
        }

        const double ratio = normal_norm / Hdirection_norm;
        const double alpha = ratio * ratio;
        if (!(alpha > 0.0) || !isfinite(alpha)) { rc = AIM_ERR_PRECISION; goto root_fail_with_counts; }
        rc = aim_daxpy(n, alpha, direction, step);
        if (rc == AIM_OK) rc = aim_daxpy(n, alpha, Hdirection, residual);
        if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, step);
        if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, residual);
        if (rc != AIM_OK) goto root_fail_with_counts;

        double residual_norm = 0.0;
        rc = aim_newton_norm(n, residual, &residual_norm);
        if (rc != AIM_OK) goto root_fail_with_counts;
        if (residual_norm <= options->stationarity_tol) {
            rc = aim_newton_root_finish(AIM_OK, n, step, residual, initial_norm, iterations, hvp_applications,
                                        0, 1, 0, 0, 0, report_out);
            free(work);
            return rc;
        }

        rc = aim_newton_root_apply(n, hvp, project, user, residual, normal_residual, &hvp_applications);
        if (rc != AIM_OK) goto root_fail_with_counts;
        double new_normal_norm = 0.0;
        rc = aim_newton_norm(n, normal_residual, &new_normal_norm);
        if (rc != AIM_OK) goto root_fail_with_counts;
        if (new_normal_norm <= normal_roundoff_tol) {
            least_squares_stationary = 1;
            rank_deficient = 1;
            finished = 1;
            rc = aim_newton_root_finish(AIM_ERR_CONVERGE, n, step, residual, initial_norm,
                                        iterations, hvp_applications, 0, 0,
                                        least_squares_stationary, 0, rank_deficient, report_out);
            free(work);
            return rc;
        }
        const double beta_ratio = new_normal_norm / normal_norm;
        const double beta = beta_ratio * beta_ratio;
        if (!(beta >= 0.0) || !isfinite(beta)) { rc = AIM_ERR_PRECISION; goto root_fail_with_counts; }
        rc = aim_dscal(n, beta, direction);
        if (rc == AIM_OK) rc = aim_daxpy(n, -1.0, normal_residual, direction);
        if (rc == AIM_OK) rc = aim_newton_project_checked(n, project, user, direction);
        if (rc != AIM_OK) goto root_fail_with_counts;
        normal_norm = new_normal_norm;
    }
    if (!finished) rc = AIM_ERR_CONVERGE;
    if (rc == AIM_ERR_CONVERGE) {
        rc = aim_newton_root_finish(AIM_ERR_CONVERGE, n, step, residual, initial_norm,
                                    iterations, hvp_applications, 0, 0,
                                    least_squares_stationary, radius_limited, rank_deficient, report_out);
    }
    free(work);
    return rc;

root_fail_with_counts:
    memset(step, 0, nn * sizeof(double));
    memset(report_out, 0, sizeof(*report_out));
    report_out->status = rc;
    report_out->iterations = iterations;
    report_out->hvp_applications = hvp_applications;
    free(work);
    return rc;
root_fail:
    memset(step, 0, nn * sizeof(double));
    memset(report_out, 0, sizeof(*report_out));
    report_out->status = rc;
    free(work);
    return rc;
}

/* ------------------------------------------------------------------------------------------------------------------------
 * Trust-region root step by the Lanczos process.
 *
 * The root equation g + H s = 0 has a symmetric H, so the Krylov space of H and g, not that of H^2 and H g (the one CGLS
 * builds from two products per step), is the natural space of its solution, and one product per step extends it. The process
 * writes H V_k = V_{k+1} T_k with orthonormal V (every vector projected into the caller's tangent and reorthogonalized twice
 * against all the earlier ones) and a tridiagonal T_k of k + 1 rows, so that for s = V_k y the linearized residual is
 * g + H s = V_{k+1} rho, rho = b e_1 + T_k y, b = ||g||, and the step norm is ||y||. The trust-region problem
 * min ||g + H s|| subject to ||s|| <= radius is then a small dense one in y, solved exactly, and the step that is returned is
 * the minimizer of the model over the whole space at that radius: not an iterate of a recurrence that is cut where its path
 * leaves the ball (which keeps 74 to 85 % of the reduction that the model allows, a different part of it for each cut), but the
 * best step of the space. The basis is kept, so a smaller radius after a rejected trial costs no product.
 *
 * Where the space may stop growing is decided by the optimality of the step in the full space, not by a plateau of the model
 * (the residual of a root problem with soft modes stays flat for many steps and then falls), and not by the size of H g (which
 * the stiffest modes set, orders of magnitude above the soft modes that the root equation is still waiting for). With mu the
 * multiplier of the ball, the residual of H (g + H s) + mu s vanishes on the space by construction and is spanned by the next
 * two Lanczos vectors:
 *     kkt_k = hypot(beta_{k-1} rho_{k-1} + alpha_k rho_k, beta_k rho_k)    (0-based alpha, beta as in the code),
 * known one step late with no further product (it equals the full-space residual: the offline dense check in CONVENTIONS.md).
 * The model f = 1/2 ||g + H s||^2 is convex, so f(s_k) - f(s*) <= kkt_k ||s_k - s*|| <= 2 radius kkt_k, and the residual of the
 * step exceeds the best one of the ball by at most 4 radius kkt_k / ||rho_k||. The step of k vectors is accepted when that bound
 * is below 5 % of its own predicted reduction plus 1e-4 ||g|| at k and at k - 1 (a dip is not a convergence); when the space is
 * invariant (the rest of the problem is outside the range of H: the residual is final); when the linearized residual of an
 * interior step meets the caller's tolerance; or at the cap, which is a budget exhaustion with a valid candidate unless the
 * same test passes there. A singular value of T below 1e3 times the roundoff of the largest is not resolved and is left out of a
 * step without a multiplier.
 * ------------------------------------------------------------------------------------------------------------------------ */

struct aim_newton_root_lanczos {
    int32_t n;
    int32_t capacity;               /* most Lanczos steps (= most vectors in y) */
    int32_t steps;                  /* completed steps: alpha[0..steps-1], beta[0..steps-1] */
    int32_t invariant;              /* beta[steps-1] vanished: the space is invariant and the solve in it is exact */
    int32_t hvp_applications;       /* every product of the model, over all the calls */
    aim_newton_hvp_fn hvp;
    aim_newton_project_fn project;
    void *user;
    double initial_norm;            /* ||projected gradient|| = b */
    double *basis;                  /* (capacity + 1) vectors of n */
    double *alpha, *beta;           /* capacity each: the diagonal, and the norm of the residual vector after each step */
    double *scratch;                /* n */
    double *normal;                 /* (2 capacity + 1)^2: the symmetric matrix of the singular values of T (and T itself in the correction) */
    double *vectors;                /* (2 capacity + 1)^2: its eigenvectors */
    double *values;                 /* 2 capacity + 1 */
    double *forcing;                /* capacity */
    double *solution, *spare;       /* capacity each: the step of the last solve, and the one of the check before it */
};

#define AIM_NEWTON_LANCZOS_RELATIVE_GAIN 0.05   /* the step may be worse than the best of the ball by this fraction of its own reduction */
#define AIM_NEWTON_LANCZOS_ABSOLUTE_GAIN 1e-4   /* or by this fraction of the gradient, which no outer iteration can resolve */

typedef struct aim_newton_lanczos_eval {
    double mu;          /* multiplier of the trust ball */
    double y_norm;      /* ||s|| = ||y|| */
    double rho_norm;    /* linearized residual norm of the step */
    double kkt;         /* full-space optimality residual; INFINITY when the step after the last one is not yet known */
    int32_t active;     /* the step is on the boundary */
} aim_newton_lanczos_eval;

void aim_newton_root_lanczos_destroy(aim_newton_root_lanczos *model)
{
    if (!model) return;
    free(model->basis);
    free(model->alpha);
    free(model->beta);
    free(model->scratch);
    free(model->normal);
    free(model->vectors);
    free(model->values);
    free(model->forcing);
    free(model->solution);
    free(model->spare);
    free(model);
}

int32_t aim_newton_root_lanczos_create(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    int32_t max_iterations, aim_newton_root_lanczos **model_out)
{
    if (!model_out) return AIM_ERR_ARG;
    *model_out = NULL;
    if (n < 1 || !gradient || !hvp || max_iterations < 1) return AIM_ERR_ARG;
    const int32_t capacity = max_iterations < n ? max_iterations : n;
    const size_t nn = (size_t)n, cc = (size_t)capacity;
    if ((cc + 1u) > SIZE_MAX / (nn * sizeof(double)) || (2u * cc + 1u) > SIZE_MAX / ((2u * cc + 1u) * sizeof(double))) return AIM_ERR_RANGE;
    if (!aim_newton_vector_finite(n, gradient)) return AIM_ERR_PRECISION;
    aim_newton_root_lanczos *m = (aim_newton_root_lanczos *)calloc(1u, sizeof(*m));
    if (!m) return AIM_ERR_NOMEM;
    m->basis = (double *)calloc((cc + 1u) * nn, sizeof(double));
    m->alpha = (double *)calloc(cc, sizeof(double));
    m->beta = (double *)calloc(cc, sizeof(double));
    m->scratch = (double *)calloc(nn, sizeof(double));
    m->normal = (double *)calloc((2u * cc + 1u) * (2u * cc + 1u), sizeof(double));
    m->vectors = (double *)calloc((2u * cc + 1u) * (2u * cc + 1u), sizeof(double));
    m->values = (double *)calloc(2u * cc + 1u, sizeof(double));
    m->forcing = (double *)calloc(cc, sizeof(double));
    m->solution = (double *)calloc(cc, sizeof(double));
    m->spare = (double *)calloc(cc, sizeof(double));
    if (!m->basis || !m->alpha || !m->beta || !m->scratch || !m->normal || !m->vectors || !m->values ||
        !m->forcing || !m->solution || !m->spare) {
        aim_newton_root_lanczos_destroy(m);
        return AIM_ERR_NOMEM;
    }
    m->n = n;
    m->capacity = capacity;
    m->hvp = hvp;
    m->project = project;
    m->user = user;
    memcpy(m->basis, gradient, nn * sizeof(double));
    int32_t rc = aim_newton_project_checked(n, project, user, m->basis);
    if (rc == AIM_OK) rc = aim_newton_norm(n, m->basis, &m->initial_norm);
    if (rc != AIM_OK) {
        aim_newton_root_lanczos_destroy(m);
        return rc;
    }
    if (m->initial_norm > 0.0) {
        const double inverse = 1.0 / m->initial_norm;
        for (int32_t i = 0; i < n; ++i) m->basis[i] *= inverse;
    }
    *model_out = m;
    return AIM_OK;
}

/* One Lanczos step: the next vector of the space, with the diagonal alpha and the residual norm beta of the recurrence. */
static int32_t aim_newton_lanczos_extend(aim_newton_root_lanczos *m)
{
    const int32_t n = m->n, j = m->steps;
    const double *v = m->basis + (size_t)j * (size_t)n;
    double *w = m->scratch;
    memset(w, 0, (size_t)n * sizeof(double));
    int32_t rc = m->hvp(m->user, n, v, w);
    ++m->hvp_applications;
    if (rc == AIM_OK) rc = aim_newton_project_checked(n, m->project, m->user, w);
    if (rc != AIM_OK) return rc;
    double raw = 0.0, alpha = 0.0;
    rc = aim_newton_norm(n, w, &raw);
    if (rc == AIM_OK) rc = aim_newton_dot(n, v, w, &alpha);
    if (rc != AIM_OK) return rc;
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t i = 0; i <= j; ++i) {
            const double *vi = m->basis + (size_t)i * (size_t)n;
            double c = 0.0;
            rc = aim_newton_dot(n, vi, w, &c);
            if (rc != AIM_OK) return rc;
            for (int32_t r = 0; r < n; ++r) w[r] -= c * vi[r];
        }
    }
    double beta = 0.0;
    rc = aim_newton_norm(n, w, &beta);
    if (rc != AIM_OK) return rc;
    m->alpha[j] = alpha;
    m->steps = j + 1;
    if (!(beta > 64.0 * DBL_EPSILON * raw)) {
        m->invariant = 1;
        m->beta[j] = 0.0;
        return AIM_OK;
    }
    m->beta[j] = beta;
    double *next = m->basis + (size_t)(j + 1) * (size_t)n;
    const double inverse = 1.0 / beta;
    for (int32_t r = 0; r < n; ++r) next[r] = w[r] * inverse;
    return AIM_OK;
}

/* The trust-region minimizer y (k entries, written to y_out) of ||b e_1 + T_k y|| and the optimality residual of its step, from the
 * singular value decomposition T_k = sum_j sigma_j u_j v_j^T of the (k + 1) x k tridiagonal matrix, which is read from the symmetric
 * matrix [[0, T_k], [T_k^T, 0]] (eigenvalues +-sigma_j and one zero; the eigenvectors of the largest k are (u_j; v_j) / sqrt(2)): the
 * singular values are then resolved to the roundoff of the largest, not to its square (the normal matrix T^T T resolves a singular
 * value of the size of 1e-7 of the largest only as the noise of its eigenvalue, and discards it: a gradient that lies in a single
 * soft mode of 4e-5 beside a stiff 253 was then left unresolved, and the solve of the E multiplet of CH3 stalled at 5.8e-5).
 * With the multiplier mu of the ball, y(mu) = -b sum_j sigma_j u_j[0] / (sigma_j^2 + mu) v_j, ||y(mu)||^2 is a sum of squares, and the
 * multiplier is found by a monotone scalar search. A singular value below 1e3 times the roundoff of the largest is not resolved and is
 * left out of a step without a multiplier. */
static int32_t aim_newton_lanczos_solve(
    aim_newton_root_lanczos *m, int32_t k, double radius, double *y_out, aim_newton_lanczos_eval *out)
{
    const double *alpha = m->alpha, *beta = m->beta;
    const int32_t m2 = 2 * k + 1;
    const size_t mm = (size_t)m2;
    double *W = m->normal;
    memset(W, 0, mm * mm * sizeof(double));
    /* rows 0..k of T are the first k + 1 indices, columns 0..k-1 are the indices k + 1 .. 2k */
    for (int32_t i = 0; i < k; ++i) {
        const size_t col = (size_t)(k + 1 + i);
        const double entries[3] = {i > 0 ? beta[i - 1] : 0.0, alpha[i], beta[i]};
        for (int32_t d = -1; d <= 1; ++d) {
            const int32_t r = i + d;
            if (r < 0 || r > k) continue;
            const double v = entries[d + 1];
            W[(size_t)r * mm + col] = v;
            W[col * mm + (size_t)r] = v;
        }
    }
    for (size_t i = 0; i < mm * mm; ++i) if (!isfinite(W[i])) return AIM_ERR_PRECISION;
    int32_t rc = aim_dsyev(m2, W, m->values, m->vectors);
    if (rc != AIM_OK) return rc;
    const double *V = m->vectors;
    const size_t top = (size_t)(k + 1);               /* the largest k eigenvalues are the singular values */
    double sigma_max = 0.0;
    for (int32_t j = 0; j < k; ++j) sigma_max = fmax(sigma_max, m->values[top + (size_t)j]);
    const double floor_sigma = 1e3 * DBL_EPSILON * sigma_max;
    const double inv_sqrt2 = 1.0 / sqrt(2.0);
    double fnorm = 0.0;
    for (int32_t j = 0; j < k; ++j) {
        const double sigma = m->values[top + (size_t)j];
        const double u0 = V[top + (size_t)j] / inv_sqrt2;   /* u_j[0] = sqrt(2) x_u[0] */
        m->forcing[j] = sigma > floor_sigma ? -m->initial_norm * sigma * u0 : 0.0;
        fnorm = hypot(fnorm, m->forcing[j]);
    }
    /* sigma^2 as the weights of the scalar search; modes below the floor have no forcing, so they never enter */
    double mu = 0.0;
    int32_t active = 0;
    double ss = 0.0;
    for (int32_t j = 0; j < k; ++j) {
        const double sigma = m->values[top + (size_t)j];
        if (sigma > floor_sigma) { const double yj = m->forcing[j] / (sigma * sigma); ss += yj * yj; }
    }
    if (sqrt(ss) > radius) {
        double lo = 1e-30 * (sigma_max > 0.0 ? sigma_max * sigma_max : 1.0), hi = fnorm / radius * (1.0 + 1e-12);
        if (!(hi > lo)) hi = 2.0 * lo;
        for (int rep = 0; rep < 200 && hi > lo * (1.0 + 4.0 * DBL_EPSILON); ++rep) {
            const double mid = sqrt(lo * hi);
            double s2 = 0.0;
            for (int32_t j = 0; j < k; ++j) {
                const double sigma = m->values[top + (size_t)j];
                const double yj = m->forcing[j] / (sigma * sigma + mid);
                s2 += yj * yj;
            }
            if (sqrt(s2) > radius) lo = mid; else hi = mid;
        }
        mu = hi;
        active = 1;
    }
    double ynorm_sq = 0.0;
    for (int32_t i = 0; i < k; ++i) y_out[i] = 0.0;
    for (int32_t j = 0; j < k; ++j) {
        const double sigma = m->values[top + (size_t)j];
        if (!(m->forcing[j] != 0.0)) continue;
        const double c = m->forcing[j] / (sigma * sigma + mu);
        for (int32_t i = 0; i < k; ++i) y_out[i] += c * V[(size_t)(k + 1 + i) * mm + top + (size_t)j] / inv_sqrt2;
    }
    for (int32_t i = 0; i < k; ++i) ynorm_sq += y_out[i] * y_out[i];
    /* rho = b e_1 + T_k y (k + 1 entries); the last two are the ones of the optimality residual */
    double rho_sq = 0.0, rho_next_to_last = 0.0, rho_last = 0.0;
    for (int32_t r = 0; r <= k; ++r) {
        double t = (r == 0) ? m->initial_norm : 0.0;
        if (r < k) t += alpha[r] * y_out[r];
        if (r + 1 < k) t += beta[r] * y_out[r + 1];
        if (r > 0) t += beta[r - 1] * y_out[r - 1];
        rho_sq += t * t;
        rho_next_to_last = rho_last;
        rho_last = t;
    }
    out->mu = mu;
    out->active = active;
    out->y_norm = sqrt(ynorm_sq);
    out->rho_norm = sqrt(rho_sq);
    if (m->invariant && k == m->steps) out->kkt = 0.0;
    else if (k < m->steps) out->kkt = hypot(beta[k - 1] * rho_next_to_last + alpha[k] * rho_last, beta[k] * rho_last);
    else out->kkt = INFINITY;
    return isfinite(out->rho_norm) && isfinite(out->y_norm) ? AIM_OK : AIM_ERR_PRECISION;
}

/* Second-order correction of a trial in the stiff part of the kept space. A trial at x + s has the residual r = g(x + s), which
 * differs from the predicted g + H s by the second-order terms of the field; in the modes that the step resolves (the stiff ones) these
 * are corrected by a simplified Newton step with the old H, whose Ritz pairs the kept space holds (the largest converge first, and the
 * soft ones, whose Newton step lies beyond the ball and is what the trust region is limiting, are left to the next step). Only the
 * Ritz modes whose correction is no larger than `limit` * AIM_NEWTON_LANCZOS_CORRECTION_FRACTION are corrected, and the correction is
 * capped at half of `limit`. No product is taken. */
#define AIM_NEWTON_LANCZOS_CORRECTION_FRACTION 0.1
#define AIM_NEWTON_LANCZOS_CORRECTION_CAP 0.5   /* of the radius */

int32_t aim_newton_root_lanczos_correct(
    aim_newton_root_lanczos *model, const double *residual, double limit, double *correction_out)
{
    if (!model || !residual || !correction_out || !(limit > 0.0) || !isfinite(limit)) return AIM_ERR_ARG;
    const int32_t n = model->n, k = model->steps;
    memset(correction_out, 0, (size_t)n * sizeof(double));
    if (k < 2) return AIM_OK;
    const size_t kk = (size_t)k;
    double *T = model->normal;
    double *theta = model->values, *U = model->vectors;
    memset(T, 0, kk * kk * sizeof(double));
    for (int32_t i = 0; i < k; ++i) {
        T[(size_t)i * kk + (size_t)i] = model->alpha[i];
        if (i + 1 < k) T[(size_t)i * kk + (size_t)(i + 1)] = T[(size_t)(i + 1) * kk + (size_t)i] = model->beta[i];
    }
    int32_t rc = aim_dsyev(k, T, theta, U);
    if (rc != AIM_OK) return rc;
    double *coefficient = model->forcing, *y = model->spare;
    for (int32_t i = 0; i < k; ++i) {
        rc = aim_newton_dot(n, model->basis + (size_t)i * (size_t)n, residual, &coefficient[i]);
        if (rc != AIM_OK) return rc;
    }
    const double allowed = AIM_NEWTON_LANCZOS_CORRECTION_FRACTION * limit;
    memset(y, 0, kk * sizeof(double));
    for (int32_t j = 0; j < k; ++j) {
        double q = 0.0;
        for (int32_t i = 0; i < k; ++i) q += U[(size_t)i * kk + (size_t)j] * coefficient[i];
        if (!(fabs(theta[j]) > 0.0) || fabs(q) > allowed * fabs(theta[j])) continue;
        const double d = -q / theta[j];
        for (int32_t i = 0; i < k; ++i) y[i] += U[(size_t)i * kk + (size_t)j] * d;
    }
    for (int32_t j = 0; j < k; ++j) {
        const double *vj = model->basis + (size_t)j * (size_t)n;
        for (int32_t r = 0; r < n; ++r) correction_out[r] += y[j] * vj[r];
    }
    double norm = 0.0;
    rc = aim_newton_project_checked(n, model->project, model->user, correction_out);
    if (rc == AIM_OK) rc = aim_newton_norm(n, correction_out, &norm);
    if (rc != AIM_OK) { memset(correction_out, 0, (size_t)n * sizeof(double)); return rc; }
    if (norm > AIM_NEWTON_LANCZOS_CORRECTION_CAP * limit) {
        const double scale = AIM_NEWTON_LANCZOS_CORRECTION_CAP * limit / norm;
        for (int32_t r = 0; r < n; ++r) correction_out[r] *= scale;
    }
    return AIM_OK;
}

/* The step of an evaluation is optimal to within the tolerance of the stopping rule: the convexity bound on how much better the best
 * step of the ball can be, 4 radius kkt / ||rho||, against the reduction that the step itself predicts. */
static int aim_newton_lanczos_certified(
    const aim_newton_root_lanczos *m, double radius, const aim_newton_lanczos_eval *e)
{
    if (!isfinite(e->kkt)) return 0;
    if (e->kkt == 0.0) return 1;
    if (!(e->rho_norm > 0.0) || !(e->rho_norm < m->initial_norm)) return 0;
    const double gain = m->initial_norm - e->rho_norm;
    const double possible = 4.0 * radius * e->kkt / e->rho_norm;
    const double abs_floor = (gain > AIM_NEWTON_LANCZOS_ABSOLUTE_GAIN * m->initial_norm)
        ? AIM_NEWTON_LANCZOS_ABSOLUTE_GAIN * m->initial_norm
        : 0.0;
    const double allowed = AIM_NEWTON_LANCZOS_RELATIVE_GAIN * gain + abs_floor;
    return possible <= allowed;
}

int32_t aim_newton_root_lanczos_step(
    aim_newton_root_lanczos *model, const aim_newton_root_options *options, double *step,
    aim_newton_root_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!model || !options || !step || !report_out) return AIM_ERR_ARG;
    const int32_t n = model->n;
    const int32_t hvp_at_entry = model->hvp_applications;
    memset(step, 0, (size_t)n * sizeof(double));
    if (!(options->radius > 0.0) || !isfinite(options->radius) || !(options->stationarity_tol >= 0.0) ||
        !isfinite(options->stationarity_tol)) {
        report_out->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    report_out->initial_residual_norm = model->initial_norm;
    if (model->initial_norm <= options->stationarity_tol) {
        report_out->status = AIM_OK;
        report_out->candidate_available = 1;
        report_out->stationary_candidate = 1;
        report_out->linear_converged = 1;
        report_out->linearized_residual_norm = model->initial_norm;
        return AIM_OK;
    }
    int32_t rc = AIM_OK, k = 0, iteration_limited = 0;
    aim_newton_lanczos_eval last, earlier;
    memset(&last, 0, sizeof(last));
    memset(&earlier, 0, sizeof(earlier));
    for (;;) {
        const int32_t steps = model->steps;
        const int32_t at_end = model->invariant || steps >= model->capacity;
        const int32_t stride = steps < 64 ? 1 : steps < 128 ? 2 : steps < 256 ? 4 : 8;
        if (steps >= 3 && (at_end || steps % stride == 0)) {
            /* the step of the space without its last vector is the one that the last step has made known to be optimal or not;
             * an invariant space has no next step, and its own step is exact */
            k = model->invariant ? steps : steps - 1;
            rc = aim_newton_lanczos_solve(model, k, options->radius, model->solution, &last);
            if (rc != AIM_OK) break;
            if (model->invariant || (!last.active && last.rho_norm <= options->stationarity_tol)) break;
            if (aim_newton_lanczos_certified(model, options->radius, &last)) {
                rc = aim_newton_lanczos_solve(model, k - 1, options->radius, model->spare, &earlier);
                if (rc != AIM_OK) break;
                if (aim_newton_lanczos_certified(model, options->radius, &earlier)) break;
            }
        }
        if (at_end) {
            /* the cap, with no certified step: the step of the whole space is the best that there is */
            k = steps;
            rc = aim_newton_lanczos_solve(model, k, options->radius, model->solution, &last);
            if (rc != AIM_OK) break;
            iteration_limited = !model->invariant && !(!last.active && last.rho_norm <= options->stationarity_tol);
            break;
        }
        rc = aim_newton_lanczos_extend(model);
        if (rc != AIM_OK) break;
    }
    if (rc != AIM_OK) {
        memset(step, 0, (size_t)n * sizeof(double));
        memset(report_out, 0, sizeof(*report_out));
        report_out->status = rc;
        report_out->iterations = model->steps;
        report_out->hvp_applications = model->hvp_applications - hvp_at_entry;
        return rc;
    }
    for (int32_t j = 0; j < k; ++j) {
        const double *vj = model->basis + (size_t)j * (size_t)n;
        const double yj = model->solution[j];
        for (int32_t r = 0; r < n; ++r) step[r] += yj * vj[r];
    }
    rc = aim_newton_project_checked(n, model->project, model->user, step);
    double step_norm = 0.0;
    if (rc == AIM_OK) rc = aim_newton_norm(n, step, &step_norm);
    if (rc != AIM_OK) {
        memset(step, 0, (size_t)n * sizeof(double));
        memset(report_out, 0, sizeof(*report_out));
        report_out->status = rc;
        return rc;
    }
    report_out->iterations = model->steps;
    report_out->hvp_applications = model->hvp_applications - hvp_at_entry;
    report_out->candidate_available = 1;
    report_out->initial_residual_norm = model->initial_norm;
    report_out->linearized_residual_norm = last.rho_norm;
    report_out->predicted_residual_reduction = model->initial_norm - last.rho_norm;
    report_out->step_norm = step_norm;
    report_out->radius_limited = last.active;
    report_out->linear_converged = last.rho_norm <= options->stationarity_tol;
    if (model->invariant && !last.active && !report_out->linear_converged) {
        /* the whole range of H is spanned and the residual is not small: a root equation without a root in the tangent */
        report_out->least_squares_stationary = 1;
        report_out->rank_deficient = 1;
        report_out->status = AIM_ERR_CONVERGE;
        return AIM_ERR_CONVERGE;
    }
    report_out->status = iteration_limited ? AIM_ERR_CONVERGE : AIM_OK;
    return report_out->status;
}
