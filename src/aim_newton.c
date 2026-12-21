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
