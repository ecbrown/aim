/*
 * test_newton_trust.c — deterministic analytic-HVP checks for the projected trust-step core
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_gasscf_joint.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct newton_model {
    int32_t n;
    double H[9];
    uint8_t keep[3];
    int32_t calls;
    int32_t fail_status;
} newton_model;

static int32_t model_hvp(void *user, int32_t n, const double *v, double *Hv)
{
    newton_model *m = (newton_model *)user;
    if (!m || !v || !Hv || n != m->n) return AIM_ERR_ARG;
    ++m->calls;
    if (m->fail_status != AIM_OK) return m->fail_status;
    for (int32_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int32_t j = 0; j < n; ++j) sum += m->H[(size_t)i * (size_t)n + (size_t)j] * v[j];
        Hv[i] = sum;
    }
    return AIM_OK;
}

static int32_t model_project(void *user, int32_t n, double *v)
{
    newton_model *m = (newton_model *)user;
    if (!m || !v || n != m->n) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) if (!m->keep[i]) v[i] = 0.0;
    return AIM_OK;
}

static int close_to(double actual, double expected, double tol)
{
    return fabs(actual - expected) <= tol * (1.0 + fabs(expected));
}

static int check(int ok, const char *what)
{
    if (ok) return 1;
    fprintf(stderr, "FAIL: %s\n", what);
    return 0;
}

typedef struct joint_gate_model {
    int32_t n;
    double x;
    double trial_x;
    int32_t trial_active;
    double target;
    double offset;   /* a constant added to the objective: the size of an energy */
    double rounding; /* added to the objective of a trial: the rounding of the terms of an energy */
    double terms;    /* the size of the terms of the objective */
    int32_t reverse; /* the retraction moves against the step: a model that lowers neither the objective nor the gradient */
    double residual_floor;
    double residual_tolerance;
    int32_t hvp_calls;
    int32_t preconditioner_calls;
    double preconditioner_state[4];
    int32_t residual_calls;
    int32_t validate_calls;
    int32_t retract_calls;
    int32_t commit_calls;
} joint_gate_model;

static int32_t joint_gate_hvp(void *user, int32_t n, const double *v, double *Hv)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (!m || n != m->n || n != 1 || !v || !Hv) return AIM_ERR_ARG;
    ++m->hvp_calls;
    Hv[0] = v[0];
    return AIM_OK;
}

static int32_t joint_gate_prepare_preconditioner(
    void *user, int32_t n, double *diagonal_out, int32_t *hvp_applications_out)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (!m || n != m->n || n < 1 || !diagonal_out || !hvp_applications_out) return AIM_ERR_ARG;
    if (m->preconditioner_calls < 4)
        m->preconditioner_state[m->preconditioner_calls] = m->x;
    ++m->preconditioner_calls;
    *hvp_applications_out = 0;
    for (int32_t k = 0; k < n; ++k) {
        double unit = 1.0, hv = 0.0;
        ++*hvp_applications_out;
        const int32_t rc = joint_gate_hvp(m, 1, &unit, &hv);
        if (rc != AIM_OK) return rc;
        diagonal_out[k] = fmax(fabs(hv), sqrt(DBL_EPSILON) * fmax(1.0, fabs(hv)));
    }
    return AIM_OK;
}

static int32_t joint_gate_evaluate(void *user, double *objective_out, double *gradient_out)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (!m || !objective_out || m->n < 0 || (m->n == 1 && !gradient_out)) return AIM_ERR_ARG;
    const double x = m->trial_active ? m->trial_x : m->x;
    const double delta = x - m->target;
    *objective_out = m->offset + 0.5 * delta * delta + (m->trial_active ? m->rounding : 0.0);
    if (m->n == 1) gradient_out[0] = delta;
    return AIM_OK;
}

static double joint_gate_objective_scale(void *user)
{
    return ((const joint_gate_model *)user)->terms;
}

static int32_t joint_gate_retract(void *user, int32_t n, const double *step)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (!m || n != m->n || n != 1 || !step) return AIM_ERR_ARG;
    ++m->retract_calls;
    m->trial_x = m->reverse ? m->x - step[0] : m->x + step[0];
    m->trial_active = 1;
    return isfinite(m->trial_x) ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t joint_gate_commit(void *user)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (!m) return AIM_ERR_ARG;
    ++m->commit_calls;
    m->x = m->trial_x;
    m->trial_active = 0;
    return AIM_OK;
}

static void joint_gate_rollback(void *user)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (m) {
        m->trial_x = m->x;
        m->trial_active = 0;
    }
}

static int32_t joint_gate_stationarity_residual(void *user, double *norm_out, double *tolerance_out)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (!m || !norm_out || !tolerance_out) return AIM_ERR_ARG;
    ++m->residual_calls;
    *norm_out = m->residual_floor + fabs(m->x);
    *tolerance_out = m->residual_tolerance;
    return AIM_OK;
}

static int32_t joint_gate_validate(void *user, double objective, double gradient_norm)
{
    joint_gate_model *m = (joint_gate_model *)user;
    if (!m || !isfinite(objective) || !isfinite(gradient_norm)) return AIM_ERR_ARG;
    ++m->validate_calls;
    return AIM_OK;
}

static int run_joint_stationarity_gate_cases(void)
{
    const aim_gasscf_joint_callbacks callbacks = {
        .evaluate = joint_gate_evaluate,
        .retract = joint_gate_retract,
        .commit = joint_gate_commit,
        .rollback = joint_gate_rollback,
        .prepare_trust_preconditioner = joint_gate_prepare_preconditioner,
        .stationarity_residual = joint_gate_stationarity_residual,
        .validate_stationary = joint_gate_validate
    };
    aim_gasscf_joint_options options = {
        .mode = AIM_GASSCF_JOINT_MINIMIZE,
        .max_iterations = 3,
        .max_backtracks = 4,
        .initial_radius = 1.0,
        .maximum_radius = 1.0,
        .minimum_radius = 1e-8,
        .gradient_tolerance = 1.0,
        .curvature_tolerance = 1e-12,
        .acceptance_ratio = 0.1,
        .krylov_iterations = 8
    };
    aim_gasscf_joint_report report;
    joint_gate_model model;
    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.x = 0.5;
    model.target = 0.05;
    model.residual_tolerance = 0.1;
    int ok = check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_OK,
        "a pending tracked-root residual takes a coupled Newton step");
    ok &= check(report.converged && report.iterations == 1 && report.accepted_steps == 1 &&
        !report.additional_stationarity_pending && model.validate_calls == 1 &&
        model.retract_calls == 1 && model.commit_calls == 1 && model.hvp_calls > 0 &&
        model.preconditioner_calls == 1 && report.preconditioner_rebuilds == 1 &&
        report.preconditioner_hvp_applications == 1 &&
        fabs(model.x - 0.05) <= 1e-14 && report.additional_stationarity_residual_norm <=
        report.additional_stationarity_tolerance,
        "the secondary residual must pass before final stationary validation");

    /* The opt-in remains optional: the old joint path uses the same trust model without setup HVPs. */
    aim_gasscf_joint_callbacks unpreconditioned_callbacks = callbacks;
    unpreconditioned_callbacks.prepare_trust_preconditioner = NULL;
    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.x = 0.5;
    model.target = 0.05;
    model.residual_tolerance = 0.1;
    options.mode = AIM_GASSCF_JOINT_MINIMIZE;
    ok &= check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &unpreconditioned_callbacks, &options, &report) == AIM_OK,
        "the generic joint path remains available without a preconditioner callback");
    ok &= check(report.converged && report.accepted_steps == 1 &&
        model.preconditioner_calls == 0 && report.preconditioner_rebuilds == 0 &&
        report.preconditioner_hvp_applications == 0 && fabs(model.x - 0.05) <= 1e-14,
        "unpreconditioned fallback performs no setup and preserves the coupled step");

    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.x = 0.5;
    model.target = 0.05;
    model.residual_tolerance = 0.1;
    options.mode = AIM_GASSCF_JOINT_STATIONARY_ROOT;
    ok &= check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_OK,
        "a pending tracked-root residual takes a coupled stationary-root step");
    ok &= check(report.converged && report.iterations == 1 && report.accepted_steps == 1 &&
        !report.additional_stationarity_pending && model.validate_calls == 1 &&
        model.retract_calls == 1 && model.commit_calls == 1 && model.hvp_calls > 0 &&
        report.preconditioner_rebuilds == 0 && report.preconditioner_hvp_applications == 0 &&
        fabs(model.x - 0.05) <= 1e-14,
        "stationary-root mode requires the same secondary residual before final validation");

    memset(&model, 0, sizeof(model));
    model.n = 0;
    model.residual_floor = 0.2;
    model.residual_tolerance = 0.1;
    options.mode = AIM_GASSCF_JOINT_MINIMIZE;
    options.max_iterations = 3;
    ok &= check(aim_gasscf_joint_optimize(0, NULL, NULL, &model,
        &callbacks, &options, &report) == AIM_ERR_CONVERGE,
        "an unmet tracked-root residual with a zero-dimensional tangent refuses");
    ok &= check(report.additional_stationarity_pending && report.iterations == 0 &&
        model.validate_calls == 0 && model.retract_calls == 0 && model.hvp_calls == 0,
        "a zero tangent cannot be accepted when the secondary residual fails");

    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.x = model.target = 0.05;
    model.residual_floor = 0.2;
    model.residual_tolerance = 0.1;
    ok &= check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_ERR_CONVERGE,
        "an exact zero gradient with a nonempty tangent cannot mask an unmet root residual");
    ok &= check(report.additional_stationarity_pending && report.iterations == 0 &&
        model.validate_calls == 0 && model.retract_calls == 0 && model.hvp_calls == 0,
        "an exact zero-gradient residual failure refuses without an artificial step");

    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.x = 0.5;
    model.residual_floor = 0.2;
    model.residual_tolerance = 0.55;
    options.max_iterations = 1;
    options.initial_radius = 0.1;
    options.maximum_radius = 0.1;
    ok &= check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_ERR_CONVERGE,
        "the coupled iteration cap remains a refusal if the secondary residual is unresolved");
    ok &= check(report.iterations == 1 && report.accepted_steps == 1 &&
        report.additional_stationarity_pending && model.validate_calls == 0 &&
        fabs(model.x - 0.4) <= 1e-14 &&
        fabs(report.additional_stationarity_residual_norm - 0.6) <= 1e-14,
        "the iteration cap preserves the pending residual and does not bypass validation");

    /* The current-point metric is rebuilt after each accepted retraction, never cached across states. */
    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.x = 1.0;
    model.target = 0.0;
    options.max_iterations = 2;
    options.initial_radius = 0.2;
    options.maximum_radius = 0.4;
    options.gradient_tolerance = 0.01;
    options.mode = AIM_GASSCF_JOINT_MINIMIZE;
    ok &= check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_ERR_CONVERGE,
        "an accepted-state preconditioner refresh does not bypass the outer iteration cap");
    ok &= check(report.iterations == 2 && report.accepted_steps == 2 &&
        report.preconditioner_rebuilds == 2 && report.preconditioner_hvp_applications == 2 &&
        model.preconditioner_calls == 2 && close_to(model.preconditioner_state[0], 1.0, 1e-14) &&
        close_to(model.preconditioner_state[1], 0.8, 1e-14) && close_to(model.x, 0.4, 1e-14),
        "each accepted point rebuilds the exact diagonal in that point's fixed tangent");
    return ok;
}

/* The objective of a nearly stationary state is not resolved: a state of 75 hartree has a rounding of a few 1e-14, and a Newton step from
 * a gradient of 5e-8 predicts a reduction of 1e-15. The step is judged by the gradient there. */
static int run_joint_noise_floor_cases(void)
{
    const aim_gasscf_joint_callbacks callbacks = {
        .evaluate = joint_gate_evaluate,
        .retract = joint_gate_retract,
        .commit = joint_gate_commit,
        .rollback = joint_gate_rollback,
        .validate_stationary = joint_gate_validate
    };
    const aim_gasscf_joint_options options = {
        .mode = AIM_GASSCF_JOINT_MINIMIZE,
        .max_iterations = 20,
        .max_backtracks = 16,
        .initial_radius = 0.2,
        .maximum_radius = 2.0,
        .minimum_radius = 1e-8,
        .gradient_tolerance = 1e-8,
        .curvature_tolerance = 1e-10,
        .acceptance_ratio = 0.1,
        .krylov_iterations = 8
    };
    aim_gasscf_joint_report report;
    joint_gate_model model;
    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.offset = -75.0;
    model.target = 0.0;
    model.x = 5e-8; /* the gradient of the full-valence water that stalled: 4.9e-8 */
    int ok = check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_OK,
        "a step below the resolution of the objective is accepted on the gradient");
    ok &= check(report.converged && report.accepted_steps == 1 && report.noise_limited_steps == 1 &&
        report.rejected_trials == 0 && fabs(model.x) <= 1e-14 && model.validate_calls == 1 &&
        report.trust_radius == options.initial_radius,
        "the step that the objective cannot resolve is taken once, whole, and leaves the radius alone");

    /* the objective alone never accepts: a retraction that does not lower the gradient is refused, the radius collapses, as before */
    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.offset = -75.0;
    model.reverse = 1;
    model.x = 5e-8;
    ok &= check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_ERR_CONVERGE,
        "a step that raises the gradient is refused although the objective cannot resolve it");
    ok &= check(!report.converged && report.accepted_steps == 0 && report.noise_limited_steps == 0 &&
        report.rejected_trials > 0 && model.commit_calls == 0 && model.validate_calls == 0,
        "no step is committed on the noise of the objective");

    /* the rounding follows the terms of the energy and not their total: the [8]annulene of D4h (304 hartree, terms of more than 2000)
     * found its energy 2.8e-12 higher after a step that lowered the gradient */
    aim_gasscf_joint_callbacks scaled = callbacks;
    scaled.objective_scale = joint_gate_objective_scale;
    for (int variant = 0; variant < 3; ++variant) {
        memset(&model, 0, sizeof(model));
        model.n = 1;
        model.offset = -304.0;
        model.rounding = 2.8e-12;
        model.terms = 2000.0;
        model.x = 5e-7;
        model.reverse = variant == 2;
        const int32_t status = aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
            variant == 0 ? &callbacks : &scaled, &options, &report);
        if (variant == 1)
            ok &= check(status == AIM_OK && report.converged && report.noise_limited_steps == 1 && fabs(model.x) <= 1e-14,
                "a step below the resolution of the terms of the objective is accepted on the gradient");
        else
            ok &= check(status == AIM_ERR_CONVERGE && report.accepted_steps == 0 && model.commit_calls == 0, variant == 0
                ? "without the terms the same step is above the resolution of the total and is refused"
                : "a step that raises the gradient is refused whatever the size of the terms");
    }

    /* a resolved step is judged by the objective as before: no step of the same model counts as noise-limited */
    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.offset = -75.0;
    model.x = 0.5;
    ok &= check(aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model,
        &callbacks, &options, &report) == AIM_OK && report.converged && report.accepted_steps >= 1 &&
        report.noise_limited_steps == 0 && fabs(model.x) <= 1e-8,
        "a step of a resolved reduction is judged by the objective as before");

    /* the stationary-root mode has no objective: its steps are judged by the residual alone */
    memset(&model, 0, sizeof(model));
    model.n = 1;
    model.offset = -75.0;
    model.x = 5e-8;
    aim_gasscf_joint_options root_options = options;
    root_options.mode = AIM_GASSCF_JOINT_STATIONARY_ROOT;
    (void)aim_gasscf_joint_optimize(1, joint_gate_hvp, NULL, &model, &callbacks, &root_options, &report);
    ok &= check(report.noise_limited_steps == 0, "the stationary-root mode has no objective resolution");
    return ok;
}

/* A stationary-root model of four coordinates: the symmetric indefinite field F(x) = A x + 0.3 x.x - b of a known root, whose
 * Jacobian A + 0.6 diag(x) is the Hessian of the root solve. The root of the linear part lies at a distance of about 3, so
 * that the full step is rejected at large radii and the radius has to find the nonlinearity. */
typedef struct joint_root_model {
    double A[16];
    double b[4];
    double x[4], trial_x[4];
    int32_t trial_active;
    int32_t hvp_calls, retract_calls, commit_calls, validate_calls;
} joint_root_model;

static void joint_root_field(const joint_root_model *m, const double *x, double *F)
{
    for (int32_t i = 0; i < 4; ++i) {
        double s = -m->b[i] + 0.3 * x[i] * x[i];
        for (int32_t j = 0; j < 4; ++j) s += m->A[4 * i + j] * x[j];
        F[i] = s;
    }
}

static int32_t joint_root_evaluate(void *user, double *objective_out, double *gradient_out)
{
    joint_root_model *m = (joint_root_model *)user;
    if (!m || !objective_out || !gradient_out) return AIM_ERR_ARG;
    double F[4];
    joint_root_field(m, m->trial_active ? m->trial_x : m->x, F);
    *objective_out = 0.0;
    for (int32_t i = 0; i < 4; ++i) gradient_out[i] = F[i];
    return AIM_OK;
}

static int32_t joint_root_hvp(void *user, int32_t n, const double *v, double *Hv)
{
    joint_root_model *m = (joint_root_model *)user;
    if (!m || n != 4 || !v || !Hv) return AIM_ERR_ARG;
    ++m->hvp_calls;
    for (int32_t i = 0; i < 4; ++i) {
        double s = 0.6 * m->x[i] * v[i];
        for (int32_t j = 0; j < 4; ++j) s += m->A[4 * i + j] * v[j];
        Hv[i] = s;
    }
    return AIM_OK;
}

static int32_t joint_root_retract(void *user, int32_t n, const double *step)
{
    joint_root_model *m = (joint_root_model *)user;
    if (!m || n != 4 || !step) return AIM_ERR_ARG;
    ++m->retract_calls;
    for (int32_t i = 0; i < 4; ++i) m->trial_x[i] = m->x[i] + step[i];
    m->trial_active = 1;
    return AIM_OK;
}

static int32_t joint_root_commit(void *user)
{
    joint_root_model *m = (joint_root_model *)user;
    if (!m) return AIM_ERR_ARG;
    ++m->commit_calls;
    memcpy(m->x, m->trial_x, sizeof(m->x));
    m->trial_active = 0;
    return AIM_OK;
}

static void joint_root_rollback(void *user)
{
    joint_root_model *m = (joint_root_model *)user;
    if (m) m->trial_active = 0;
}

static int32_t joint_root_validate(void *user, double objective, double gradient_norm)
{
    joint_root_model *m = (joint_root_model *)user;
    (void)objective;
    if (!m || !isfinite(gradient_norm)) return AIM_ERR_ARG;
    ++m->validate_calls;
    return AIM_OK;
}

static void joint_root_setup(joint_root_model *m)
{
    memset(m, 0, sizeof(*m));
    const double A[16] = { 2.0, 0.3, 0.0, 0.1,
                           0.3, -1.5, 0.2, 0.0,
                           0.0, 0.2, 0.05, 0.1,
                           0.1, 0.0, 0.1, 0.8 };
    const double root[4] = {1.5, -2.0, 3.0, 0.5};
    memcpy(m->A, A, sizeof(A));
    double Fr[4];
    for (int32_t i = 0; i < 4; ++i) {
        double s = 0.3 * root[i] * root[i];
        for (int32_t j = 0; j < 4; ++j) s += A[4 * i + j] * root[j];
        m->b[i] = s;
    }
    (void)Fr;
}

/* The root solve through the CGLS step and through the Lanczos step, without and with the forcing term: the same root from the same
 * start (the field has several roots; the iterations follow one path), and the Lanczos solve spends one product per Krylov vector
 * where CGLS spends two. */
static int run_joint_root_solver_cases(void)
{
    const aim_gasscf_joint_callbacks callbacks = {
        .evaluate = joint_root_evaluate,
        .retract = joint_root_retract,
        .commit = joint_root_commit,
        .rollback = joint_root_rollback,
        .validate_stationary = joint_root_validate
    };
    aim_gasscf_joint_options options = {
        .mode = AIM_GASSCF_JOINT_STATIONARY_ROOT,
        .max_iterations = 60,
        .max_backtracks = 12,
        .initial_radius = 0.5,
        .maximum_radius = 8.0,
        .minimum_radius = 1e-8,
        .gradient_tolerance = 1e-10,
        .curvature_tolerance = 1e-12,
        .acceptance_ratio = 0.1,
        .krylov_iterations = 4
    };
    const double x0[4] = {0.2, 0.1, -0.3, 0.1};
    joint_root_model models[3];
    aim_gasscf_joint_report reports[3];
    int ok = 1;
    for (int variant = 0; variant < 3; ++variant) {
        options.root_solver = variant > 0 ? AIM_GASSCF_JOINT_ROOT_LANCZOS : AIM_GASSCF_JOINT_ROOT_CGLS;
        options.root_forcing = variant == 2;
        joint_root_setup(&models[variant]);
        memcpy(models[variant].x, x0, sizeof(x0));
        ok &= check(aim_gasscf_joint_optimize(4, joint_root_hvp, NULL, &models[variant], &callbacks, &options, &reports[variant]) == AIM_OK &&
                    reports[variant].converged && models[variant].validate_calls == 1,
                    "the root solve of the four-coordinate field converges and validates its root once");
        double F[4];
        joint_root_field(&models[variant], models[variant].x, F);
        ok &= check(sqrt(F[0] * F[0] + F[1] * F[1] + F[2] * F[2] + F[3] * F[3]) <= 1e-9, "the root solve leaves a field below its tolerance");
    }
    for (int variant = 1; variant < 3; ++variant) {
        double d = 0.0;
        for (int32_t i = 0; i < 4; ++i) d = fmax(d, fabs(models[variant].x[i] - models[0].x[i]));
        ok &= check(d <= 1e-8, "the Lanczos root solve reaches the root that the CGLS solve reaches");
        ok &= check(models[variant].hvp_calls < models[0].hvp_calls,
                    "the Lanczos root solve takes fewer Hessian-vector products than the CGLS solve");
        ok &= check(models[variant].hvp_calls <= 4 * (reports[variant].accepted_steps + reports[variant].rejected_trials + 1),
                    "a Lanczos Newton step takes at most the products of its four-vector space, whatever its number of trial radii");
    }

    /* a root solver that does not exist is refused before any product */
    options.root_solver = 7;
    joint_root_model refused;
    joint_root_setup(&refused);
    memcpy(refused.x, x0, sizeof(x0));
    aim_gasscf_joint_report refused_report;
    ok &= check(aim_gasscf_joint_optimize(4, joint_root_hvp, NULL, &refused, &callbacks, &options, &refused_report) == AIM_ERR_ARG &&
                refused.hvp_calls == 0, "an unknown root solver is refused before any product");
    return ok;
}

int main(void)
{
    int ok = 1;
    ok &= run_joint_stationarity_gate_cases();
    ok &= run_joint_root_solver_cases();
    ok &= run_joint_noise_floor_cases();
    double metric_diagonal[3] = {-2.0, 0.0, 1e-30};
    const double metric_floor = sqrt(DBL_EPSILON);
    ok &= check(aim_newton_abs_diagonal_metric(3, metric_diagonal, metric_diagonal) == AIM_OK,
                "absolute Hessian diagonal metric accepts finite signed entries");
    ok &= check(metric_diagonal[0] == 1.0 && metric_diagonal[1] == metric_floor &&
        metric_diagonal[2] == metric_floor && metric_diagonal[0] > 0.0 &&
        metric_diagonal[1] > 0.0 && metric_diagonal[2] > 0.0,
        "signed and near-zero curvature receive a scale-free positive metric floor");
    double zero_metric[2] = {0.0, 0.0};
    ok &= check(aim_newton_abs_diagonal_metric(2, zero_metric, zero_metric) == AIM_OK &&
        zero_metric[0] == 1.0 && zero_metric[1] == 1.0,
        "an all-zero Hessian diagonal uses the identity metric");
    double invalid_hessian_diagonal[2] = {1.0, NAN};
    const double invalid_metric_before[2] = {7.0, 8.0};
    double invalid_metric[2] = {invalid_metric_before[0], invalid_metric_before[1]};
    ok &= check(aim_newton_abs_diagonal_metric(2, invalid_hessian_diagonal, invalid_metric) == AIM_ERR_PRECISION &&
        invalid_metric[0] == invalid_metric_before[0] && invalid_metric[1] == invalid_metric_before[1],
        "nonfinite Hessian diagonal refuses without partially replacing the metric");
    aim_newton_trust_options opts = {2.0, 1e-12, 1e-14, 8};
    aim_newton_trust_report rep;
    double step[3] = {0.0, 0.0, 0.0};
    double g2[2];
    newton_model model;
    memset(&model, 0, sizeof(model));
    model.n = 2;
    model.keep[0] = model.keep[1] = 1;

    /* Diagonal positive-definite Hessian: the exact Newton step lies inside the ball. */
    model.H[0] = 2.0;
    model.H[3] = 8.0;
    g2[0] = -2.0;
    g2[1] = 8.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "diagonal SPD solve status");
    ok &= check(rep.linear_converged && !rep.boundary_hit && rep.iterations == 2,
                "diagonal SPD solve classification");
    ok &= check(close_to(step[0], 1.0, 1e-13) && close_to(step[1], -1.0, 1e-13),
                "diagonal SPD exact step");
    ok &= check(close_to(rep.predicted_reduction, 5.0, 1e-13), "diagonal SPD predicted reduction");

    /* Off-diagonal positive-definite Hessian: exercise the full matrix-free CG recurrence. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 4.0; model.H[1] = 1.0;
    model.H[2] = 1.0; model.H[3] = 3.0;
    opts.radius = 1.0;
    g2[0] = -1.0;
    g2[1] = -2.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "off-diagonal SPD solve status");
    ok &= check(rep.linear_converged && !rep.boundary_hit, "off-diagonal SPD solve classification");
    ok &= check(close_to(step[0], 1.0 / 11.0, 1e-12) && close_to(step[1], 7.0 / 11.0, 1e-12),
                "off-diagonal SPD exact step");
    ok &= check(close_to(rep.predicted_reduction, 15.0 / 22.0, 1e-12),
                "off-diagonal SPD predicted reduction");

    /* PCG uses a positive diagonal metric but minimizes the same Euclidean trust model. */
    const double diagonal_preconditioner[2] = {4.0, 3.0};
    double preconditioned_step[3] = {0.0, 0.0, 0.0};
    ok &= check(aim_newton_trust_step_preconditioned(2, g2, model_hvp, NULL, &model,
        diagonal_preconditioner, &opts, preconditioned_step, &rep) == AIM_OK,
        "preconditioned SPD solve status");
    ok &= check(rep.linear_converged && !rep.boundary_hit && rep.iterations <= 2 &&
        close_to(preconditioned_step[0], 1.0 / 11.0, 1e-12) &&
        close_to(preconditioned_step[1], 7.0 / 11.0, 1e-12) &&
        close_to(rep.predicted_reduction, 15.0 / 22.0, 1e-12),
        "preconditioned SPD solve matches the independent dense Newton model");

    /* A negative-curvature ray still minimizes the exact model on the Euclidean ball. */
    model.n = 1;
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = -2.0;
    model.keep[0] = 1;
    const double negative_gradient[1] = {1.0};
    const double negative_diagonal[1] = {2.0};
    opts.radius = 0.4;
    ok &= check(aim_newton_trust_step_preconditioned(1, negative_gradient, model_hvp, NULL,
        &model, negative_diagonal, &opts, preconditioned_step, &rep) == AIM_OK,
        "preconditioned negative-curvature solve status");
    ok &= check(rep.boundary_hit && rep.negative_curvature &&
        close_to(preconditioned_step[0], -0.4, 1e-13) &&
        close_to(rep.predicted_reduction, 0.56, 1e-13),
        "preconditioning preserves exact negative-curvature boundary minimization");

    /* The preconditioned residual is projected before forming a search direction. */
    model.n = 2;
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 4.0;
    model.H[3] = 3.0;
    model.keep[0] = 1;
    model.keep[1] = 0;
    const double projected_gradient[2] = {1.0, 10.0};
    opts.radius = 0.2;
    ok &= check(aim_newton_trust_step_preconditioned(2, projected_gradient, model_hvp,
        model_project, &model, diagonal_preconditioner, &opts, preconditioned_step, &rep) == AIM_OK,
        "preconditioned projected solve status");
    const double projected_dense_reduction = -(projected_gradient[0] * preconditioned_step[0] +
        projected_gradient[1] * preconditioned_step[1]) - 0.5 * (
        preconditioned_step[0] * (model.H[0] * preconditioned_step[0] + model.H[1] * preconditioned_step[1]) +
        preconditioned_step[1] * (model.H[2] * preconditioned_step[0] + model.H[3] * preconditioned_step[1]));
    ok &= check(rep.boundary_hit && close_to(preconditioned_step[0], -0.2, 1e-12) &&
        preconditioned_step[1] == 0.0 && close_to(projected_dense_reduction, 0.12, 1e-12) &&
        close_to(rep.predicted_reduction, projected_dense_reduction, 1e-12),
        "preconditioned solve remains in the exact projected Euclidean tangent");

    /* In two dimensions the preconditioned Krylov path still stops on the Euclidean sphere and reports the
     * reduction from the unmodified dense quadratic model. */
    model.keep[0] = model.keep[1] = 1;
    const double boundary_gradient[2] = {-2.0, -2.0};
    const double boundary_diagonal[2] = {1.0, 10.0};
    opts.radius = 0.5;
    ok &= check(aim_newton_trust_step_preconditioned(2, boundary_gradient, model_hvp, NULL,
        &model, boundary_diagonal, &opts, preconditioned_step, &rep) == AIM_OK,
        "multidimensional preconditioned boundary solve status");
    const double boundary_model_reduction = -(boundary_gradient[0] * preconditioned_step[0] +
        boundary_gradient[1] * preconditioned_step[1]) - 0.5 * (
        preconditioned_step[0] * (model.H[0] * preconditioned_step[0] + model.H[1] * preconditioned_step[1]) +
        preconditioned_step[1] * (model.H[2] * preconditioned_step[0] + model.H[3] * preconditioned_step[1]));
    ok &= check(rep.boundary_hit && close_to(rep.step_norm, opts.radius, 1e-12) &&
        close_to(hypot(preconditioned_step[0], preconditioned_step[1]), opts.radius, 1e-12) &&
        rep.predicted_reduction > 0.0 && close_to(rep.predicted_reduction, boundary_model_reduction, 1e-12),
        "multidimensional preconditioned step remains on the Euclidean boundary with exact model reduction");

    /* Invalid nonpositive metrics refuse before any HVP or candidate can be accepted. */
    const double invalid_diagonal[2] = {1.0, 0.0};
    model.keep[0] = model.keep[1] = 1;
    const int32_t before_invalid_preconditioner = model.calls;
    preconditioned_step[0] = preconditioned_step[1] = 9.0;
    ok &= check(aim_newton_trust_step_preconditioned(2, g2, model_hvp, NULL, &model,
        invalid_diagonal, &opts, preconditioned_step, &rep) == AIM_ERR_ARG,
        "nonpositive preconditioner diagonal is rejected");
    ok &= check(model.calls == before_invalid_preconditioner &&
        preconditioned_step[0] == 0.0 && preconditioned_step[1] == 0.0,
        "invalid preconditioner cannot run or leave a usable candidate");

    /* Krylov budget exhaustion retains a validated in-ball model step for an outer trust-ratio test. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 1.0;
    model.H[3] = 3.0;
    model.fail_status = AIM_OK;
    opts.radius = 2.0;
    opts.max_iterations = 1;
    g2[0] = -1.0;
    g2[1] = -1.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_ERR_CONVERGE,
                "iteration-limited trust-step status remains explicit");
    ok &= check(rep.iteration_limited && !rep.linear_converged && rep.iterations == 1 &&
                rep.status == AIM_ERR_CONVERGE, "iteration-limit classification");
    ok &= check(close_to(step[0], 0.5, 1e-13) && close_to(step[1], 0.5, 1e-13) &&
                close_to(rep.step_norm, sqrt(0.5), 1e-13) &&
                close_to(rep.predicted_reduction, 0.5, 1e-13),
                "iteration-limited trust step retains a bounded positive model decrease");

    /* Strong scale separation still returns a directly checkable in-ball model iterate at the HVP budget. */
    model.n = 3;
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 1e-12;
    model.H[4] = 1.0;
    model.H[8] = 1e12;
    model.keep[0] = model.keep[1] = model.keep[2] = 1;
    const double g3[3] = {1.0, 1.0, 1.0};
    opts.radius = 4.0;
    opts.gradient_tol = 1e-16;
    opts.curvature_tol = 1e-14;
    opts.max_iterations = 2;
    ok &= check(aim_newton_trust_step(3, g3, model_hvp, NULL, &model, &opts, step, &rep) == AIM_ERR_CONVERGE,
                "ill-conditioned trust solve keeps iteration-limit status");
    double Hstep3[3] = {0.0, 0.0, 0.0};
    for (int32_t i = 0; i < 3; ++i) {
        for (int32_t j = 0; j < 3; ++j) Hstep3[i] += model.H[(size_t)i * 3u + (size_t)j] * step[j];
    }
    double direct_reduction = 0.0;
    for (int32_t i = 0; i < 3; ++i) direct_reduction -= g3[i] * step[i] + 0.5 * step[i] * Hstep3[i];
    ok &= check(rep.iteration_limited && rep.iterations == 2 && rep.step_norm <= opts.radius &&
                rep.predicted_reduction > 0.0,
                "ill-conditioned trust solve exposes a bounded model-decreasing iterate");
    ok &= check(fabs(rep.predicted_reduction - direct_reduction) <=
                1e-12 * fabs(direct_reduction) + 1e-25,
                "ill-conditioned trust model decrease matches independent HVP contraction");

    /* Exact stationarity is a no-HVP early return, not an implicit minimum/inertia claim. */
    const int32_t before_zero = model.calls;
    model.n = 2;
    opts.max_iterations = 1;
    g2[0] = 0.0;
    g2[1] = 0.0;
    step[0] = step[1] = 7.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "zero-gradient status");
    ok &= check(model.calls == before_zero && rep.stationary_candidate && rep.linear_converged,
                "zero-gradient no-HVP stationary candidate");
    ok &= check(step[0] == 0.0 && step[1] == 0.0 && rep.predicted_reduction == 0.0,
                "zero-gradient zero step");

    /* A rank-deficient Hessian uses the exact boundary step along a null direction. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0;
    opts.radius = 0.5;
    opts.curvature_tol = 1e-12;
    g2[0] = 0.0;
    g2[1] = -1.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "rank-deficient status");
    ok &= check(rep.boundary_hit && rep.near_null_curvature && !rep.negative_curvature,
                "rank-deficient curvature classification");
    ok &= check(close_to(step[0], 0.0, 1e-14) && close_to(step[1], 0.5, 1e-14) &&
                close_to(rep.predicted_reduction, 0.5, 1e-13), "rank-deficient boundary model");

    /* Indefinite curvature is followed to the boundary; the step minimizes the model on both line endpoints. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = -2.0;
    model.H[3] = 1.0;
    opts.radius = 0.4;
    g2[0] = 1.0;
    g2[1] = 1.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "negative-curvature status");
    ok &= check(rep.boundary_hit && rep.negative_curvature && rep.predicted_reduction > 0.0,
                "negative-curvature boundary classification");
    ok &= check(close_to(rep.step_norm, opts.radius, 1e-12), "negative-curvature boundary norm");

    /* The caller projector removes a null coordinate from both gradient and HVP, preserving a reduced SPD model. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0; model.H[1] = 5.0;
    model.H[2] = 5.0; model.H[3] = 3.0;
    model.keep[0] = 1;
    model.keep[1] = 0;
    opts.radius = 0.2;
    g2[0] = 1.0;
    g2[1] = 10.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, model_project, &model, &opts, step, &rep) == AIM_OK,
                "projected null status");
    ok &= check(rep.boundary_hit && close_to(step[0], -0.2, 1e-12) && step[1] == 0.0,
                "projected null step");
    ok &= check(close_to(rep.predicted_reduction, 0.16, 1e-12), "projected null predicted reduction");

    /* Callback failures propagate and never leave a partial step looking usable. */
    model.fail_status = AIM_ERR_PRECISION;
    g2[0] = 1.0;
    g2[1] = 0.0;
    step[0] = step[1] = 9.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, model_project, &model, &opts, step, &rep) == AIM_ERR_PRECISION,
                "HVP failure status");
    ok &= check(rep.status == AIM_ERR_PRECISION && step[0] == 0.0 && step[1] == 0.0,
                "HVP failure clears step");

    model.fail_status = AIM_ERR_CONVERGE;
    step[0] = step[1] = 9.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, model_project, &model, &opts, step, &rep) == AIM_ERR_CONVERGE,
                "callback convergence status propagates");
    ok &= check(!rep.iteration_limited && step[0] == 0.0 && step[1] == 0.0,
                "callback convergence error is not mistaken for an iteration-limited step");

    if (!ok) return 1;
    printf("PASS: analytic projected trust-region Newton step cases\n");
    return 0;
}
