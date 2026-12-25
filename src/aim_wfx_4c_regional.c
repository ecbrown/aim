/*
 * aim_wfx_4c_regional.c -- adaptive canonical four-component basin fields
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    AIM_4C_REGIONAL_VNN = AIM_4C_ALLSPACE_N_VALUES - 1,
    AIM_4C_REGIONAL_DIPOLE_X,
    AIM_4C_REGIONAL_DIPOLE_Y,
    AIM_4C_REGIONAL_DIPOLE_Z,
    AIM_4C_REGIONAL_CHANNELS
};

_Static_assert((int)AIM_4C_ALLSPACE_N_VALUES == (int)AIM_H5_4C_FIELD_VALUE_COUNT,
               "regional field channel count must match the molecular record");

typedef struct aim_4c_regional_sampler {
    const aim_4c_field_plan *plan;
    const aim_atom_result *atoms;
    const int32_t *origin_rows;
    int32_t n_origins;
    int32_t origin_slot;
    double dipole_origin[3];
    int32_t project_dipole;
    double dipole_projector[9];
    int32_t profile_enabled;
    int32_t profile_worker_count;
    int32_t region_row;
    int32_t target;
    int64_t profile_started_ns;
    struct aim_4c_regional_profile_worker *profile_workers;
} aim_4c_regional_sampler;

typedef struct aim_4c_regional_profile_worker {
    int64_t last_ns;
    int32_t sidecar_failure_reported;
} aim_4c_regional_profile_worker;

static int32_t aim_4c_regional_profile_requested(void)
{
    /* Private diagnostics are silent unless a caller explicitly sets this exact environment value. */
    const char *value = getenv("AIM_4C_REGIONAL_PROFILE");
    return value && strcmp(value, "1") == 0;
}

static void aim_4c_regional_profile_stage(
    int32_t enabled, int64_t started_ns, int64_t *stage_ns, const char *stage,
    int32_t status, int32_t region, int32_t target, int32_t origin)
{
    if (!enabled || !stage_ns || !stage) return;
    const int64_t now = aim_sym_now_ns();
    if (now <= 0) return;
    const double total_s = started_ns > 0 && now >= started_ns
        ? (double)(now - started_ns) * 1e-9 : 0.0;
    const double stage_s = *stage_ns > 0 && now >= *stage_ns
        ? (double)(now - *stage_ns) * 1e-9 : 0.0;
    *stage_ns = now;
    fprintf(stderr,
        "aim-4c-regional-profile stage=%s status=%d total_s=%.6f stage_s=%.6f region=%d owner=%d origin=%d\n",
        stage, (int)status, total_s, stage_s, (int)region, (int)target, (int)origin);
}

static void aim_4c_regional_work_increment(int64_t *value)
{
    if (value && *value >= 0 && *value < INT64_MAX) ++*value;
}

static void aim_4c_regional_log_density(
    const void *user, const double xyz[3], double *scratch, double *log_density, double grad[3])
{
    const aim_4c_field_plan *plan = (const aim_4c_field_plan *)user;
    /* a large basis: the jet of the fast engine (same definition, the even spinors with weight 2); status 1 means that the point
     * is outside what its shifted evaluation covers, and the legacy jet answers */
    if (plan->basis.fast && plan->basis.fast_primary &&
        aim_4c_fast_log_density_jet1(plan->basis.fast, xyz, scratch, log_density, grad) == AIM_OK) return;
    if (aim_wfx_4c_log_density_jet(plan->density, xyz, 1, scratch, log_density, grad, NULL) != AIM_OK) {
        *log_density = NAN;
        grad[0] = grad[1] = grad[2] = NAN;
    }
}

static int32_t aim_4c_regional_log_hessian(
    const void *user, const double xyz[3], double *scratch, double hessian[9])
{
    const aim_4c_field_plan *plan = (const aim_4c_field_plan *)user;
    double log_density, grad[3];
    return aim_wfx_4c_log_density_jet(plan->density, xyz, 2, scratch, &log_density, grad, hessian);
}

static double aim_4c_regional_density(const void *user, const double xyz[3], double *scratch)
{
    const aim_4c_field_plan *plan = (const aim_4c_field_plan *)user;
    double rho = NAN;
    if (plan->source.eval(plan->source.user, xyz, 0, scratch, &rho, NULL, NULL) != AIM_OK)
        return NAN;
    return rho;
}

static int32_t aim_4c_regional_workspace_create(const void *shared, void **out)
{
    const aim_4c_regional_sampler *sampler = (const aim_4c_regional_sampler *)shared;
    aim_4c_field_workspace *work = (aim_4c_field_workspace *)calloc(1, sizeof(*work));
    if (!work) return AIM_ERR_NOMEM;
    const int32_t rc = aim_4c_field_workspace_init(work, sampler->plan);
    if (rc != AIM_OK) {
        aim_4c_field_workspace_free(work);
        free(work);
        return rc;
    }
    if (sampler->profile_enabled && sampler->profile_workers) {
        work->regional_profile = (aim_4c_field_profile_workspace *)calloc(1, sizeof(*work->regional_profile));
        if (work->regional_profile) work->regional_profile->worker_id = -1;
    }
    *out = work;
    return AIM_OK;
}

static void aim_4c_regional_workspace_destroy(const void *shared, void *workspace)
{
    (void)shared;
    aim_4c_field_workspace *work = (aim_4c_field_workspace *)workspace;
    aim_4c_field_workspace_free(work);
    free(work);
}

static void aim_4c_regional_workspace_work(
    const void *shared, const void *workspace_ptr, aim_basin_channel_work *work_out)
{
    (void)shared;
    const aim_4c_field_workspace *work = (const aim_4c_field_workspace *)workspace_ptr;
    if (!work_out) return;
    if (work && work->regional_profile) *work_out = work->regional_profile->work;
    else memset(work_out, 0, sizeof(*work_out));
}

static void aim_4c_regional_workspace_worker_id(const void *shared, void *workspace, int32_t worker_id)
{
    const aim_4c_regional_sampler *sampler = (const aim_4c_regional_sampler *)shared;
    aim_4c_field_workspace *work = (aim_4c_field_workspace *)workspace;
    if (!sampler || !work) return;
    /* the fast engine's counters: one slot per worker, so that no lock is needed */
    if (work->fields.fast_work && sampler->plan && sampler->plan->basis.fast)
        aim_4c_fast_work_bind(work->fields.fast_work, sampler->plan->basis.fast, worker_id);
    if (work->regional_profile) {
        work->regional_profile->worker_id = worker_id;
        return;
    }
    if (worker_id < 0 || worker_id >= sampler->profile_worker_count || !sampler->profile_workers) return;
    aim_4c_regional_profile_worker *profile_worker = &sampler->profile_workers[worker_id];
    if (!profile_worker->sidecar_failure_reported) {
        profile_worker->sidecar_failure_reported = 1;
        fprintf(stderr,
            "aim-4c-regional-profile stage=worker-counters status=disabled region=%d owner=%d origin=%d "
            "worker=%d reason=workspace-sidecar-allocation\n",
            (int)sampler->region_row, (int)sampler->target,
            (int)sampler->origin_rows[sampler->origin_slot], (int)worker_id);
    }
}

static int32_t aim_4c_regional_profile_due(
    const aim_4c_regional_sampler *sampler, aim_4c_field_workspace *work, double *elapsed_s)
{
    if (!sampler || !sampler->profile_enabled || !work || !work->regional_profile || !elapsed_s ||
        !sampler->profile_workers || work->regional_profile->worker_id < 0 ||
        work->regional_profile->worker_id >= sampler->profile_worker_count) return 0;
    /* Each executor tid owns one cadence slot; no worker writes another worker's slot. */
    aim_4c_regional_profile_worker *profile_worker =
        &sampler->profile_workers[work->regional_profile->worker_id];
    const int64_t now = aim_sym_now_ns();
    if (now <= 0 || profile_worker->last_ns <= 0 || now < profile_worker->last_ns ||
        now - profile_worker->last_ns < 5000000000LL) return 0;
    profile_worker->last_ns = now;
    *elapsed_s = sampler->profile_started_ns > 0 && now >= sampler->profile_started_ns
        ? (double)(now - sampler->profile_started_ns) * 1e-9 : 0.0;
    return 1;
}

static void aim_4c_regional_panel_progress(
    const void *shared, void *workspace_ptr, int32_t target, int32_t panel_depth,
    int32_t disposition, double density_error, double density_budget,
    const double *channel_errors, const double *channel_budgets)
{
    const aim_4c_regional_sampler *sampler = (const aim_4c_regional_sampler *)shared;
    aim_4c_field_workspace *work = (aim_4c_field_workspace *)workspace_ptr;
    if (!sampler || !work || !work->regional_profile) return;
    aim_4c_field_profile_workspace *profile = work->regional_profile;
    if (profile->panels_evaluated < INT64_MAX) ++profile->panels_evaluated;
    if (disposition == 1 && profile->panels_accepted < INT64_MAX) ++profile->panels_accepted;
    if (disposition == 2 && profile->panels_unconverged < INT64_MAX) ++profile->panels_unconverged;
    double elapsed_s = 0.0;
    if (!aim_4c_regional_profile_due(sampler, work, &elapsed_s)) return;
    const char *kind = disposition == 0 ? "split" : disposition == 1 ? "accepted" : "unconverged";
    fprintf(stderr,
        "aim-4c-regional-profile stage=radial-panel region=%d owner=%d origin=%d worker=%d elapsed_s=%.6f "
        "batch_channel_calls=%lld batch_density_field_points=%lld batch_bie_field_points=%lld "
        "batch_panels[e/a/u]=%lld/%lld/%lld "
        "disposition=%s depth=%d Nerr=%.4g/%.4g "
        "channels[T=%.4g/%.4g,Vne_ep=%.4g/%.4g,Vne_field=%.4g/%.4g,"
        "C_ep=%.4g/%.4g,C_vol=%.4g/%.4g,G_ep=%.4g/%.4g,G_vol=%.4g/%.4g,"
        "R_ep=%.4g/%.4g,R_vol=%.4g/%.4g,B_ep=%.4g/%.4g,B_vol=%.4g/%.4g,"
        "Vnn=%.4g/%.4g,Dx=%.4g/%.4g,Dy=%.4g/%.4g,Dz=%.4g/%.4g]\n",
        (int)sampler->region_row, (int)target, (int)sampler->origin_rows[sampler->origin_slot],
        (int)profile->worker_id, elapsed_s,
        (long long)profile->work.n_point_samples,
        (long long)profile->work.n_density_evaluations,
        (long long)profile->work.n_bie_evaluations,
        (long long)profile->panels_evaluated,
        (long long)profile->panels_accepted,
        (long long)profile->panels_unconverged,
        kind, (int)panel_depth, density_error, density_budget,
        channel_errors[0], channel_budgets[0], channel_errors[1], channel_budgets[1],
        channel_errors[2], channel_budgets[2], channel_errors[3], channel_budgets[3],
        channel_errors[4], channel_budgets[4], channel_errors[5], channel_budgets[5],
        channel_errors[6], channel_budgets[6], channel_errors[7], channel_budgets[7],
        channel_errors[8], channel_budgets[8], channel_errors[9], channel_budgets[9],
        channel_errors[10], channel_budgets[10], channel_errors[11], channel_budgets[11],
        channel_errors[12], channel_budgets[12], channel_errors[13], channel_budgets[13],
        channel_errors[14], channel_budgets[14]);
}

static void aim_4c_regional_profile_cubature(
    int32_t enabled, int64_t started_ns, int32_t status, int32_t region, int32_t target, int32_t origin,
    const aim_basin_report *report, const aim_ray_accum *part)
{
    if (!enabled || !report || !part) return;
    const int64_t now = aim_sym_now_ns();
    const double elapsed_s = started_ns > 0 && now >= started_ns
        ? (double)(now - started_ns) * 1e-9 : 0.0;
    char line[3072];
    int wrote = snprintf(line, sizeof(line),
        "aim-4c-regional-profile stage=origin-cubature status=%d region=%d owner=%d origin=%d "
        "elapsed_s=%.6f points=%lld radial_unconverged=%d radial_error_N=%.4g angular_error_N=%.4g "
        "report_unconverged_panels=%d\n",
        (int)status, (int)region, (int)target, (int)origin, elapsed_s,
        (long long)report->n_points, (int)part->n_unconverged,
        report->radial_error_N, report->angular_error_N, (int)report->n_unconverged_panels);
    if (wrote >= 0 && (size_t)wrote < sizeof(line)) (void)fputs(line, stderr);
}

/* A basin can hold more than one point nucleus. Use a smooth partition of
 * unity over its ray origins, proportional to |x - R_i|^-4. The other
 * weights vanish to fourth order at each puncture; only the ray system
 * centred on that puncture sees its singular field. All origins belong
 * to this same basin, and every sample still uses its exact J0 ownership. */
static double aim_4c_regional_origin_distance2(
    const aim_4c_regional_sampler *sampler, int32_t slot, const double xyz[3])
{
    const double *center = sampler->atoms[sampler->origin_rows[slot]].center;
    double distance2 = 0.0;
    for (int32_t q = 0; q < 3; ++q) {
        const double d = xyz[q] - center[q];
        distance2 += d * d;
    }
    return distance2;
}

static double aim_4c_regional_origin_weight(const aim_4c_regional_sampler *sampler, const double xyz[3])
{
    if (sampler->n_origins == 1) return 1.0;
    double nearest2 = DBL_MAX;
    for (int32_t i = 0; i < sampler->n_origins; ++i) {
        const double r2 = aim_4c_regional_origin_distance2(sampler, i, xyz);
        if (r2 == 0.0) return i == sampler->origin_slot ? 1.0 : 0.0;
        nearest2 = fmin(nearest2, r2);
    }
    double sum = 0.0, weight = 0.0;
    for (int32_t i = 0; i < sampler->n_origins; ++i) {
        const double ratio = nearest2 / aim_4c_regional_origin_distance2(sampler, i, xyz);
        const double w = ratio * ratio;
        sum += w;
        if (i == sampler->origin_slot) weight = w;
    }
    return weight / sum;
}

/* The words of the run note that names the engine of the transition fields: which engine is primary, its bounds and, once the run has
 * finished, what the double-double check found; when the legacy engine of a small basis refused points that the fast exact engine then
 * evaluated (the named fallback), how many. */
static void aim_4c_regional_field_engine_note(
    const aim_4c_field_plan *plan, const aim_wfx_4c_density *density, int64_t n_fallback, int finished, char *note, size_t cap)
{
    char dd[256];
    dd[0] = '\0';
    if (plan->basis.fast) {
        if (finished) {
            (void)aim_4c_fast_dd_report(plan->basis.fast, dd, sizeof(dd));
        } else if (aim_4c_fast_dd_policy_text(plan->basis.fast, dd, sizeof(dd)) <= 0) {
            dd[0] = '\0';
        }
    }
    if (plan->basis.fast && plan->basis.fast_primary) {
        const int32_t st = aim_4c_fast_structure(plan->basis.fast);
        (void)snprintf(note, cap,
            "field engine fast exact (%d primitives, %d spinors; %.1f MiB shared, %.1f MiB per worker%s%s)%s%s",
            (int)density->n_prims, (int)density->n_active_spinors,
            (double)aim_4c_fast_plan_bytes(plan->basis.fast) / 1048576.0,
            (double)aim_4c_fast_work_bytes(plan->basis.fast) / 1048576.0,
            (st & 1) ? "; Kramers block structure" : "", (st & 2) ? "; fast ownership jet" : "", dd[0] ? "; " : "", dd);
    }
    else if (plan->basis.fast && n_fallback > 0)
        (void)snprintf(note, cap,
            "field engine legacy (%d primitives) with NAMED FALLBACK: its Hermiticity or contraction gate refused %lld field "
            "points, which the fast exact engine evaluated%s%s",
            (int)density->n_prims, (long long)n_fallback, dd[0] ? "; " : "", dd);
    else if (plan->basis.fast)
        (void)snprintf(note, cap,
            "field engine legacy (%d primitives); the fast exact engine is the named retry of a point that the legacy "
            "Hermiticity or contraction gate refuses", (int)density->n_prims);
    else
        (void)snprintf(note, cap, "field engine legacy (%d primitives)%s%s", (int)density->n_prims,
            plan->basis.fast_reason ? "; the fast exact engine is not used: " : "",
            plan->basis.fast_reason ? plan->basis.fast_reason : "");
}

/* A run note of stage `stage`. The notes live in the symmetry state (aim_sym_state_note_text); there is none when the symmetry is off, and
 * it keeps four. A note that matters (a named fallback, a DD correction) that cannot be stored goes to stderr instead of being lost. */
static void aim_4c_regional_note(const aim_ctx *ctx, const char *stage, const char *text, int important)
{
    const aim_sym_state *st = ctx ? ctx->sym_state : NULL;
    int stored = 0;
    if (st) {
        for (int32_t i = 0; i < st->n_site_notes && !stored; ++i)
            stored = strncmp(st->site_notes[i].stage, stage, sizeof(st->site_notes[i].stage) - 1u) == 0;
        if (!stored && st->n_site_notes < 4) stored = 1;
    }
    if (stored) aim_sym_state_note_text(ctx, stage, text);
    else if (important) fprintf(stderr, "aim: %s: %s\n", stage, text);
}

static int32_t aim_4c_regional_sample(
    const void *shared, void *workspace, const double xyz[3], double *channels, double *rho)
{
    const aim_4c_regional_sampler *sampler = (const aim_4c_regional_sampler *)shared;
    aim_4c_field_workspace *work = (aim_4c_field_workspace *)workspace;
    const double weight = aim_4c_regional_origin_weight(sampler, xyz);
    if (!isfinite(weight) || weight < 0.0 || weight > 1.0) return AIM_ERR_RANGE;
    if (weight == 0.0) {
        *rho = 0.0;
        memset(channels, 0, AIM_4C_REGIONAL_CHANNELS * sizeof(*channels));
        if (sampler->profile_enabled)
            if (work->regional_profile)
                aim_4c_regional_work_increment(&work->regional_profile->work.n_point_samples);
        return AIM_OK;
    }
    double point[AIM_4C_ALLSPACE_N_VALUES], nn;
    const int32_t rc = aim_4c_field_point(sampler->plan, work, xyz, point, &nn);
    if (rc != AIM_OK) return rc;
    if (sampler->profile_enabled) {
        if (work->regional_profile) {
            aim_4c_regional_work_increment(&work->regional_profile->work.n_point_samples);
            aim_4c_regional_work_increment(&work->regional_profile->work.n_density_evaluations);
            aim_4c_regional_work_increment(&work->regional_profile->work.n_bie_evaluations);
        }
        double elapsed_s = 0.0;
        if (aim_4c_regional_profile_due(sampler, work, &elapsed_s))
            fprintf(stderr,
                "aim-4c-regional-profile stage=field-sample region=%d owner=%d origin=%d worker=%d "
                "elapsed_s=%.6f batch_channel_calls=%lld batch_density_field_points=%lld "
                "batch_bie_field_points=%lld batch_panels[e/a/u]=%lld/%lld/%lld\n",
                (int)sampler->region_row, (int)sampler->target,
                (int)sampler->origin_rows[sampler->origin_slot], (int)work->regional_profile->worker_id,
                elapsed_s, (long long)work->regional_profile->work.n_point_samples,
                (long long)work->regional_profile->work.n_density_evaluations,
                (long long)work->regional_profile->work.n_bie_evaluations,
                (long long)work->regional_profile->panels_evaluated,
                (long long)work->regional_profile->panels_accepted,
                (long long)work->regional_profile->panels_unconverged);
    }
    *rho = weight * point[AIM_4C_ALLSPACE_N];
    for (int32_t k = 1; k < AIM_4C_ALLSPACE_N_VALUES; ++k)
        channels[k - 1] = weight * point[k];
    channels[AIM_4C_REGIONAL_VNN] = weight * nn;
    double dipole[3];
    for (int32_t k = 0; k < 3; ++k) dipole[k] = -*rho * (xyz[k] - sampler->dipole_origin[k]);
    for (int32_t k = 0; k < 3; ++k) {
        double v = dipole[k];
        if (sampler->project_dipole) {
            v = 0.0;
            for (int32_t j = 0; j < 3; ++j) v += sampler->dipole_projector[3 * k + j] * dipole[j];
        }
        channels[AIM_4C_REGIONAL_DIPOLE_X + k] = v;
    }
    return *rho >= 0.0 && aim_all_finite(channels, AIM_4C_REGIONAL_CHANNELS) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_4c_regional_owner(
    const aim_basin_field *field, const double xyz[3], double *scratch, int32_t *owner)
{
    int unlisted = 0, captured = 0;
    const double unit = field->unit > 0.0 ? field->unit : 1.0;
    const double scaled[3] = {xyz[0] / unit, xyz[1] / unit, xyz[2] / unit};
    const int32_t a = aim_basin_owner(field, scaled, 3e-7, scratch, NULL, &unlisted, &captured);
    if (!captured || unlisted || a < 0 || a >= field->n_attr) return AIM_ERR_CONVERGE;
    *owner = a;
    return AIM_OK;
}

static void aim_4c_regional_field_params(aim_ctx *ctx, aim_basin_field *field)
{
    field->ray_nprobe = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_nprobe", 512);
    field->ray_max_segments = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_max_segments", 16);
    field->ray_max_depth = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ray_max_depth", 14);
    field->line_npanel = (int32_t)aim_ctx_param_i64_or(ctx, "basin.line_npanel", 64);
    field->ascent_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ascent_max_steps", 6000);
    field->stiff_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.stiff_max_steps", 3000);
    const double budget_s = aim_ctx_param_f64_or(ctx, "basin.max_seconds", 0.0);
    field->deadline_ns = (ctx && ctx->bie_deadline_ns > 0) ? ctx->bie_deadline_ns
        : ((budget_s > 0.0 && isfinite(budget_s) && budget_s < 1.0e7) ? aim_sym_now_ns() + (int64_t)(budget_s * 1.0e9) : 0);
    field->deadline_cut = (ctx && ctx->bie_deadline_ns > 0) ? &ctx->bie_budget_cut : NULL;
}

/* Physical coordinates, fitted capture balls, and the completed topology.  No
 * minimum/maximum of a model fit is substituted for a listed J0 attractor. */
static int32_t aim_4c_regional_attractors(
    const aim_wfx_4c_density *density, const aim_cp *cps, const aim_cp_search_report *search,
    double *xyz, double *cap)
{
    int32_t n = 0;
    for (int32_t k = 0; k < search->n_written; ++k) {
        const aim_cp *cp = &cps[k];
        if (cp->type != AIM_CP_ATTRACTOR) continue;
        if (!cp->local_test_passed || cp->rank != 3 || cp->signature != -3 ||
            !aim_coords_ok(cp->xyz, 3) || n >= search->counts_nbrc[0])
            return AIM_ERR_CONVERGE;
        memcpy(xyz + 3u * (size_t)n, cp->xyz, 3u * sizeof(double));
        ++n;
    }
    if (n != search->counts_nbrc[0]) return AIM_ERR_CONVERGE;
    for (int32_t a = 0; a < n; ++a) {
        double nearest = DBL_MAX;
        for (int32_t b = 0; b < n; ++b) {
            if (a == b) continue;
            double r2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double x = xyz[3u * (size_t)a + (size_t)q] -
                                 xyz[3u * (size_t)b + (size_t)q];
                r2 += x * x;
            }
            if (!(r2 > 1e-12) || !isfinite(r2)) return AIM_ERR_CONVERGE;
            nearest = fmin(nearest, sqrt(r2));
        }
        cap[a] = fmin(0.28, 0.25 * nearest);
        if (density && density->atom_xyz) {
            int32_t own_atom = -1;
            double best_own = 0.35 * 0.35;
            for (int32_t c = 0; c < density->n_atoms; ++c) {
                double r2 = 0.0;
                for (int32_t q = 0; q < 3; ++q) {
                    const double x = xyz[3u * (size_t)a + (size_t)q] -
                                     density->atom_xyz[3u * (size_t)c + (size_t)q];
                    r2 += x * x;
                }
                if (!isfinite(r2)) return AIM_ERR_CONVERGE;
                if (r2 > best_own) continue;
                int closest_attr = 1;
                for (int32_t b = 0; b < n; ++b) {
                    if (b == a) continue;
                    double b2 = 0.0;
                    for (int32_t q = 0; q < 3; ++q) {
                        const double x = xyz[3u * (size_t)b + (size_t)q] -
                                         density->atom_xyz[3u * (size_t)c + (size_t)q];
                        b2 += x * x;
                    }
                    if (!(r2 < b2)) { closest_attr = 0; break; }
                }
                if (closest_attr) {
                    best_own = r2;
                    own_atom = c;
                }
            }
            for (int32_t c = 0; c < density->n_atoms; ++c) {
                if (c == own_atom) continue;
                double r2 = 0.0;
                for (int32_t q = 0; q < 3; ++q) {
                    const double x = xyz[3u * (size_t)a + (size_t)q] -
                                     density->atom_xyz[3u * (size_t)c + (size_t)q];
                    r2 += x * x;
                }
                if (!isfinite(r2)) return AIM_ERR_CONVERGE;
                if (r2 > 1e-6) cap[a] = fmin(cap[a], 0.18 * sqrt(r2));
            }
        }
        /* Keep the trial ball away from the listed non-attractor critical
         * points as well, particularly the saddle of a close pitchfork. */
        for (int32_t b = 0; b < search->n_written; ++b) {
            if (cps[b].type == AIM_CP_ATTRACTOR) continue;
            if (!aim_coords_ok(cps[b].xyz, 3)) return AIM_ERR_CONVERGE;
            double r2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double x = xyz[3u * (size_t)a + (size_t)q] - cps[b].xyz[q];
                r2 += x * x;
            }
            if (!(r2 > 0.0) || !isfinite(r2)) return AIM_ERR_CONVERGE;
            cap[a] = fmin(cap[a], 0.38 * sqrt(r2));
        }
        if (!(cap[a] > 0.0) || !isfinite(cap[a])) return AIM_ERR_CONVERGE;
    }
    return AIM_OK;
}

static double aim_4c_regional_length_unit(const aim_basin_field *field)
{
    double nearest2 = 1.0;
    for (int32_t kind = 0; kind < 2; ++kind) {
        const double *xyz = kind == 0 ? field->center_xyz : field->attr_xyz;
        const int32_t n = kind == 0 ? field->n_center : field->n_attr;
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t j = 0; j < i; ++j) {
                double distance2 = 0.0;
                for (int32_t q = 0; q < 3; ++q) {
                    const double d = xyz[3u * (size_t)i + (size_t)q] - xyz[3u * (size_t)j + (size_t)q];
                    distance2 += d * d;
                }
                if (distance2 > 1e-8 && distance2 < nearest2) nearest2 = distance2;
            }
        }
    }
    return sqrt(nearest2);
}

static int32_t aim_4c_regional_fit_capture(const aim_basin_field *field, double *cap, double unit)
{
    for (int32_t k = 0; k < field->n_attr; ++k) {
        cap[k] = fmin(cap[k], 0.28 * unit);
        if (!(cap[k] >= 1e-5 * unit)) return AIM_ERR_CONVERGE;
    }
    if (unit >= 1.0) return aim_basin_fit_capture(field, cap);
    aim_basin_view *view = aim_basin_view_create(field, unit);
    if (!view) return AIM_ERR_NOMEM;
    const aim_basin_field *scaled = aim_basin_view_field(view);
    double *scaled_cap = (double *)scaled->attr_cap;
    const int32_t rc = aim_basin_fit_capture(scaled, scaled_cap);
    for (int32_t k = 0; rc >= 0 && k < field->n_attr; ++k) cap[k] = scaled_cap[k] * unit;
    aim_basin_view_destroy(view);
    return rc;
}

void aim_4c_regional_field_result_free(aim_4c_regional_field_result *result)
{
    if (!result) return;
    free(result->regions);
    free(result->atoms);
    free(result->errors);
    memset(result, 0, sizeof(*result));
}

static void aim_4c_regional_init_row(
    aim_4c_regional_field_result *result, int32_t row, int32_t atom, const double origin[3], double charge)
{
    aim_atom_result *a = &result->atoms[row];
    aim_h5_4c_adaptive_region *r = &result->regions[row];
    a->atom_index = atom;
    memcpy(a->center, origin, sizeof(a->center));
    a->nuclear_charge = charge;
    a->q = charge;
    a->volume = a->G = a->K = a->L = a->lambda_loc = a->dV_surf = a->reserved_energy = NAN;
    r->field.atom_index = atom;
    r->basin_row_index = row;
    r->representative_region_index = row;
    r->symmetry_operation_index = -1;
    r->convergence_status = AIM_H5_4C_FIELD_REGION_INACTIVE;
    r->radial_order = r->angular_points = 0;
    memcpy(r->dipole_origin, origin, sizeof(r->dipole_origin));
    for (int32_t q = 0; q < 3; ++q) r->symmetry_R[3 * q + q] = 1.0;
    r->metadata_flags = AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW |
                        AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN |
                        AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE;
    for (int32_t e = 0; e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e) {
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
            r->estimator_error[e][k] = NAN;
        r->estimator_V_nn_error[e] = NAN;
        for (int32_t q = 0; q < 3; ++q) r->estimator_dipole_error[e][q] = NAN;
    }
    result->errors[row].radial_error_L = NAN;
}

/* A nuclear row owns an attractor only when the exact ascent from that
 * nucleus reaches the associated maximum. Additional maxima become NNA
 * rows; a held nucleus must have the same owner on all seven probes. */
static int32_t aim_4c_regional_rows(
    const aim_4c_field_plan *plan, const aim_basin_field *field,
    double unit, aim_4c_regional_field_result *result, int32_t *row_of_attr)
{
    const aim_wfx_4c_density *density = plan->density;
    const int32_t nat = density->n_atoms, nattr = field->n_attr;
    if (nat <= 0 || nattr <= 0 || nat > INT32_MAX - nattr) return AIM_ERR_RANGE;
    const int32_t capacity = nat + nattr;
    result->atoms = (aim_atom_result *)calloc((size_t)capacity, sizeof(*result->atoms));
    result->regions = (aim_h5_4c_adaptive_region *)calloc((size_t)capacity, sizeof(*result->regions));
    result->errors = (aim_basin_error *)calloc((size_t)capacity, sizeof(*result->errors));
    int32_t *owner = (int32_t *)malloc((size_t)nat * sizeof(*owner));
    double *scratch = (double *)malloc((size_t)field->n_scratch * sizeof(double));
    aim_basin_view *view = unit < 1.0 ? aim_basin_view_create(field, unit) : NULL;
    const aim_basin_field *ownership = view ? aim_basin_view_field(view) : field;
    int32_t rc = AIM_OK;
    if (!result->atoms || !result->regions || !result->errors || !owner || !scratch || (unit < 1.0 && !view)) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    result->n_rows = nat;
    for (int32_t a = 0; a < nat; ++a) {
        const double *center = density->atom_xyz + 3u * (size_t)a;
        aim_4c_regional_init_row(result, a, a, center, density->atomic_Z[a]);
        rc = aim_4c_regional_owner(ownership, center, scratch, &owner[a]);
        if (rc != AIM_OK) {
            aim_error_detail_set("four-component nuclear owner unresolved at nucleus %d", (int)a);
            goto done;
        }
    }
    for (int32_t k = 0; k < nattr; ++k) {
        const double *maximum = field->attr_xyz + 3u * (size_t)k;
        const int32_t nucleus = aim_flow_center_for_attractor(&plan->source, maximum);
        int32_t row = -1;
        if (nucleus >= 0 && owner[nucleus] == k && !result->regions[nucleus].active_region)
            row = nucleus;
        if (row < 0) {
            row = result->n_rows++;
            aim_4c_regional_init_row(result, row, -1, maximum, 0.0);
        }
        row_of_attr[k] = row;
        result->regions[row].active_region = 1;
        result->regions[row].radial_order = result->regions[row].angular_points = -1;
        result->regions[row].convergence_status = AIM_H5_4C_FIELD_REGION_UNAVAILABLE;
    }
    for (int32_t a = 0; a < nat; ++a) {
        if (result->regions[a].active_region) continue;
        const double *center = density->atom_xyz + 3u * (size_t)a;
        for (int32_t q = 0; q < 3; ++q) {
            for (int32_t sign = -1; sign <= 1; sign += 2) {
                double point[3] = {center[0], center[1], center[2]};
                int32_t nearby = -1;
                point[q] += sign * 1e-3 * unit;
                rc = aim_4c_regional_owner(ownership, point, scratch, &nearby);
                if (rc != AIM_OK || nearby != owner[a]) {
                    aim_error_detail_set("four-component held nucleus %d has unresolved surrounding ownership", (int)a);
                    rc = AIM_ERR_CONVERGE;
                    goto done;
                }
            }
        }
        const int32_t host = row_of_attr[owner[a]];
        result->atoms[host].nuclear_charge += result->atoms[a].nuclear_charge;
        result->atoms[a].nuclear_charge = result->atoms[a].q = 0.0;
        result->atoms[a].host_basin = host + 1;
        result->regions[a].host_basin = host + 1;
    }
done:
    aim_basin_view_destroy(view);
    free(scratch);
    free(owner);
    return rc;
}

/* The orbital certificate proves the state representation; this additional
 * local sentinel checks that the operator field channels carry through the
 * same spatial operation.  A failed sentinel leaves that basin independent.
 * 1: the channels agree at the probe points; 0: they differ; -1: the operation does not carry the origin onto the target (nothing was
 * evaluated); -2: a probe point could not be evaluated. */
static int aim_4c_regional_field_symmetry_status(
    const aim_4c_field_plan *plan, aim_4c_field_workspace *work,
    const aim_sym_group *group, int32_t op_index,
    const double rep_origin[3], const double target_origin[3])
{
    const aim_sym_op *op = &group->ops[op_index];
    double transformed_origin[3];
    aim_sym_apply_point(op, group->com, rep_origin, transformed_origin);
    double distance2 = 0.0;
    for (int32_t q = 0; q < 3; ++q) {
        const double d = transformed_origin[q] - target_origin[q];
        distance2 += d * d;
    }
    if (sqrt(distance2) > group->site_tol) return -1;
    static const double probes[7][3] = {
        {0.17, 0.08, 0.04}, {-0.11, 0.19, 0.06}, {0.09, -0.07, 0.23},
        {0.71, 0.24, -0.18}, {-0.43, -0.53, 0.42}, {1.17, -0.85, 1.54},
        {3.17, 4.71, -2.33}
    };
    const double tol = 2e-8;
    for (size_t i = 0; i < sizeof(probes) / sizeof(probes[0]); ++i) {
        double x[3], y[3], a[AIM_4C_ALLSPACE_N_VALUES], b[AIM_4C_ALLSPACE_N_VALUES], nn_a, nn_b;
        for (int32_t q = 0; q < 3; ++q) x[q] = rep_origin[q] + probes[i][q];
        aim_sym_apply_point(op, group->com, x, y);
        if (aim_4c_field_point(plan, work, x, a, &nn_a) != AIM_OK ||
            aim_4c_field_point(plan, work, y, b, &nn_b) != AIM_OK) return -2;
        for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
            if (fabs(a[k] - b[k]) > tol * fmax(1.0, fmax(fabs(a[k]), fabs(b[k])))) return 0;
        }
        if (fabs(nn_a - nn_b) > tol * fmax(1.0, fmax(fabs(nn_a), fabs(nn_b)))) return 0;
    }
    return 1;
}

static int aim_4c_regional_field_symmetry(
    const aim_4c_field_plan *plan, aim_4c_field_workspace *work,
    const aim_sym_group *group, int32_t op_index,
    const double rep_origin[3], const double target_origin[3])
{
    return aim_4c_regional_field_symmetry_status(plan, work, group, op_index, rep_origin, target_origin) == 1;
}

static int aim_4c_regional_nuclear_symmetry(
    const aim_4c_regional_field_result *result, const aim_sym_group *group,
    int32_t op_index, int32_t from, int32_t to, int32_t n_atoms)
{
    const int32_t *permutation = group->ops[op_index].atom_perm;
    if (!permutation || group->n_atoms != n_atoms) return 0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        const int32_t b = permutation[a];
        if (b < 0 || b >= n_atoms) return 0;
        const int belongs_from = a == from || result->regions[a].host_basin == from + 1;
        const int belongs_to = b == to || result->regions[b].host_basin == to + 1;
        if (belongs_from != belongs_to) return 0;
    }
    return 1;
}

static int aim_4c_regional_fixes_point(const aim_sym_group *group, const aim_sym_op *op, const double point[3])
{
    double image[3], r2 = 0.0;
    aim_sym_apply_point(op, group->com, point, image);
    for (int32_t q = 0; q < 3; ++q) {
        const double d = image[q] - point[q];
        r2 += d * d;
    }
    return isfinite(r2) && r2 <= 4e-16;
}

/* A site wedge can expose a cyclic rotation subgroup and, when present, its
 * phi-reflection coset. Use only operations which fix this basin attractor
 * and every point-nucleus partition origin individually. The latter keeps
 * the puncture partition unity pointwise invariant; basin and scalar field
 * invariance are checked before any reduced angular measure is accepted. */
static int32_t aim_4c_regional_prepare_fold_mode(
    const aim_sym_group *group, const aim_basin_field *field, aim_4c_regional_sampler *sampler,
    aim_basin_channel_field *channels, int32_t allow_mirror)
{
    channels->phi_fold = 1;
    channels->symmetry_certified = channels->channels_invariant = 0;
    sampler->project_dipole = 0;
    if (!group || group->n_ops < 2 || group->n_ops > AIM_SYM_MAX_OPS) return 1;
    const aim_atom_result *origin = &sampler->atoms[sampler->origin_rows[sampler->origin_slot]];
    aim_sym_site_wedge wedge = {0};
    if (aim_sym_build_site_wedge(group, origin->atom_index, origin->center, &wedge) != AIM_OK) {
        aim_sym_site_wedge_free(&wedge);
        return 1;
    }
    if (allow_mirror && wedge.n_fold_phi == 1 && !wedge.mirror_phi && wedge.mirror_z) {
        double n_mir[3] = {wedge.frame[6], wedge.frame[7], wedge.frame[8]};
        const double n_norm = aim_hypot3(n_mir[0], n_mir[1], n_mir[2]);
        if (n_norm > 0.5) {
            for (int q = 0; q < 3; ++q) n_mir[q] /= n_norm;
            double best_d2 = DBL_MAX;
            double v[3] = {0.0, 0.0, 0.0};
            for (int32_t b = 0; b < field->n_attr; ++b) {
                if (b == field->target) continue;
                const double dx = field->attr_xyz[3 * b + 0] - origin->center[0];
                const double dy = field->attr_xyz[3 * b + 1] - origin->center[1];
                const double dz = field->attr_xyz[3 * b + 2] - origin->center[2];
                const double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 > 1e-12 && d2 < best_d2) {
                    const double dot = dx * n_mir[0] + dy * n_mir[1] + dz * n_mir[2];
                    const double px = dx - dot * n_mir[0];
                    const double py = dy - dot * n_mir[1];
                    const double pz = dz - dot * n_mir[2];
                    if (aim_hypot3(px, py, pz) > 1e-6) {
                        best_d2 = d2;
                        v[0] = px; v[1] = py; v[2] = pz;
                    }
                }
            }
            if (best_d2 == DBL_MAX) {
                const double dot = wedge.frame[0] * n_mir[0] + wedge.frame[1] * n_mir[1] +
                                   wedge.frame[2] * n_mir[2];
                v[0] = wedge.frame[0] - dot * n_mir[0];
                v[1] = wedge.frame[1] - dot * n_mir[1];
                v[2] = wedge.frame[2] - dot * n_mir[2];
            }
            const double p_norm = aim_hypot3(v[0], v[1], v[2]);
            if (p_norm > 1e-6) {
                const double pole_cs[3] = {v[0] / p_norm, v[1] / p_norm, v[2] / p_norm};
                const double e2_cs[3] = {n_mir[0], n_mir[1], n_mir[2]};
                const double e1_cs[3] = {
                    e2_cs[1] * pole_cs[2] - e2_cs[2] * pole_cs[1],
                    e2_cs[2] * pole_cs[0] - e2_cs[0] * pole_cs[2],
                    e2_cs[0] * pole_cs[1] - e2_cs[1] * pole_cs[0]
                };
                memcpy(&wedge.frame[0], e1_cs, sizeof(e1_cs));
                memcpy(&wedge.frame[3], e2_cs, sizeof(e2_cs));
                memcpy(&wedge.frame[6], pole_cs, sizeof(pole_cs));
                wedge.mirror_phi = 1;
                wedge.mirror_z = 0;
                wedge.has_wedge_sector = 1;
                wedge.phi_min = 0.0;
                wedge.phi_max = AIM_PI;
            }
        }
    }
    const double *e1 = &wedge.frame[0], *e2 = &wedge.frame[3], *pole = &wedge.frame[6];
    const int32_t use_phi_mirror = allow_mirror && wedge.mirror_phi;
    if (use_phi_mirror) {
        const int32_t expected_fold = 2 * wedge.n_fold_phi;
        if (!wedge.has_wedge_sector || expected_fold < 2 || expected_fold > AIM_FLOW_WEDGE_MAX_OPS ||
            fabs(wedge.phi_min) > 2e-8 ||
            fabs((wedge.phi_max - wedge.phi_min) - 2.0 * AIM_PI / (double)expected_fold) > 2e-8) goto done;
    }

    int32_t op_index[AIM_SYM_MAX_OPS], n_ops = 0, n_rot_ops = 0, n_mirror_ops = 0;
    double op_angle[AIM_SYM_MAX_OPS];
    uint8_t op_mirror[AIM_SYM_MAX_OPS];
    uint8_t rot_used[AIM_SYM_MAX_OPS] = {0};
    uint8_t mirror_used[AIM_SYM_MAX_OPS] = {0};
    for (int32_t k = 0; k < wedge.n_stab_ops; ++k) {
        const int32_t i = wedge.stab_op_indices[k];
        const aim_sym_op *op = &group->ops[i];
        double local[9], translation2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) translation2 += op->t[q] * op->t[q];
        if (translation2 > 1e-20) continue;
        const double *frame[3] = {e1, e2, pole};
        for (int32_t a = 0; a < 3; ++a) {
            for (int32_t b = 0; b < 3; ++b) {
                double image[3], dot = 0.0;
                aim_sym_apply_vec(op, frame[b], image);
                for (int32_t q = 0; q < 3; ++q) dot += frame[a][q] * image[q];
                local[3 * a + b] = dot;
            }
        }
        if (fabs(local[2]) > 2e-8 || fabs(local[5]) > 2e-8 || fabs(local[6]) > 2e-8 ||
            fabs(local[7]) > 2e-8 || fabs(local[8] - 1.0) > 2e-8) continue;

        const double det2 = local[0] * local[4] - local[1] * local[3];
        int32_t is_rotation = op->det > 0.0 && fabs(det2 - 1.0) <= 2e-8 &&
                              fabs(local[0] - local[4]) <= 2e-8 && fabs(local[1] + local[3]) <= 2e-8;
        int32_t is_phi_mirror = use_phi_mirror && op->det < 0.0 && fabs(det2 + 1.0) <= 2e-8 &&
                                fabs(local[0] + local[4]) <= 2e-8 && fabs(local[1] - local[3]) <= 2e-8;
        if (!is_rotation && !is_phi_mirror) continue;
        if (!aim_4c_regional_fixes_point(group, op, field->attr_xyz + 3u * (size_t)field->target)) continue;
        int fixes = 1;
        for (int32_t q = 0; q < sampler->n_origins; ++q) {
            const double *point = sampler->atoms[sampler->origin_rows[q]].center;
            if (!aim_4c_regional_fixes_point(group, op, point)) { fixes = 0; break; }
        }
        if (!fixes) continue;

        double angle = atan2(local[3], local[0]);
        if (angle < 0.0) angle += 2.0 * AIM_PI;
        if (n_ops >= AIM_SYM_MAX_OPS || !isfinite(angle)) goto done;
        op_index[n_ops] = i;
        op_angle[n_ops] = angle;
        op_mirror[n_ops] = (uint8_t)(is_phi_mirror != 0);
        ++n_ops;
        if (is_phi_mirror) ++n_mirror_ops;
        else ++n_rot_ops;
    }
    /* A site descriptor with an uncertifiable mirror coset may still admit a cyclic subgroup. For that subgroup,
     * discover the order from the actual fixed-origin rotations, independently of the wedge descriptor. */
    const int32_t n_rot = use_phi_mirror ? wedge.n_fold_phi : n_rot_ops;
    const int32_t fold = n_rot * (use_phi_mirror ? 2 : 1);
    if (fold < 2 || fold > AIM_FLOW_WEDGE_MAX_OPS || n_rot < 1 || n_rot_ops != n_rot ||
        n_mirror_ops != (use_phi_mirror ? n_rot : 0) || n_ops != fold) goto done;
    for (int32_t k = 0; k < n_ops; ++k) {
        const double angle = op_angle[k];
        const int32_t slot = (int32_t)lround(angle * n_rot / (2.0 * AIM_PI)) % n_rot;
        if (slot < 0 || slot >= n_rot ||
            fabs(remainder(angle - 2.0 * AIM_PI * slot / n_rot, 2.0 * AIM_PI)) > 2e-8) goto done;
        if (op_mirror[k]) {
            if (mirror_used[slot]) goto done;
            mirror_used[slot] = 1;
        } else {
            if (rot_used[slot]) goto done;
            rot_used[slot] = 1;
        }
    }
    if (use_phi_mirror && !mirror_used[0]) goto done;
    for (int32_t k = 0; k < n_rot; ++k)
        if (!rot_used[k] || (use_phi_mirror && !mirror_used[k])) goto done;

    double average[9] = {0.0};
    for (int32_t k = 0; k < n_ops; ++k) {
        const double *rotation = group->ops[op_index[k]].R;
        for (int32_t q = 0; q < 9; ++q) average[q] += rotation[q] / fold;
    }
    for (int32_t i = 0; i < 3; ++i) {
        double pole_image = 0.0;
        for (int32_t j = 0; j < 3; ++j) pole_image += average[3 * i + j] * pole[j];
        if (!isfinite(pole_image) || fabs(pole_image - pole[i]) > 2e-8) goto done;
        for (int32_t j = 0; j < 3; ++j) {
            double projected = 0.0;
            for (int32_t q = 0; q < 3; ++q) projected += average[3 * i + q] * average[3 * q + j];
            if (!isfinite(average[3 * i + j]) ||
                fabs(average[3 * i + j] - average[3 * j + i]) > 2e-8 ||
                fabs(projected - average[3 * i + j]) > 2e-8) goto done;
            sampler->dipole_projector[3 * i + j] = average[3 * i + j];
        }
    }
    aim_4c_field_workspace work = {0};
    const int32_t workspace_rc = aim_4c_field_workspace_init(&work, sampler->plan);
    int invariant = workspace_rc == AIM_OK;
    for (int32_t k = 0; invariant && k < n_ops; ++k) {
        if (!group->ops[op_index[k]].is_identity &&
            !aim_4c_regional_field_symmetry(sampler->plan, &work, group, op_index[k], origin->center, origin->center))
            invariant = 0;
    }
    aim_4c_field_workspace_free(&work);
    if (invariant) {
        channels->phi_fold = fold;
        channels->symmetry_certified = channels->channels_invariant = 1;
        sampler->project_dipole = 1;
        memcpy(channels->ray_frame, wedge.frame, sizeof(channels->ray_frame));
        memcpy(channels->dipole_projector, sampler->dipole_projector, sizeof(channels->dipole_projector));
    }
done:
    aim_sym_site_wedge_free(&wedge);
    return channels->phi_fold;
}

static int32_t aim_4c_regional_prepare_fold(
    const aim_sym_group *group, const aim_basin_field *field, aim_4c_regional_sampler *sampler,
    aim_basin_channel_field *channels)
{
    const int32_t fold = aim_4c_regional_prepare_fold_mode(group, field, sampler, channels, 1);
    if (fold > 1) return fold;
    return aim_4c_regional_prepare_fold_mode(group, field, sampler, channels, 0);
}

static int32_t aim_4c_regional_extract_mirrors(
    const aim_sym_group *group, double normals_out[32][3])
{
    if (!group || group->n_ops < 2 || !group->ops || !normals_out) return 0;
    int32_t n_mirror = 0;
    for (int32_t k = 0; k < group->n_ops && n_mirror < 32; ++k) {
        const aim_sym_op *op = &group->ops[k];
        if (!(op->det < 0.0)) continue;
        const double t2 = op->t[0] * op->t[0] + op->t[1] * op->t[1] + op->t[2] * op->t[2];
        if (!isfinite(t2) || t2 > 1e-20) continue;
        const double *R = op->R;
        int sym_ok = 1;
        for (int i = 0; i < 3 && sym_ok; ++i) {
            for (int j = 0; j < 3; ++j) {
                if (!isfinite(R[3 * i + j]) || fabs(R[3 * i + j] - R[3 * j + i]) > 1e-8) {
                    sym_ok = 0;
                    break;
                }
            }
        }
        if (!sym_ok) continue;
        const double trace = R[0] + R[4] + R[8];
        if (fabs(trace - 1.0) > 1e-7) continue;
        double P[9];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                P[3 * i + j] = 0.5 * ((i == j ? 1.0 : 0.0) - R[3 * i + j]);
            }
        }
        double proj_err = 0.0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double sq = 0.0;
                for (int q = 0; q < 3; ++q) sq += P[3 * i + q] * P[3 * q + j];
                proj_err += (sq - P[3 * i + j]) * (sq - P[3 * i + j]);
            }
        }
        if (!isfinite(proj_err) || sqrt(proj_err) > 1e-7) continue;
        int best_col = 0;
        double best_n2 = 0.0;
        for (int j = 0; j < 3; ++j) {
            const double n2 = P[j] * P[j] + P[3 + j] * P[3 + j] + P[6 + j] * P[6 + j];
            if (n2 > best_n2) { best_n2 = n2; best_col = j; }
        }
        if (!(best_n2 > 1e-12)) continue;
        const double inv_n = 1.0 / sqrt(best_n2);
        const double n[3] = {
            P[best_col] * inv_n,
            P[3 + best_col] * inv_n,
            P[6 + best_col] * inv_n
        };
        int dup = 0;
        for (int32_t m = 0; m < n_mirror; ++m) {
            const double dot = n[0] * normals_out[m][0] + n[1] * normals_out[m][1] + n[2] * normals_out[m][2];
            if (fabs(dot) > 1.0 - 1e-8) { dup = 1; break; }
        }
        if (!dup) {
            normals_out[n_mirror][0] = n[0];
            normals_out[n_mirror][1] = n[1];
            normals_out[n_mirror][2] = n[2];
            ++n_mirror;
        }
    }
    return n_mirror;
}

static void aim_4c_regional_set_atom(
    aim_atom_result *atom, const aim_h5_4c_field_region *field)
{
    atom->N = field->value[AIM_H5_4C_FIELD_N];
    atom->q = atom->nuclear_charge - atom->N;
    atom->V_BIE = field->V_BIE;
    atom->E_BIE = field->E_BIE;
    memcpy(atom->dipole, field->dipole, sizeof(atom->dipole));
}

/* ---- The axial meridian: the certificate of continuous axial symmetry ------------------------------------------------------------------
 * A linear molecule in a state that is invariant under every rotation about its axis has the same integrand on every meridian, and the
 * azimuthal cubature then evaluates 45 identical lines. The single meridian of aim_basin_cubature_ex replaces them (weight 2 pi, its rays on
 * all the workers) and is used only where that invariance is CERTIFIED here, never assumed from the point group:
 *   1. the group of the run is linear with an axial candidate, and the pole of the certified finite fold of the origin is its axis;
 *   2. the ray origins and the attractor of the basin lie on the axis, and the dipole projector is the projector on it;
 *   3. the 1-RDM of the spinor state is invariant under the SU(2) lifts of rotations by two irrational angles about the axis, measured as for
 *      the finite operations (the leakage of the image out of the occupied space and the commutator with the 1-RDM, each within the state
 *      tolerance of the run, and never above 1e-8, the absolute standard that admits the finite operations to this route), and the external
 *      fields of the state lie along the axis;
 *   4. the field integrand itself, the channels at the seven probe points of the finite operations about the origin of the basin, is
 *      invariant under the same two rotations (2e-8, the tolerance of the finite operations);
 *   5. aim_basin_cubature_axial integrates a few rays at other azimuths and compares them with the meridian (the sentinel); the largest
 *      difference that it measures is added, times 4 pi, to the error of the result, and a meridian that does not meet its budgets is
 *      withdrawn.
 * Anything else, and a state with a correlated pair density, is the full cubature, unchanged, with the reason in the run note.
 * AIM_4C_AXIAL_MERIDIAN=off forces the full cubature. */
static int32_t aim_4c_regional_axial_mode(int *enabled)
{
    const char *env = getenv("AIM_4C_AXIAL_MERIDIAN");
    *enabled = 1;
    if (!env || !env[0] || strcmp(env, "auto") == 0) return AIM_OK;
    if (strcmp(env, "off") == 0) { *enabled = 0; return AIM_OK; }
    aim_error_detail_set("AIM_4C_AXIAL_MERIDIAN must be auto or off, not '%s'", env);
    return AIM_ERR_ARG;
}

static void aim_4c_regional_axis_rotation(const double axis[3], double angle, double R[9])
{
    const double c = cos(angle), s = sin(angle), k = 1.0 - c;
    const double x = axis[0], y = axis[1], z = axis[2];
    R[0] = c + k * x * x;     R[1] = k * x * y - s * z; R[2] = k * x * z + s * y;
    R[3] = k * y * x + s * z; R[4] = c + k * y * y;     R[5] = k * y * z - s * x;
    R[6] = k * z * x - s * y; R[7] = k * z * y + s * x; R[8] = c + k * z * z;
}

static double aim_4c_regional_axis_distance(const aim_sym_group *group, const double p[3])
{
    const double d[3] = {p[0] - group->com[0], p[1] - group->com[1], p[2] - group->com[2]};
    const double along = d[0] * group->linear_dir[0] + d[1] * group->linear_dir[1] + d[2] * group->linear_dir[2];
    return aim_hypot3(d[0] - along * group->linear_dir[0], d[1] - along * group->linear_dir[1], d[2] - along * group->linear_dir[2]);
}

/* the checks 1 (first half) and 3: those of the state and the group, once per region; `tols` are the tolerances of the run's symmetry state
 * (NULL: the run has none, and nothing is certified) */
void aim_4c_regional_axial_state_cert(
    const aim_4c_field_plan *plan, const aim_sym_group *group, const aim_sym_tols *tols, aim_4c_axial_cert *cert)
{
    memset(cert, 0, sizeof(*cert));
    cert->evaluated = 1;
    if (!group || group->n_ops < 2 || !group->is_linear || !group->is_axial_exact ||
        !(fabs(group->linear_dir[0]) + fabs(group->linear_dir[1]) + fabs(group->linear_dir[2]) > 0.0)) {
        (void)snprintf(cert->reason, sizeof(cert->reason), "the molecule is not linear with an axial candidate group");
        return;
    }
    if (!tols || !(tols->state_tol > 0.0) || !isfinite(tols->state_tol)) {
        (void)snprintf(cert->reason, sizeof(cert->reason), "the run has no certified four-component symmetry state");
        return;
    }
    /* the finite operations are admitted to this route at 1e-8 absolute whatever the state tolerance: the continuous group is held to that too */
    const double density_tol = fmin(tols->state_tol, 1e-8);
    cert->tolerance = density_tol;
    double geom = group->geom_tol > 0.0 ? 10.0 * group->geom_tol : 1e-6;
    if (geom < 1e-9) geom = 1e-9;
    aim_sym_spinor_report rep;
    char why[200];
    const int32_t rc = aim_sym_spinor_axial_check(plan->density, group->linear_dir, group->com, geom, tols->field_tol, &rep, why, sizeof(why));
    if (rc != AIM_OK) {
        (void)snprintf(cert->reason, sizeof(cert->reason), "the 1-RDM cannot be tested under a continuous rotation: %.120s", why[0] ? why : "no reason given");
        return;
    }
    cert->res_leak = rep.res_leak;
    cert->res_occupation = rep.res_occupation;
    cert->res_closure = rep.res_closure;
    if (!rep.closed || !(rep.res_leak <= density_tol) || !(rep.res_occupation <= density_tol)) {
        (void)snprintf(cert->reason, sizeof(cert->reason),
                       "the 1-RDM is not invariant under a rotation about the axis (leakage %.1e, commutator %.1e, tolerance %.1e)",
                       rep.res_leak, rep.res_occupation, density_tol);
        return;
    }
    cert->ok = 1;
}

/* the check 4, at one origin (a point of the axis): the field channels at the probe points about it, under two rotations about the axis.
 * 1: invariant; 0: the channels differ; -1: the origin is not on the axis (the rotation moves it: nothing was evaluated); -2: the field could
 * not be evaluated. */
int aim_4c_regional_axial_probe(const aim_4c_field_plan *plan, const aim_sym_group *group, const double origin[3])
{
    static const double angles[2] = {0.731829405193728, 2.173654981234567};
    aim_4c_field_workspace work = {0};
    if (aim_4c_field_workspace_init(&work, plan) != AIM_OK) return -2;
    int ok = 1;
    for (int k = 0; k < 2 && ok == 1; ++k) {
        aim_sym_op ops[2];
        memset(ops, 0, sizeof(ops));
        ops[0] = group->ops[0];
        aim_4c_regional_axis_rotation(group->linear_dir, angles[k], ops[1].R);
        ops[1].det = 1.0;
        aim_sym_group g2 = *group;
        g2.n_ops = 2;
        g2.ops = ops;
        ok = aim_4c_regional_field_symmetry_status(plan, &work, &g2, 1, origin, origin);
    }
    aim_4c_field_workspace_free(&work);
    return ok;
}

/* the checks 1 (second half) and 2, of one origin: the pole of its certified fold is the axis and its projector the projector on it, the
 * origins and every attractor lie on the axis */
static int aim_4c_regional_axial_origin_ok(
    const aim_sym_group *group, const aim_basin_channel_field *channels, const aim_basin_field *field,
    const aim_4c_regional_sampler *sampler, char *reason, size_t cap)
{
    const double *pole = &channels->ray_frame[6];
    const double *ax = group->linear_dir;
    /* the pole is the axis up to sign: their cross product, not the cosine of their angle (which is 1 - 1e-8 at a tilt of 1.4e-4 rad) */
    if (!(aim_hypot3(pole[1] * ax[2] - pole[2] * ax[1], pole[2] * ax[0] - pole[0] * ax[2], pole[0] * ax[1] - pole[1] * ax[0]) <= 1e-8)) {
        (void)snprintf(reason, cap, "the pole of the certified fold is not the molecular axis");
        return 0;
    }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (fabs(channels->dipole_projector[3 * i + j] - pole[i] * pole[j]) > 1e-8) {
                (void)snprintf(reason, cap, "the dipole projector of the certified fold is not the projector on the axis");
                return 0;
            }
    const double site_tol = group->site_tol > 0.0 ? group->site_tol : 1e-6;
    for (int32_t q = 0; q < sampler->n_origins; ++q) {
        if (aim_4c_regional_axis_distance(group, sampler->atoms[sampler->origin_rows[q]].center) > site_tol) {
            (void)snprintf(reason, cap, "a ray origin of the basin lies off the axis");
            return 0;
        }
    }
    /* the ownership of a point depends on every attractor, not only on the target's */
    for (int32_t a = 0; a < field->n_attr; ++a) {
        if (aim_4c_regional_axis_distance(group, field->attr_xyz + 3u * (size_t)a) > site_tol) {
            (void)snprintf(reason, cap, "an attractor of the molecule lies off the axis");
            return 0;
        }
    }
    return 1;
}

/* The far radius that the channel budget asks for. The rays of a basin are scanned for their ownership out to a far radius, and beyond
 * it a ray is taken to stay inside its basin; the volume channels (the nuclear attraction, the electron-electron field energy and the
 * nuclear repulsion) carry the algebraic tails A_k / r^2 of the total charges, so what is integrated beyond that radius, and where the
 * rays that leave their basin there are cut, has an error that is a fixed fraction of the tail, about eps A / r_far, the same for the
 * three channels, and it does not shrink with the budget unless the radius grows. The amplitudes are the charge products of the pair
 * fields (the self terms are not in them): N Z, N (N - 1) / 2 and the sum over i < j of Z_i Z_j; their sum is 9.6e3 for AuH and 4.4e4
 * for Au2. eps is 1e-3 (measured on H2 over the radii 8 to 3.2e5 bohr: 2e-5 to 3.3e-4 of the tail, the three channels in the ratio of their
 * amplitudes), and the tail is held to a tenth of the budget of a channel: r = 1e-2 A / budget, up to 3e4 bohr (beyond that the last
 * panel of the compactified tail is badly conditioned and the coordinate box is near). */
static double aim_4c_regional_far_radius(const aim_wfx_4c_density *density, double channel_budget)
{
    double z_total = 0.0, nn_pairs = 0.0;
    for (int32_t i = 0; i < density->n_atoms; ++i) {
        const double z = density->atomic_Z[i];
        nn_pairs += z_total * z;
        z_total += z;
    }
    const double n = density->electron_count;
    const double amplitude = fabs(n * z_total) + 0.5 * fabs(n * (n - 1.0)) + fabs(nn_pairs);
    if (!(channel_budget > 0.0) || !isfinite(amplitude) || !(amplitude > 0.0)) return 0.0;
    const double r = 1e-2 * amplitude / channel_budget;
    return r > 3e4 ? 3e4 : r;
}

static int32_t aim_4c_regional_integrate_one(
    aim_ctx *ctx, const aim_4c_field_plan *plan, const aim_basin_field *ownership,
    const aim_sym_group *group, double unit, int32_t target, uint32_t operator_flag, double population_tolerance,
    double energy_tolerance, int64_t max_rays, aim_4c_regional_field_result *result, int32_t row,
    int32_t profile_enabled, int64_t profile_started_ns)
{
    aim_h5_4c_adaptive_region *region = &result->regions[row];
    aim_atom_result *atom = &result->atoms[row];
    aim_4c_regional_sampler sampler = {0};
    sampler.plan = plan;
    sampler.atoms = result->atoms;
    sampler.profile_enabled = profile_enabled;
    sampler.region_row = row;
    sampler.target = target;
    sampler.profile_started_ns = profile_started_ns;
    if (profile_enabled) {
        sampler.profile_worker_count = aim_ctx_num_threads(ctx);
        if (sampler.profile_worker_count < 1) sampler.profile_worker_count = 1;
        if ((size_t)sampler.profile_worker_count <= SIZE_MAX / sizeof(*sampler.profile_workers)) {
            sampler.profile_workers =
                (aim_4c_regional_profile_worker *)calloc((size_t)sampler.profile_worker_count,
                                                          sizeof(*sampler.profile_workers));
        }
        if (sampler.profile_workers) {
            for (int32_t i = 0; i < sampler.profile_worker_count; ++i)
                sampler.profile_workers[i].last_ns = profile_started_ns;
        } else {
            sampler.profile_worker_count = 0;
            fprintf(stderr,
                "aim-4c-regional-profile stage=panel-cadence status=disabled reason=worker-clock-allocation\n");
        }
    }
    memcpy(sampler.dipole_origin, atom->center, sizeof(sampler.dipole_origin));

    aim_basin_channel_field channels = {0};
    channels.shared = &sampler;
    channels.n_channels = AIM_4C_REGIONAL_CHANNELS;
    channels.workspace_create = aim_4c_regional_workspace_create;
    channels.workspace_destroy = aim_4c_regional_workspace_destroy;
    channels.sample = aim_4c_regional_sample;
    channels.workspace_worker_id = aim_4c_regional_workspace_worker_id;
    if (profile_enabled) {
        channels.workspace_work = aim_4c_regional_workspace_work;
        channels.panel_progress = aim_4c_regional_panel_progress;
    }

    aim_basin_field field = *ownership;
    field.target = target;
    field.channels = &channels;
    {
        /* per origin the channel budget is energy_tolerance / 5 shared by the origins of the region (below), the same for every origin */
        const double far_radius = aim_4c_regional_far_radius(plan->density, energy_tolerance / 5.0);
        if (far_radius > field.ray_far_min) field.ray_far_min = far_radius;
    }

    aim_ray_tol tolerance = {0};
    tolerance.N = population_tolerance;
    tolerance.E = energy_tolerance;
    tolerance.L = fmin(1e-5, population_tolerance);
    tolerance.n_channels = AIM_4C_REGIONAL_CHANNELS;
    /* Five channels enter the selected total: T, Vne, Vnn, C and G/B.
     * Check every diagnostic endpoint and volume channel at that same budget. */
    for (int32_t k = 0; k <= AIM_4C_REGIONAL_VNN; ++k)
        tolerance.channel_abs[k] = energy_tolerance / 5.0;
    double extent = 1.0;
    for (int32_t a = 0; a < field.n_center; ++a) {
        double r2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) {
            const double d = field.center_xyz[3u * (size_t)a + (size_t)q] - sampler.dipole_origin[q];
            r2 += d * d;
        }
        extent = fmax(extent, sqrt(r2));
    }
    for (int32_t q = 0; q < 3; ++q)
        tolerance.channel_abs[AIM_4C_REGIONAL_DIPOLE_X + q] = population_tolerance * extent;

    int32_t *origins = (int32_t *)malloc((size_t)result->n_rows * sizeof(*origins));
    if (!origins) {
        free(sampler.profile_workers);
        return AIM_ERR_NOMEM;
    }
    origins[0] = row;
    int32_t n_origins = 1;
    for (int32_t i = 0; i < result->n_rows; ++i) {
        if (!result->regions[i].active_region && result->regions[i].host_basin == row + 1)
            origins[n_origins++] = i;
    }
    sampler.origin_rows = origins;
    sampler.n_origins = n_origins;
    aim_ray_tol part_tolerance = tolerance;
    part_tolerance.N /= n_origins;
    part_tolerance.E /= n_origins;
    part_tolerance.L /= n_origins;
    for (int32_t k = 0; k < AIM_4C_REGIONAL_CHANNELS; ++k)
        part_tolerance.channel_abs[k] /= n_origins;

    aim_ray_accum total = {0};
    aim_basin_report report = {0};
    total.n_channels = AIM_4C_REGIONAL_CHANNELS;
    report.converged = 1;
    int32_t rc = AIM_OK;
    aim_4c_axial_cert axial_cert;
    memset(&axial_cert, 0, sizeof(axial_cert));
    int64_t profile_stage_ns = profile_enabled ? aim_sym_now_ns() : 0;
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "owner-start", AIM_OK, row, target, -1);
    /* Each quadrature is over the same exact basin with its partition weight.
     * The per-origin errors share the region budget and are added absolutely. */
    for (int32_t i = 0; i < n_origins; ++i) {
        sampler.origin_slot = i;
        const aim_atom_result *ray_origin = &result->atoms[origins[i]];
        memcpy(field.origin, ray_origin->center, sizeof(field.origin));
        field.origin_Z = ray_origin->atom_index >= 0 ? plan->density->atomic_Z[ray_origin->atom_index] : 0.0;
        field.origin_zeta = (ray_origin->atom_index >= 0 && plan->density->nuclear_zeta)
            ? plan->density->nuclear_zeta[ray_origin->atom_index] : 0.0;
        aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                      "origin-fold-begin", AIM_OK, row, target, origins[i]);
        const int32_t fold = aim_4c_regional_prepare_fold(group, &field, &sampler, &channels);
        /* the route of this origin: the single axial meridian where the continuous axial symmetry is certified (see above), else the full cubature */
        channels.axial_meridian = 0;
        char axial_reason[200];
        axial_reason[0] = '\0';
        if (fold > 1) {
            int axial_enabled = 1;
            rc = aim_4c_regional_axial_mode(&axial_enabled);
            if (rc != AIM_OK) break;
            if (!axial_enabled) {
                (void)snprintf(axial_reason, sizeof(axial_reason), "switched off by AIM_4C_AXIAL_MERIDIAN=off");
            } else {
                if (!axial_cert.evaluated) {
                    const aim_sym_state *axial_state = aim_sym_state_installed(ctx);
                    const int axial_have = axial_state && axial_state->kind == AIM_SYM_KIND_4C;
                    aim_4c_regional_axial_state_cert(plan, group, axial_have ? &axial_state->tols : NULL, &axial_cert);
                }
                if (!axial_cert.ok) (void)snprintf(axial_reason, sizeof(axial_reason), "%s", axial_cert.reason);
                else if (!aim_4c_regional_axial_origin_ok(group, &channels, &field, &sampler, axial_reason, sizeof(axial_reason))) { /* named */ }
                else {
                    const int probe = aim_4c_regional_axial_probe(plan, group, sampler.atoms[sampler.origin_rows[sampler.origin_slot]].center);
                    if (probe == 1) channels.axial_meridian = 1;
                    else
                        (void)snprintf(axial_reason, sizeof(axial_reason), "%s",
                                       probe == 0 ? "the field channels differ at the probe points under a rotation about the axis"
                                       : probe == -1 ? "the ray origin lies off the axis"
                                       : "the field could not be evaluated at the probe points");
                }
            }
        } else {
            (void)snprintf(axial_reason, sizeof(axial_reason), "no certified finite fold at this origin");
        }
        aim_ray_accum part = {0};
        aim_basin_report measured = {0};
        aim_cubature_route route;
        memset(&route, 0, sizeof(route));
        aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                      "origin-fold-ready", AIM_OK, row, target, origins[i]);
        aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                      "origin-start", AIM_OK, row, target, origins[i]);
        aim_basin_view *view = unit < 1.0 ? aim_basin_view_create(&field, unit) : NULL;
        if (unit < 1.0 && !view) { rc = AIM_ERR_NOMEM; break; }
        const aim_basin_field *scaled = view ? aim_basin_view_field(view) : &field;
        rc = aim_basin_cubature_ex(ctx, scaled, &part_tolerance, max_rays / n_origins, &part, &measured, &route);
        aim_basin_view_destroy(view);
        channels.axial_meridian = 0;
        if (profile_enabled)
            fprintf(stderr, "aim-4c-regional-profile stage=cubature-route region=%d owner=%d origin=%d route=%s meridian_lines=%lld "
                            "sentinel_rays=%lld sentinel_worst=%.3g ray_far_min=%.4g rays_scanned_past_default_far=%lld "
                            "rays_with_ownership_change_past_it=%lld status=%d%s%s\n",
                    (int)row, (int)target, (int)origins[i], route.kind == 1 ? "axial-meridian" : "full-cubature",
                    (long long)route.n_lines, (long long)route.n_sentinel_rays, route.sentinel_worst, field.ray_far_min,
                    (long long)part.work.n_far_scan_rays, (long long)part.work.n_far_crossing_rays, (int)rc,
                    route.withdrawn ? " withdrawn: " : (axial_reason[0] ? " axial not used: " : ""),
                    route.withdrawn ? route.note : axial_reason);
        const int32_t profile_rc = rc != AIM_OK ? rc : measured.converged ? AIM_OK : AIM_ERR_CONVERGE;
        aim_4c_regional_profile_cubature(profile_enabled, profile_started_ns, profile_rc, row, target,
                                         origins[i], &measured, &part);
        aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                      "origin-done", profile_rc, row, target, origins[i]);
        if (rc != AIM_OK) break;
        if (!measured.converged || part.n_unresolved_nodes || part.n_unresolved_rays || part.n_unlisted_max_nodes ||
            part.n_coordinate_limit_events || part.n_channels != AIM_4C_REGIONAL_CHANNELS) {
            int32_t worst = -1;
            double ratio = (measured.radial_error_N + measured.angular_error_N) / part_tolerance.N;
            for (int32_t k = 0; k < AIM_4C_REGIONAL_CHANNELS; ++k) {
                const double e = (part.err_channel[k] + part.angular_error_channel[k]) / part_tolerance.channel_abs[k];
                if (e > ratio) { ratio = e; worst = k; }
            }
            aim_error_detail_set("%s4c region %d origin %d unresolved: rays=%lld points=%lld panels=%d final_radial_panels=%d owner_nodes=%lld owner_rays=%lld unlisted_maxima=%lld coordinate_events=%lld worst_channel=%d error_over_budget=%.9g",
                aim_basin_budget_spent(&field) ? "the wall-clock budget (--max-seconds) was spent; " : "",
                (int)row, (int)origins[i], (long long)measured.n_rays, (long long)measured.n_points,
                (int)measured.n_unconverged_panels, (int)part.n_unconverged,
                (long long)part.n_unresolved_nodes, (long long)part.n_unresolved_rays,
                (long long)part.n_unlisted_max_nodes, (long long)part.n_coordinate_limit_events, (int)worst, ratio);
            rc = AIM_ERR_CONVERGE;
            break;
        }
        if (measured.n_points < 0 || measured.n_points > INT64_MAX - report.n_points ||
            measured.n_unconverged_panels < 0 || measured.n_unconverged_panels > INT32_MAX - report.n_unconverged_panels) {
            rc = AIM_ERR_RANGE;
            break;
        }
        if (route.kind == 1) {
            ++result->n_axial_origins;
            result->axial_lines += route.n_lines;
            if (route.sentinel_worst > result->axial_sentinel_worst) result->axial_sentinel_worst = route.sentinel_worst;
            if (result->axial_tolerance == 0.0) {
                result->axial_res_leak = axial_cert.res_leak;
                result->axial_res_occupation = axial_cert.res_occupation;
                result->axial_tolerance = axial_cert.tolerance;
            }
        } else {
            ++result->n_full_origins;
            if (route.withdrawn) ++result->n_axial_withdrawn;
            if (!result->axial_note[0] || (route.withdrawn && strncmp(result->axial_note, "WITHDRAWN", 9) != 0))
                (void)snprintf(result->axial_note, sizeof(result->axial_note), "%s%s",
                               route.withdrawn ? "WITHDRAWN: " : "", route.withdrawn ? route.note : axial_reason);
        }
        report.n_points += measured.n_points;
        if (fold > 1) {
            ++result->n_folded_origins;
            if (fold > result->max_phi_fold) result->max_phi_fold = fold;
        }
        report.n_unconverged_panels += measured.n_unconverged_panels;
        report.radial_error_N += measured.radial_error_N;
        report.angular_error_N += measured.angular_error_N;
        total.N += part.N;
        total.vol += part.vol;
        for (int32_t k = 0; k < AIM_4C_REGIONAL_CHANNELS; ++k) {
            total.channel[k] += part.channel[k];
            total.err_channel[k] += part.err_channel[k];
            total.angular_error_channel[k] += part.angular_error_channel[k];
        }
    }
    free(origins);
    free(sampler.profile_workers);
    if (rc != AIM_OK) {
        aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                      "owner-failed", rc, row, target, -1);
        return rc;
    }
    if (total.n_channels != AIM_4C_REGIONAL_CHANNELS) {
        aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                      "owner-channel-mismatch", AIM_ERR_CONVERGE, row, target, -1);
        return AIM_ERR_CONVERGE;
    }
    const int32_t radial = AIM_H5_4C_FIELD_ESTIMATE_RADIAL;
    const int32_t angular = AIM_H5_4C_FIELD_ESTIMATE_ANGULAR;
    region->field.value[AIM_H5_4C_FIELD_N] = total.N;
    region->estimator_error[radial][AIM_H5_4C_FIELD_N] = report.radial_error_N;
    region->estimator_error[angular][AIM_H5_4C_FIELD_N] = report.angular_error_N;
    int converged = report.converged && !total.n_unresolved_nodes &&
                    isfinite(total.N) && total.N >= 0.0;
    for (int32_t k = 1; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
        region->field.value[k] = total.channel[k - 1];
        region->estimator_error[radial][k] = total.err_channel[k - 1];
        region->estimator_error[angular][k] = total.angular_error_channel[k - 1];
    }
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
        const double r = region->estimator_error[radial][k], a = region->estimator_error[angular][k];
        const double limit = k == AIM_H5_4C_FIELD_N ? tolerance.N : tolerance.channel_abs[k - 1];
        region->field.error[k] = r + a;
        if (!isfinite(region->field.value[k]) || !isfinite(r) || !isfinite(a) ||
            r < 0.0 || a < 0.0 || r + a > limit) converged = 0;
    }
    region->field.V_nn_field = total.channel[AIM_4C_REGIONAL_VNN];
    region->estimator_V_nn_error[radial] = total.err_channel[AIM_4C_REGIONAL_VNN];
    region->estimator_V_nn_error[angular] = total.angular_error_channel[AIM_4C_REGIONAL_VNN];
    region->field.V_nn_error = region->estimator_V_nn_error[radial] + region->estimator_V_nn_error[angular];
    if (!isfinite(region->field.V_nn_field) || !isfinite(region->field.V_nn_error) ||
        region->estimator_V_nn_error[radial] < 0.0 || region->estimator_V_nn_error[angular] < 0.0 ||
        region->field.V_nn_error > tolerance.channel_abs[AIM_4C_REGIONAL_VNN]) converged = 0;
    for (int32_t q = 0; q < 3; ++q) {
        const int32_t k = AIM_4C_REGIONAL_DIPOLE_X + q;
        region->field.dipole[q] = total.channel[k];
        region->estimator_dipole_error[radial][q] = total.err_channel[k];
        region->estimator_dipole_error[angular][q] = total.angular_error_channel[k];
        region->field.dipole_error[q] = total.err_channel[k] + total.angular_error_channel[k];
        if (!isfinite(region->field.dipole[q]) || !isfinite(region->field.dipole_error[q]) ||
            total.err_channel[k] < 0.0 || total.angular_error_channel[k] < 0.0 ||
            region->field.dipole_error[q] > tolerance.channel_abs[k]) converged = 0;
    }

    const double *value = region->field.value;
    region->field.V_BIE = value[AIM_H5_4C_FIELD_VNE_FIELD] + region->field.V_nn_field +
                         value[AIM_H5_4C_FIELD_C_VOLUME];
    if (operator_flag == AIM_4C_BIE_GAUNT) region->field.V_BIE += value[AIM_H5_4C_FIELD_G_VOLUME];
    if (operator_flag == AIM_4C_BIE_BREIT) region->field.V_BIE += value[AIM_H5_4C_FIELD_B_VOLUME];
    region->field.E_BIE = value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + region->field.V_BIE;
    if (!isfinite(region->field.E_BIE) || !isfinite(region->field.V_BIE)) converged = 0;
    region->n_points = report.n_points;
    region->n_unconverged = report.n_unconverged_panels;
    region->metadata_flags |= AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR | AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR;
    region->convergence_status = converged ? AIM_H5_4C_FIELD_REGION_CONVERGED : AIM_H5_4C_FIELD_REGION_UNCONVERGED;

    aim_4c_regional_set_atom(atom, &region->field);
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "owner-done", converged ? AIM_OK : AIM_ERR_CONVERGE, row, target, -1);
    /* The legacy isodensity volume threshold cannot be taken on weighted
     * densities. It remains unavailable for a multi-origin region. */
    atom->volume = n_origins == 1 ? total.vol : NAN;
    result->errors[row].radial_error_N = report.radial_error_N;
    result->errors[row].n_points = report.n_points;
    result->errors[row].n_unconverged_panels = report.n_unconverged_panels;
    return converged ? AIM_OK : AIM_ERR_CONVERGE;
}

static void aim_4c_regional_copy(
    aim_4c_regional_field_result *result, int32_t from, int32_t to, const aim_sym_op *op, int32_t op_index)
{
    const aim_h5_4c_adaptive_region *source = &result->regions[from];
    aim_h5_4c_adaptive_region *target = &result->regions[to];
    const int32_t atom_index = target->field.atom_index;
    double origin[3];
    memcpy(origin, target->dipole_origin, sizeof(origin));
    *target = *source;
    target->field.atom_index = atom_index;
    target->basin_row_index = to;
    target->representative_region_index = from;
    target->symmetry_operation_index = op_index;
    target->metadata_flags |= AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP;
    target->n_points = 0;
    memcpy(target->dipole_origin, origin, sizeof(origin));
    memcpy(target->symmetry_R, op->R, sizeof(target->symmetry_R));
    aim_sym_apply_vec(op, source->field.dipole, target->field.dipole);
    for (int32_t q = 0; q < 3; ++q) {
        target->field.dipole_error[q] = 0.0;
        for (int32_t j = 0; j < 3; ++j)
            target->field.dipole_error[q] += fabs(op->R[3 * q + j]) * source->field.dipole_error[j];
        for (int32_t e = 0; e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e) {
            if (!isfinite(source->estimator_dipole_error[e][0])) continue;
            target->estimator_dipole_error[e][q] = 0.0;
            for (int32_t j = 0; j < 3; ++j)
                target->estimator_dipole_error[e][q] += fabs(op->R[3 * q + j]) *
                                                        source->estimator_dipole_error[e][j];
        }
    }
    aim_4c_regional_set_atom(&result->atoms[to], &target->field);
    result->atoms[to].volume = result->atoms[from].volume;
    result->errors[to] = result->errors[from];
    result->errors[to].n_points = 0;
}

static int32_t aim_4c_regional_sum(
    const aim_wfx_4c_density *density, aim_4c_regional_field_result *result,
    double population_tolerance, double energy_tolerance, uint32_t operator_flag)
{
    aim_4c_allspace_field_result *aggregate = &result->aggregate;
    aggregate->n_regions = result->n_rows;
    aggregate->radial_order = aggregate->angular_points = -1;
    aggregate->plane_max_abs_grad = aggregate->plane_max_abs_flux = aggregate->orbital_tolerance = NAN;
    aggregate->exterior_V_nn = aggregate->symmetric_V_ne = NAN;
    double omitted_repulsion;
    int32_t n_external;
    int32_t rc = aim_center_repulsion(density->n_atoms, density->atomic_Z, density->atom_xyz, density->center_role,
                                     &aggregate->reference_V_nn, &omitted_repulsion, &n_external);
    if (rc != AIM_OK) return rc;
    if (n_external != 0 || omitted_repulsion != 0.0) return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < result->n_rows; ++i) {
        const aim_h5_4c_adaptive_region *r = &result->regions[i];
        if (!r->active_region) continue;
        if (r->convergence_status != AIM_H5_4C_FIELD_REGION_CONVERGED) return AIM_ERR_CONVERGE;
        for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
            aggregate->value[k] += r->field.value[k];
            aggregate->error[k] += r->field.error[k];
        }
        aggregate->V_nn_field += r->field.V_nn_field;
        aggregate->V_nn_error += r->field.V_nn_error;
        if (r->n_points < 0 || r->n_points > INT64_MAX - aggregate->n_points) return AIM_ERR_RANGE;
        aggregate->n_points += r->n_points;
    }
    const double *error = aggregate->error;
    const double total_error = error[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] + error[AIM_4C_ALLSPACE_VNE_FIELD] +
                               error[AIM_4C_ALLSPACE_C_VOLUME] + aggregate->V_nn_error +
                               (operator_flag == AIM_4C_BIE_GAUNT ? error[AIM_4C_ALLSPACE_G_VOLUME] :
                                operator_flag == AIM_4C_BIE_BREIT ? error[AIM_4C_ALLSPACE_B_VOLUME] : 0.0);
    if (!aim_all_finite(aggregate->value, AIM_4C_ALLSPACE_N_VALUES) ||
        !aim_all_finite(error, AIM_4C_ALLSPACE_N_VALUES) || !isfinite(aggregate->V_nn_field) ||
        !isfinite(aggregate->V_nn_error) || !isfinite(total_error) || total_error > energy_tolerance ||
        error[AIM_4C_ALLSPACE_N] > population_tolerance) return AIM_ERR_CONVERGE;
    return AIM_OK;
}

typedef struct aim_4c_guide_user {
    const aim_density_source *src;
} aim_4c_guide_user;

static void aim_4c_guide_log_density(
    const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const aim_4c_guide_user *u = (const aim_4c_guide_user *)user;
    aim_basin_stats_add(AIM_STAT_GUIDE_CALLS, 1);
    double rho = 0.0, grad[3] = {0.0, 0.0, 0.0};
    const int32_t st = u->src->eval(u->src->user, x, 1, scratch, &rho, grad, NULL);
    if (st != AIM_OK || !(rho > 0.0) || !isfinite(rho) || !aim_all_finite(grad, 3)) {
        *ln_rho = -1e300;
        g[0] = g[1] = g[2] = 0.0;
        return;
    }
    *ln_rho = log(rho);
    for (int q = 0; q < 3; ++q) g[q] = grad[q] / rho;
}

static int32_t aim_4c_guide_log_hessian(
    const void *user, const double x[3], double *scratch, double H[9])
{
    const aim_4c_guide_user *u = (const aim_4c_guide_user *)user;
    aim_basin_stats_add(AIM_STAT_GUIDE_CALLS, 1);
    double rho = 0.0, grad[3], hess[9];
    const int32_t rc = u->src->eval(u->src->user, x, 2, scratch, &rho, grad, hess);
    if (rc != AIM_OK) return rc;
    if (!(rho > 1e-300) || !isfinite(rho) || !aim_all_finite(grad, 3) || !aim_all_finite(hess, 9))
        return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        const double gi = grad[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (grad[j] / rho);
    }
    return aim_all_finite(H, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static double aim_4c_guide_density(const void *user, const double x[3], double *scratch)
{
    const aim_4c_guide_user *u = (const aim_4c_guide_user *)user;
    double rho = 0.0;
    return u->src->eval(u->src->user, x, 0, scratch, &rho, NULL, NULL) == AIM_OK && isfinite(rho) ? rho : 0.0;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfx_4c_bie_regional_field(
    aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_cp *cps,
    const aim_cp_search_report *search, uint32_t operator_flag,
    double population_tolerance, double energy_tolerance, int64_t max_rays,
    aim_4c_regional_field_result *result)
{
    aim_error_detail_clear();
    if (!result) return AIM_ERR_ARG;
    memset(result, 0, sizeof(*result));
    if (!ctx || !density || !cps || !search || !isfinite(population_tolerance) ||
        population_tolerance <= 0.0 || !isfinite(energy_tolerance) || energy_tolerance <= 0.0 || max_rays < 0)
        return AIM_ERR_ARG;
    if (operator_flag != AIM_4C_BIE_COULOMB && operator_flag != AIM_4C_BIE_GAUNT &&
        operator_flag != AIM_4C_BIE_BREIT) return AIM_ERR_UNSUPPORTED;
    const int32_t nattr = search->counts_nbrc[0];
    if (nattr <= 0 || nattr > search->n_written || nattr > INT32_MAX / 3 ||
        search->n_written != search->n_found || search->n_degenerate || search->n_local_test_failed ||
        (search->status_flags & ~AIM_CPS_BELOW_FLOOR_ZEROS)) return AIM_ERR_CONVERGE;

    const int32_t profile_enabled = aim_4c_regional_profile_requested();
    const int64_t profile_started_ns = profile_enabled ? aim_sym_now_ns() : 0;
    int64_t profile_stage_ns = profile_started_ns;
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "begin", AIM_OK, -1, -1, -1);
    aim_4c_field_plan plan = {0};
    aim_4c_field_workspace symmetry_workspace = {0};
    aim_sym_group group = {0};
    aim_sym_orbits orbits = {0};
    double *attr_xyz = NULL, *cap = NULL;
    double *guide_att_xyz = NULL, *guide_att_cap = NULL;
    aim_4c_guide_user guide_user = {0};
    aim_basin_field guide_field = {0};
    double mirror_normals[32][3];
    int32_t *rows = NULL, *rep = NULL, *operations = NULL;
    int32_t rc = aim_4c_field_plan_init(&plan, density);
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "plan-ready", rc, -1, -1, -1);
    if (rc != AIM_OK) goto done;
    {   /* an unknown value of the route switch is a refusal, whatever the symmetry of the run */
        int axial_switch = 1;
        rc = aim_4c_regional_axial_mode(&axial_switch);
        if (rc != AIM_OK) goto done;
    }
    if (plan.basis.fast && plan.basis.fast_primary) {
        /* The fast engine, when it is the primary one, is named in the run notes (CONVENTIONS.md) */
        char note[640]; /* the longest text with the 255 characters of the double-double check */
        aim_4c_regional_field_engine_note(&plan, density, 0, 0, note, sizeof(note));
        aim_4c_regional_note(ctx, "4c field engine", note, 0);
    }
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "attractors-begin", AIM_OK, -1, -1, -1);
    attr_xyz = (double *)malloc(3u * (size_t)nattr * sizeof(double));
    cap = (double *)malloc((size_t)nattr * sizeof(double));
    rows = (int32_t *)malloc((size_t)nattr * sizeof(int32_t));
    rep = (int32_t *)malloc((size_t)nattr * sizeof(int32_t));
    operations = (int32_t *)malloc((size_t)nattr * sizeof(int32_t));
    if (!attr_xyz || !cap || !rows || !rep || !operations) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    rc = aim_4c_regional_attractors(density, cps, search, attr_xyz, cap);
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "attractors-ready", rc, -1, -1, -1);
    if (rc != AIM_OK) goto done;

    aim_basin_field field = {0};
    field.user = &plan;
    field.n_scratch = plan.source.n_scratch;
    if (plan.basis.fast) plan.basis.fast_retry = 1; /* this driver counts a retry and names it in the run note */
    if (plan.basis.fast && plan.basis.fast_primary) {
        if (aim_4c_fast_jet_scratch(plan.basis.fast) > (size_t)field.n_scratch)
            field.n_scratch = (aim_int)aim_4c_fast_jet_scratch(plan.basis.fast); /* the scratch of the fast ownership jet */
        aim_4c_fast_jet_grant(plan.basis.fast, (size_t)field.n_scratch); /* the jet answers only with what it was granted */
    }
    field.log_density = aim_4c_regional_log_density;
    field.log_hessian = aim_4c_regional_log_hessian;
    field.density = aim_4c_regional_density;
    field.n_attr = nattr;
    field.attr_xyz = attr_xyz;
    field.attr_cap = cap;
    field.n_center = density->n_atoms;
    field.center_xyz = density->atom_xyz;
    field.unit = 1.0;
    aim_4c_regional_field_params(ctx, &field);
    const double unit = aim_4c_regional_length_unit(&field);
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "capture-begin", AIM_OK, -1, -1, -1);
    rc = aim_4c_regional_fit_capture(&field, cap, unit);
    if (rc != 0) {
        aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                      "capture-failed", rc, -1, -1, -1);
        if (rc > 0) {
            aim_error_detail_set("four-component capture-ball verification failed for %d attractors", (int)rc);
            rc = AIM_ERR_CONVERGE;
        }
        goto done;
    }
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "capture-verified", AIM_OK, -1, -1, -1);
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "rows-begin", AIM_OK, -1, -1, -1);
    rc = aim_4c_regional_rows(&plan, &field, unit, result, rows);
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "rows-ready", rc, -1, -1, -1);
    if (rc != AIM_OK) goto done;
    for (int32_t k = 0; k < nattr; ++k) {
        rep[k] = k;
        operations[k] = -1;
    }

    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "symmetry-begin", AIM_OK, -1, -1, -1);
    const aim_sym_state *state = aim_sym_state_installed(ctx);
    if (aim_sym_mode(ctx) == AIM_SYM_MODE_AUTO && state && state->kind == AIM_SYM_KIND_4C &&
        state->object == density && state->certificate_kind == AIM_SYM_CERT_ORBITAL &&
        state->tols.state_tol > 0.0 && isfinite(state->tols.state_tol) &&
        state->worst_kept_ratio * state->tols.state_tol <= 1e-8) {
        rc = aim_sym_get_4c(ctx, density, &group);
        if (rc != AIM_OK) goto done;
        if (group.n_ops > 1) {
            rc = aim_sym_group_filter_sites(ctx, &group, nattr, attr_xyz, "4c canonical adaptive attractors");
            if (rc != AIM_OK) goto done;
            rc = aim_sym_build_orbits(&group, nattr, attr_xyz, 0.0, &orbits);
            if (rc != AIM_OK) goto done;
            rc = aim_4c_field_workspace_init(&symmetry_workspace, &plan);
            if (rc != AIM_OK) goto done;
            int32_t independent = 0;
            for (int32_t k = 0; k < nattr; ++k) {
                const int32_t r = orbits.site_rep[k];
                if (r == k) continue;
                const int32_t op_index = orbits.site_rep_op[k];
                const aim_atom_result *a = &result->atoms[rows[r]], *b = &result->atoms[rows[k]];
                if (a->nuclear_charge != b->nuclear_charge || (a->atom_index < 0) != (b->atom_index < 0) ||
                    !aim_4c_regional_nuclear_symmetry(result, &group, op_index, rows[r], rows[k], density->n_atoms) ||
                    !aim_4c_regional_field_symmetry(&plan, &symmetry_workspace, &group, op_index,
                                                    a->center, b->center)) {
                    ++independent;
                    continue;
                }
                rep[k] = r;
                operations[k] = op_index;
            }
            if (independent > 0)
                aim_sym_state_note_text(ctx, "4c canonical adaptive fields",
                    "Independent basin cubature for origins or operator fields failing the partner sentinel");
        }
        if (group.n_ops > 1) {
            const int32_t n_mirror = aim_4c_regional_extract_mirrors(&group, mirror_normals);
            if (n_mirror > 0) {
                field.n_mirror = n_mirror;
                field.mirror_normals = &mirror_normals[0][0];
                field.mirror_point = group.com;
            }
        }
    } else if (aim_sym_mode(ctx) == AIM_SYM_MODE_AUTO && state && state->kind == AIM_SYM_KIND_4C &&
               state->object == density && state->used.n_ops > 1) {
        aim_sym_state_note_text(ctx, "4c canonical adaptive fields",
            "Independent basin cubature because the occupied-space certificate did not meet the field reuse tolerance");
    }
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "symmetry-ready", AIM_OK, -1, -1, -1);
    if (ctx->has_guide && nattr > 0) {
        guide_user.src = &ctx->guide;
        if (ctx->guide.n_scratch > field.n_scratch) field.n_scratch = ctx->guide.n_scratch;
        guide_field = field;
        guide_field.guide = NULL;
        guide_field.phi_fold = 0;
        guide_field.symmetry_certified = 0;
        guide_field.user = &guide_user;
        guide_field.log_density = aim_4c_guide_log_density;
        guide_field.log_hessian = aim_4c_guide_log_hessian;
        guide_field.density = aim_4c_guide_density;
        guide_field.sample = NULL;
        int guide_ok = 1;
        guide_att_xyz = (double *)malloc(3u * (size_t)nattr * sizeof(double));
        guide_att_cap = (double *)malloc((size_t)nattr * sizeof(double));
        double *g_scr = (double *)malloc((size_t)(ctx->guide.n_scratch > 0 ? ctx->guide.n_scratch : 1) * sizeof(double));
        if (!guide_att_xyz || !guide_att_cap || !g_scr) {
            guide_ok = 0;
        } else {
            const double leash = 0.15 * unit;
            for (int32_t a = 0; a < nattr && guide_ok; ++a) {
                const double *orig_a = &attr_xyz[3 * a];
                const double rho_check = aim_4c_guide_density(&guide_user, orig_a, g_scr);
                if (!(rho_check > 0.0) || !isfinite(rho_check)) {
                    guide_ok = 0;
                    break;
                }
                double cur[3] = {orig_a[0], orig_a[1], orig_a[2]};
                double ln0 = -1e300, gg[3] = {0.0, 0.0, 0.0};
                aim_4c_guide_log_density(&guide_user, cur, g_scr, &ln0, gg);
                double step_h = 0.25 * leash;
                if (step_h > 0.015 * unit) step_h = 0.015 * unit;
                for (int it = 0; it < 30; ++it) {
                    const double gn = aim_hypot3(gg[0], gg[1], gg[2]);
                    if (!(gn > 1e-12) || step_h < 1e-5 * unit) break;
                    const double cand[3] = {
                        cur[0] + step_h * (gg[0] / gn),
                        cur[1] + step_h * (gg[1] / gn),
                        cur[2] + step_h * (gg[2] / gn)
                    };
                    const double sx = cand[0] - orig_a[0];
                    const double sy = cand[1] - orig_a[1];
                    const double sz = cand[2] - orig_a[2];
                    if (sx * sx + sy * sy + sz * sz > leash * leash) {
                        step_h *= 0.5;
                        continue;
                    }
                    double lnc = -1e300, gc[3] = {0.0, 0.0, 0.0};
                    aim_4c_guide_log_density(&guide_user, cand, g_scr, &lnc, gc);
                    if (isfinite(lnc) && lnc > ln0) {
                        cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                        ln0 = lnc;
                        gg[0] = gc[0]; gg[1] = gc[1]; gg[2] = gc[2];
                    } else {
                        step_h *= 0.5;
                    }
                }
                guide_att_xyz[3 * a + 0] = cur[0];
                guide_att_xyz[3 * a + 1] = cur[1];
                guide_att_xyz[3 * a + 2] = cur[2];
            }
            if (guide_ok) {
                for (int32_t a = 0; a < nattr; ++a) {
                    double min_nn = 1e30;
                    for (int32_t b = 0; b < nattr; ++b) {
                        if (b == a) continue;
                        const double dx = guide_att_xyz[3 * a + 0] - guide_att_xyz[3 * b + 0];
                        const double dy = guide_att_xyz[3 * a + 1] - guide_att_xyz[3 * b + 1];
                        const double dz = guide_att_xyz[3 * a + 2] - guide_att_xyz[3 * b + 2];
                        const double d = sqrt(dx * dx + dy * dy + dz * dz);
                        if (d < min_nn) min_nn = d;
                    }
                    double r_cap = (nattr > 1) ? (0.12 * min_nn) : (0.04 * unit);
                    if (r_cap > 0.04 * unit) r_cap = 0.04 * unit;
                    if (r_cap < 0.008 * unit) r_cap = 0.008 * unit;
                    if (cap[a] > 0.0 && cap[a] < r_cap) r_cap = cap[a];
                    guide_att_cap[a] = r_cap;
                }
                guide_field.attr_xyz = guide_att_xyz;
                guide_field.attr_cap = guide_att_cap;
                field.guide = &guide_field;
            }
        }
        free(g_scr);
    }
    /* Budget all physical regions, including correlated symmetry copies. */
    for (int32_t k = 0; k < nattr; ++k) {
        if (rep[k] != k) continue;
        rc = aim_4c_regional_integrate_one(ctx, &plan, &field, &group, unit, k, operator_flag, population_tolerance / nattr,
                                          energy_tolerance / nattr, max_rays, result, rows[k],
                                          profile_enabled, profile_started_ns);
        if (rc != AIM_OK) goto done;
    }
    for (int32_t k = 0; k < nattr; ++k) {
        if (rep[k] == k) continue;
        const aim_sym_op *op = &group.ops[operations[k]];
        /* The stored index names the installed certificate, even after a site
         * subgroup was selected. The rotation in the region record is explicit. */
        int32_t original = -1;
        for (int32_t i = 0; i < state->used.n_ops; ++i) {
            if (memcmp(state->used.ops[i].R, op->R, sizeof(op->R)) == 0 &&
                memcmp(state->used.ops[i].t, op->t, sizeof(op->t)) == 0) {
                original = i;
                break;
            }
        }
        if (original < 0) { rc = AIM_ERR_CONVERGE; goto done; }
        aim_4c_regional_copy(result, rows[rep[k]], rows[k], op, original);
    }
    rc = aim_4c_regional_sum(density, result, population_tolerance, energy_tolerance, operator_flag);
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "sum-check", rc, -1, -1, -1);
    if (rc == AIM_OK && result->n_folded_origins > 0) {
        char report[160];
        (void)snprintf(report, sizeof(report), "Certified finite site-stabilizer sectors for %d ray origins, maximum fold %d",
                       (int)result->n_folded_origins, (int)result->max_phi_fold);
        aim_sym_state_note_text(ctx, "4c canonical angular symmetry", report);
    }
    if (rc == AIM_OK && profile_enabled && plan.basis.fast) {
        int64_t pc[4];
        if (aim_4c_fast_point_counts(plan.basis.fast, pc))
            fprintf(stderr,
                    "aim-4c-regional-profile stage=fast-engine-points status=0 evaluated=%lld within_0.01=%lld within_0.03=%lld within_0.1=%lld\n",
                    (long long)pc[0], (long long)pc[1], (long long)pc[2], (long long)pc[3]);
    }
    if (rc == AIM_OK && (result->n_axial_origins > 0 || result->n_full_origins > 0)) {
        /* which route integrated the basins. The stored note is short and begins with the route (the symmetry line keeps 768 characters, which
         * the notes before it already fill, so what is cut is the end of the last note); the explanation goes to stderr as well when the run has
         * a progress callback, and a note that could not be stored goes there whatever the callback */
        char route_note[200], route_text[360];
        const char *route_why = result->axial_note[0] ? result->axial_note : "no reason recorded";
        if (result->n_axial_origins > 0 && result->n_full_origins == 0) {
            (void)snprintf(route_note, sizeof(route_note),
                "route=axial-meridian (certified C-inf, residual %.1e of %.0e, sentinel %.1e): %lld meridian%s, not 45 each",
                fmax(result->axial_res_leak, result->axial_res_occupation), result->axial_tolerance, result->axial_sentinel_worst,
                (long long)result->axial_lines, result->axial_lines == 1 ? "" : "s");
            (void)snprintf(route_text, sizeof(route_text),
                "route=axial-meridian (certified C-infinity: the 1-RDM is invariant under rotations about the axis, residual %.1e against its "
                "%.0e tolerance, the integrand probes agree, the sentinel is at %.1e of its threshold): %lld meridian%s for %d origin%s, not 45 each",
                fmax(result->axial_res_leak, result->axial_res_occupation), result->axial_tolerance, result->axial_sentinel_worst,
                (long long)result->axial_lines, result->axial_lines == 1 ? "" : "s", (int)result->n_axial_origins,
                result->n_axial_origins == 1 ? "" : "s");
        } else if (result->n_axial_origins > 0) {
            (void)snprintf(route_note, sizeof(route_note), "route=axial-meridian for %d origin%s, full-cubature for %d (%.90s)",
                (int)result->n_axial_origins, result->n_axial_origins == 1 ? "" : "s", (int)result->n_full_origins, route_why);
            (void)snprintf(route_text, sizeof(route_text),
                "route=axial-meridian for %d origin%s (sentinel at %.1e of its threshold), full-cubature for %d (%.200s)",
                (int)result->n_axial_origins, result->n_axial_origins == 1 ? "" : "s", result->axial_sentinel_worst,
                (int)result->n_full_origins, route_why);
        } else {
            const char *prefix = strncmp(route_why, "WITHDRAWN", 9) == 0 ? "" : "not used: ";
            (void)snprintf(route_note, sizeof(route_note), "route=full-cubature (axial meridian %s%.100s)", prefix, route_why);
            (void)snprintf(route_text, sizeof(route_text), "route=full-cubature (axial meridian %s%.240s)", prefix, route_why);
        }
        aim_4c_regional_note(ctx, "4c cubature route", route_note, result->n_axial_origins > 0 || result->n_axial_withdrawn > 0);
        if (ctx->progress_fn) fprintf(stderr, "aim: 4c cubature %s\n", route_text);
    }
    if (rc == AIM_OK && plan.basis.fast && (plan.basis.fast_primary || aim_4c_fast_retry_count(plan.basis.fast) > 0)) {
        /* the same stage name replaces the note of the start of the run, so the one note says both */
        char note[640]; /* the longest text with the 255 characters of the double-double check */
        const int64_t fallback = aim_4c_fast_retry_count(plan.basis.fast);
        aim_4c_regional_field_engine_note(&plan, density, fallback, 1, note, sizeof(note));
        aim_4c_regional_note(ctx, "4c field engine", note, fallback > 0 || aim_4c_fast_dd_events(plan.basis.fast) > 0);
    }
done:
    aim_4c_regional_profile_stage(profile_enabled, profile_started_ns, &profile_stage_ns,
                                  "done", rc, -1, -1, -1);
    aim_4c_field_workspace_free(&symmetry_workspace);
    aim_sym_orbits_free(&orbits);
    aim_sym_group_free(&group);
    free(guide_att_xyz);
    free(guide_att_cap);
    free(attr_xyz);
    free(cap);
    free(rows);
    free(rep);
    free(operations);
    aim_4c_field_plan_free(&plan);
    if (rc != AIM_OK) aim_4c_regional_field_result_free(result);
    return rc;
}
