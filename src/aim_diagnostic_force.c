/*
 * aim_diagnostic_force.c — Molecular rho-basin Ehrenfest force diagnostic
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

enum { AIM_DIAGNOSTIC_FORCE_BATCH = 64 };

typedef struct aim_force_accumulator {
    const aim_wfn *wfn;
    int32_t max_basins;
    int32_t n_threads;
    double *sum;       /* [basin][worker][Cartesian component] */
    double *correction;
    int64_t *count;    /* [basin][worker] */
} aim_force_accumulator;

static void aim_force_kahan_add(double value, double *sum, double *correction)
{
    const double y = value - *correction;
    const double next = *sum + y;
    *correction = (next - *sum) - y;
    *sum = next;
}

static int32_t aim_force_wfn_density_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    const aim_wfn *wfn = (const aim_wfn *)user;
    if (!wfn || !xyz || !rho || deriv_order < 0 || deriv_order > 2 ||
        (deriv_order >= 1 && !grad) || (deriv_order >= 2 && !hess)) return AIM_ERR_ARG;
    aim_eval_density_point_buf(wfn, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    if (!isfinite(*rho)) return AIM_ERR_RANGE;
    if (deriv_order >= 1) {
        for (int a = 0; a < 3; ++a) if (!isfinite(grad[a])) return AIM_ERR_RANGE;
    }
    if (deriv_order >= 2) {
        for (int k = 0; k < 9; ++k) if (!isfinite(hess[k])) return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

static int32_t aim_force_sample_sink(
    int32_t basin_idx, int32_t atom_idx, int32_t tid, aim_int n_pts,
    const double *xyz_pts, const double *weights, void *user)
{
    (void)atom_idx;
    aim_force_accumulator *acc = (aim_force_accumulator *)user;
    if (!acc || basin_idx < 0 || basin_idx >= acc->max_basins || n_pts < 0 ||
        (n_pts > 0 && (!xyz_pts || !weights))) return AIM_ERR_ARG;
    if (n_pts == 0) return AIM_OK;
    if (tid < 0 || tid >= acc->n_threads) return AIM_ERR_RANGE;
    if ((uint64_t)n_pts > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;

    const size_t slot = (size_t)basin_idx * (size_t)acc->n_threads + (size_t)tid;
    for (aim_int first = 0; first < n_pts; first += AIM_DIAGNOSTIC_FORCE_BATCH) {
        aim_int count = n_pts - first;
        if (count > AIM_DIAGNOSTIC_FORCE_BATCH) count = AIM_DIAGNOSTIC_FORCE_BATCH;
        aim_point_observables point[AIM_DIAGNOSTIC_FORCE_BATCH];
        const size_t offset = (size_t)first;
        int32_t rc = aim_eval_observables_batch(
            NULL, acc->wfn, count, xyz_pts + 3u * offset, 0, point);
        if (rc != AIM_OK) return rc;
        for (aim_int k = 0; k < count; ++k) {
            const size_t q = offset + (size_t)k;
            const double weight = weights[q];
            if (!isfinite(weight)) return AIM_ERR_RANGE;
            for (int a = 0; a < 3; ++a) {
                const double force_density = point[k].F_ehrenfest[a];
                if (!isfinite(force_density)) return AIM_ERR_RANGE;
                const double value = weight * force_density;
                if (!isfinite(value)) return AIM_ERR_RANGE;
                const size_t at = 3u * slot + (size_t)a;
                aim_force_kahan_add(value, &acc->sum[at], &acc->correction[at]);
            }
            if (acc->count[slot] == INT64_MAX) return AIM_ERR_RANGE;
            ++acc->count[slot];
        }
    }
    return AIM_OK;
}

static void aim_force_report_init(aim_ehrenfest_force_report *r)
{
    if (!r) return;
    memset(r, 0, sizeof(*r));
    r->electron_population_residual = NAN;
    for (int a = 0; a < 3; ++a) {
        r->basin_sum_au[a] = NAN;
        r->molecular_reference_au[a] = NAN;
        r->balance_residual_au[a] = NAN;
    }
}

static int32_t aim_force_check_wfn(const aim_wfn *wfn)
{
    if (!wfn || wfn->n_atoms < 1 || wfn->nao < 1 || wfn->n_no < 1 || !wfn->atom_xyz ||
        !wfn->atomic_Z || !wfn->no_occ || !wfn->no_C) return AIM_ERR_ARG;
    if (!isfinite(wfn->nelec) || wfn->n_edf < 0 || wfn->em_n_pulse_modes < 0) return AIM_ERR_RANGE;
    if (wfn->n_edf != 0 || wfn->wfx_is_spinor || wfn->has_ext_field_frame ||
        wfn->em_has_gauge_origin || wfn->em_has_vec_potential || wfn->em_london_giao ||
        wfn->em_n_pulse_modes > 0) return AIM_ERR_UNSUPPORTED;
    for (int a = 0; a < 3; ++a) {
        if (!isfinite(wfn->ext_efield[a]) || !isfinite(wfn->ext_bfield[a]) ||
            !isfinite(wfn->em_vec_potential[a])) return AIM_ERR_RANGE;
        if (wfn->ext_efield[a] != 0.0 || wfn->ext_bfield[a] != 0.0 ||
            wfn->em_vec_potential[a] != 0.0) return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

int32_t aim_diagnostic_ehrenfest_force_wfn(
    aim_ctx *ctx, const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_ehrenfest_force_basin *basins_out,
    aim_ehrenfest_force_report *report_out)
{
    if (!report_out) return AIM_ERR_ARG;
    aim_force_report_init(report_out);
    report_out->flow_status = AIM_ERR_UNSUPPORTED;
    if (!basins_out || max_basins < 1) {
        report_out->flow_status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    if ((size_t)max_basins > SIZE_MAX / sizeof(*basins_out)) {
        report_out->flow_status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }
    memset(basins_out, 0, (size_t)max_basins * sizeof(*basins_out));

    int32_t rc = aim_force_check_wfn(wfn);
    if (rc != AIM_OK) {
        report_out->flow_status = rc;
        return rc;
    }
    if ((uint64_t)wfn->nao > (uint64_t)INT64_MAX / (uint64_t)AIM_AO_JET_NCOMP(2) ||
        (size_t)max_basins > SIZE_MAX / sizeof(aim_basin_flow_result)) {
        report_out->flow_status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }

    int32_t n_threads = ctx ? aim_ctx_num_threads(ctx) : 1;
    if (n_threads < 1) n_threads = 1;
    if ((size_t)max_basins > SIZE_MAX / (size_t)n_threads) {
        report_out->flow_status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }
    const size_t n_slots = (size_t)max_basins * (size_t)n_threads;
    if (n_slots > SIZE_MAX / (3u * sizeof(double)) || n_slots > SIZE_MAX / sizeof(int64_t)) {
        report_out->flow_status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }

    aim_basin_flow_result *flow_basins = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*flow_basins));
    double *sum = (double *)calloc(3u * n_slots, sizeof(double));
    double *correction = (double *)calloc(3u * n_slots, sizeof(double));
    int64_t *count = (int64_t *)calloc(n_slots, sizeof(int64_t));
    if (!flow_basins || !sum || !correction || !count) {
        free(flow_basins); free(sum); free(correction); free(count);
        report_out->flow_status = AIM_ERR_NOMEM;
        return AIM_ERR_NOMEM;
    }

    aim_density_source source;
    memset(&source, 0, sizeof(source));
    source.eval = aim_force_wfn_density_eval;
    source.user = (void *)wfn;
    source.n_scratch = (aim_int)AIM_AO_JET_NCOMP(2) * (aim_int)wfn->nao;
    source.n_centers = wfn->n_atoms;
    source.center_xyz = wfn->atom_xyz;
    source.n_mirror_planes = wfn->n_bk_mirror_planes;
    source.mirror_point = wfn->bk_mirror_cbar;
    source.mirror_normals = &wfn->bk_mirror_normals[0][0];

    aim_force_accumulator acc;
    acc.wfn = wfn;
    acc.max_basins = max_basins;
    acc.n_threads = n_threads;
    acc.sum = sum;
    acc.correction = correction;
    acc.count = count;
    aim_density_basins_report flow_report;
    memset(&flow_report, 0, sizeof(flow_report));
    rc = aim_integrate_density_basins_flow_sampled(
        ctx, &source, cp_options, flow_options, max_basins, flow_basins,
        &flow_report, aim_force_sample_sink, &acc);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        free(flow_basins); free(sum); free(correction); free(count);
        report_out->flow_status = rc;
        return rc;
    }

    const int32_t n_basins = flow_report.n_basins;
    if (n_basins < 0 || n_basins > max_basins) {
        free(flow_basins); free(sum); free(correction); free(count);
        report_out->flow_status = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }
    report_out->n_basins = n_basins;
    report_out->flow_status = rc;
    report_out->stress_convention = AIM_DIAGNOSTIC_FORCE_STRESS_BADER_1990_EQ_6_26;
    report_out->boundary_convention = AIM_DIAGNOSTIC_FORCE_BOUNDARY_INSTANTANEOUS_RHO_ZERO_FLUX;
    report_out->balance_law = AIM_DIAGNOSTIC_FORCE_BALANCE_WHOLE_SPACE_STRESS_DECAY;
    report_out->frame_convention = AIM_DIAGNOSTIC_FORCE_FRAME_WFN_CARTESIAN_SNAPSHOT;
    report_out->independent_molecular_balance_available = 1;
    report_out->force_quadrature_error_available = 0;
    report_out->moving_boundary_terms_available = 0;
    report_out->electron_population_residual = 0.0;
    for (int a = 0; a < 3; ++a) {
        report_out->basin_sum_au[a] = 0.0;
        report_out->molecular_reference_au[a] = 0.0;
        report_out->balance_residual_au[a] = 0.0;
    }

    double population_sum = 0.0, population_correction = 0.0;
    double report_correction[3] = {0.0, 0.0, 0.0};
    int64_t total_points = 0;
    for (int32_t b = 0; b < n_basins; ++b) {
        double regional_correction[3] = {0.0, 0.0, 0.0};
        aim_ehrenfest_force_basin *out = &basins_out[b];
        const aim_basin_flow_result *flow = &flow_basins[b];
        out->attractor_index = flow->attractor_index;
        out->atom_index = flow->atom_index;
        out->flow_status = flow->status;
        out->converged = flow->converged;
        memcpy(out->attractor_xyz, flow->attractor_xyz, sizeof(out->attractor_xyz));
        if (!flow->converged) ++report_out->n_unconverged_basins;
        if (!isfinite(flow->N)) {
            free(flow_basins); free(sum); free(correction); free(count);
            report_out->flow_status = AIM_ERR_RANGE;
            return AIM_ERR_RANGE;
        }
        aim_force_kahan_add(flow->N, &population_sum, &population_correction);
        for (int32_t t = 0; t < n_threads; ++t) {
            const size_t slot = (size_t)b * (size_t)n_threads + (size_t)t;
            if (count[slot] > INT64_MAX - total_points) {
                free(flow_basins); free(sum); free(correction); free(count);
                report_out->flow_status = AIM_ERR_RANGE;
                return AIM_ERR_RANGE;
            }
            total_points += count[slot];
            if (count[slot] > INT64_MAX - out->n_quadrature_points) {
                free(flow_basins); free(sum); free(correction); free(count);
                report_out->flow_status = AIM_ERR_RANGE;
                return AIM_ERR_RANGE;
            }
            out->n_quadrature_points += count[slot];
            for (int a = 0; a < 3; ++a) {
                const size_t at = 3u * slot + (size_t)a;
                const double partial = sum[at] - correction[at];
                if (!isfinite(partial)) {
                    free(flow_basins); free(sum); free(correction); free(count);
                    report_out->flow_status = AIM_ERR_RANGE;
                    return AIM_ERR_RANGE;
                }
                aim_force_kahan_add(partial, &out->force_au[a], &regional_correction[a]);
            }
        }
        for (int a = 0; a < 3; ++a) {
            out->force_au[a] -= regional_correction[a];
            if (!isfinite(out->force_au[a])) {
                free(flow_basins); free(sum); free(correction); free(count);
                report_out->flow_status = AIM_ERR_RANGE;
                return AIM_ERR_RANGE;
            }
            aim_force_kahan_add(out->force_au[a], &report_out->basin_sum_au[a], &report_correction[a]);
        }
    }
    report_out->electron_population_residual = population_sum - population_correction - wfn->nelec;
    report_out->n_quadrature_points = total_points;
    for (int a = 0; a < 3; ++a) {
        report_out->basin_sum_au[a] -= report_correction[a];
        report_out->balance_residual_au[a] = report_out->basin_sum_au[a] - report_out->molecular_reference_au[a];
    }

    free(flow_basins); free(sum); free(correction); free(count);
    return rc;
}
