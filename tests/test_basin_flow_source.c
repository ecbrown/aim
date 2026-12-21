/*
 * test_basin_flow_source.c - verify aim_integrate_density_basins_flow_source against aim_integrate_density_basins_flow.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_internal.h"
#include "aim_test_threads.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { TEST_FLOW_DENSE_SAMPLE_CAPACITY = 16 };

AIM_INTERNAL int32_t aim_flow_test_rodas_source_auxiliary_check(
    const aim_density_source *source, const double origin[3], const double y[10],
    const double d0[10], const double y1[10], const double d1[10],
    double h_step, double delta_rho_weighted, double tolerance,
    double sample_xyz_out[3 * TEST_FLOW_DENSE_SAMPLE_CAPACITY],
    double sample_wts_out[TEST_FLOW_DENSE_SAMPLE_CAPACITY], size_t sample_capacity,
    size_t *sample_count_out);

static int32_t wfn_source_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                               double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    const aim_wfn *wfn = (const aim_wfn *)user;
    aim_eval_density_point_buf(wfn, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    return AIM_OK;
}

static int32_t wfn_kinetic_eval(void *user, const double xyz[3], double *scratch, double *G, double *K)
{
    (void)scratch;
    const aim_wfn *wfn = (const aim_wfn *)user;
    double rho = 0.0;
    aim_eval_density_point_buf(wfn, xyz, 2, scratch, &rho, NULL, NULL, NULL, G, K);
    return AIM_OK;
}

/* Along the line joining the centers, rho is a weighted sum of two normalized Gaussians.
 * The transverse Gaussian factor makes the interatomic surface the plane through the
 * minimum of that sum. The charge on either side is then a sum of two error functions. */
static double planar_population(void)
{
    const double b = 1000.0, d = 0.08;
    double lo = 0.25 * d, hi = 0.75 * d;
    for (int i = 0; i < 60; ++i) {
        const double z = 0.5 * (lo + hi), s = z - d;
        const double slope = -1.28 * z * exp(-b * z * z) - 0.72 * s * exp(-b * s * s);
        if (slope < 0.0) lo = z; else hi = z;
    }
    const double cut = 0.5 * (lo + hi);
    return 0.64 * erfc(-sqrt(b) * cut) + 0.36 * erfc(sqrt(b) * (d - cut));
}

static int32_t unit_density_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                 double *rho, double grad[3], double hess[9])
{
    (void)user;
    (void)xyz;
    (void)scratch;
    if (!rho) return AIM_ERR_ARG;
    *rho = 1.0;
    if (deriv_order >= 1 && grad) memset(grad, 0, 3u * sizeof(double));
    if (deriv_order >= 2 && hess) memset(hess, 0, 9u * sizeof(double));
    return AIM_OK;
}

typedef struct bounded_gaussian_source_state {
    int32_t calls;
    double exponent;
} bounded_gaussian_source_state;

static int32_t bounded_gaussian_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                     double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    bounded_gaussian_source_state *state = (bounded_gaussian_source_state *)user;
    if (!state || !xyz || !rho) return AIM_ERR_ARG;
    ++state->calls;
    const double a = state->exponent;
    const double b = 2.0 * a;
    const double rho0 = 2.0 * pow(2.0 * a / AIM_PI, 1.5);
    const double r2 = xyz[0] * xyz[0] + xyz[1] * xyz[1] + xyz[2] * xyz[2];
    const double value = rho0 * exp(-b * r2);
    *rho = value;
    if (deriv_order >= 1) {
        if (!grad) return AIM_ERR_ARG;
        for (int32_t d = 0; d < 3; ++d) grad[d] = -2.0 * b * xyz[d] * value;
    }
    if (deriv_order >= 2) {
        if (!hess) return AIM_ERR_ARG;
        for (int32_t i = 0; i < 3; ++i) {
            for (int32_t j = 0; j < 3; ++j) {
                hess[3 * i + j] = ((i == j ? -2.0 * b : 0.0) + 4.0 * b * b * xyz[i] * xyz[j]) * value;
            }
        }
    }
    return AIM_OK;
}

static int test_bounded_flow_contract(void)
{
    const double center[3] = {0.0, 0.0, 0.0};
    const double cell_lo[3] = {-1.0, -1.0, -1.0};
    const double cell_hi[3] = {1.0, 1.0, 1.0};
    bounded_gaussian_source_state state = {0, 10.0};
    aim_density_source source;
    memset(&source, 0, sizeof(source));
    source.eval = bounded_gaussian_eval;
    source.user = &state;
    source.n_centers = 1;
    source.center_xyz = center;
    aim_cp_search_options cp;
    memset(&cp, 0, sizeof(cp));
    cp.box_margin = 1.0;
    aim_basin_flow_options flow = {1e-12, 2e-8, 1e-4, 64, 128};
    aim_basin_flow_result basins[2];
    aim_bounded_density_basins_report report;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 1;
    if (aim_ctx_set_param_i64(ctx, "sym.mode", AIM_SYM_MODE_OFF) != AIM_OK) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    int failed = 0;
    const double degenerate_cell_hi[3] = {-1.0, 1.0, 1.0};
    int32_t rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, degenerate_cell_hi, 0.0, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_ARG || state.calls != 0) {
        fprintf(stderr, "a zero-volume source cell was not refused before field evaluation (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, cell_hi, 2e-4, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_CONVERGE || state.calls != 0 || report.population_error_budget_satisfied != 0 ||
        report.source_cell_respected != 1 || report.critical_point_search_box_fits_cell != 1 ||
        report.certified_omitted_population_abs_bound != 2e-4) {
        fprintf(stderr, "a tail bound beyond tolerance was not refused before field evaluation (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    /* For this normalized analytic Gaussian, the omitted mass outside the cube is bounded by the radial tail
     * beyond r=1. The density-cutoff sphere is farther out, so the analytic spherical tail is a certificate. */
    const double tail_x = sqrt(20.0);
    const double certified_tail_bound =
        2.0 * (erfc(tail_x) + 2.0 * tail_x * exp(-20.0) / sqrt(AIM_PI));
    const double rho_at_cell_face = 2.0 * pow(20.0 / AIM_PI, 1.5) * exp(-20.0);
    if (!(certified_tail_bound < 1e-6) || !(rho_at_cell_face > flow.density_cutoff)) {
        fprintf(stderr, "the analytic source-tail fixture does not establish its omitted-mass bound\n");
        aim_ctx_destroy(ctx);
        return 1;
    }
    cp.box_margin = 1.5;
    state.calls = 0;
    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, cell_hi, certified_tail_bound, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_RANGE || state.calls != 0 || report.source_cell_respected != 1 ||
        report.critical_point_search_box_fits_cell != 0) {
        fprintf(stderr, "the bounded flow did not preflight an oversized critical-point box (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    cp.box_margin = 1.0;
    state.calls = 0;
    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, cell_hi, certified_tail_bound, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_RANGE || report.source_cell_respected != 0 ||
        report.critical_point_search_box_fits_cell != 1 || report.population_error_budget_satisfied != 0 ||
        report.certified_omitted_population_abs_bound != certified_tail_bound || state.calls == 0) {
        fprintf(stderr, "the flow did not refuse a trajectory outside its finite source cell (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    /* The same exact Gaussian has a complete flow path when its cutoff sphere is inside the supplied cell.
     * Its analytic radial tail beyond rho=cutoff certifies every population omitted by the cutoff or cell. */
    const double large_cell_lo[3] = {-3.0, -3.0, -3.0};
    const double large_cell_hi[3] = {3.0, 3.0, 3.0};
    const double rho0 = 2.0 * pow(20.0 / AIM_PI, 1.5);
    const double cutoff_x = sqrt(log(rho0 / flow.density_cutoff));
    const double cutoff_radius = cutoff_x / sqrt(20.0);
    const double certified_cutoff_tail_bound =
        2.0 * (erfc(cutoff_x) + 2.0 * cutoff_x * exp(-cutoff_x * cutoff_x) / sqrt(AIM_PI));
    state.calls = 0;
    memset(basins, 0, sizeof(basins));
    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, large_cell_lo, large_cell_hi, certified_cutoff_tail_bound, &cp, &flow, 2, basins, &report);
    if (rc != AIM_OK || !(cutoff_radius < 3.0) || report.source_cell_respected != 1 ||
        report.critical_point_search_box_fits_cell != 1 || report.population_error_budget_satisfied != 1 ||
        report.flow.n_basins != 1 || !basins[0].converged || !isfinite(basins[0].N) ||
        fabs(basins[0].N - 2.0) > flow.population_tolerance || state.calls == 0) {
        fprintf(stderr, "a fully covered Gaussian basin did not pass with its analytic tail bound (rc=%d N=%.17g)\n",
                rc, basins[0].N);
        failed = 1;
    }

    aim_ctx_destroy(ctx);
    return failed;
}

static int test_rodas_auxiliary(void)
{
    /* For constant rho and a linear trajectory, N and all dipole increments are
     * analytic. GL3 on two Hermite subsegments integrates them exactly. Each
     * auxiliary check uses max(tolerance/4, 1e-8) times the controller scale
     * 1 + max(|start|, |end|); the quadrature-change and tableau-residual checks
     * therefore reserve at most half that local tolerance together. */
    const double origin[3] = {0.0, 0.0, 0.0};
    const double velocity[3] = {1.0, 2.0, -1.0};
    const double h = 0.4;
    const double tolerance = 1e-4;
    aim_density_source source = {0};
    source.eval = unit_density_eval;
    source.n_centers = 1;
    source.center_xyz = origin;
    double y[10] = {0.0}, d0[10] = {0.0}, y1[10] = {0.0}, d1[10] = {0.0};
    d0[4] = d1[4] = 1.0;
    y1[4] = h;
    for (int32_t axis = 0; axis < 3; ++axis) {
        y1[axis] = h * velocity[axis];
        d0[axis] = d1[axis] = velocity[axis];
        y1[5 + axis] = -0.5 * h * h * velocity[axis];
        d1[5 + axis] = -h * velocity[axis];
    }
    double sample_xyz[3 * TEST_FLOW_DENSE_SAMPLE_CAPACITY];
    double sample_wts[TEST_FLOW_DENSE_SAMPLE_CAPACITY];
    size_t sample_count = 0u;
    int32_t rc = aim_flow_test_rodas_source_auxiliary_check(
        &source, origin, y, d0, y1, d1, h, h, tolerance, sample_xyz, sample_wts,
        TEST_FLOW_DENSE_SAMPLE_CAPACITY, &sample_count);
    int failed = rc != AIM_OK || sample_count != 7u ||
                 sample_xyz[0] != 9.0 || sample_xyz[1] != 8.0 || sample_xyz[2] != 7.0 ||
                 sample_wts[0] != 11.0;
    double weight_sum = 0.0, moment[3] = {0.0, 0.0, 0.0};
    for (size_t p = 1u; p < sample_count; ++p) {
        weight_sum += sample_wts[p];
        for (int32_t axis = 0; axis < 3; ++axis) {
            moment[axis] += sample_wts[p] * sample_xyz[3u * p + (size_t)axis];
        }
    }
    if (!failed && (fabs(weight_sum - h) > 1e-13 ||
                    fabs(moment[0] + y1[5]) > 1e-13 ||
                    fabs(moment[1] + y1[6]) > 1e-13 ||
                    fabs(moment[2] + y1[7]) > 1e-13)) {
        fprintf(stderr, "accepted Rodas dense samples do not match analytic N/dipoles\n");
        failed = 1;
    }

    for (int32_t property = 1; property < 6; ++property) {
        double wrong_y1[10];
        memcpy(wrong_y1, y1, sizeof(wrong_y1));
        wrong_y1[4 + property] += 0.01;
        sample_count = 0u;
        rc = aim_flow_test_rodas_source_auxiliary_check(
            &source, origin, y, d0, wrong_y1, d1, h, h, tolerance, sample_xyz, sample_wts,
            TEST_FLOW_DENSE_SAMPLE_CAPACITY, &sample_count);
        if (rc != AIM_ERR_CONVERGE || sample_count != 1u ||
            sample_xyz[0] != 9.0 || sample_xyz[1] != 8.0 || sample_xyz[2] != 7.0 || sample_wts[0] != 11.0) {
            fprintf(stderr, "rejected Rodas auxiliary %d changed accepted samples (rc=%d, n=%zu)\n",
                    (int)property, rc, sample_count);
            failed = 1;
        }
    }
    return failed;
}

static int32_t refuse_samples(int32_t basin, int32_t atom, int32_t tid, aim_int n,
                              const double *xyz, const double *weights, void *user)
{
    (void)basin; (void)atom; (void)tid; (void)n; (void)xyz; (void)weights; (void)user;
    return AIM_ERR_IO;
}

static int test_diffuse_edf(void)
{
    const double Z[1] = {1.0}, X[3] = {0.0, 0.0, 0.0};
    const int32_t center[1] = {0}, type[1] = {1};
    const double alpha[1] = {1.0}, occ[1] = {1.0}, C[1] = {1.0};
    const int32_t edf_atom[2] = {0, 0}, edf_type[2] = {1, 1};
    const double edf_exp[2] = {0.1, 0.1}, edf_coeff[2] = {1.0, -0.25};
    const int32_t group[1] = {0}, lead[1] = {0};
    const double point[3] = {20.0, 0.0, 0.0};
    double scratch[5], ln_rho, grad[3];
    int32_t rc = AIM_OK;
    aim_wfn *w = aim_wfn_create_raw_prims(1, Z, X, 1, center, type, NULL, alpha, 1, occ, C,
                                          NULL, 0, NULL, NULL, &rc);
    if (!w) {
        fprintf(stderr, "could not initialize diffuse signed EDF fixture (rc=%d)\n", rc);
        return 1;
    }
    rc = aim_wfn_set_edf_primitives(w, 2, edf_atom, edf_type, edf_exp, edf_coeff);
    if (rc != AIM_OK) {
        fprintf(stderr, "could not attach diffuse signed EDF fixture (rc=%d)\n", rc);
        aim_wfn_destroy(w);
        return 1;
    }
    int failed = !aim_eval_logdensity(w, group, lead, 1, NULL, NULL, point,
                                      scratch, &ln_rho, grad);
    if (failed) fprintf(stderr, "diffuse signed EDF returned no positive density\n");
    const double expected_ln_rho = log(0.75) - 40.0;
    if (!failed && (!isfinite(ln_rho) || fabs(ln_rho - expected_ln_rho) > 1e-12 ||
                    !isfinite(grad[0]) || fabs(grad[0] + 4.0) > 1e-12 ||
                    !isfinite(grad[1]) || fabs(grad[1]) > 1e-12 ||
                    !isfinite(grad[2]) || fabs(grad[2]) > 1e-12)) {
        fprintf(stderr, "diffuse signed EDF log-density/gradient mismatch: ln(rho)=%.17g grad=(%.17g,%.17g,%.17g)\n",
                ln_rho, grad[0], grad[1], grad[2]);
        failed = 1;
    }
    aim_wfn_destroy(w);
    return failed;
}

static int test_cancellation(void)
{
    /* The Kramers partners in the fixture each have large components on opposite spin
     * channels at the two centers, and small components +/-i 0.001 times the large ones.
     * Their summed J^0 is a rotated copy of the scalar model's rho. The two orientations
     * exercise accidental per-region cancellation for the respective operators. */
    const double q[2] = {1.0, 1.0}, occ[2] = {1.28, 0.72}, alpha[2] = {500.0, 500.0};
    const int32_t center[2] = {0, 1}, type[2] = {1, 1};
    const double X[6] = {0.0, 0.0, 0.0, 0.064 * sin(0.58), 0.048 * sin(0.58), 0.08 * cos(0.58)};
    const double norm = pow(1000.0 / acos(-1.0), 0.75), C[4] = {norm, 0.0, 0.0, norm};
    const double exact[2] = {planar_population(), 2.0 - planar_population()};
    const aim_cp_search_options cp = {.box_margin = 0.08};
    aim_basin_flow_options opts = {.population_tolerance = 5e-5, .max_angular_patches = 1024};
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    int32_t rc = AIM_OK;
    aim_wfn *w = aim_wfn_create_raw_prims(2, q, X, 2, center, type, NULL, alpha, 2, occ, C,
                                          NULL, 0, NULL, NULL, &rc);
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(
        AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &rc);
    aim_density_source src;
    int failed = !ctx || !w || !d || aim_wfx_4c_density_as_source(d, &src) != AIM_OK;
    if (failed) fprintf(stderr, "could not initialize the Gaussian pair (rc=%d)\n", rc);

    for (int mode = 0; mode < 3 && !failed; ++mode) {
        opts.population_tolerance = mode == 0 ? 4.5e-4 : 5e-5;
        const char *label = mode == 0 ? "scalar" : mode == 1 ? "J^0" : "J^0 with Dirac T";
        if (mode == 2) {
            aim_kinetic_eval_fn kinetic;
            aim_int scratch = 0;
            if (aim_wfx_4c_density_as_kinetic_source(d, &kinetic, &scratch) != AIM_OK ||
                aim_ctx_set_basin_kinetic(ctx, kinetic, d, scratch) != AIM_OK) {
                failed = 1;
                break;
            }
        }
        aim_basin_flow_result b[2] = {0};
        aim_density_basins_report report = {0};
        rc = mode == 0 ? aim_integrate_density_basins_flow(ctx, w, &cp, &opts, 2, b, &report)
                       : aim_integrate_density_basins_flow_source(ctx, &src, &cp, &opts, 2, b, &report);
        printf("%s: regional errors %+.9g %+.9g, molecular error %+.9g, converged %d %d\n",
               label, b[0].N - exact[0], b[1].N - exact[1], report.sum_N - 2.0, b[0].converged, b[1].converged);
        if ((rc != AIM_OK && rc != AIM_ERR_CONVERGE) || report.n_basins != 2 ||
            !isfinite(report.sum_N) || fabs(report.sum_N - 2.0) > 1e-6 ||
            (rc == AIM_OK) != (b[0].converged && b[1].converged)) failed = 1;
        for (int i = 0; i < 2; ++i) {
            /* S = +/-i 0.001 L cancels the local alpha.p cross term, leaving
             * exactly the small-component rest-energy subtraction, relative to rho. */
            const double exact_T = -2.0 * AIM_C_AU * AIM_C_AU * 1e-6 / (1.0 + 1e-6) * b[i].N;
            if (mode == 2 && (!isfinite(b[i].K) || fabs(b[i].K - exact_T) > 1e-10)) failed = 1;
            if (mode == 0 && !b[i].converged && b[i].n_angular_patches <= opts.max_angular_patches) {
                fprintf(stderr, "unresolved scalar basin %d was not retried above %d angular patches\n",
                        i, (int)opts.max_angular_patches);
                failed = 1;
            }
            if (b[i].atom_index != i || !isfinite(b[i].N) || b[i].n_failed_streams != 0 ||
                (fabs(b[i].N - exact[i]) > opts.population_tolerance &&
                 (b[i].converged || b[i].status != AIM_ERR_CONVERGE ||
                  !(report.status_flags & AIM_DBAS_UNCONVERGED_BASIN)))) failed = 1;
        }
    }
    if (!failed) {
        aim_basin_flow_result b[2];
        aim_density_basins_report report;
        rc = aim_integrate_density_basins_flow_sampled(ctx, &src, &cp, &opts, 2, b, &report, refuse_samples, NULL);
        if (rc != AIM_ERR_IO) {
            fprintf(stderr, "Becke sample consumer returned AIM_ERR_IO, flow returned %d\n", rc);
            failed = 1;
        }
    }
    aim_wfx_4c_density_destroy(d);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return failed;
}

static int test_population_tolerance(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 1;
    const double flow_n = 0.00273, ray_n = 0.00353;
    int failed = 0;
    if (aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 1e-5) != AIM_OK) failed = 1;
    const double strict = aim_basin_effective_population_tolerance(ctx, 5e-2);
    if (strict != 1e-5 || !aim_basin_flow_ray_populations_disagree(ctx, 5e-2, flow_n, ray_n)) {
        fprintf(stderr, "FAIL: strict population override was not used for flow/ray disagreement\n");
        failed = 1;
    }
    if (aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 5e-3) != AIM_OK) failed = 1;
    const double relaxed = aim_basin_effective_population_tolerance(ctx, 1e-5);
    if (relaxed != 5e-3 || aim_basin_flow_ray_populations_disagree(ctx, 1e-5, flow_n, ray_n)) {
        fprintf(stderr, "FAIL: relaxed population override was not used for flow/ray disagreement\n");
        failed = 1;
    }
    aim_ctx_destroy(ctx);
    if (!failed) printf("ok (effective population tolerance controls both disagreement directions)\n");
    return failed;
}

int main(int argc, char **argv)
{
    if (argc == 2 && strcmp(argv[1], "rodas_auxiliary") == 0) return test_rodas_auxiliary();
    if (argc == 2 && strcmp(argv[1], "diffuse_edf") == 0) return test_diffuse_edf();
    if (argc == 2 && strcmp(argv[1], "cancellation") == 0) return test_cancellation();
    if (argc == 2 && strcmp(argv[1], "population_tolerance") == 0) return test_population_tolerance();
    if (argc == 2 && strcmp(argv[1], "bounded_contract") == 0) return test_bounded_flow_contract();
    if (argc != 1) return 1;
    if (test_rodas_auxiliary()) return 1;
    if (test_diffuse_edf()) return 1;
    if (test_population_tolerance()) return 1;
    const char *path = AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx";
    aim_wfn *wfn = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
    if (!wfn) {
        printf("FAIL: could not load %s\n", path);
        return 1;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        aim_wfn_destroy(wfn);
        return 1;
    }

    aim_basin_flow_result ref[8], got[8];
    aim_density_basins_report rep_ref, rep_got;
    memset(ref, 0, sizeof(ref));
    memset(got, 0, sizeof(got));

    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = wfn_source_eval;
    src.user = wfn;
    src.n_scratch = (aim_int)(10 * wfn->nao);
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;

    int32_t rc2 = aim_integrate_density_basins_flow_source(ctx, &src, NULL, NULL, 8, got, &rep_got);
    if (rc2 != AIM_OK) {
        printf("FAIL: source flow returned %d (search flags=%d n_written=%d, dbas flags=%d, n_basins=%d)\n",
               rc2, rep_got.search.status_flags, rep_got.search.n_written, rep_got.status_flags, rep_got.n_basins);
        for (int32_t i = 0; i < rep_got.n_basins && i < 8; ++i) {
            printf("  basin %d status=%d beta=%g N=%g\n", i, got[i].status, got[i].beta_radius, got[i].N);
        }
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        return 1;
    }

    int32_t rc1 = aim_integrate_density_basins_flow(ctx, wfn, NULL, NULL, 8, ref, &rep_ref);
    if (rc1 != AIM_OK) {
        printf("FAIL: reference flow returned %d\n", rc1);
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        return 1;
    }

    int fails = 0;
    if (rep_ref.n_basins != rep_got.n_basins) {
        printf("FAIL: n_basins %d vs %d\n", rep_ref.n_basins, rep_got.n_basins);
        ++fails;
    }
    for (int32_t i = 0; i < rep_ref.n_basins && !fails; ++i) {
        if (fabs(ref[i].N - got[i].N) > 1e-7) {
            printf("FAIL: basin %d N %.15g vs %.15g\n", i, ref[i].N, got[i].N);
            ++fails;
        }
        if (!isnan(got[i].G) || !isnan(got[i].K)) {
            printf("FAIL: basin %d expected NaN G/K, got %.6g / %.6g\n", i, got[i].G, got[i].K);
            ++fails;
        }
    }

    if (!fails) {
        if (aim_ctx_set_basin_kinetic(ctx, wfn_kinetic_eval, wfn, (aim_int)(10 * wfn->nao)) != AIM_OK) {
            printf("FAIL: set_basin_kinetic failed\n");
            ++fails;
        } else {
            aim_basin_flow_result got_k[8];
            aim_density_basins_report rep_k;
            memset(got_k, 0, sizeof(got_k));
            memset(&rep_k, 0, sizeof(rep_k));
            int32_t rc3 = aim_integrate_density_basins_flow_source(ctx, &src, NULL, NULL, 8, got_k, &rep_k);
            if (rc3 != AIM_OK || rep_k.n_basins != rep_ref.n_basins) {
                printf("FAIL: kinetic source flow returned %d\n", rc3);
                ++fails;
            }
            for (int32_t i = 0; i < rep_ref.n_basins && !fails; ++i) {
                if (fabs(ref[i].N - got_k[i].N) > 1e-7 ||
                    fabs(ref[i].G - got_k[i].G) > 1e-7 ||
                    fabs(ref[i].K - got_k[i].K) > 1e-7) {
                    printf("FAIL: kinetic basin %d N/G/K mismatch\n", i);
                    ++fails;
                }
            }
            aim_ctx_set_basin_kinetic(ctx, NULL, NULL, 0);
        }
    }

    aim_ctx_destroy(ctx);
    aim_wfn_destroy(wfn);
    if (!fails) printf("ok (%d basins matched)\n", rep_got.n_basins);
    return fails ? 1 : 0;
}
