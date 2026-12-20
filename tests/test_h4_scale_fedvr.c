/*
 * test_h4_scale_fedvr.c — scaled nuclear FE-DVR kernel and refinement contract
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_h4_scale_fedvr_internal.h"
#include "aim_test_skip.h"
#include "aim.h"

#include "aim/constants.h"
#include "aim/export.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures;

static void check(int ok, const char *what)
{
    if (!ok) {
        fprintf(stderr, "FAIL: %s\n", what);
        ++failures;
    }
}

static int close_abs(double a, double b, double tol)
{
    return isfinite(a) && isfinite(b) && fabs(a - b) <= tol;
}

static void check_analytic_dilation(void)
{
    const double alpha = 0.73;
    const double mean_r2 = 3.0 / (4.0 * alpha);
    const double mean_r4 = 15.0 / (16.0 * alpha * alpha);
    const double mean_g = 1.5 - 2.0 * alpha * mean_r2;
    const double gram_g = 2.25 - 6.0 * alpha * mean_r2 + 4.0 * alpha * alpha * mean_r4;
    check(close_abs(mean_g, 0.0, 2e-15), "normalized 3D Gaussian has zero mean dilation generator");
    check(close_abs(gram_g, 1.5, 2e-15), "normalized 3D Gaussian has analytic dilation Gram <Gphi|Gphi>=3/2");

    const double edges[2] = {1.0, 2.0};
    const int32_t order[1] = {2};
    aim_h4_scale_mesh *mesh = NULL;
    check(aim_h4_scale_mesh_create(edges, order, 1, AIM_H4_SCALE_DIRICHLET_BOX, &mesh) == AIM_OK,
          "single-element p=2 scale mesh creates one interior FE-DVR node");
    if (!mesh) return;
    const double s[1] = {1.0}, zero[1] = {0.0}, q[1] = {1.5}, qzero[1] = {0.0};
    aim_h4_scale_operator *with_q = NULL, *without_q = NULL;
    const double mass = 1.5 * AIM_M_PROTON_AU;
    const double expected_b = 16.0 * (25.0 / 3.0 - 12.0 * log(2.0));
    aim_h4_scale_assembly_report rep;
    int32_t rc = aim_h4_scale_operator_create(mesh, 1, s, zero, zero, zero, q, mass,
                                               AIM_H4_SCALE_BO_BORN_HUANG, &with_q, &rep);
    check(rc == AIM_OK, "direct Gaussian dilation Gram assembles in the positive nuclear weak form");
    rc = aim_h4_scale_operator_create(mesh, 1, s, zero, zero, zero, qzero, mass,
                                      AIM_H4_SCALE_BO_BORN_HUANG, &without_q, NULL);
    check(rc == AIM_OK, "zero Gram comparison operator assembles");
    if (with_q && without_q) {
        const double *hw = aim_h4_scale_operator_hamiltonian(with_q);
        const double *h0 = aim_h4_scale_operator_hamiltonian(without_q);
        const double want = 1.5 * expected_b / (2.0 * mass);
        check(aim_h4_scale_operator_dimension(with_q) == 1 && close_abs(hw[0] - h0[0], want, 2e-12),
              "Q is assembled independently from D^T D with the analytic weighted FE integral");
        check(rep.electronic_mass_me == 1.0 && rep.nuclear_mass_me == mass &&
                  rep.electronic_model == AIM_H4_SCALE_BO_BORN_HUANG,
              "kernel labels the explicit clamped-electron Born-Huang mass convention");
    }
    aim_h4_scale_operator_free(with_q);
    aim_h4_scale_operator_free(without_q);
    aim_h4_scale_mesh_free(mesh);
}

static int make_two_channel_operator(const double *edges, const int32_t *orders, size_t ne,
                                     int32_t boundary, aim_h4_scale_mesh **mesh_out,
                                     aim_h4_scale_operator **op_out)
{
    const double s[4] = {1.0, 0.0, 0.0, 1.0};
    const double t[4] = {0.52, 0.025, 0.025, 0.71};
    const double v[4] = {-0.84, -0.035, -0.035, -0.62};
    const double d[4] = {0.0, 0.18, -0.18, 0.0};
    /* Direct channel Gram. Its entries are not constructed from the projected D. */
    const double q[4] = {1.5, 0.04, 0.04, 1.72};
    int32_t rc = aim_h4_scale_mesh_create(edges, orders, ne, boundary, mesh_out);
    if (rc != AIM_OK) return rc;
    rc = aim_h4_scale_operator_create(*mesh_out, 2, s, t, v, d, q,
                                      1.5 * AIM_M_PROTON_AU,
                                      AIM_H4_SCALE_BO_BORN_HUANG, op_out, NULL);
    if (rc != AIM_OK) { aim_h4_scale_mesh_free(*mesh_out); *mesh_out = NULL; }
    return rc;
}

static int32_t adaptive_energy_observable(const aim_h4_scale_operator *op,
                                          const double *state_re, const double *state_im,
                                          size_t n_observables, double *values, void *user_data)
{
    if (!op || !state_re || !state_im || n_observables != 1u || !values || !user_data) return AIM_ERR_ARG;
    double norm = 0.0, energy = 0.0;
    int32_t rc = aim_h4_scale_state_metrics(op, state_re, state_im, &norm, &energy);
    if (rc != AIM_OK || !isfinite(norm) || !isfinite(energy)) return rc == AIM_OK ? AIM_ERR_RANGE : rc;
    values[0] = energy;
    ++*(size_t *)user_data;
    return AIM_OK;
}

static void check_propagation_refinement(void)
{
    const double edges[4] = {0.4, 0.6, 0.8, 1.0};
    const int32_t orders[3] = {3, 3, 3};
    aim_h4_scale_mesh *mesh = NULL;
    aim_h4_scale_operator *op = NULL;
    int32_t rc = make_two_channel_operator(edges, orders, 3, AIM_H4_SCALE_CONTINUUM_LIMIT, &mesh, &op);
    check(rc == AIM_OK, "three-element continuum-sequence scale operator assembles");
    if (!op) return;
    const size_t n = aim_h4_scale_operator_dimension(op), ne = aim_h4_scale_mesh_n_elements(mesh);
    double *r = (double *)calloc(n, sizeof(*r)), *im = (double *)calloc(n, sizeof(*im));
    double *r1 = (double *)calloc(n, sizeof(*r1)), *im1 = (double *)calloc(n, sizeof(*im1));
    double *dr = (double *)calloc(n, sizeof(*dr)), *di = (double *)calloc(n, sizeof(*di));
    double *errors = (double *)calloc(ne, sizeof(*errors)), *tails = (double *)calloc(ne, sizeof(*tails));
    if (!r || !im || !r1 || !im1 || !dr || !di || !errors || !tails) {
        check(0, "allocations for bounded scale kernel fixture");
        free(r); free(im); free(r1); free(im1); free(dr); free(di); free(errors); free(tails);
        aim_h4_scale_operator_free(op); aim_h4_scale_mesh_free(mesh); return;
    }
    const double channel_re[2] = {1.0, 0.0}, channel_im[2] = {0.0, 0.0};
    double norm = 0.0, energy = 0.0;
    rc = aim_h4_scale_initial_gaussian(op, 0.7, 0.04132855, channel_re, channel_im, r, im, &norm);
    check(rc == AIM_OK && close_abs(norm, 1.0, 3e-14),
          "archived a0=0.7 sigma=0.04132855 envelope initializes without claiming an electronic H4 state");
    rc = aim_h4_scale_state_metrics(op, r, im, &norm, &energy);
    check(rc == AIM_OK && close_abs(norm, 1.0, 3e-14) && isfinite(energy),
          "generalized FE metric returns finite normalized state and energy");
    rc = aim_h4_scale_cayley_step(op, AIM_H4_SCALE_REAL_TIME, 1e-6, NAN, r, im, r1, im1);
    check(rc == AIM_OK, "one split-complex generalized Cayley step succeeds");
    double n1 = 0.0, e1 = 0.0;
    (void)aim_h4_scale_state_metrics(op, r1, im1, &n1, &e1);
    check(fabs(n1 - norm) < 2e-12 && fabs(e1 - energy) < 2e-10,
          "real-time Cayley step preserves the FE metric norm and Hermitian energy");

    rc = aim_h4_scale_time_derivative(op, AIM_H4_SCALE_REAL_TIME, NAN, r, im, dr, di);
    check(rc == AIM_OK, "semi-discrete real-time derivative is available for residual-driven adaptation");
    aim_h4_scale_error_report er;
    rc = aim_h4_scale_estimate_error(op, AIM_H4_SCALE_REAL_TIME, NAN, r, im, dr, di, errors, tails, &er);
    check(rc == AIM_OK && er.n_elements == ne && isfinite(er.right_boundary_population) &&
              isfinite(er.max_residual),
          "strong residual, hp-tail and continuum-edge population indicators are finite");

    aim_h4_scale_propagation_options po = {
        AIM_H4_SCALE_REAL_TIME, 5e-5, 1e-5, 1e-8, 2e-5, 1e-10, 1e-7, NAN, 64, 32
    };
    aim_h4_scale_propagation_report pr;
    rc = aim_h4_scale_propagate(op, &po, r1, im1, &pr);
    check(rc == AIM_OK && pr.accepted_steps > 0 && close_abs(pr.final_norm, pr.initial_norm, 2e-10) &&
              pr.max_real_time_energy_drift_ha < 2e-9,
          "adaptive step-doubling real-time propagation preserves metric norm and energy");
    rc = aim_h4_scale_cayley_step(op, AIM_H4_SCALE_IMAGINARY_TIME, 1e-6, energy, r, im, r1, im1);
    (void)aim_h4_scale_state_metrics(op, r1, im1, &n1, &e1);
    check(rc == AIM_OK && close_abs(n1, norm, 2e-11) && e1 <= energy + 2e-12,
          "shifted imaginary-time Cayley step preserves norm after normalization and lowers energy");
    po.mode = AIM_H4_SCALE_IMAGINARY_TIME;
    po.final_time_au = 2e-5;
    po.initial_step_au = 1e-6;
    po.min_step_au = 1e-8;
    po.max_step_au = 2e-6;
    po.imaginary_energy_shift_ha = energy;
    rc = aim_h4_scale_propagate(op, &po, r1, im1, &pr);
    check(rc == AIM_OK && pr.accepted_steps > 0 && close_abs(pr.final_norm, pr.initial_norm, 2e-10) &&
              pr.final_energy_ha <= pr.initial_energy_ha + 2e-11,
          "adaptive imaginary-time filtering normalizes in the FE metric and never accepts an energy rise");

    /* A smooth, high-residual element raises p; the edge indicator extends the
     * finite Dirichlet box.  A rough element instead bisects h. */
    double fake_error[3] = {1.0, 0.0, 0.0}, fake_tail[3] = {0.0, 0.0, 0.0};
    aim_h4_scale_error_report fake = {3, fake_error, fake_tail, 0.0, 0.2, 1.0, 0.0, 0.0, 0.0};
    aim_h4_scale_refine_options ro = {0.1, 0.05, 0.2, 1.0, 8, 32, 64};
    aim_h4_scale_mesh *refined = NULL;
    aim_h4_scale_refine_report rr;
    rc = aim_h4_scale_refine_mesh(mesh, &fake, &ro, &refined, &rr);
    check(rc == AIM_OK && rr.p_refinements == 1 && rr.extended_right &&
              aim_h4_scale_mesh_n_elements(refined) == 4,
          "error-driven p enrichment and a_max continuum extension create a new mesh");
    aim_h4_scale_operator *refined_op = NULL;
    if (refined) {
        const double s[4] = {1.0, 0.0, 0.0, 1.0}, t[4] = {0.52, 0.025, 0.025, 0.71};
        const double v[4] = {-0.84, -0.035, -0.035, -0.62}, d[4] = {0.0, 0.18, -0.18, 0.0};
        const double q[4] = {1.5, 0.04, 0.04, 1.72};
        rc = aim_h4_scale_operator_create(refined, 2, s, t, v, d, q, 1.5 * AIM_M_PROTON_AU,
                                          AIM_H4_SCALE_BO_BORN_HUANG, &refined_op, NULL);
        check(rc == AIM_OK, "refined hp and extended continuum-sequence operator assembles");
    }
    if (refined_op) {
        const size_t nn = aim_h4_scale_operator_dimension(refined_op);
        double *projected_re = (double *)malloc(nn * sizeof(*projected_re));
        double *projected_im = (double *)malloc(nn * sizeof(*projected_im));
        aim_h4_scale_projection_report projection;
        rc = aim_h4_scale_project_state(op, r, im, refined_op, projected_re, projected_im, &projection);
        check(rc == AIM_OK && fabs(projection.norm_after - projection.norm_before) < 2e-12 &&
                  projection.orthogonal_projection_error < 2e-8,
              "remesh projection preserves the metric norm and reports the pre-rescale projection error");
        const double observables_old[2] = {0.7, 0.0}, observables_new[2] = {0.7, 0.0};
        aim_h4_scale_convergence_options co = {2e-7, 2e-6, 1e-12, 1e-8, 2e-7};
        aim_h4_scale_convergence_report cr;
        rc = aim_h4_scale_compare(op, r, im, observables_old, refined_op, projected_re, projected_im,
                                  observables_new, 2, &co, &cr);
        check(rc == AIM_OK && cr.phase_error_rad < 1e-8 && cr.remesh_projection_error < 2e-8,
              "controlled mesh comparison reports observable, energy, norm, state and phase convergence");
        free(projected_re); free(projected_im);
    }

    double rough_error[3] = {1.0, 0.0, 0.0}, rough_tail[3] = {0.8, 0.0, 0.0};
    aim_h4_scale_error_report rough = {3, rough_error, rough_tail, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0};
    aim_h4_scale_mesh *bisected = NULL;
    rc = aim_h4_scale_refine_mesh(mesh, &rough, &ro, &bisected, &rr);
    check(rc == AIM_OK && rr.h_refinements == 1 && aim_h4_scale_mesh_n_elements(bisected) == 4,
          "non-smooth indicator drives h bisection when p enrichment is inefficient");
    aim_h4_scale_mesh_free(bisected);

    const double s[4] = {1.0, 0.0, 0.0, 1.0};
    const double t[4] = {0.52, 0.025, 0.025, 0.71};
    const double v[4] = {-0.84, -0.035, -0.035, -0.62};
    const double d[4] = {0.0, 0.18, -0.18, 0.0};
    const double q[4] = {1.5, 0.04, 0.04, 1.72};
    size_t observable_calls = 0;
    aim_h4_scale_adaptive_options adaptive = {
        .initial_mesh = mesh,
        .n_channel = 2,
        .channel_s = s,
        .channel_t_y = t,
        .channel_v_y = v,
        .channel_d = d,
        .channel_q = q,
        .nuclear_mass_me = 1.5 * AIM_M_PROTON_AU,
        .electronic_model = AIM_H4_SCALE_BO_BORN_HUANG,
        .initial_state_re = r,
        .initial_state_im = im,
        .propagation = {AIM_H4_SCALE_REAL_TIME, 2e-8, 1e-8, 1e-12, 1e-8,
                        1e-8, 1e-7, NAN, 512, 64},
        .refinement = {1e6, 1.1, 0.2, 1.0, 8, 32, 64},
        .convergence = {1e-10, 1e-4, 1e-4, 1e-3, 1e-3},
        .quadrature_error_tolerance = 1e-6,
        .max_mesh_levels = 3,
        .max_time_refinements = 2,
        .n_observables = 1,
        .observable = adaptive_energy_observable,
        .observable_user_data = &observable_calls
    };
    aim_h4_scale_adaptive_result adaptive_result;
    rc = aim_h4_scale_adaptive_solve(&adaptive, &adaptive_result);
    if (rc != AIM_OK || !adaptive_result.converged || !adaptive_result.mesh_converged ||
        !adaptive_result.time_converged || adaptive_result.mesh_levels < 2 ||
        adaptive_result.time_levels < 2 || observable_calls < 4u ||
        !adaptive_result.error.element_error || !adaptive_result.error.modal_tail_ratio) {
        fprintf(stderr,
                "adaptive driver diagnostic: rc=%d mesh_levels=%d time_levels=%d "
                "converged=%d mesh=%d time=%d observable_calls=%zu residual=%.9g "
                "left=%.9g right=%.9g quad=%.9g time_state=%.9g time_phase=%.9g "
                "mesh_state=%.9g mesh_phase=%.9g initial_projection=%.9g detail=%s\n",
                (int)rc, (int)adaptive_result.mesh_levels,
                (int)adaptive_result.time_levels, (int)adaptive_result.converged,
                (int)adaptive_result.mesh_converged, (int)adaptive_result.time_converged,
                observable_calls, adaptive_result.error.max_residual,
                adaptive_result.error.left_boundary_population,
                adaptive_result.error.right_boundary_population,
                adaptive_result.error.quadrature_error_estimate,
                adaptive_result.time_convergence.state_error,
                adaptive_result.time_convergence.phase_error_rad,
                adaptive_result.mesh_convergence.state_error,
                adaptive_result.mesh_convergence.phase_error_rad,
                adaptive_result.initial_projection.orthogonal_projection_error,
                aim_last_error_detail() ? aim_last_error_detail() : "(none)");
    }
    check(rc == AIM_OK && adaptive_result.converged && adaptive_result.mesh_converged &&
              adaptive_result.time_converged && adaptive_result.mesh_levels >= 2 &&
              adaptive_result.time_levels >= 2 && observable_calls >= 4u &&
              adaptive_result.error.element_error && adaptive_result.error.modal_tail_ratio,
          "top-level driver repeats the projected initial state, tightens time resolution, and certifies callback observables across h/p meshes");
    if (rc == AIM_OK && adaptive_result.converged && adaptive_result.op &&
        adaptive_result.error.element_error && adaptive_result.error.modal_tail_ratio) {
        const aim_h4_scale_mesh *final_mesh = aim_h4_scale_operator_mesh(adaptive_result.op);
        const size_t final_elements = aim_h4_scale_mesh_n_elements(final_mesh);
        const size_t final_dof = aim_h4_scale_mesh_n_dof(final_mesh);
        const int32_t *final_orders = aim_h4_scale_mesh_orders(final_mesh);
        int32_t min_order = INT32_MAX, max_order = 0;
        double max_tail = 0.0, max_element_error = 0.0;
        for (size_t e = 0; e < final_elements; ++e) {
            min_order = final_orders[e] < min_order ? final_orders[e] : min_order;
            max_order = final_orders[e] > max_order ? final_orders[e] : max_order;
            max_tail = fmax(max_tail, adaptive_result.modal_tail_ratio[e]);
            max_element_error = fmax(max_element_error, adaptive_result.element_error[e]);
        }
        printf("scaled FE-DVR adaptive diagnostic: mesh/time levels=%d/%d, final elements/dof=%zu/%zu, "
               "p=%d..%d, norm=%.12g, energy=%.12g Ha, observable(E)=%.12g Ha, calls=%zu; "
               "time state/phase/norm/E/observable errors=%.3g/%.3g/%.3g/%.3g/%.3g, "
               "mesh state/phase/norm/E/observable errors=%.3g/%.3g/%.3g/%.3g/%.3g; "
               "residual=%.3g element=%.3g tail=%.3g edge=%.3g/%.3g quad=%.3g, "
               "initial reprojection=%.3g\n",
               (int)adaptive_result.mesh_levels, (int)adaptive_result.time_levels,
               final_elements, final_dof, (int)min_order, (int)max_order,
               adaptive_result.error.total_norm, adaptive_result.error.energy_ha,
               adaptive_result.observables[0], observable_calls,
               adaptive_result.time_convergence.state_error,
               adaptive_result.time_convergence.phase_error_rad,
               adaptive_result.time_convergence.norm_error,
               adaptive_result.time_convergence.energy_error_ha,
               adaptive_result.time_convergence.observable_max_error,
               adaptive_result.mesh_convergence.state_error,
               adaptive_result.mesh_convergence.phase_error_rad,
               adaptive_result.mesh_convergence.norm_error,
               adaptive_result.mesh_convergence.energy_error_ha,
               adaptive_result.mesh_convergence.observable_max_error,
               adaptive_result.error.max_residual, max_element_error, max_tail,
               adaptive_result.error.left_boundary_population,
               adaptive_result.error.right_boundary_population,
               adaptive_result.error.quadrature_error_estimate,
               adaptive_result.initial_projection.orthogonal_projection_error);
    }
    aim_h4_scale_adaptive_result_free(&adaptive_result);

    aim_h4_scale_mesh_free(refined);
    aim_h4_scale_operator_free(refined_op);
    free(r); free(im); free(r1); free(im1); free(dr); free(di); free(errors); free(tails);
    aim_h4_scale_operator_free(op);
    aim_h4_scale_mesh_free(mesh);
}

int main(void)
{
    if (aim_test_experimental_skipped("scaled-coordinate H4 nuclear FE-DVR kernel only; set AIM_RUN_EXPERIMENTAL=1 to run"))
        return aim_test_status(0);
    printf("scaled nuclear FE-DVR kernel: algebraic channel fixtures, not an H4 electronic spectrum or explosion solution\n");
    printf("model: equal-proton fixed-Td Born-Huang channels; M=3*m_p/2, m_e=1, +6/a; finite Dirichlet boxes\n");
    printf("initialization reference: a0=0.7 bohr, sigma=0.04132855 bohr; caller must provide actual electronic channels\n");
    check_analytic_dilation();
    check_propagation_refinement();
    if (failures) fprintf(stderr, "FAIL: %d scaled FE-DVR kernel checks failed\n", failures);
    else puts("PASS: scaled weak operator, analytic dilation Gram, adaptive propagation and hp/domain contract");
    return failures ? 1 : 0;
}
