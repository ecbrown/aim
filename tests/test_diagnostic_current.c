/*
 * test_diagnostic_current.c — Signed mesh current and boundary-motion controls
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#  include <process.h>
#  define AIM_DIAG_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_DIAG_TEST_PID() ((int)getpid())
#endif

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static aim_wfn *make_current_test_wfn(void)
{
    const double nuclear_charge[1] = {1.0};
    const double atom_xyz[3] = {0.0, 0.0, 0.0};
    const int32_t shell_atom[1] = {0};
    const int32_t shell_l[1] = {0};
    const int32_t shell_nprim[1] = {1};
    const double exponent[1] = {1.0};
    const double primitive_coefficient[1] = {1.0};
    const double occupation[1] = {1.0};
    const double orbital_coefficient[1] = {1.0};
    return aim_wfn_create_gto(1, nuclear_charge, atom_xyz, 1, shell_atom, shell_l, shell_nprim,
                              exponent, primitive_coefficient, 0, 1, 1, occupation, orbital_coefficient);
}

#ifdef AIM_HAVE_HDF5
static int test_unsupported_surface_cleanup(void)
{
    const double nuclear_charge[2] = {1.0, 1.0};
    const double atom_xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    const int32_t shell_atom[2] = {0, 1}, shell_l[2] = {0, 0}, shell_nprim[2] = {1, 1};
    const double exponent[2] = {0.65, 0.65}, primitive_coefficient[2] = {1.0, 1.0};
    const double overlap = exp(-1.3), occupation[1] = {1.0};
    double C[2] = {0.0, 0.0};
    const double norm = 1.0 / sqrt(2.0 * (1.0 + overlap));
    C[0] = C[1] = norm;
    char wfx_path[1024], h5_path[1024];
    const int32_t pid = AIM_DIAG_TEST_PID();
    int nw = snprintf(wfx_path, sizeof(wfx_path), "%s/diagnostic-current-leak-%d.wfx", AIM_BINARY_DIR, (int)pid);
    int nh = snprintf(h5_path, sizeof(h5_path), "%s/diagnostic-current-leak-%d.aimh5", AIM_BINARY_DIR, (int)pid);
    if (nw < 0 || (size_t)nw >= sizeof(wfx_path) || nh < 0 || (size_t)nh >= sizeof(h5_path)) return 0;
    (void)remove(wfx_path);
    (void)remove(h5_path);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 0;
    aim_wfn *wfn = aim_wfn_create_gto(2, nuclear_charge, atom_xyz, 2, shell_atom, shell_l, shell_nprim,
                                      exponent, primitive_coefficient, 0, 1, 1, occupation, C);
    int32_t rc = wfn ? aim_wfn_write_wfx3(wfn, wfx_path) : AIM_ERR_NOMEM;
    aim_wfn_destroy(wfn);
    int32_t n_cps = 0, n_basins = 0;
    if (rc == AIM_OK) rc = aim_wfx_to_h5(wfx_path, h5_path);
    if (rc == AIM_OK) rc = aim_h5_run_project(ctx, h5_path, AIM_H5_BIE_OFF, 0, &n_cps, &n_basins);

    const double vertices[9] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    const int32_t triangles[3] = {0, 1, 2};
    aim_diagnostic_surface surface;
    memset(&surface, 0, sizeof(surface));
    surface.n_vertices = 3;
    surface.n_triangles = 1;
    surface.vertices_xyz_bohr = vertices;
    surface.triangles_idx = triangles;
    surface.surface_kind = 0; /* unsupported kind: refusal follows basin-current sampling */
    aim_h5_diagnostics_options options;
    memset(&options, 0, sizeof(options));
    options.components = AIM_H5_DIAG_NOETHER_CURRENT;
    options.surface = &surface;
    if (rc == AIM_OK && n_basins > 0) rc = aim_h5_run_project_diagnostics(ctx, h5_path, &options);
    else if (rc == AIM_OK) rc = AIM_ERR_RANGE;

    (void)remove(wfx_path);
    (void)remove(h5_path);
    aim_ctx_destroy(ctx);
    return rc == AIM_ERR_UNSUPPORTED;
}
#endif

int main(void)
{
    int failed = 0;
    aim_wfn *wfn = make_current_test_wfn();
    if (!expect(wfn != NULL, "create scalar current fixture")) return 1;

    aim_em_field_spec field;
    memset(&field, 0, sizeof(field));
    field.has_vec_potential = 1;
    field.vec_potential[2] = 1.0;
    failed |= !expect(aim_wfn_set_em_field(wfn, &field) == AIM_OK, "set constant vector potential");

    const double vertices[9] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    int32_t triangles[3] = {0, 1, 2};
    const double drift = 1.0 / AIM_C_AU;
    double velocity[9] = {0.0, 0.0, drift, 0.0, 0.0, drift, 0.0, 0.0, drift};
    double vertex_current[9];
    aim_diagnostic_surface surface;
    memset(&surface, 0, sizeof(surface));
    surface.n_vertices = 3;
    surface.n_triangles = 1;
    surface.vertices_xyz_bohr = vertices;
    surface.triangles_idx = triangles;
    surface.surface_kind = AIM_DIAGNOSTIC_SURFACE_IAS_PATCH;
    surface.boundary_motion = AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED;

    aim_diagnostic_current_options options;
    memset(&options, 0, sizeof(options));
    options.density_time_mode = AIM_DIAGNOSTIC_DENSITY_TIME_STATIONARY;
    aim_diagnostic_current_result forward;
    int32_t rc = aim_diagnostic_current_wfn(NULL, wfn, &surface, &options, vertex_current, &forward);
    failed |= !expect((rc == AIM_OK || rc == AIM_ERR_CONVERGE) &&
                      forward.absolute_flux_tolerance_e_per_au == 1e-8 &&
                      forward.absolute_continuity_tolerance_e_per_bohr_au == 1e-8 &&
                      forward.relative_tolerance == 1e-6 && forward.max_refinement_depth == 4,
                      "use documented physical-unit quadrature defaults and expose convergence status");
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
        failed |= !expect(forward.current_operator == AIM_DIAGNOSTIC_CURRENT_OPERATOR_SCALAR_PROBABILITY &&
                          forward.frame_convention == AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE &&
                          forward.boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED &&
                          forward.density_time_mode == AIM_DIAGNOSTIC_DENSITY_TIME_STATIONARY &&
                          forward.time_au == 0.0,
                          "record the operator, frame, time, and explicit stationarity models");
        failed |= !expect(forward.n_triangles_total == 1 && forward.n_triangles_integrated == 1 &&
                          fabs(forward.mesh_area_bohr2 - 0.5) < 1e-15,
                          "report triangle count and exact geometric area");
        failed |= !expect(forward.signed_lab_flux_e_per_au > 0.0 &&
                          !forward.relative_flux_available && isnan(forward.signed_relative_flux_e_per_au),
                          "preserve signed lab flux and leave relative flux unavailable by default");
        failed |= !expect(forward.continuity_control_available &&
                          isfinite(forward.continuity_surface_rms_e_bohr3_au) &&
                          isfinite(forward.continuity_surface_l1_e_per_bohr_au) &&
                          isfinite(forward.continuity_l1_error_estimate_e_per_bohr_au),
                          "evaluate continuity only under the explicit stationary-density assertion");
        failed |= !expect(isfinite(forward.lab_flux_error_estimate_e_per_au) &&
                          (forward.quadrature_converged ? rc == AIM_OK : rc == AIM_ERR_CONVERGE),
                          "report raw embedded flux error and make status match the convergence flag");
        failed |= !expect(forward.orientation_is_supplied_winding && !forward.outward_orientation_certified &&
                          !forward.physical_boundary_coverage_available && !forward.closed_basin_balance_available,
                          "do not claim physical boundary coverage or basin closure for an IAS patch");
        failed |= !expect(isfinite(vertex_current[2]) && vertex_current[2] > 0.0,
                          "export current-density vector components at mesh vertices");
    }

    options.absolute_flux_tolerance_e_per_au = 1e-14;
    options.absolute_continuity_tolerance_e_per_bohr_au = 1e-14;
    options.relative_tolerance = 1e-12;
    options.max_refinement_depth = 1;
    aim_diagnostic_current_result coarse;
    rc = aim_diagnostic_current_wfn(NULL, wfn, &surface, &options, NULL, &coarse);
    failed |= !expect((rc == AIM_OK || rc == AIM_ERR_CONVERGE) &&
                      isfinite(coarse.lab_flux_error_estimate_e_per_au),
                      "bounded coarse embedded quadrature returns its error estimate");
    options.max_refinement_depth = 4;
    aim_diagnostic_current_result refined;
    int32_t refined_rc = aim_diagnostic_current_wfn(NULL, wfn, &surface, &options, NULL, &refined);
    failed |= !expect((refined_rc == AIM_OK || refined_rc == AIM_ERR_CONVERGE) &&
                      isfinite(refined.lab_flux_error_estimate_e_per_au) &&
                      refined.lab_flux_error_estimate_e_per_au < coarse.lab_flux_error_estimate_e_per_au,
                      "additional adaptive levels reduce the nontrivial Gaussian triangle error estimate");

    options.absolute_flux_tolerance_e_per_au = 1e-4;
    options.absolute_continuity_tolerance_e_per_bohr_au = 1e-4;
    options.relative_tolerance = 1e-4;
    options.max_refinement_depth = 4;

    surface.boundary_motion = AIM_DIAGNOSTIC_BOUNDARY_STATIONARY;
    aim_diagnostic_current_result stationary_boundary;
    rc = aim_diagnostic_current_wfn(NULL, wfn, &surface, &options, NULL, &stationary_boundary);
    failed |= !expect(rc == AIM_OK && stationary_boundary.relative_flux_available &&
                      stationary_boundary.boundary_transport_e_per_au == 0.0 &&
                      stationary_boundary.signed_relative_flux_e_per_au == stationary_boundary.signed_lab_flux_e_per_au,
                      "stationary-boundary relative flux requires and honors the explicit assertion");

    surface.boundary_motion = AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY;
    surface.vertex_velocity_bohr_per_au = velocity;
    aim_diagnostic_current_result moving;
    rc = aim_diagnostic_current_wfn(NULL, wfn, &surface, &options, NULL, &moving);
    failed |= !expect(rc == AIM_OK && moving.relative_flux_available &&
                      moving.boundary_transport_e_per_au > 0.0 &&
                      fabs(moving.signed_relative_flux_e_per_au -
                           (moving.signed_lab_flux_e_per_au - moving.boundary_transport_e_per_au)) < 1e-15 &&
                      fabs(moving.signed_relative_flux_e_per_au) < 1e-14,
                      "moving-boundary balance subtracts rho v_n and vanishes when v_surface=A/c");

    surface.vertex_velocity_bohr_per_au = NULL;
    surface.boundary_motion = AIM_DIAGNOSTIC_BOUNDARY_STATIONARY;
    triangles[0] = 0;
    triangles[1] = 2;
    triangles[2] = 1;
    aim_diagnostic_current_result reverse;
    rc = aim_diagnostic_current_wfn(NULL, wfn, &surface, &options, NULL, &reverse);
    failed |= !expect(rc == AIM_OK && fabs(reverse.signed_lab_flux_e_per_au +
                                           stationary_boundary.signed_lab_flux_e_per_au) < 1e-14,
                      "reversing triangle winding reverses the signed current flux");
    aim_wfn_destroy(wfn);

    int32_t status = AIM_OK;
    aim_wfx_4c_density *density = aim_wfx_4c_density_load_state(
        AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &status);
    if (!expect(density != NULL && status == AIM_OK, "load full-component 4c current fixture")) return 1;
    if (density) {
        surface.triangles_idx = triangles;
        surface.boundary_motion = AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED;
        options.density_time_mode = AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE;
        options.absolute_flux_tolerance_e_per_au = 1e-4;
        options.absolute_continuity_tolerance_e_per_bohr_au = 1e-4;
        options.relative_tolerance = 1e-4;
        options.max_refinement_depth = 4;
        aim_diagnostic_current_result d4_forward, d4_reverse;
        double d4_vertex_current[9];
        rc = aim_diagnostic_current_4c(NULL, density, &surface, &options, d4_vertex_current, &d4_forward);
        failed |= !expect(rc == AIM_OK && isfinite(d4_forward.signed_lab_flux_e_per_au) &&
                          d4_forward.current_operator == AIM_DIAGNOSTIC_CURRENT_OPERATOR_DIRAC_PROBABILITY &&
                          d4_forward.frame_convention == AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE &&
                          !d4_forward.continuity_control_available &&
                          !d4_forward.relative_flux_available && isfinite(d4_vertex_current[0]),
                          "integrate and export 4c Dirac current while leaving unspecified controls unavailable");
        triangles[1] = 1;
        triangles[2] = 2;
        rc = aim_diagnostic_current_4c(NULL, density, &surface, &options, NULL, &d4_reverse);
        failed |= !expect(rc == AIM_OK && fabs(d4_forward.signed_lab_flux_e_per_au +
                                               d4_reverse.signed_lab_flux_e_per_au) < 1e-12,
                          "4c patch flux also changes sign with supplied triangle winding");
        aim_wfx_4c_density_destroy(density);
    }
#ifdef AIM_HAVE_HDF5
    failed |= !expect(test_unsupported_surface_cleanup(),
                      "unsupported Noether-current surface refusal releases sampled basin-current allocations");
#endif
    return failed ? 1 : 0;
}
