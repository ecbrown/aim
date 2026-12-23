/*
 * aim/topology.h — Critical points, multipole approximate density, persistence & spacetime CPs
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TOPOLOGY_H
#define AIM_TOPOLOGY_H

#include "aim/wfn.h"

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 6. Critical Points, Bond Paths, & 4D Sylvester Inertia
 * ------------------------------------------------------------------------- */
/* Newton refinement of one critical point from seed_xyz, followed by the sampled local test (the "certify" in these
 * two names is historical). Returns AIM_OK for a Newton step below 1e-8 bohr or an exact zero gradient and Hessian
 * at positive density (rank zero, which does not pass the local test). Returns
 * AIM_ERR_CONVERGE when it did not; cp_out then holds the last iterate, with local_test_passed = 0 and
 * krawczyk_radius = -1, and its type does not describe a critical point. Other negative values leave cp_out
 * untouched. A positive krawczyk_box_halfwidth is the initial trial halfwidth; the sampled box is halved until the
 * contraction test passes or reaches the coordinate-resolution floor. A value <= 0 selects an initial 1e-4 bohr.
 * The initial halfwidth is raised to the resolution floor when necessary. No threshold is absolute in the density:
 * convergence is judged on the step, rank relative to the largest Hessian eigenvalue (1e-10). */
AIM_API int32_t aim_refine_and_certify_cp(
    const aim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    aim_cp *cp_out);

AIM_API int32_t aim_certify_cp_flat(
    const aim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    double *out_buf14);

/* -------------------------------------------------------------------------
 * Critical-point search of a molecular density
 *
 * A sampled multistart Newton search (seeds from the geometry, from the points already found, and from a
 * deterministic low-discrepancy sequence in a box about the nuclei), refined in rounds. It carries no completeness
 * guarantee: points can be missed. The Poincare-Hopf sum n - b + r - c of the points found is reported as computed.
 * When the superlevel set rho >= rho_floor is compact (the density is below rho_floor outside a box), with every
 * critical point in it listed and none degenerate, the sum is the Euler characteristic of the region rho >= rho_floor,
 * which is 1 when that region is a ball, as for most molecules. A density with zero surfaces,
 * as one orbital that a diffuse basis makes change sign far out (H2+ in aug-cc-pVQZ: two maxima of 5.5e-10 beyond a
 * closed zero surface), splits the region, and the sum is then that of its parts: AIM_CPS_SEPARATE_REGIONS says that
 * no listed bond point joins all the listed maxima (each path is followed for at most 4000 steps of at most 0.3 bohr,
 * so a maximum more than about 1200 bohr along a path is not joined, and a path from a bond point that leaves the
 * search box or reaches no listed maximum joins nothing), and aim_cp_regions numbers the regions. So a sum other
 * than 1 means points are missing (or lie outside the box or are degenerate), the superlevel set is not compact, or
 * rho >= rho_floor is not a ball; a sum of 1 does not show that none are missing. The local_test_passed member of
 * aim_cp is a contraction test sampled at 27 points of a box. Its initial halfwidth is reduced until the test passes
 * or reaches coordinate resolution; it is not an interval proof. The result is the same
 * for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum aim_cp_search_flag {
    AIM_CPS_PH_MISMATCH        = 1,  /* n - b + r - c != 1 */
    AIM_CPS_TRUNCATED          = 2,  /* more points found than max_cps */
    AIM_CPS_DEGENERATE_POINTS  = 4,  /* rank < 3 zeros of grad rho were reached; not listed or counted */
    AIM_CPS_LOCAL_TEST_FAILED  = 8,  /* some listed points fail the sampled contraction test */
    AIM_CPS_STILL_FINDING      = 16, /* the last round still added points */
    AIM_CPS_BELOW_FLOOR_ZEROS  = 32, /* zeros of grad rho below rho_floor were reached and discarded */
    AIM_CPS_DENSITY_AT_BOX     = 64, /* rho >= rho_floor on a face of the box: points may lie outside it */
    AIM_CPS_SOURCE_FAILED      = 128, /* the density callback failed: nothing else in the report is a result */
    AIM_CPS_SEPARATE_REGIONS   = 256  /* no listed bond point joins all the listed maxima into one region, as far as
                                         * the paths from them reach listed maxima inside the box */
};

typedef struct aim_cp_search_options {
    double  rho_floor;    /* points of lower density are not reported; <= 0 selects 1e-10 */
    double  box_margin;   /* search box margin beyond the nuclei in bohr; <= 0 selects 12 */
    int32_t max_rounds;   /* refinement rounds after the geometric round; <= 0 selects 6 */
    int32_t reserved;     /* set to 0 */
} aim_cp_search_options;

typedef struct aim_cp_search_report {
    int32_t status_flags;       /* OR of enum aim_cp_search_flag */
    int32_t n_found;            /* non-degenerate points found */
    int32_t n_written;          /* points stored in cps_out */
    int32_t counts_nbrc[4];     /* over all n_found points */
    int32_t euler;              /* n - b + r - c of those counts */
    int32_t n_degenerate;       /* distinct degenerate zeros reached; a continuum of them gives many */
    int32_t n_local_test_failed;
    int32_t rounds;             /* refinement rounds run */
    int32_t n_new_last_round;   /* non-degenerate points first reached in the last round */
    int32_t source_status;      /* the callback's status when AIM_CPS_SOURCE_FAILED is set, else 0 */
    int64_t n_seeds;            /* Newton iterations started (seeds at or above the floor) */
    int64_t n_unconverged;
    int64_t n_left_region;      /* left the box or fell far below the floor */
    int64_t n_below_floor;      /* converged below the floor and discarded */
    double  rho_floor;
    double  box_lo[3];
    double  box_hi[3];
    double  box_face_rho_max;   /* largest density sampled on a 41 x 41 mesh of each box face */
} aim_cp_search_report;

/* A real density seen by the search. eval writes rho at xyz, and for deriv_order 2 also grad[3] and the row-major
 * hess[9] (both NULL for deriv_order 0); it returns AIM_OK or a negative status. The values must be finite wherever
 * it is called in the box: a value that is not counts as a failure with AIM_ERR_RANGE. A failure ends the search: that
 * status is returned (AIM_ERR_ARG for a positive one) and report carries AIM_CPS_SOURCE_FAILED, which tells a
 * callback's AIM_ERR_RANGE or AIM_ERR_CONVERGE apart from the search's own. It is called concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic.
 * The centres (usually the nuclei, at least one) fix the search box and the geometric seeds. */
typedef int32_t (*aim_density_jet_fn)(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                        double *rho, double grad[3], double hess[9]);

typedef struct aim_density_source {
    aim_density_jet_fn eval;
    void           *user;
    aim_int       n_scratch;
    int32_t         n_centers;
    int32_t         n_extra_seeds;   /* optional further seeds */
    int32_t         n_mirror_planes; /* optional symmetry planes (r - mirror_point) . n = 0 of the caller, used only for
                                      * seeding; aim_search_critical_points takes none from a wavefunction in 1.7.1 */
    int32_t         reserved;        /* set to 0 */
    const double   *center_xyz;      /* [3 * n_centers] */
    const double   *extra_seed_xyz;  /* [3 * n_extra_seeds] */
    const double   *mirror_point;    /* [3] */
    const double   *mirror_normals;  /* [3 * n_mirror_planes], unit vectors */
} aim_density_source;

/* An approximate density that guides the ray integration of the basins (aim_integrate_atom_adaptive_flat and the
 * other ray entry points that take a context). The integrator finds each interatomic surface along a ray by bisection,
 * and each step is an ascent on the exact density. With a guide the bisection is first run on the guide, down to a
 * width where the guide is trusted; the exact density then checks the two ends of that interval, and the exact
 * bisection resumes inside it. A proposal that the exact density does not confirm is dropped (the call then costs two
 * ascents more than without a guide) and the bisection runs as before, so a guide changes the cost and not the
 * surface: the crossing it ends with is the crossing between the same two exactly confirmed points. A bad guide
 * therefore costs time and cannot change a result beyond the bisection width. A guide helps when the exact density is
 * expensive (a large basis, many core functions, a heavy atom) or hard to climb.
 *
 * guide->eval is called with deriv_order 0 (rho), deriv_order 1 (rho and grad[3], hess NULL), and deriv_order 2
 * (rho, grad[3], and hess[9] when BK natural-flow pre-refines angular patches and seeds critical points for
 * aim_integrate_density_basins / _flow / _flow_source), concurrently, each caller with its own scratch of
 * guide->n_scratch doubles, and must be deterministic; rho must be positive where the exact density is. On small
 * wavefunctions (below ~250 AOs) evaluating the guide can cost more than the exact basis; the guide helps when
 * the exact density is expensive (large nao, many core primitives, heavy atoms, 4c spinors) or hard to climb.
 * The multipole approximate density (aim_multipole_approx_density_as_source) is such a source. Only eval, user and n_scratch are
 * read; the attractors and centers are those of the wavefunction. The context copies the structure, not what user
 * points to: that, and the callback, must stay valid until the guide is cleared (guide NULL) or the context is
 * destroyed. The guide is optional and off by default. AIM_ERR_ARG for a NULL eval or a negative n_scratch. */
AIM_API int32_t aim_ctx_set_basin_guide(aim_ctx *ctx, const aim_density_source *guide);

/* Evaluate the selected four-component J^0 field at one Cartesian point in bohr. rho_out is required; grad_out
 * and hess_out are optional, and are written when deriv_order is at least one or two. The density is the real-space
 * contraction of the selected full-complex spinor 1-RDM with the explicit quaternion/Kramers spinor basis. */
AIM_API int32_t aim_wfx_4c_density_eval_point(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9]);

/* The density of the small components alone, rho_S = psi_S^dagger psi_S, at one Cartesian point in bohr, with the same
 * arguments as aim_wfx_4c_density_eval_point. J^0 = rho_L + rho_S for the large-component density rho_L, so the large
 * component is the difference of the two evaluations. A density without small-component functions has rho_S = 0
 * everywhere. rho_S is the density whose boundary flux aim_mc_integrate_basins reports as small_component_boundary_flux.
 * AIM_ERR_ARG, AIM_ERR_RANGE and AIM_ERR_NOMEM as for aim_wfx_4c_density_eval_point. */
AIM_API int32_t aim_wfx_4c_density_eval_small_point(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9]);

/* Adapt a loaded 4C J^0 handle to the general density-source interface. source_out's pointers refer into density,
 * so the handle must outlive every use of the source. Each concurrent callback requires n_scratch doubles, as set
 * by this function. This enables density-only critical-point search through aim_search_critical_points_source. */
AIM_API int32_t aim_wfx_4c_density_as_source(
    const aim_wfx_4c_density *density,
    aim_density_source *source_out);

/* As aim_search_critical_points, for any density source */
AIM_API int32_t aim_search_critical_points_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* As aim_search_critical_points_source for a source defined on a closed rectangular cell. The cell bounds are in bohr.
 * The full CP search box must lie in the cell; an insufficient cell or a named seed outside the search box returns
 * AIM_ERR_RANGE before the callback is called. Generated seeds outside the search box or cell are refused. The callback
 * is guarded against every out-of-cell query, including symmetry checks. This function does not extend or approximate
 * the source outside its declared cell. The existing unbounded source entry point and aim_density_source layout are
 * unchanged. */
AIM_API int32_t aim_search_critical_points_bounded_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const double source_lo_bohr[3],
    const double source_hi_bohr[3],
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* Metadata for a loaded native multiwavelet density snapshot. The density handle evaluates only the stored real
 * density. Native orbital arrays may be archived in the file, but this handle does not reconstruct or evaluate them.
 * Pair density, one-/two-electron integrals, and BIE operators are explicitly unavailable in this density-only v1
 * reader. cell_bohr is [xlo,xhi,ylo,yhi,zlo,zhi]; boundary_condition_codes uses the same face order and MADNESS
 * boundary enum values. The currently evaluated snapshot requires BC_FREE (2) on every face. */
typedef struct aim_native_mra_density_info {
    int64_t state_id;
    int32_t basis_order;
    int32_t n_centers;
    int64_t n_nodes;
    int64_t n_coeff_nodes;
    double mra_threshold;
    int32_t native_orbitals_in_file;
    int64_t native_orbital_count_in_file;
    int32_t pair_density_available;
    int32_t integrals_available;
    int32_t bie_available;
    double cell_bohr[6];
    int32_t boundary_condition_codes[6];
} aim_native_mra_density_info;

/* Read-only, thread-safe access to a reconstructed real MADNESS 3D density. Every coordinate and derivative uses the
 * normalized shifted-Legendre coefficients stored in the native tree; no grid projection or finite difference is
 * performed. Coordinates outside the closed native cell return AIM_ERR_RANGE. */
AIM_API void aim_native_mra_density_destroy(aim_native_mra_density *density);
AIM_API int32_t aim_native_mra_density_get_info(
    const aim_native_mra_density *density,
    aim_native_mra_density_info *info_out);
AIM_API int32_t aim_native_mra_density_eval_point(
    const aim_native_mra_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9]);
/* The handle must outlive every use of source_out. Use info.cell_bohr to bound a subsequent
 * aim_search_critical_points_bounded_source call. */
AIM_API int32_t aim_native_mra_density_as_source(
    const aim_native_mra_density *density,
    aim_density_source *source_out);

/* options may be NULL. Returns AIM_OK, AIM_ERR_RANGE if truncated, else AIM_ERR_CONVERGE if the Poincare-Hopf
 * sum is not 1; in all three cases cps_out (up to max_cps points, in order of discovery) and report are filled.
 * Past the argument checks report is always written (zeroed first); on any other failure it holds no result, and
 * cps_out is not written. */
AIM_API int32_t aim_search_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* Flat form for foreign-function callers: cps_out14[14 * max_cps] as aim_certify_cp_flat; report_out20 =
 * {status_flags, n_found, n_written, n, b, r, c, euler, n_degenerate, n_local_test_failed, rounds, n_new_last_round,
 *  n_seeds, n_unconverged, n_left_region, n_below_floor, rho_floor, box_lo_x, box_hi_x, box_face_rho_max} */
AIM_API int32_t aim_search_critical_points_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20);

/* The regions of rho >= rho_floor as the listed bond points show them: two maxima at or above the floor share a region
 * when both rising paths from a listed bond point at or above the floor end on them, directly or through other maxima,
 * without falling below rho_floor at the points where it is tested: the density is sampled at the start, the middle and
 * the end of each step, so a zero of the density that lies between two samples is not detected. A path follows steepest
 * ascent for at most 4000 steps of at most 0.3 bohr and, where
 * that stalls on a saddle (as along a symmetry axis into a ring point), goes on along an ascending eigenvector, at most
 * eight times along one path; a maximum more than about 1200 bohr along a path, or beyond a ninth saddle, is therefore
 * not joined (in the search AIM_CPS_SEPARATE_REGIONS is set, and aim_cp_regions returns AIM_ERR_CONVERGE). Each maximum's capture ball (at most 0.01 bohr) is shrunk on
 * 26 sample directions and checked at three interior points of the capture segment to stay at or above rho_floor; a
 * narrower below-floor feature missing those samples is a limit. Separate regions mean that no listed bond point joins
 * them: the density may fall below the floor between them, as across a zero surface, a bond point may be missing from
 * the list, or a path may not reach its maximum.
 *   cps[n_cps]: critical points of this density as the search lists them (xyz, rho and type are read; coordinates must
 *     be finite, within 1e6 bohr of the origin, and at least 1e-4 bohr apart, and rho must be finite);
 *   region_out[n_cps]: for a maximum at or above the floor its region, numbered from 0 in the order of the first maximum
 *     of each; for a bond point at or above the floor whose paths both end on such maxima, their region; else -1;
 *   n_regions_out: the number of regions.
 * rho_floor <= 0 selects 1e-10; give the floor of the search. Returns AIM_OK; AIM_ERR_CONVERGE, with every output
 * written, when a path from a bond point at or above the floor ends on no listed maximum, so that regions may be counted
 * apart; or, with nothing written, AIM_ERR_ARG (NULL pointers, n_cps < 0, non-finite rho_floor or cps xyz/rho, a
 * coordinate beyond 1e6 bohr, or two cps closer than 1e-4 bohr), AIM_ERR_NOMEM (allocation failure), or
 * AIM_ERR_RANGE (a density or derivative evaluation is not finite). */
AIM_API int32_t aim_cp_regions(
    const aim_wfn *wfn,
    double rho_floor,
    int32_t n_cps,
    const aim_cp *cps,
    int32_t *region_out,
    int32_t *n_regions_out);

/* The search above with default options. Returns the number of points stored (<= max_cps), or a negative status;
 * counts_nbrc_out and euler_out cover all points found. It does not signal a Poincare-Hopf mismatch or truncation
 * through its return value, and discards every other report flag (density at the box, failed local tests, degenerate
 * zeros, still finding, separate regions): check *euler_out, or call aim_search_critical_points. This search costs one to two orders of
 * magnitude more CPU time than that of libaim 1.6.0. */
AIM_API int32_t aim_find_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_cps,
    aim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out);

/* -------------------------------------------------------------------------
 * The multipole approximate density
 *
 * A sum over the centers of the density's atomic pieces (Becke's partition of unity), each expanded about its center
 * in real solid harmonics S_lm = r^l Y_lm up to degree lmax, with cubic-spline radial functions of t = r^2 (the log of
 * the l = 0 function and the ratios to it for l > 0). Beyond the last node the log of the l = 0 function goes on
 * linearly, with the slope that the spline has there, and the ratios stay at their last values: the multipole approximate density is
 * continuous at the join, but its gradient and Hessian are not in general. It is built from the density itself, from
 * values of order 0 on shells about each center (a Gauss-Legendre by equally spaced rule of 2 (lmax + 2)^2 points on
 * each shell, exact for polynomials of degree 2 lmax + 3, at radii r_min q^i, q the radial ratio; the last radius is
 * no farther than the nearest face of the box that margin bohr beyond the centers makes, and the shells end where the
 * density of the shell has fallen below a trillionth of the floor), and is evaluated with analytic first and second
 * derivatives. Its cost does not depend on the size of the density's own basis, so it is a small fraction of the cost of
 * the density for a wavefunction of ordinary size, and it need not be one for a density that is cheap itself. It is an
 * approximation, wrong by an amount that the search estimates by sampling and does not bound. The construction splines
 * the log of the l = 0 function and the ratios to it, so it needs the density to be positive at every center: a
 * density that is zero or not positive at a center, and a box that does not reach twice the innermost radius of a
 * center, are refused with AIM_ERR_RANGE. The partition and the radial nodes are chosen by the library: for a
 * aim_wfn the partition uses the nuclear charges (Bragg-Slater radii) and the innermost radius
 * r_min = 0.02 / sqrt(2 alpha) of the tightest primitive on each center; for a density source neither is known, the
 * centers are treated alike and r_min is 1e-3 bohr. The harmonics are real and orthonormal, without the Condon-Shortley
 * phase.
 * ------------------------------------------------------------------------- */

typedef struct aim_multipole_approx_density_options {
    int32_t lmax;          /* highest degree of the harmonics, 0..8; <= 0 selects 0 */
    int32_t reserved;      /* set to 0 */
    double  rho_floor;     /* the radial profile of a center is not followed below this density; <= 0 selects 1e-10 */
    double  box_margin;    /* the profile of a center reaches the nearest face of the box this far (bohr) beyond the centers; <= 0 selects 12 */
    double  radial_ratio;  /* ratio of consecutive radial nodes, in (1, 4]; <= 0 selects 1.46 for lmax 0, 1.33 for 1 and 2, 1.21 above */
} aim_multipole_approx_density_options;

/* Build the multipole approximate density source or of a wavefunction's density (NULL options select the defaults). Returns
 * NULL with *status_out (may be NULL) AIM_ERR_ARG (a source that the exact search would refuse, or options out of
 * range), AIM_ERR_NOMEM, AIM_ERR_RANGE (a value of the density that is not finite, a density that is not positive at
 * a center, a box too small for a shell, or more nodes than 4000), or the status of a failing density callback (a
 * positive status as AIM_ERR_ARG, as the search gives it). The callback is called with order 0 only, concurrently,
 * each caller with its own scratch of n_scratch doubles. The result is the same for every backend and thread count.
 * Release it with aim_multipole_approx_density_destroy. */
AIM_API aim_multipole_approx_density *aim_multipole_approx_density_build_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_multipole_approx_density_options *options,
    int32_t *status_out);

AIM_API aim_multipole_approx_density *aim_multipole_approx_density_build_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density_options *options,
    int32_t *status_out);

/* The multipole approximate density and its derivatives at n_pts points (deriv_order 0, 1 or 2: rho_out[n], grad_out[3 n], hess_out[9 n]
 * row-major; the arrays of the orders not asked for may be NULL). AIM_ERR_ARG for arguments out of range and for a
 * coordinate that is not finite; AIM_ERR_RANGE when a value is not finite (a point so far out that its squared
 * distance overflows), the outputs from that point on then being undefined. */
AIM_API int32_t aim_multipole_approx_density_eval(
    const aim_multipole_approx_density *approx_density,
    aim_int n_pts,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* The multipole approximate density as a density source (for aim_search_critical_points_source or any other user of one); the multipole approximate density
 * must outlive it. */
AIM_API int32_t aim_multipole_approx_density_as_source(const aim_multipole_approx_density *approx_density, aim_density_source *source_out);

/* Adapt a Gaussian density-fit handle to aim_density_source; gdf must outlive source_out. */
AIM_API int32_t aim_gaussian_df_as_source(
    const aim_gaussian_df *gdf,
    aim_density_source *source_out);

AIM_API void aim_multipole_approx_density_destroy(aim_multipole_approx_density *approx_density);

/* -------------------------------------------------------------------------
 * Multipole-approximate-density-seeded critical-point search (opt-in)
 *
 * The search builds the multipole approximate density (density values of order 0 on atom-centered shells), estimates its error from the
 * density and its gradient at points that the build did not use, searches the multipole approximate density for critical points with the
 * exact search's own multistart Newton (cheap: no density call), and refines each point it finds by Newton's method on
 * the density itself. It then runs the search of aim_search_critical_points_source on the density over the danger
 * zone alone, with the refined points as seeds. Every point it returns was reached by Newton's method on the density
 * and went through the sampled local test of the exact search, whose result it carries in local_test_passed: a point
 * that fails the test is listed and flagged, as in the exact search. No point comes from the multipole approximate density.
 *
 * The danger zone is the set of points where the multipole approximate density cannot rule out a zero of grad rho: |grad rho~| <= L ||hess
 * rho~||_F (Frobenius norm), and the larger of rho~ and its spherical part (the terms of degree 0) is at least
 * 1e-4 rho_floor. Where rho~ itself is not positive (the harmonics of degree 1 and up can take it through zero where
 * the density is small) the gradient test is not applied. L is a length, set for each decade of rho~ at 1.5 times the
 * largest value of |grad rho - grad rho~| / ||hess rho~||_F on the validation sample and at the refined points in that
 * decade and the decades beside it (a decade without a sample takes the nearest one that has). The validation sample is
 * the density and its gradient at the geometric means of neighboring radial nodes, in the directions of the angular
 * rule shifted by half a step, along the six coordinate half-axes and towards and away from each of the six nearest
 * other centers. A seed outside the zone does not start; the nuclei and the caller's extra seeds (and with them the
 * refined points) always do. The 41 x 41 mesh of each box face is evaluated only where the same screen is passed, so
 * box_face_rho_max and AIM_CPS_DENSITY_AT_BOX rest on those points. Where the sample shows the multipole approximate density to be poor,
 * the zone grows, and the saving is then only that of the screens. Where the sample does not reach, the zone cannot
 * grow: a feature of the density that no center expands (a narrow bump away from every center) is carried only by
 * the harmonics of the centers, and the sample may not see it. List every center of the density (for a wavefunction
 * the nuclei are the centers). tests/test_multipole_approx_density.c has a density with such a bump: the seeded search finds it only
 * when the center of the bump is listed.
 *
 * Checks. If the Poincare-Hopf sum of the points found is not 1 (AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM), or a guaranteed pair
 * of the multipole approximate density has no counterpart among them (_PAIR), the full exact search runs and its result is returned, bit
 * for bit that of aim_search_critical_points_source (both checks look at every point found, whether or not max_cps
 * cuts the list that is returned). The calls of the failed attempt stay in the count. The attempt stops at the end of
 * its third round when its sum is not 1, where the exact search would go on to its last; when the pair check fails
 * the attempt has run to its end, and the fallback costs the exact search plus the whole attempt, which has come to
 * as many calls as the exact search itself (in the sweep of random models, case random of tests/test_multipole_approx_density.c, the
 * worst seeded search took about twice the calls of the exact one), and has no bound. So the cost of a seeded search
 * is not at most that of the exact one; the report gives the calls of each phase.
 *
 * What the multipole approximate density guarantees, and what it does not. If |rho - rho~| <= eps over the box, the stability theorem of
 * persistence diagrams (Cohen-Steiner, Edelsbrunner and Harer, 2007) gives every persistence pair of rho~ whose
 * persistence exceeds 2 eps a pair of rho whose critical values are within eps of its own. The persistence pairs of the
 * multipole approximate density are those of dimension 0 (a maximum, the bond point at which it joins a higher one) and dimension 2 (a ring
 * point, the cage or the outside it joins), found by following gradient paths from each bond and ring point; bond points
 * and ring points that only close and fill cycles (dimension 1) are counted in n_loops and not paired. eps is taken
 * for each pair in its own window, from the lowest density up to its higher critical value plus its persistence: where
 * the density and the multipole approximate density are both above the window they are not compared, so the cores do not enter. A guaranteed
 * pair is matched when both its points have a counterpart among the points found: the same type, a density within
 * 2 eps of the multipole approximate density's value there, and a position within 0.5 bohr of the point or of the point its refinement
 * reached. The theorem controls critical values and not positions; the position is a further condition of this
 * library, which a pair whose points the refinement carried farther away fails, and the search then falls back (safe,
 * and costly). eps and L are estimates from a sample, not bounds: the stability theorem and the zone argument give a
 * guarantee only to the extent that the sample shows the true errors, and the search of the zone is a sampled
 * multistart like every other. The pairs are those of the critical points that the multipole approximate density's own sampled search
 * listed; the theorem presumes that list complete, and multipole_approx_consistent only says that it is not obviously
 * incomplete. A pair of the density below 2 eps need not be in the multipole approximate density: the zone search is what looks for it.
 * Nothing here proves completeness. The result is the same for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum aim_multipole_approx_density_fallback {
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE  = 0,
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_BUILD = 1, /* the multipole approximate density could not be built (centers closer than 1e-8 bohr, a density that is not positive at a center, a box too small) or its own search failed */
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM   = 2, /* the Poincare-Hopf sum of the points found was not 1 */
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_PAIR  = 3  /* a guaranteed pair of the multipole approximate density had no counterpart among the points found */
};

typedef struct aim_multipole_approx_density_report {
    int32_t used;                 /* 1: the points returned come from the seeded search; 0: from the exact search alone (no
                                   * multipole approximate density asked for, the multipole approximate density could not be built, or the fallback ran, in which case
                                   * the points of the failed attempt are discarded, whether or not they equal the exact
                                   * search's: fallback_reason says which check failed) */
    int32_t lmax;                 /* degree of the multipole approximate density (0 when none was built) */
    int32_t fallback;             /* 1: the full exact search ran as the fallback, for the reason in fallback_reason */
    int32_t fallback_reason;      /* enum aim_multipole_approx_density_fallback */
    int32_t n_candidates;         /* critical points of the multipole approximate density, at or above the floor, in the box */
    int32_t n_candidates_refined; /* of them, those that Newton's method on the density took to a critical point */
    int32_t n_pairs;              /* persistence pairs of the multipole approximate density, dimensions 0 and 2 */
    int32_t n_pairs_guaranteed;   /* of them, those of persistence above twice their window error: 0 unless multipole_approx_consistent */
    int32_t n_pairs_matched;      /* of those, the pairs of which both points have a counterpart among the points found */
    int32_t n_loops;              /* bond points of the multipole approximate density that join no two components, so close a cycle (dimension 1) */
    int32_t n_zone_found;         /* points found that are not a refined candidate: the search of the zone found them */
    int32_t multipole_approx_consistent;   /* 1: the multipole approximate density's own sum n - b + r - c is 1, nothing degenerate, every path ended on a
                                   * point of its list, and as many bond points as ring points close cycles */
    int64_t n_eval_build;         /* values of the density (order 0) used to build the multipole approximate density */
    int64_t n_eval_validation;    /* values, gradients and Hessians (order 2) used to estimate its error */
    int64_t n_eval_refine;        /* density calls of the Newton refinement of the candidates */
    int64_t n_eval_zone;          /* density calls of the search of the danger zone, with the local tests */
    int64_t n_eval_fallback;      /* density calls of the full exact search, when it ran (alone or as the fallback) */
    int64_t n_eval_total;         /* the sum of the five: every call of the density callback that was made, one that failed
                                   * included (the near-nuclear seeds of a wavefunction's exact search, at most 121 calls
                                   * per atom, are not in it) */
    int64_t n_seeds_refused;      /* seeds that the zone kept from starting */
    int64_t n_face_points_refused;/* box-face mesh points at which the density was not evaluated */
    double  error_rho;            /* sampled sup |rho - rho~| where either is >= 1e-4 rho_floor */
    double  error_grad;           /* sampled sup |grad rho - grad rho~| in the same region */
    double  error_length;         /* sampled sup |grad rho - grad rho~| / ||hess rho~||_F there, in bohr */
    double  zone_length;          /* 1.5 times the larger of error_length and the same at the refined points: the largest
                                   * L of the zone */
    double  max_point_gradient;   /* the largest |grad rho~| at a refined point (the multipole approximate density's own gradient error there) */
    double  min_pair_persistence; /* the least persistence among the guaranteed pairs (0 if none) */
} aim_multipole_approx_density_report;

/* As aim_search_critical_points_source and aim_search_critical_points, with the multipole approximate density of approx_options (NULL:
 * no multipole approximate density, the exact search alone, and approx_report, if given, says so and counts its density calls). The
 * floor and the box margin of options are those of the multipole approximate density too (those of approx_options are for
 * aim_multipole_approx_density_build_source and _wfn alone). report and the return value are those of the search that produced the
 * points: AIM_OK, AIM_ERR_RANGE for a list cut off at max_cps, AIM_ERR_CONVERGE for a Poincare-Hopf sum other
 * than 1 (which first sends the search to the fallback), or the status of a failing callback with the report of a
 * failed source. The points are in the order that search found them, which is not the order of the exact search. The
 * density callback is called with order 0 (the build) and 2, concurrently, each caller with its own scratch. */
AIM_API int32_t aim_search_critical_points_multipole_approx_density_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *approx_options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_multipole_approx_density_report *approx_report);

AIM_API int32_t aim_search_critical_points_multipole_approx_density(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *approx_options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_multipole_approx_density_report *approx_report);

/* Evaluate one center's Becke-partitioned solid-harmonic piece of a multipole approximate density. */
AIM_API int32_t aim_multipole_approx_density_eval_center(
    const aim_multipole_approx_density *approx_density,
    int32_t center_idx,
    aim_int n_pts,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* Superlevel persistence merge tree mapping shallow field-induced ripples back to surviving
 * superbasin maximum attractors along bond paths (and recording loop bond/ring cycles). */
typedef struct aim_persistence_peak {
    int32_t cp_index;
    int32_t parent_peak;
    int32_t saddle_cp_index;
    int32_t superbasin_maximum_peak;
    int32_t nearest_atom;
    int32_t is_superbasin_maximum;
    double  xyz[3];
    double  rho;
    double  persistence;
} aim_persistence_peak;

typedef struct aim_persistence_report {
    int32_t n_peaks;
    int32_t n_superbasin_maxima;
    int32_t n_folded_ripples;
    int32_t n_loop_bonds;
    int32_t n_loop_rings;
    int32_t graph_consistent;
    double  persistence_tol;
    double  atom_capture_bohr;
} aim_persistence_report;

AIM_API int32_t aim_persistence_superbasins(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_multipole_approx_density *approx_density,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    int32_t n_cps,
    const aim_cp *cps,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out);

AIM_API int32_t aim_persistence_superbasins_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out);

AIM_API int32_t aim_trace_bond_path(
    const aim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double max_step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out);

/* Inertia of a symmetric n x n matrix (n <= 4) after a diagonal congruence that equilibrates it, which preserves
 * the inertia; with error bounds the decision follows a change of the units of any coordinate, without them it can
 * still depend on those units. inertia_out4 = {n_pos, n_neg, n_zero, n_undetermined}; n_zero counts rows that are exactly zero. Returns AIM_OK when n_undetermined is 0, else
 * AIM_ERR_CONVERGE with the output filled.
 * err_rowmajor (n x n, >= 0) bounds the error of each entry: a sign is decided only where the equilibrated
 * eigenvalue exceeds the norm of the equilibrated error (tol is not used). With err_rowmajor NULL there is no such
 * bound: eigenvalues within tol (<= 0 selects 1e-10) of zero, relative to the largest equilibrated one, are
 * undetermined, as are rows no larger than 64 machine epsilons of the largest entry. That is a heuristic: noise above
 * that level in an otherwise null direction is taken for curvature. */
AIM_API int32_t aim_symmetric_inertia(
    int32_t n,
    const double *a_rowmajor,
    const double *err_rowmajor,
    double tol,
    int32_t *inertia_out4);

/* aim_symmetric_inertia of a 4 x 4 matrix without error bounds: rank_sig_out = {n_pos + n_neg, n_pos - n_neg}.
 * Returns AIM_ERR_CONVERGE, with rank_sig_out filled from the decided eigenvalues, when any is undetermined. */
AIM_API int32_t aim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor,
    double eig_tol,
    int32_t *rank_sig_out);

/* 4D Spacetime Critical Points (grad4 rho = (d_t rho, grad rho) = 0, 4x4 Hessian H_(4),
 * and continuity residual d_t rho + div j = 0) over a multi-frame trajectory. */
enum aim_spacetime_cp_type {
    AIM_STCP_DEGENERATE = 0,
    AIM_STCP_MAXIMUM    = 1, /* spacetime event: rank=4, sig=-4 (4 negative eigenvalues) */
    AIM_STCP_SADDLE_1   = 2, /* spacetime event: rank=4, sig=-2 (3 neg, 1 pos) */
    AIM_STCP_SADDLE_2   = 3, /* spacetime event: rank=4, sig= 0 (2 neg, 2 pos) */
    AIM_STCP_SADDLE_3   = 4, /* spacetime event: rank=4, sig=+2 (1 neg, 3 pos) */
    AIM_STCP_MINIMUM    = 5, /* spacetime event: rank=4, sig=+4 (4 positive eigenvalues) */
    AIM_STCP_STATIONARY_RIDGE = 6 /* rank=3: exact time tangent with a nondegenerate spatial jet */
};

typedef struct aim_spacetime_cp {
    double  tx[4];               /* {t_au, x_bohr, y_bohr, z_bohr} */
    double  rho;
    double  grad4[4];            /* {d_rho_dt, gx, gy, gz} */
    double  hess4[16];           /* row-major 4x4 Hessian H_(4) */
    double  eig4[4];             /* ascending eigenvalues of H_(4) */
    double  current3[3];         /* probability current j at (t, x) */
    double  div_current;         /* nabla . j at (t, x) */
    double  continuity_residual; /* d_t rho + div j; stationary API sets d_t rho exactly to zero */
    int32_t rank;
    int32_t signature;
    int32_t type;                /* enum aim_spacetime_cp_type */
} aim_spacetime_cp;

typedef struct aim_spacetime_options {
    double  rho_floor;
    double  grad4_tol;
    double  step_tol;
    double  eig_tol;
    double  dup_tol;
    double  box_margin;
    int32_t max_newton;
    int32_t n_time_substeps;
} aim_spacetime_options;

AIM_API int32_t aim_spacetime_eval_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_search_spacetime_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out);

AIM_API int32_t aim_spacetime_eval_4c_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_search_spacetime_4c_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out);

/* Explicit stationary-model evaluations of one scalar density or 4c J^0 field. The caller asserts that the supplied
 * state/density is stationary; these routines do not infer stationarity from a single WFX or validate that it is an
 * eigenstate. They set d_t rho and the time/mixed Hessian block exactly to zero, then embed the analytic spatial jet in
 * coordinates (t,x,y,z). Rank and signature are taken from the spatial Hessian. For a nondegenerate spatial critical
 * point, output has rank=3 and type=AIM_STCP_STATIONARY_RIDGE (one exact time tangent), not a rank-4 spacetime event.
 * The returned grad4 lets the caller check that the supplied location is in fact spatially critical.
 *
 * current3 uses the probability-current convention of the selected field. For a scalar electron density it is
 * j = Im sum_i n_i psi_i^* grad(psi_i) + rho A/c, with the Gaussian vector potential A and electron charge -1; for
 * 4c J^0 it is the Dirac current c psi^dagger alpha psi. In the scalar call tx[0] samples any external field used by
 * the current; it does not estimate d_t rho. continuity_residual is d_t rho + div j, with d_t rho set to zero by the
 * explicit stationary model. It is a control value, not proof of stationarity or a worldtube balance.
 * The 4c call returns AIM_ERR_UNSUPPORTED when the stored components do not determine the spatial current. Both calls
 * return AIM_ERR_CONVERGE with output written when the Hessian inertia is undetermined at eig_tol. */
AIM_API int32_t aim_spacetime_eval_stationary(
    const aim_wfn *wfn,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_spacetime_eval_4c_stationary(
    const aim_wfx_4c_density *density,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

/* -------------------------------------------------------------------------
 * 7c. Live Candidate Selector Evaluators (All Green & Best-Case-Green Fields)
 * ------------------------------------------------------------------------- */
typedef struct aim_selector_eval_options {
    const char *selector_id;            /* "rho", "f_of_rho", "J0_space", "J0_spacetime", "rho_prop", "gamma_MC", "rho_S", "rho_L" */
    double      frame_velocity_au[3];   /* Boost velocity v (|v| < c) defining slice 4-velocity u^mu = Lambda(c, v) */
    int32_t     f_transform_kind;       /* 0: rho^gamma, 1: ln(rho + eps), 2: rho / (1 + alpha * rho) */
    double      f_param;                /* Parameter gamma / eps / alpha (default 1.0 or 1e-14 if <= 0) */
    int32_t     n_species;              /* Multicomponent species count for gamma_MC (default 1) */
    const double *species_masses_au;    /* Nullable [n_species] masses in m_e = 1 a.u. (electron = 1.0) */
    const aim_wfn *const *species_wfns; /* Nullable [n_species] species wavefunctions */
    const aim_wfn *small_wfn;           /* Nullable 4c small-component companion wavefunction */
    double      current_velocity_au[3]; /* Spinor/flow drift velocity v_j for synthetic/model 4c checks */
    double      time_au;                /* Coordinate time t for J0_spacetime slice */
    double      omega_drive_au;         /* Drive frequency omega for time-modulated density */
    double      drive_amp_au;           /* Relative modulation amplitude A for J0_spacetime */
} aim_selector_eval_options;

typedef struct aim_selector_eval_handle aim_selector_eval_handle;

AIM_API int32_t aim_selector_source_create(
    const aim_wfn *primary_wfn,
    const aim_selector_eval_options *opt,
    aim_selector_eval_handle **handle_out,
    aim_density_source *src_out,
    aim_selector_info *meta_out);

AIM_API void aim_selector_source_destroy(aim_selector_eval_handle *h);

AIM_API int32_t aim_selector_eval_spacetime_hessian4(
    const aim_selector_eval_handle *h,
    double t_au,
    const double xyz[3],
    double *val_out,
    double grad4_out[4],
    double hess16_out[16],
    int32_t *rank4_out,
    int32_t *sig4_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_TOPOLOGY_H */
