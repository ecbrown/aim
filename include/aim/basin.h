/*
 * aim/basin.h — Adaptive ray/BK-flow basin integrators, Zero-ODE IAS & 3D/4c BIE
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_BASIN_H
#define AIM_BASIN_H

#include "aim/topology.h"

#ifdef __cplusplus
extern "C" {
#endif

/* One ray of the basin of a listed attractor of a density source (for the four-component J^0 field, the source of
 * aim_wfx_4c_density_as_source), integrated per steradian from the attractor target: out11 = {N, dx, dy, dz, volume,
 * NaN, NaN, NaN, radial error of N, NaN, NaN}. The source gives the density only, so G, K and V_BIE, which need a
 * wavefunction, are NaN. The attractors are the points that the caller lists (usually the nuclei or the maxima of
 * aim_search_critical_points_source), n_attractors of them, xyz in bohr; each is given a capture radius of 0.12 of the
 * distance to the nearest other one, between 0.008 and 0.04 bohr. A context with a guide
 * (aim_ctx_set_basin_guide) uses it for this call; ctx may be NULL. AIM_ERR_ARG for invalid arguments and a source
 * that fails. The ray is one of the rays of aim_integrate_atom_adaptive_flat's cubature, with the same ascents and
 * tolerances. */
AIM_API int32_t aim_ray_basin_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    const double *dir3,
    double tol_N,
    double *out11);

/* -------------------------------------------------------------------------
 * 7. Analytical Boys-Hermite / McMurchie-Davidson 3D Punctured-Maxwell Fields
 * ------------------------------------------------------------------------- */
/* Returns AIM_OK; AIM_ERR_ARG, with nothing written, for a NULL wfn, n_pts below 0 or NULL xyz_pts with points to
 * evaluate; AIM_ERR_UNSUPPORTED when u_bie_A_out is asked of a handle whose pair density is unavailable;
 * AIM_ERR_NOMEM when a worker could not allocate its scratch, or when the n_pts bytes that record this could not be
 * had: the outputs of the points of a worker that failed are then not written, and the others are. */
AIM_API int32_t aim_eval_maxwell_fields_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_bie_A_out);

/* -------------------------------------------------------------------------
 * 8. Symmetry-Projected & C1 Zero-Flux Basin + 3D Punctured-Maxwell BIE
 * ------------------------------------------------------------------------- */
/* The whole-molecule entry points of this section (aim_integrate_basins, _sym, _flat, _tol, _zero_ode and
 * _zero_ode_flat) partition space among one attractor per nucleus. They return AIM_ERR_CONVERGE, with every output
 * written as for AIM_OK, when some basin is not converged (aim_basin_report.converged = 0): its angular tolerance
 * was not met, or some ascent ended on a density maximum of 1e-8 or more that belongs to no nucleus (a non-nuclear
 * attractor, or a maximum in the tail of a Gaussian basis; the electrons of its basin are then shared among the nuclei
 * on no topological ground: a point whose ascent ends there goes to the atom whose attractor (its density
 * maximum, which for hydrogen lies off the nucleus) is nearest to that point, on every call path), or the capture
 * ball of some nucleus or ghost centre cannot be verified (as at a
 * counterpoise ghost atom without a density maximum; aim_integrate_atom_adaptive then reports converged = 0 on every
 * atom, also where its population is not affected). aim_integrate_density_basins gives each such non-nuclear maximum that the critical-point search lists
 * its own basin.
 *
 * `aim_integrate_basins_sym` and `aim_integrate_basins_sym_tol` detect exact point-group symmetry on the
 * geometry and wavefunction: under `AIM_SYM_MAXIMAL`, only certified symmetry-unique orbit representatives
 * are integrated, and when `unfold_full_orbit != 0` partner rows are unfolded via exact orthogonal site
 * rotations; under `AIM_SYM_C1`, every atom is integrated independently (`n_unique_computed_out == natoms`).
 * The BK `_flow_sym` entry point takes the group of the run's symmetry state (the orbital proof where the state has
 * orbitals, a sampling certificate with a site sentinel otherwise; the tolerance follows the convergence the state
 * declares) and projects from the subgroup under which its attractors close. */
AIM_API int32_t aim_integrate_basins_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    int32_t sym_mode,          /* AIM_SYM_MAXIMAL or AIM_SYM_C1 */
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out);

AIM_API int32_t aim_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out);

AIM_API int32_t aim_integrate_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    double *atoms_flat_out,
    double *summary_out4);

/* Radial quadrature report of one basin. The estimates cover the radial rule only; the angular estimate is in
 * aim_basin_report. There is no converged member: aim_integrate_basins_tol says it by AIM_ERR_CONVERGE. */
typedef struct aim_basin_error {
    double  radial_error_N;       /* electrons: sum of |Kronrod - Gauss| over accepted panels */
    double  radial_error_L;       /* hartree, for int (K - G) */
    int64_t n_points;             /* integration samples or flow seeds used for this basin */
    int32_t n_unconverged_panels; /* panels accepted at the bisection limit */
} aim_basin_error;

/* Achieved errors of one basin integrated adaptively in angle and radius. The estimates are differences between
 * successive rules and exclude surface-position uncertainty. The ray is sampled every 0.3 bohr to 8 bohr, then
 * every 30 percent of r (finer near atoms more than 6 bohr from the origin). Additional ascents probe changes
 * between foreign owners, dips in the smallest |grad ln rho| on an ascent, and transverse gradient reversals.
 * The reversal test also uses the projection toward the nearest competing attractor off the ray. Points on either
 * side of every change of owner are confirmed by ascent with a lateral tolerance of 3e-9 bohr per step. If the
 * list of 2048 probes fills, some crossings can retain coarser owners and the ray is counted in
 * n_unconverged_panels with converged 0. A segment or gap between probes can still be missed, and so can a
 * change of surfaces narrower than the meridian scan and the quadrature nodes. Further limits:
 *  - Radial panels accepted at the bisection limit are counted in n_unconverged_panels; converged = 1 then still says
 *    that the summed radial estimates meet tol_N (with compute_bie tol_E) and, for int (K - G), 20 times
 *    min(tol_N, 1e-5) hartree (20 tol_L in aim_integrate_basins_tol). The angular rule holds its own estimate for
 *    L = K - G to the same bound. The volume has no error control and converges more slowly than the population.
 *  - A single ray near tangency to an interatomic surface has been seen wrong by up to 4e-4 electron per steradian.
 *  - A missing attractor is detected only where a sampled ascent ends on it, on a maximum of density 1e-8 or more
 *    that is no listed attractor. A listed point is checked to be a maximum (below).
 *  - An incomplete attractor list can cost about ten times the complete one before it reports converged = 0, and a
 *    very extended system (a chain of 290 bohr) can run out of ray probes and report converged = 0. */
typedef struct aim_basin_report {
    double  radial_error_N;
    double  radial_error_L;
    double  radial_error_E;       /* hartree, for G + V_BIE; 0 without compute_bie */
    double  angular_error_N;      /* electrons */
    double  angular_error_E;      /* hartree */
    int64_t n_rays;                    /* ray work; a shared-owner row carries the common batch count, not an apportioned count; 0 for a
                                        * basin that is the image of another under an operation of the group that the state certifies
                                        * (aim_integrate_density_basins_bie and _ray, and the ray fallback of aim_integrate_density_basins,
                                        * as in the regional route): its row has the representative's values, its own centre and its
                                        * dipole turned by the operation, and nothing was integrated for it */
    int64_t n_points;                  /* point work; a shared-owner row carries the common batch count, not an apportioned count; 0 for an image */
    int32_t n_unconverged_panels; /* includes rays with more than 16 segments and rays left unresolved */
    int32_t converged;            /* 1: the angular and radial estimates met tol_N, the bound on int (K - G) above (and
                                   * tol_E) within max_rays, no ray was left unresolved (an ascent that could not be
                                   * followed to a listed attractor or that ended on a maximum of density 1e-8 or more
                                   * that is not listed, more than 16 segments, more than 24 changes of surfaces on a
                                   * meridian, or probes exhausted), and every listed attractor and capture ball was
                                   * verified (below) */
} aim_basin_report;

/* An ascent that comes within a capture radius of a maximum, 0.12 of the distance to the nearest other one within
 * 0.008 to 0.04 bohr, is taken to be in its basin. Each listed attractor must be a maximum: Newton iteration from it
 * has to reach a point of negative definite Hessian of ln rho within half the radius, and two entries must not reach
 * the same one. Each ball is checked by ascents from sample points on its sphere (among them along the principal axes
 * of the maximum, where critical points born from it lie) and reduced where one of them belongs elsewhere (a saddle
 * inside the ball, as just after a pitchfork). report.converged is 0 for every basin of the call when any entry or
 * ball cannot be verified, as happens at a counterpoise ghost atom or a proton inside the density of a heavy
 * neighbor. aim_integrate_density_basins_ray also keeps each radius below a tenth of the distance to the nearest
 * listed saddle or minimum. The checks are sampled, not a proof.
 *
 * An ascent that the unit-speed rule cannot finish (beside a nearly degenerate pair of critical points, where the
 * density is almost flat along one axis) is carried on by exponential steps of the linearized gradient field, whose
 * lateral tolerance is 3e-7 bohr at the finest.
 *
 * Where two nuclei of positive charge, or two listed attractors, are closer than 1 bohr, the lengths built into the
 * integrator (capture radii, probe steps, ascent steps) are taken in units of that distance.
 *
 * Legacy ray cubature: every segment of every ray from the nucleus that ascends to it. With compute_bie ownership is followed
 * to 1e4 bohr and a ray still inside there runs to infinity; without it a ray still inside ends once it has left
 * every nucleus by 4 bohr and the density is negligible. The directions are
 * (theta, phi) about a pole towards a neighbouring atom. Each meridian is split at the polar angles where the set of
 * interatomic surfaces met by the ray changes (the ray integral has a square-root onset there) and integrated with
 * adaptive Gauss-Kronrod 7/15 panels; the meridians are integrated over phi with the same rule, adaptively, until
 * the angular estimates meet tol_N electrons and, with compute_bie, tol_E hartree, or max_rays is reached (0: first
 * mesh only). The angular estimate is the difference |Kronrod - Gauss| in phi plus that of the meridians.
 * Atomic BIE energies cover all of space exactly once: the ascent follows grad ln(rho), which remains defined
 * where rho underflows. aim_integrate_basins and the explicit *_ray entries use adaptive cubature with
 * tol_N = 5e-5, tol_E = 3e-3 and max_rays = 400000 per atom (overridable via ctx/tol parameters).
 *
 * max_rays limits refinement only: the initial adaptive mesh is always evaluated in full, and it grows as tol_N
 * falls (a call with max_rays = 1 can take thousands of rays).
 * AIM_OK does not mean converged: this call and aim_integrate_attractor_basin_ray return AIM_OK with
 * report_out->converged = 0, and say nothing when report_out is NULL. */
AIM_API int32_t aim_integrate_atom_adaptive(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* Whole-molecule symmetry-aware adaptive basin integration with explicit
 * tolerances, optional per-basin quadrature reports, and orbit unfolding.
 * Under AIM_SYM_MAXIMAL, integrates each certified unique orbit representative
 * once via aim_integrate_atom_adaptive and unfolds symmetry-equivalent atoms
 * when unfold_full_orbit != 0. */
AIM_API int32_t aim_integrate_basins_sym_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    aim_basin_report *reports_out, /* may be NULL */
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out);

/* BK single-basin convenience call. attractor_xyz must list every density maximum and target selects one by its
 * coordinate, including non-nuclear maxima. The implementation searches the complete critical-point list and
 * integrates all listed basins before returning the requested result via adaptive cubature.
 * Unavailable fields in atom_out and report_out are NaN. */
AIM_API int32_t aim_integrate_attractor_basin(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* The previous steepest-ascent ray cubature on one listed maximum, as aim_integrate_atom_adaptive without BIE, for
 * the basin of attractor target in a list of the maxima of the density given by the caller (from a critical-point
 * search): attractor_xyz[3 n_attractors]. The maxima need not belong to nuclei. The list must hold them all: an
 * ascent that reaches none is assigned to the nearest one; when it ends on a maximum of density 1e-8 or more that is
 * not listed, the report has converged = 0. This includes maxima in the tail of a Gaussian basis, which the
 * one-attractor-per-nucleus entry points give to the nearest atom. Maxima of lower density are not reported. A listed
 * point that is no maximum gives converged = 0 for every basin. The attractors must be finite, within 1e6 bohr of the
 * origin and 1e-4 bohr apart. An attractor within 0.3 bohr of a nucleus whose basin holds that nucleus counts as that
 * atom's (its rays start on the nucleus and atom_out carries its charge); otherwise atom_out->nuclear_charge is 0 and
 * the rays start on the attractor. atom_out->atom_index is target. */
AIM_API int32_t aim_integrate_attractor_basin_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* As aim_integrate_attractor_basin_ray with optional unforced Punctured-Maxwell BIE
 * for both nuclear attractors and non-nuclear attractors (using punctured_atom_A = -1
 * on NNA basins whose nucleus index is absent). */
AIM_API int32_t aim_integrate_attractor_basin_bie(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* Flat form of aim_integrate_attractor_basin; atom_out14 and report_out9 as aim_integrate_atom_adaptive_flat */
AIM_API int32_t aim_integrate_attractor_basin_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9);

/* Flat form of the explicit legacy ray entry point. The default
 * aim_integrate_attractor_basin_flat uses Biegler–König natural flow. */
AIM_API int32_t aim_integrate_attractor_basin_ray_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9);

/* -------------------------------------------------------------------------
 * Default whole-molecule integration of all listed density basins
 *
 * aim_integrate_density_basins now uses the Biegler–König natural-flow
 * coordinates: each listed (3,-3) maximum has an inner beta sphere, a radial
 * core integral, and outward reverse-gradient trajectories with an evolved
 * flow Jacobian. It returns one result per listed maximum, including
 * non-nuclear attractors. The critical-point search and launch-sphere checks
 * remain sampled diagnostics, and the embedded angular errors are estimates,
 * not certificates of coverage or basin ownership. No closure correction is
 * applied. If a basin flow fails while the critical-point search has a valid
 * Euler count, the default wrapper retries the molecule with the compatibility
 * ray cubature and sets AIM_DBAS_FLOW_FALLBACK; the explicit _flow API never
 * falls back. After a fallback, each basin the flow integrated to convergence is compared with
 * its ray result: populations more than 2 tol_N apart cannot both be right, so that basin is reported unconverged and
 * the call returns AIM_ERR_CONVERGE, with the results written. Near saddles very close to a maximum, as just after
 * a bifurcation, both methods have been seen to report converged populations wrong by more than 10%; the explicit
 * _ray and _flow entry points and aim_integrate_atom_adaptive have no such cross-check. Fields not computed by the selected path in aim_atom_result
 * and aim_basin_report are NaN.
 *
 * The previous steepest-ascent ray cubature remains available explicitly as
 * aim_integrate_density_basins_ray. tol_N is the absolute population tolerance
 * and also controls the scaled errors of the other five integrals. max_rays sets
 * an approximate flow-ray refinement budget; zero selects the initial adaptive
 * angular mesh only. Use the _flow entry point below for direct control of the
 * cutoff, trajectory tolerance, radial/angular error budget, and patch count.
 * ------------------------------------------------------------------------- */
enum aim_density_basins_flag {
    AIM_DBAS_PH_MISMATCH               = 1,  /* the search's n - b + r - c != 1: points are missing */
    AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR = 2,  /* positive nucleus lacks a nearby maximum; informational for a verified scalar BIE held row */
    AIM_DBAS_NUCLEUS_WITH_SEVERAL      = 4,  /* several maxima lie near a nucleus; informational after verified scalar BIE ownership */
    AIM_DBAS_NO_ROOM                   = 8,  /* required output rows exceed max_basins */
    AIM_DBAS_UNCONVERGED_BASIN         = 16, /* some basin misses its requested numerical tolerance */
    AIM_DBAS_FLOW_FALLBACK              = 32  /* BK did not converge; ray fallback supplied output; informational on success */
};

typedef struct aim_density_basins_report {
    int32_t status_flags;               /* OR of enum aim_density_basins_flag */
    int32_t n_attractors;               /* maxima listed by the search */
    int32_t n_nuclear;                  /* of those, within 0.3 bohr of a nucleus */
    int32_t n_non_nuclear;
    int32_t n_basins;                   /* result rows written, including held nuclei; may exceed n_attractors; 0 on refusal */
    int32_t n_nuclei_without_attractor;
    int32_t n_nuclei_with_several;
    int32_t n_unconverged_basins;
    double  sum_N;                      /* over the basins written */
    double  n_electrons;                /* aim_wfn_nelec */
    double  closure_residual;           /* sum_N - n_electrons, as computed (0 when n_basins is 0) */
    double  sum_L;
    double  max_abs_L;
    aim_cp_search_report search;      /* of the critical-point search */
} aim_density_basins_report;

/* Additional evidence for aim_integrate_density_basins_flow_bounded_source.
 * The source is never evaluated outside the supplied closed cell.
 * source_cell_respected is 0 if a line of the flow or a node of the quadrature
 * was lost because it needed a point outside; a trial step that was refused
 * there and completed with a shorter one leaves it at 1; critical_point_search_box_fits_cell records the stricter
 * critical-point-box preflight. certified_omitted_population_abs_bound is supplied by the
 * caller and must bound the integral of |rho| over every part omitted by the
 * finite cell or the density cutoff. population_error_budget_satisfied also
 * requires each basin's embedded population estimate plus that certified tail
 * bound to fit the effective population tolerance. The embedded integration
 * estimates remain estimates, not rigorous bounds on unresolved angular
 * regions. No population is normalized or corrected by this entry point. */
typedef struct aim_bounded_density_basins_report {
    aim_density_basins_report flow;
    double source_cell_lo_bohr[3];
    double source_cell_hi_bohr[3];
    double certified_omitted_population_abs_bound;
    int32_t source_cell_respected;
    int32_t critical_point_search_box_fits_cell;
    int32_t population_error_budget_satisfied;
} aim_bounded_density_basins_report;

/* Per-basin Biegler–König natural-flow result. The natural atom is the same
 * density-gradient basin used by the other AIM integrators; beta_radius is
 * the inner sphere from which the flow coordinates cover its exterior. Radial
 * beta-core quadrature and angular patches adapt independently; non-nuclear
 * basins start with a finer polar partition. The reported error components
 * are embedded estimates over completed streams, not certified bounds on
 * missed launch regions, angular destination changes, trajectory error, or
 * density-cutoff tails. The multi-attractor Becke fallback compares grids with
 * different angular axes and checks the signed integral of the density Laplacian
 * in each basin against its integrated absolute magnitude.
 * A one-centre s-only density may use its exact spherical
 * symmetry to evaluate one streamline; its angular estimate is then zero by
 * symmetry, and its dipole about the nuclear centre is zero. When streams fail,
 * estimates omit those streams and `n_failed_streams` must be checked. */
typedef struct aim_basin_flow_result {
    int32_t attractor_index;
    int32_t atom_index;                  /* -1 for a non-nuclear attractor */
    int32_t status;                      /* AIM_OK or a basin integration status */
    int32_t converged;                   /* all streams complete and combined scaled radial/angular estimates <= tolerance */
    int32_t launch_samples_passed;       /* sampled outward-gradient and density checks on the beta sphere */
    int32_t n_failed_streams;
    double  nuclear_charge;              /* 0 for a non-nuclear basin */
    double  attractor_xyz[3];
    double  moment_origin_xyz[3];
    double  beta_radius;
    double  N;
    double  q;                            /* nuclear_charge - N */
    double  dipole[3];                    /* -int (r - moment_origin) rho dV */
    double  G;
    double  K;
    double  L;                            /* raw K - G */
    double  estimated_error[6];          /* combined absolute radial-plus-angular estimates: N, dipole x/y/z, G, K */
    double  estimated_angular_error[6];  /* sum of absolute embedded angular-rule differences */
    double  estimated_radial_error[6];   /* angularly integrated absolute GK15/G7 radial differences */
    double  minimum_launch_outward;       /* minimum sampled v.n at the launch sphere */
    double  maximum_flow_parameter;
    int64_t n_streams;
    int64_t n_flow_steps;
    int32_t n_angular_patches;         /* one reduced patch for an exact spherical-density calculation */
} aim_basin_flow_result;

typedef struct aim_basin_flow_options {
    double  density_cutoff;               /* <= 0 selects 1e-12 a.u. */
    double  flow_step_tolerance;           /* <= 0 selects 2e-8 */
    double  population_tolerance;          /* <= 0 selects 5e-5; combined radial/angular target, absolute for N and scaled otherwise */
    int32_t max_angular_patches;           /* <= 0 selects 1024; range 32..4096; a non-nuclear basin needs at least 256 */
    int32_t max_radial_panels;             /* <= 0 selects 1024; range 7..8192; exhausting this budget reports unconverged */
} aim_basin_flow_options;

/* Results are ordered nuclear basins first in atom order, followed by non-nuclear maxima in search order.
 * Budget and tolerance semantics are documented above. The flow calculation writes raw results even on
 * AIM_ERR_CONVERGE. */
AIM_API int32_t aim_integrate_density_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,       /* [max_basins] */
    aim_basin_report *reports_out,     /* [max_basins], may be NULL */
    aim_density_basins_report *report);

/* Compatibility entry point for the previous adaptive steepest-ascent ray cubature. New whole-molecule
 * calculations should use aim_integrate_density_basins or aim_integrate_density_basins_flow. */
AIM_API int32_t aim_integrate_density_basins_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report);

/* Whole-molecule critical-point-ordered ray integration including optional unforced Punctured-Maxwell BIE on nuclear
 * and non-nuclear basins. For a complete supported scalar BIE topology, verified held nuclei are written as empty
 * nuclear rows whose charge is carried by the verified owner basin. Thus n_basins can exceed n_attractors, and
 * max_basins is checked against the exact output-row count. In this route AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR and
 * AIM_DBAS_NUCLEUS_WITH_SEVERAL are informational when the regional owner mapping verifies every nucleus and maximum;
 * unresolved ownership still returns AIM_ERR_CONVERGE.
 * With compute_bie == 0, the compatibility path and its existing status behavior are unchanged. */
AIM_API int32_t aim_integrate_density_basins_bie(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report);

/* Integrate every listed (3,-3) maximum with Biegler–König natural-flow
 * coordinates. Critical points are searched internally, ordered nuclear
 * basins first and non-nuclear basins second, and beta launch spheres are
 * chosen from the nearest listed stationary points and other attractors.
 * Output arrays contain raw, unforced values even when the function returns
 * AIM_ERR_CONVERGE. The launch check and angular error estimate are sampled
 * numerical diagnostics; neither certifies topology completeness or absence
 * of unresolved angular destination changes. No population closure correction
 * is applied, but the closure is tested: when the integral of the density is
 * known (a wavefunction that a loader checked against the overlap of its orbitals, with no
 * core densities), a sum of the populations that misses it by more than the sum of the reported errors,
 * population_tolerance, and the density below the cutoff (1e4 electrons per unit of density_cutoff) reports every
 * basin unconverged and returns AIM_ERR_CONVERGE: the estimates are embedded-rule differences and do not see a
 * part of the angular domain that no node of either rule samples (lithium hydride with a maximum in its
 * tail: the hydrogen basin claimed 5e-7 at the default tolerance and lacked 5.3e-5 electrons), and the deficit
 * cannot be given to one basin. The default wrapper then takes the ray path. */
AIM_API int32_t aim_integrate_density_basins_flow(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report);

/* Fit the shared interatomic surface to downhill density-gradient paths
 * from a diatomic molecule's bond saddle, then integrate N, the electronic
 * dipoles about the respective nuclei, G and K on both sides. Requires an
 * on-axis saddle joining the two nuclear attractors, Gaussians on the nuclei
 * and a surface that remains single-valued in polar angle at each azimuth
 * on confocal ellipsoids. A topology
 * outside that class returns AIM_ERR_UNSUPPORTED. AIM_ERR_CONVERGE means the
 * surface or quadrature did not resolve to the requested scaled tolerance.
 * Convergence also checks regional K-G and the molecular electron count.
 * estimated_error is the combined successive-grid difference and estimated
 * uncertain-tail contribution. n_streams counts azimuthal surface grid points.
 * The separate BK angular, radial and launch diagnostics do not apply. */
AIM_API int32_t aim_integrate_diatomic_basins(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_cp_search_options *cp_options,
    double tolerance, aim_basin_flow_result basins_out[2], aim_density_basins_report *report);

/* Biegler-Koenig natural-flow integration on an arbitrary aim_density_source
 * (e.g. four-component J^0 or two-component spinor densities). Density,
 * dipole, and volume are integrated; kinetic/energy fields (G, K) are NaN
 * unless a kinetic callback is supplied. */
AIM_API int32_t aim_integrate_density_basins_flow_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report);

/* Bounded-domain form for a density source defined only on a closed
 * rectangular cell. The critical-point search box and every later density
 * callback must fit in the cell; a line of the flow that needs a point outside
 * it returns AIM_ERR_RANGE.
 * The nodes of the Becke partition that lie outside the cell are left out: the
 * certified bound below covers what they would have added to the population.
 * The caller must supply a certified upper bound on integral(|rho|) over all
 * density omitted by the cutoff and over the rest of space outside the cell.
 * An invalid bound returns AIM_ERR_ARG; a bound exceeding the effective
 * population tolerance returns AIM_ERR_CONVERGE. The flow's embedded
 * radial/angular differences are still estimates, so the returned report
 * records that limitation instead of claiming a rigorous total error. A
 * context basin guide makes this entry point unsupported. A kinetic callback of
 * the context (aim_ctx_set_basin_kinetic) is held to the same cell; the bound
 * covers the population and not the kinetic energy beyond the cell.
 * Results remain raw, and no closure correction or renormalization is applied. */
AIM_API int32_t aim_integrate_density_basins_flow_bounded_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const double source_lo_bohr[3],
    const double source_hi_bohr[3],
    double certified_omitted_population_abs_bound,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_bounded_density_basins_report *report);

/* Optional kinetic energy density callback (G, K) for aim_integrate_density_basins_flow_source.
 * Pass eval = NULL to clear. */
typedef int32_t (*aim_kinetic_eval_fn)(void *user, const double xyz[3], double *scratch, double *G, double *K);

AIM_API int32_t aim_ctx_set_basin_kinetic(
    aim_ctx *ctx,
    aim_kinetic_eval_fn eval,
    void *user,
    aim_int n_scratch);

/* Analytic whole-space contractions of the selected spinor 1-RDM. All outputs
 * are required: population, rest-energy-subtracted Dirac kinetic energy,
 * nuclear attraction of the represented charge density, and its electronic
 * dipole about the origin, in atomic units. Large-component-only states retain
 * the charge observables and return NaN for the unavailable Dirac kinetic energy. */
AIM_API int32_t aim_4c_mol_ref_1e(
    aim_ctx *ctx, const aim_wfx_4c_density *d,
    double *ref_N_out, double *ref_T_out, double *ref_Vne_out, double ref_dipole_out[3]);

/* The local Dirac kinetic density requires both large and small components.
 * A large-component-only state returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_wfx_4c_density_as_kinetic_source(
    const aim_wfx_4c_density *density,
    aim_kinetic_eval_fn *eval_out,
    aim_int *n_scratch_out);

/* Spatial Dirac current c psi^dagger alpha psi requires both components.
 * Large-component-only states return AIM_ERR_UNSUPPORTED for current and flux. */
AIM_API int32_t aim_wfx_4c_density_eval_current(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    double j_out[3]);

AIM_API int32_t aim_wfx_4c_density_eval_current_batch(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    aim_int n_pts,
    const double *xyz_bohr,
    double *j_out3);

/* Explicit symmetry control for the BK path. C1 integrates every searched attractor with mirror sectors disabled.
 * MAXIMAL takes the group of the run's symmetry state: the operations that the certificate of the density (the
 * orbital proof, or the sampling stencil for a density without orbitals) accepts at the run's tolerance (ten times the SCF convergence the state declares, 1e-8 if none, sym.state_tol /
 * --sym-state-tol overriding), and of those the ones that take the searched attractors onto attractors within
 * sym.site_tol, closed to a group. It projects only when the attractors then form matching orbits; otherwise it falls
 * back to the C1 calculation, and the state records the operations it left out. A representative whose stabilizer holds
 * rotations, mirror planes (in any orientation), the inversion or rotoreflections integrates a wedge of it, an exact
 * fundamental domain that is a rectangle of the flow's chart, proved on streams at run time and reduced to the subgroup
 * that holds (to the whole sphere if none does). Scalar outputs are those of the sphere; the dipole vector is projected on
 * the subspace the stabilizer leaves invariant and unfolded to the full basin list; current and tensor fields are outside
 * this certificate. The source basis and
 * wavefunction are not modified.
 * On projected partner rows, launch status, beta radius, maximum flow parameter, minimum launch value, and error
 * estimates are inherited from the representative; stream, step, patch, and failure counts are zero. These partner
 * diagnostics are not independent launch checks or integration estimates.
 * `n_unique_computed_out` reports representative basin-flow integrations started; in C1 or symmetry fallback, each
 * basin is its own representative. A representative that fails its sampled launch check is not counted. */
AIM_API int32_t aim_integrate_density_basins_flow_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t sym_mode,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report,
    int32_t *n_unique_computed_out);

enum aim_pair_op_kind {
    AIM_PAIR_OP_COULOMB     = 0,
    AIM_PAIR_OP_ERF_COULOMB = 1,
    AIM_PAIR_OP_YUKAWA      = 2
};

/* The pair operator uses the ordered diagonal 2-RDM convention
 * rho2(r1,r2) = rho(r1) rho(r2) + sum_m lambda_m g_m(r1) g_m(r2).
 * `compute_2rdm` requires available pair data and returns AIM_ERR_UNSUPPORTED
 * when the wavefunction does not determine rho2. Pair outputs carry no 1/2:
 * when assembling electron-electron energy from an A<=B table, use a half
 * factor on A==B entries and count each A<B entry once. */
typedef struct aim_superbasin_op_options {
    int32_t op_kind;
    double  op_param;
    double  persistence_tol;
    double  atom_capture_bohr;
    int32_t compute_exact; /* compute the sampled exact one-body Hartree-product estimate */
    int32_t compute_2rdm;  /* also integrate the available ordered 2-RDM, including cumulant modes */
    const aim_multipole_approx_density_options *approx_options;
    const aim_cp_search_options *cp_options;
    const aim_basin_flow_options *flow_options;
} aim_superbasin_op_options;

typedef struct aim_superbasin_op_pair {
    int32_t superbasin_maximum_a;
    int32_t superbasin_maximum_b;
    double  n_elec_a;
    double  n_elec_b;
    double  approx_approx_val;
    double  approx_poisson_val;
    double  exact_val;       /* sampled exact 1-RDM Hartree-product estimate; NAN unless compute_exact */
    double  pair_2rdm_val;   /* sampled ordered 2-RDM integral without 1/2; NAN unless compute_2rdm */
    int64_t n_pts_a;
    int64_t n_pts_b;
} aim_superbasin_op_pair;

AIM_API int32_t aim_superbasin_pair_operator(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density *approx_density,
    const aim_superbasin_op_options *options,
    int32_t max_pairs,
    aim_superbasin_op_pair *pairs_out,
    int32_t *n_superbasin_maxima_out,
    int32_t *n_pairs_out);

/* Flat form with default search options: basins_out14[14 * max_basins] as rows of aim_integrate_basins_flat,
 * centers_out3[3 * max_basins], reports_out9[9 * max_basins]; summary_out14 = {status_flags, n_attractors, n_nuclear,
 * n_non_nuclear, n_basins, n_nuclei_without_attractor, n_nuclei_with_several, n_unconverged_basins, sum_N,
 * n_electrons, closure_residual, sum_L, max_abs_L, search.status_flags} */
AIM_API int32_t aim_integrate_density_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    double *basins_out14,
    double *centers_out3,
    double *reports_out9,
    double *summary_out14);

/* One direction (unit vector dir3) from the nucleus of an atom, integrated over all of its in-basin segments, per
 * steradian: out11 = {N, dx, dy, dz, volume, G, K, V_BIE, radial error of N, of K - G, of G + V_BIE}. No flag says
 * that the segments of the ray were left unresolved. */
AIM_API int32_t aim_ray_basin_integrals(
    const aim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_bie,
    double *out11);

/* atom_out14 as one row of aim_integrate_basins_flat; report_out9: the members of aim_basin_report in order */
AIM_API int32_t aim_integrate_atom_adaptive_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    double *atom_out14,
    double *report_out9);

/* All atoms, adaptive in angle and radius to tol_N electrons and tol_L hartree per atom (with tol_E = 3e-3). The atoms
 * that the symmetry state of the run maps onto one another are integrated once, and the others are that atom carried
 * by the operation (no samples of their own: n_points is 0 in errors_out); with --symmetry off (sym.mode off) every atom
 * is integrated by itself. */
AIM_API int32_t aim_integrate_basins_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    double tol_L,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out);

/* Result of Bounded-Ball 2D Chebyshev-Fourier Zero-ODE IAS + Gauss-Maxwell Flux Solver */
typedef struct aim_zero_ode_ias_result {
    double  bcp_xyz[3];        /* refined (3,-1) bond critical point */
    double  bcp_rho;           /* electron density rho(r_bcp) */
    double  r0_bcp;            /* |r_bcp - R_cup| in bohr */
    double  r_ball;            /* bounding sphere radius R_ball in bohr */
    double  rms_zero_flux_cos; /* RMS |grad(rho) . n| / (|grad(rho)| |n|) on 2D IAS patch */
    double  flux_ias;          /* (1 / 4*pi) int_{IAS cap B_R} E_tot . n_out dS */
    double  flux_cap;          /* (1 / 4*pi) int_{S_R cap Omega_cup} E_tot . n_out dS */
    double  Q_net;             /* net basin charge flux_ias + flux_cap (0 ODEs, 0 3D grid pts) */
    double  N_elec;            /* basin electron population Z_cup - Q_net */
    double  L_defect_2d;       /* -(1/4) oint_{partial(Omega_cup cap B_R)} grad(rho) . n_out dS */
    double  ias_area;          /* 2D area of IAS patch inside B_R (bohr^2) */
    int32_t n_iters;           /* Gauss-Newton / LM collocation iterations (0 if mirror_exact) */
    int32_t mirror_exact;      /* 1 if closed-form mirror disk used, 0 otherwise; from 0.0.2 taken when the symmetry state certifies a mirror exchanging the two atoms */
} aim_zero_ode_ias_result;

/* Zero-ODE 2D Chebyshev-Fourier IAS Collocation + Bounded-Ball Gauss-Maxwell Surface Flux:
 * Solves nabla(rho) . n_out == 0 algebraically on S_{cup|other} cap B_{R_ball}(R_cup) via
 * analytical-Hessian Gauss-Newton collocation, closes partial(Omega_cup cap B_{R_ball}) with the analytical
 * spherical cap on S_{R_ball}, and computes Q(Omega_cup) & N(Omega_cup) from 2D Boys-Hermite electric flux
 * (0 ODEs, 0 3D pts). Up to 1.7.0 a symmetric diatomic took the exact mirror disk in 0 iterations once the density
 * agreed at two points; in 1.7.1 the disk was never taken, because that symmetry was not proven; from 0.0.2 it is taken
 * when the symmetry state of the run (a certificate of the whole density, not two points) certifies a mirror that
 * exchanges the two atoms.
 * A pair whose bond path does not join its two atoms (a density maximum between the nuclei, as the non-nuclear one
 * midway in Li2, or a third atom on the segment) has no single surface between them. Since 1.7.1 it is refused with
 * AIM_ERR_UNSUPPORTED and res_out zeroed: the bond path of the saddle found must end at both atoms; and when the
 * density at the 25 points of the segment that the bond point is sought on has two minima or more, the pair is
 * refused before any saddle is chosen (25 points can miss a narrow maximum; the bond path then decides). Where the
 * search for a bond saddle runs and finds none, as for the para carbons of benzene, the status is AIM_ERR_CONVERGE
 * (-6) instead (1.7.0 answered those from the ring point). A density or field evaluation that cannot allocate its
 * scratch gives AIM_ERR_NOMEM. 1.7.0 gave Li2 the mirror disk with AIM_OK. */
AIM_API int32_t aim_ias_gauss_maxwell_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_zero_ode_ias_result *res_out);

AIM_API int32_t aim_ias_gauss_maxwell_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15);

/* Zero-ODE 2D Chebyshev-Fourier IAS + 4c Relativistic Current Flux (j = c psi^dagger alpha psi).
 * Fills geom.{bcp_xyz, bcp_rho, r0_bcp, r_ball, rms_zero_flux_cos, L_defect_2d, ias_area, n_iters, mirror_exact}
 * and leaves electric-flux fields geom.{flux_ias, flux_cap, Q_net, N_elec} as NaN. */
typedef struct aim_4c_ias_flux_result {
    aim_zero_ode_ias_result geom;
    double j_flux_ias;      /* int_{IAS cap B_R} j . n_out dS (cup -> other, a.u.) */
    double j_flux_cap;      /* int_{S_R cap Omega_cup} j . n_out dS */
    double j_flux_total;    /* j_flux_ias + j_flux_cap (closed-surface stationary conservation check) */
    double j_abs_flux_ias;  /* int_{IAS cap B_R} |j . n_out| dS (a.u.) */
} aim_4c_ias_flux_result;

AIM_API int32_t aim_wfx_4c_ias_current_flux(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    int32_t center_cup,
    int32_t center_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_4c_ias_flux_result *res_out);

enum aim_4c_bie_flags {
    AIM_4C_BIE_COULOMB = 1u << 0,
    AIM_4C_BIE_GAUNT   = 1u << 1,
    AIM_4C_BIE_BREIT   = 1u << 2,
    AIM_4C_BIE_AOM     = 1u << 3
};

typedef struct aim_4c_bie_options {
    uint32_t flags;
    int32_t  horizon_mode;
    int32_t  sym_mode;
    const aim_wfx_4c_density *guide;
    const aim_cp_search_options *cp_options;
    const aim_basin_flow_options *flow_options;
} aim_4c_bie_options;

/* Independent analytic whole-molecule operator expectation in Hartree, including
 * nuclear repulsion. Select exactly one of AIM_4C_BIE_COULOMB (DC),
 * AIM_4C_BIE_GAUNT (DC plus Gaunt), or AIM_4C_BIE_BREIT (DC plus full Breit).
 * The selected state must supply both spinor components and a pair density.
 * AIM_ERR_UNSUPPORTED means an analytic contraction is unavailable. When the contraction is
 * refused for its size (primitive-pair quartets or the dense primitive pair-density matrix)
 * aim_last_error_detail() names the limit that was exceeded; the reference is never replaced
 * by quadrature and the result, when returned, is the exact analytic contraction. */
AIM_API int32_t aim_4c_mol_ref_energy(
    aim_ctx *ctx, const aim_wfx_4c_density *density, uint32_t operator_flag, double *energy_out);

/* Independent analytic whole-molecule energy of the operator the host SCF used, as described by
 * its AIM-WFX-3.0 operator record: the retained Dirac-Coulomb integral classes ((LL|LL),
 * (LL|SS), (SS|SS)), Gaunt when included, nuclear repulsion, and the host small-small model
 * (tabulated LVCORR charges). AIM_ERR_UNSUPPORTED when the record is absent or names a model
 * AIM cannot reproduce, or when an analytic contraction is unavailable. */
AIM_API int32_t aim_4c_mol_ref_energy_native(
    aim_ctx *ctx, const aim_wfx_4c_density *density, double *energy_out);

/* The four analytic molecular terms of the native operator, ordered one_electron (T + V_ne),
 * nuclear_repulsion, two_electron (retained classes, + Gaunt), small_small_model. A term AIM
 * cannot evaluate for this record is NAN and the call returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_4c_mol_ref_native_terms(
    aim_ctx *ctx, const aim_wfx_4c_density *density, double terms_out[4]);

typedef struct aim_4c_atom_bie {
    int32_t atom_index;
    int32_t converged;
    double  nuclear_charge;
    double  center[3];
    double  N;
    double  q;
    double  dipole[3];
    double  volume;
    double  T_dirac;
    double  V_ne_self;
    double  V_ne_other;
    double  V_ne_total;
    double  V_nn_half;
    double  V_ee_coulomb_hartree;
    double  V_ee_coulomb_xc;
    double  V_ee_coulomb_total;
    double  V_ee_gaunt_hartree;
    double  V_ee_gaunt_xc;
    double  V_ee_gaunt_total;
    double  V_ee_breit_retard_hartree;
    double  V_ee_breit_retard_xc;
    double  V_ee_breit_retard_total;
    double  V_ee_breit_total;
    double  E_coulomb;
    double  E_dcg;
    double  E_dcb;
    double  lambda_loc;
    /* Native host operator (appended in 0.0.2). The Dirac-Coulomb pair energy splits into
     * integral classes by spinor component: (LL|LL), (SS|SS) and the cross class (LL|SS).
     * A block a host did not need is NAN. V_ee_native is the two-electron energy of the
     * operator the host SCF used (its retained classes plus Gaunt when included);
     * V_ss_model_half is half of this atom's pair terms of the host model that replaces
     * dropped (SS|SS) integrals (DIRAC LVCORR: q_A q_B / R_AB of small-component atomic
     * charges; a model term, not a density integral). E_native = T_dirac + V_ne_total +
     * V_nn_half + V_ee_native + V_ss_model_half. All are NAN when the native operator is
     * unknown or unsupported (see aim_4c_bie_report.native_status). */
    double  V_ee_coulomb_ll_hartree;
    double  V_ee_coulomb_ll_xc;
    double  V_ee_coulomb_ss_hartree;
    double  V_ee_coulomb_ss_xc;
    double  V_ee_coulomb_ls_total;
    double  V_ee_native;
    double  V_ss_model_half;
    double  E_native;
    /* K3 (CONVENTIONS.md): 0 for a basin; h > 0 for a nucleus with no attractor of its own that lies in the basin of
     * row h - 1, whose nuclear terms (V_nn_half, V_ss_model_half and the energies that contain them) are on that basin;
     * h < 0 for a nucleus that no basin could be shown to contain. As aim_atom_result.host_basin. */
    int32_t host_basin;
} aim_4c_atom_bie;

typedef struct aim_4c_bie_report {
    int32_t xc_tier;
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t n_sample_points;
    int32_t finite_nucleus;            /* 1 when any nucleus has Gaussian exponent zeta > 0, else 0 */
    int32_t closure_verified;          /* 1 when all automatic whole-molecule closure tolerances pass, else 0 */
    double  sum_N;
    double  sum_T_dirac;
    double  sum_V_ne;
    double  sum_V_nn;
    double  sum_V_ee_coulomb;
    double  sum_V_ee_gaunt;
    double  sum_V_ee_breit_retard;
    double  sum_V_ee_breit_total;
    double  sum_E_coulomb;
    double  sum_E_dcg;
    double  sum_E_dcb;
    double  sum_lambda_plus_half_delta;
    double  sum_dipole[3];             /* sum_b (d_b - N_b R_b): basin sum of electronic dipole -int r rho dV */
    double  ref_N;                     /* analytical molecular primitive trace Tr(D S) */
    double  ref_T_dirac;               /* analytical molecular primitive trace Tr(D T_Dirac) */
    double  ref_V_ne;                  /* analytical molecular primitive trace Tr(D V_ne) under active nuclear model */
    double  ref_dipole[3];             /* analytical molecular electronic dipole -int r rho dV */
    double  ref_energy_total;          /* WFX state energy (<State Ensemble Metadata>) or <Energy = ...>, NAN if absent */
    double  closure_residual_N;        /* sum_N - ref_N */
    double  closure_residual_T_dirac;  /* sum_T_dirac - ref_T_dirac */
    double  closure_residual_V_ne;     /* sum_V_ne - ref_V_ne */
    int32_t ref_V_ee_exact_analytical; /* 1 when whole-molecule V_ee reference is exact analytical ERI, 0 when independent adaptive fuzzy Becke reference */
    double  ref_V_ee_coulomb;          /* whole-molecule 2e Coulomb energy reference (Hartree + XC/cumulant) */
    double  ref_V_ee_gaunt;            /* whole-molecule 2e Gaunt energy reference */
    double  ref_V_ee_breit_retard;     /* whole-molecule 2e Breit retardation energy reference */
    double  ref_V_ee_breit_total;      /* whole-molecule 2e total Breit (Gaunt + retardation) reference */
    double  closure_residual_V_ee_coulomb;       /* sum_V_ee_coulomb - ref_V_ee_coulomb */
    double  closure_residual_V_ee_gaunt;         /* sum_V_ee_gaunt - ref_V_ee_gaunt */
    double  closure_residual_V_ee_breit_retard;  /* sum_V_ee_breit_retard - ref_V_ee_breit_retard */
    /* Native host operator (appended in 0.0.2). native_status: 1 evaluated; 0 unknown (no host
     * operator description); -1 unsupported (the host model cannot be reproduced, e.g. Mulliken
     * small-component charges not exported); native_reason names the cause. */
    int32_t native_status;
    char    native_reason[64];
    char    native_operator[48];        /* e.g. "4C-DC[LL+LS]+LVCORR_TABULATED" */
    int32_t native_classes[4];          /* LL, SL, SS, Gaunt flags from the host; -1 unknown */
    char    native_ss_model[32];
    double  sum_V_ee_native;
    double  sum_V_ss_model;             /* full model energy (sum over atom pairs) */
    double  sum_E_native;
    double  ref_V_ee_coulomb_ll;        /* analytic (LL|LL) block, NAN when not evaluated */
    double  ref_V_ee_coulomb_ss;        /* analytic (SS|SS) block, NAN when not evaluated */
    double  ref_V_ee_native;            /* analytic molecular native two-electron energy */
    double  ref_E_native;               /* analytic molecular native energy, independent of the partition */
    double  closure_residual_E_native;  /* sum_E_native - ref_E_native */
    double  host_ss_model_energy;       /* host value of the model energy, NAN if absent */
    double  host_native_total;          /* host manifest total energy, NAN if absent */
    double  native_minus_host;          /* ref_E_native - host_native_total */
    /* Term-by-term comparison with the host energy manifest, in the order one_electron (T + V_ne),
     * nuclear_repulsion, two_electron (retained SCF classes, plus independently declared full Gaunt and,
     * for a qualified DCB record, Breit retardation), small_small_model. AIM terms
     * are analytic molecular values; NAN where AIM cannot evaluate the term or the host omits it.
     * native_unevaluated lists nonzero host terms AIM does not evaluate (comma separated). */
    double  native_term_aim[4];
    double  native_term_host[4];
    int32_t native_state_matches;       /* 1 host manifest describes the analysed state, 0 not, -1 no manifest */
    char    native_unevaluated[96];
} aim_4c_bie_report;

/* Needs large and small spinor components. max_atoms must cover all nuclear
 * rows plus any non-nuclear attractors found, otherwise AIM_ERR_RANGE is
 * returned. A local integration failure returns AIM_ERR_CONVERGE with raw
 * populated rows and their convergence flags. */
AIM_API int32_t aim_wfx_4c_bie(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_4c_bie_options *options,
    int32_t max_atoms,
    aim_4c_atom_bie *atoms_out,
    double *delta_ab_out,
    aim_4c_bie_report *report_out);

/* Compatibility basin entry point returning adaptive ray-integrated basins
 * without interatomic surface reconstruction artifacts. */
AIM_API int32_t aim_integrate_basins_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    double *summary_out4);

AIM_API int32_t aim_integrate_basins_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    double *atoms_flat_out,
    double *summary_out4);

#ifdef __cplusplus
}
#endif

#endif /* AIM_BASIN_H */
