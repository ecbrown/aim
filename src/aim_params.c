/*
 * aim_params.c — Unified C17 Parameter Registry, Validation & Runtime Context Overrides
 *
 * Single authoritative descriptor catalog backing direct CLI --<flag> options,
 * --set <key>=<value>, config.toml [parameters], 'aim params', HDF5 provenance,
 * and generated manual parameter tables.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <errno.h>

#define AIM_PARAM_INT(k, flg, dom, bflg, dflt, mn, mx, dstr, u, sum, adv) \
    { (k), (flg), (dom), AIM_PARAM_INT64, (bflg), (int64_t)(dflt), (int64_t)(mn), (int64_t)(mx), \
      0.0, 0.0, 0.0, (dstr), "", (u), (sum), (adv) }

#define AIM_PARAM_FLT(k, flg, dom, bflg, dflt, mn, mx, dstr, u, sum, adv) \
    { (k), (flg), (dom), AIM_PARAM_REAL, (bflg), 0, 0, 0, \
      (double)(dflt), (double)(mn), (double)(mx), (dstr), "", (u), (sum), (adv) }

#define AIM_PARAM_BLN(k, flg, dom, dflt, dstr, sum, adv) \
    { (k), (flg), (dom), AIM_PARAM_BOOL, (AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED), \
      (int64_t)((dflt) ? 1 : 0), 0, 1, 0.0, 0.0, 0.0, (dstr), "on|off", "boolean", (sum), (adv) }

#define AIM_PARAM_ENM(k, flg, dom, dflt, mx, dstr, choices, sum, adv) \
    { (k), (flg), (dom), AIM_PARAM_ENUM, (AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED), \
      (int64_t)(dflt), 0, (int64_t)(mx), 0.0, 0.0, 0.0, (dstr), (choices), "mode", (sum), (adv) }

static const aim_param_spec aim_param_registry[] = {
    /* exec */
    AIM_PARAM_INT("exec.threads", "--threads", "exec",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_ZERO_AUTO,
                  0, 1, 65536, "0 (auto)", "threads",
                  "Worker thread count for parallel AIM kernels",
                  "0 uses detected host logical CPUs (--cpus/-j); set 1 for strict serial benchmarking or N to cap pool workers."),
    AIM_PARAM_ENM("exec.backend", "--exec-backend", "exec",
                  2, 3, "osthread", "serial|openmp|osthread|gcd",
                  "Parallel execution backend scheduler",
                  "osthread reuses a persistent worker pool; serial runs single-threaded; openmp/gcd delegate to host runtime."),

    /* ints & core evaluation */
    AIM_PARAM_INT("ints.max_angular_momentum", "--max-l", "ints",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  16, 0, 16, "16", "hbar",
                  "Maximum shell angular momentum l permitted in wavefunctions and integrals",
                  "Dynamic allocation supports up to l=16; classic .wfn Keith integer type export remains limited to shells with l at most 6."),
    AIM_PARAM_FLT("ints.eri_threshold", "--ints-tau", "ints",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-13, 0.0, 1e-4, "1e-13", "Ha",
                  "Cauchy-Schwarz primitive/quartet screening threshold in McMurchie-Davidson ERIs",
                  "Lower to 1e-15 for near-linearly-dependent diffuse basis sets; set 0 for unscreened reference ERIs."),
    AIM_PARAM_FLT("ints.jet_length_bohr", "--jet-length", "ints",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-3, 1e-8, 10.0, "1e-3", "bohr",
                  "Reference length scale for higher-order density-jet precision grading",
                  "Matches CONVENTIONS.md Section 4.6; tighten only when diagnosing near-cancellation derivatives near flat saddles."),
    AIM_PARAM_FLT("ints.det_ortho_tol", "--det-ortho-tol", "ints",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-3, 0.0, 0.1, "1e-3", "dimensionless",
                  "Maximum MO overlap deviation from unit identity before refusing exact 1e exchange",
                  "Raise cautiously only when ingesting noisily rounded external WFX orbitals (canonical integer-occ check is 1e-6)."),

    /* cp */
    AIM_PARAM_FLT("cp.rho_floor", "--cp-rho-floor", "cp",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-10, 0.0, 1.0, "1e-10", "e/bohr^3",
                  "Minimum electron density included in critical-point searches",
                  "Raise to 1e-6 for rapid valence-only graphs or lower to 1e-12 for faint noncovalent interactions; df_only cartoon mode defaults to 1e-4 unless overridden."),
    AIM_PARAM_FLT("cp.box_margin", "--cp-box-margin", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  12.0, 0.5, 200.0, "12.0", "bohr",
                  "Search-box margin added beyond extremal nuclear coordinates",
                  "When unset, auto-scales above 12 bohr for diffuse exponents; increase explicitly for Rydberg or anionic states."),
    AIM_PARAM_INT("cp.max_rounds", "--cp-max-rounds", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  6, 1, 100, "6", "rounds",
                  "Maximum adaptive Poincare-Hopf subdivision rounds in CP search",
                  "Increase to 10-16 for crowded cages, clusters, or multi-ring van der Waals networks."),
    AIM_PARAM_INT("cp.newton_iters", "--cp-newton-iters", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  140, 10, 10000, "140", "iterations",
                  "Maximum damped-Newton steps per critical-point seed",
                  "Raise to 300+ when converging shallow interstitial or far-tail bond critical points."),
    AIM_PARAM_FLT("cp.step_tol", "--cp-step-tol", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-8, 1e-14, 1e-3, "1e-8", "bohr",
                  "Coordinate Newton displacement convergence tolerance for critical points",
                  "Default 1e-8 bohr is independent of density scale; tighten to 1e-10 near weak bifurcations."),
    AIM_PARAM_FLT("cp.merge_dist", "--cp-merge-dist", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-4, 1e-9, 0.5, "1e-4", "bohr",
                  "Euclidean deduplication radius merging converged critical points",
                  "Lower to 1e-6 near incipient fold/pitchfork catastrophes where distinct CPs lie sub-millibohr apart."),
    AIM_PARAM_FLT("cp.krawczyk_halfwidth", "--cp-krawczyk-hw", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-4, 1e-9, 0.5, "1e-4", "bohr",
                  "Initial Krawczyk box half-width for local uniqueness contraction check",
                  "Half-width halves automatically on failure; adjust only when inspecting nearly flat maxima or saddles."),
    AIM_PARAM_FLT("cp.eigen_tol", "--cp-eigen-tol", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-10, 1e-15, 1e-3, "1e-10", "e/bohr^5",
                  "Relative Hessian eigenvalue cutoff identifying degenerate rank-<3 points",
                  "Eigenvalues below |lambda_max| * tol mark degenerate critical points rather than (3,s) saddles."),
    AIM_PARAM_INT("cp.max_cps", "--max-cps", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_ZERO_AUTO,
                  0, 1, 1000000, "0 (auto)", "count",
                  "Upper bound on critical points collected (0 scales automatically)",
                  "0 computes capacity dynamically from atom count and rounds; set a positive cap only for bounded-memory runs."),
    AIM_PARAM_BLN("cp.seed_thinning", "--cp-seed-thinning", "cp", 0, "off",
                  "Search critical points from orbit representatives of the certified group: thin the seeds to the fundamental domain",
                  "Off (the current default): the search starts every seed of the search without symmetry and builds the multipole "
                  "approximate density from every center, whatever --symmetry says. On: the seeds that fill space are kept in the "
                  "fundamental domain, the axes of rotation are scanned and the points found are unfolded, at about 1/|G| of the work; a "
                  "point that only a few seeds of the full set reach (a maximum in the tail of a diffuse basis set) can be missed with "
                  "the Poincare-Hopf sum still 1."),
    AIM_PARAM_FLT("cp.path_max_step", "--path-max-step", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0.04, 1e-4, 1.0, "0.04", "bohr",
                  "Maximum adaptive Tsit5(4)+Rodas5P step size along traced BCP-to-attractor bond paths",
                  "Caps the adaptive ODE arclength step so sharply curved ring/cage bond paths stay dense."),
    AIM_PARAM_INT("cp.path_max_steps", "--path-max-steps", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  4000, 16, 1000000, "4000", "steps",
                  "Maximum integration steps along each bond-path branch",
                  "Raise for long-range noncovalent bond paths exceeding ~1200 bohr integrated arclength."),
    AIM_PARAM_FLT("cp.persistence_tol", "--persistence-tol", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0.0, 0.0, 10.0, "0.0", "e/bohr^3",
                  "Topological persistence threshold pruning spurious shallow pairs",
                  "0.0 keeps every certified critical point; small positive values filter ultra-shallow tail fluctuations in cartoon mode."),
    AIM_PARAM_FLT("cp.atom_capture_bohr", "--atom-capture", "cp",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0.3, 1e-4, 2.0, "0.3", "bohr",
                  "Nucleus-to-attractor association radius distinguishing NNAs from nuclei",
                  "Attractors outside this radius around every Z>0 nucleus are reported as distinct non-nuclear attractors (NNAs)."),

    /* mad */
    AIM_PARAM_INT("mad.lmax", "--mad-lmax", "mad",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  2, 0, 16, "2", "hbar",
                  "Maximum real solid-harmonic order in the multipole approximate density",
                  "Default 2 accurately guides heavy-atom basins; raise to 4-16 for highly anisotropic lone pairs or drop to 0 for speed."),
    AIM_PARAM_FLT("mad.rho_floor", "--mad-rho-floor", "mad",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-10, 0.0, 1.0, "1e-10", "e/bohr^3",
                  "Density floor terminating radial multipole spline construction",
                  "Should sit at or below cp.rho_floor so CP seeding remains complete within the search volume."),
    AIM_PARAM_FLT("mad.box_margin", "--mad-box-margin", "mad",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  12.0, 0.5, 200.0, "12.0", "bohr",
                  "Outer bounding box margin for multipole radial shell sampling",
                  "Increase alongside cp.box_margin when guiding Rydberg or loosely bound anionic systems."),
    AIM_PARAM_INT("mad.max_rnodes", "--mad-max-rnodes", "mad",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  4000, 16, 100000, "4000", "nodes",
                  "Maximum dynamically allocated geometric radial spline nodes per center",
                  "Default 4000 covers tight heavy cores out to >200 bohr; raise for ultra-fine radial ratio on steep potentials."),

    /* df */
    AIM_PARAM_ENM("df.mode", "--df", "df",
                  1, 2, "exact", "polish|exact|only",
                  "Gaussian density-fitting workflow fidelity mode",
                  "exact evaluates the canonical wavefunction directly (default); polish seeds CPs/flow on DF and certifies exact WFN (useful on coarser guided runs); only runs fast non-research cartoon mode."),
    AIM_PARAM_INT("df.max_l", "--df-max-l", "df",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  6, 0, 16, "6", "hbar",
                  "Maximum auxiliary angular momentum l in AutoAux density fitting",
                  "6 (s..i) captures correlated anisotropy cleanly; use 1-2 for ultra-fast sketches or up to 16 for high-l bases."),
    AIM_PARAM_FLT("df.aux_lindep", "--df-aux-lindep", "df",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_OPEN,
                  1e-7, 0.0, 1.0, "1e-7", "dimensionless",
                  "Pivoted-Cholesky linear-dependence threshold pruning AutoAux exponents",
                  "Lower to 1e-8..1e-9 to keep denser radial auxiliary sets; raise to 1e-5 for smaller auxiliary bases."),
    AIM_PARAM_FLT("df.metric_lindep", "--df-metric-lindep", "df",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_OPEN,
                  1e-11, 0.0, 1.0, "1e-11", "dimensionless",
                  "Relative eigenvalue cutoff on the Sobolev fitting metric pseudoinverse",
                  "Controls numerical conditioning of M_tau^-1; keep the cutoff at or below 1e-9 unless regularizing ill-conditioned host auxiliary sets."),
    AIM_PARAM_FLT("df.sobolev_tau", "--df-tau", "df",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  0.25, 0.0, 1000.0, "0.25", "bohr^2",
                  "H^1 Sobolev gradient weight tau in metric S + tau K (S + 2 tau T)",
                  "Higher tau improves zero-flux surface and CP gradient fidelity at a slight cost in valence tail smoothness."),
    AIM_PARAM_FLT("df.xc_eig_tol", "--df-xc-tol", "df",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_OPEN,
                  1e-10, 0.0, 1.0, "1e-10", "dimensionless",
                  "Relative Frobenius tolerance retaining dominant DF XC cumulant modes",
                  "Raise to 1e-5..1e-6 to compress correlated XC modes during cartoon DF-BIE exploration."),
    AIM_PARAM_BLN("df.tier2", "--df-tier2", "df",
                  1, "on",
                  "Enable Tier-2 positive-definite kinetic G(r) square-root fitting",
                  "Required for kinetic G, K, L, ELF, and DORI in df_only mode; disable (--df-tier2 off) for pure rho/ESP speed."),
    AIM_PARAM_FLT("df.tier2_occ_tol", "--df-tier2-tol", "df",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_OPEN,
                  1e-10, 0.0, 1.0, "1e-10", "e",
                  "Natural-orbital occupation floor retained in Tier-2 kinetic fitting",
                  "Raise to 1e-6 to drop weakly occupied virtual modes in rapid DF cartoon previews."),
    AIM_PARAM_INT("df.validate_samples", "--df-validate-samples", "df",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  48, 1, 100000, "48", "points",
                  "Deterministic molecular sample count recording DF density/gradient residuals",
                  "Increase for stringent statistical error telemetry across diffuse outskirts."),
    AIM_PARAM_INT("df.max_candidates", "--df-max-candidates", "df",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  96, 16, 2048, "96", "primitives",
                  "Maximum geometric AutoAux radial candidate exponents per (center, l)",
                  "Allocated dynamically; raise above 96 only for massive tempered core-valence exponent spans."),

    /* basin */
    AIM_PARAM_FLT("basin.scale_factor", "--scale", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1.0, 0.05, 50.0, "1.0", "dimensionless",
                  "Global adaptive mesh budget multiplier (>1 finer, <1 coarser)",
                  "Scales patch/panel counts up by S and tolerances down by 1/S; convenient single dial via --finer (1.5) or --coarser (0.6)."),
    AIM_PARAM_FLT("basin.density_cutoff", "--density-cutoff", "basin",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-12, 0.0, 0.1, "1e-12", "e/bohr^3",
                  "Outer isodensity cutoff truncating natural-flow integration trajectories",
                  "1e-12 yields sub-microelectron research closure; df_only cartoon mode defaults to 1e-4 unless overridden."),
    AIM_PARAM_FLT("basin.population_tolerance", "--pop-tol", "basin",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-4, 0.0, 0.5, "1e-4", "e",
                  "Target adaptive population integration error tolerance per basin",
                  "Tighten to 1e-5..1e-6 for dipole/atomic-volume benchmarks; relax to 5e-3 for interactive previews."),
    AIM_PARAM_FLT("basin.flow_step_tol", "--flow-step-tol", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  2e-8, 1e-13, 1e-2, "2e-8", "bohr",
                  "Tsit5(4) + Rodas5P streamline error tolerance in BK natural flow",
                  "Default 2e-8 captures subtle zero-flux curvatures; tighten toward 1e-10 when checking L=K-G near pitchforks."),
    AIM_PARAM_INT("basin.max_angular_patches", "--max-angular-patches", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1024, 4, 1048576, "1024", "patches",
                  "Maximum dynamically allocated adaptive spherical patches per attractor",
                  "Integer >=4; increase to 4096-16384 for large distorted metal/ring basins that saturate patch refinement."),
    AIM_PARAM_INT("basin.max_radial_panels", "--max-radial-panels", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1024, 4, 1048576, "1024", "panels",
                  "Maximum dynamically allocated adaptive Gauss-Kronrod radial panels per flow tube",
                  "Integer >=4; increase to 2048-8192 for all-electron heavy nuclei with steep core-shell radial nodes."),
    AIM_PARAM_INT("basin.max_rays", "--max-rays", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_ZERO_AUTO,
                  400000, 1, 100000000, "400000", "rays",
                  "Maximum adaptive ray subdivisions per basin (0 evaluates initial mesh only)",
                  "Integer count; increase above 400000 if ray fallback leaves angular error estimates unconverged."),
    AIM_PARAM_FLT("basin.max_seconds", "--max-seconds", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_OFF_ZERO,
                  0.0, 0.0, 1.0e7, "unset (none; --bie auto: 43200)", "s",
                  "Wall-clock budget of the BIE stage of a run, seconds; 0 or off: none",
                  "Unset: none for --bie on, and basin.bie_auto_seconds (43200 s) for --bie auto. When it is spent every owner trace answers "
                  "unresolved at once, the BIE ends not converged, --bie auto keeps the populations and reports the BIE unavailable "
                  "(bie_budget_spent), --bie on is refused by name. 0 or off removes the budget of --bie auto."),
    AIM_PARAM_FLT("basin.bie_auto_seconds", "--bie-auto-seconds", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_OFF_ZERO,
                  43200.0, 0.0, 1.0e7, "43200", "s",
                  "Default wall-clock budget of the BIE stage of --bie auto when --max-seconds is not given; 0 or off: none",
                  "12 hours: 3.8 times the longest auto BIE run on record (3.2 h) and 6 times the 7200 s hang guard of the campaign sweeps. "
                  "An explicit --max-seconds (0 and off included) takes precedence; --bie on has no default budget."),
    AIM_PARAM_INT("basin.ray_nprobe", "--ray-nprobe", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  512, 32, 65536, "512", "samples",
                  "Coarse ray-scan probe count bracketing re-entrant zero-flux crossings",
                  "Dynamically allocated; raise if narrow peninsula/filament IAS sheets are skipped along a ray."),
    AIM_PARAM_INT("basin.ray_max_segments", "--ray-max-segments", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  16, 4, 512, "16", "segments",
                  "Maximum radial in-basin segments permitted along a single non-convex ray",
                  "Dynamically allocated; raise above 16 only for pathological undulating pseudopotential/excited densities."),
    AIM_PARAM_INT("basin.ray_max_depth", "--ray-max-depth", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  14, 2, 30, "14", "levels",
                  "Maximum adaptive bisection / panel subdivision depth in ray cubature",
                  "Depth D allows up to 2^D subintervals; 14 is ~6e-5 relative subdivision resolution."),
    AIM_PARAM_INT("basin.line_npanel", "--line-npanel", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  64, 8, 4096, "64", "panels",
                  "Adaptive Gauss-Kronrod angular panel and surface-break cap per meridian",
                  "Dynamically allocated; raise for many owner-surface changes or highly oscillatory basin integrands."),
    AIM_PARAM_INT("basin.ascent_max_steps", "--ascent-max-steps", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  6000, 100, 1000000, "6000", "steps",
                  "Maximum explicit Tsit5(4) gradient-ascent steps classifying point ownership",
                  "Combined with basin.stiff_max_steps to bound adaptive gradient-ascent step counts."),
    AIM_PARAM_INT("basin.stiff_max_steps", "--stiff-max-steps", "basin",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  3000, 100, 1000000, "3000", "steps",
                  "Maximum stiffly-accurate Rodas5P steps near degenerate saddles",
                  "Dynamically budgets implicit Rosenbrock steps without hanging on near-zero gradients."),
    AIM_PARAM_FLT("basin.energy_tol", "--energy-tol", "basin",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  3e-3, 0.0, 1.0, "3e-3", "Ha",
                  "Target regional BIE energy integration tolerance per basin",
                  "Controls adaptive pair-cubature effort when BIE decomposition is active."),
    AIM_PARAM_FLT("basin.laplacian_tol", "--laplacian-tol", "basin",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-5, 0.0, 1.0, "1e-5", "Ha",
                  "Maximum regional divergence residual |L(Omega_A)|=|K-G| target",
                  "Measures exact zero-flux boundary quality; never post-hoc rescaled."),
    AIM_PARAM_ENM("basin.bie_mode", "--bie", "basin",
                  0, 2, "auto", "auto|on|off",
                  "Regional BIE energy decomposition control",
                  "auto computes canonical BIE when supported, or keeps populations with the unavailable reason; "
                  "on requires the requested route; off omits BIE."),
    AIM_PARAM_ENM("basin.bie_partition", "--bie-partition", "basin",
                  0, 3, "auto", "auto|punctured_maxwell_ray|topological_component_sum|punctured_maxwell_field",
                  "Regional BIE energy partition selection",
                  "auto selects the supported scalar ray or four-component punctured-Maxwell field route; "
                  "topological_component_sum is an explicit comparison. A named route requires BIE."),
    AIM_PARAM_BLN("basin.c1_symmetry", "--c1", "basin",
                  0, "off",
                  "Force explicit C1 integration bypassing mirror/permutation symmetry (the alias of --symmetry off)",
                  "Useful for verifying exact symmetry-projection equivalence against full-sphere reference integration."),

    AIM_PARAM_BLN("basin.bie_sector_fold", "--bie-sector-fold", "basin",
                  1, "on",
                  "Integrate the scalar BIE on each basin's sector samples, weighted by their stabilizer images",
                  "on gives the BIE the samples of a basin's symmetry-reduced sector once, each with the weight of the "
                  "images it stands for, and copies the values of a basin that is the image of another; off gives it "
                  "every basin's full image set, which is what it integrated before and what the folded set is tested "
                  "against. The four-component route and the AOM always take the full set."),

    AIM_PARAM_BLN("basin.shared_setup", "--shared-setup", "basin",
                  1, "on",
                  "Prepare the bond critical point surfaces and the energy-density table once for all basins of a molecule",
                  "on finds each crossing of an interatomic surface as a root and confirms it by exact ascents on both sides, and "
                  "takes the energy density of a non-linear molecule from one table whose error estimate is reported; off bisects "
                  "every crossing and evaluates the energy density at every point, which is what the other is tested against."),

    /* ias & diag */
    AIM_PARAM_BLN("ias.store", "--store-ias", "ias",
                  1, "on",
                  "Solve and store Zero-ODE Cartesian interatomic surfaces in .aimh5",
                  "Disable (--store-ias off) to save disk space and time on large batch screening without surface meshes."),
    AIM_PARAM_INT("ias.n_cheb", "--ias-ncheb", "ias",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  8, 3, 64, "8", "modes",
                  "Radial Chebyshev spectral expansion order for Zero-ODE 2D IAS sheets",
                  "Raise to 12-20 for strongly puckered/curved donor-acceptor interatomic surfaces."),
    AIM_PARAM_INT("ias.m_fourier", "--ias-mfourier", "ias",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  6, 1, 64, "6", "harmonics",
                  "Azimuthal Fourier harmonic order for Zero-ODE 2D IAS sheets",
                  "Raise to 10-16 around low-symmetry bonds with strong torsional/pi asymmetry."),
    AIM_PARAM_INT("ias.n_polar", "--ias-npolar", "ias",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  24, 4, 512, "24", "points",
                  "Radial/polar mesh sample count exported per Cartesian IAS patch",
                  "Controls output mesh density in .aimh5 and 3D viewers without altering spectral accuracy."),
    AIM_PARAM_INT("ias.n_azimuth", "--ias-nazimuth", "ias",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  32, 4, 1024, "32", "points",
                  "Azimuthal mesh sample count exported per Cartesian IAS patch",
                  "Raise for smoother 3D/SVG/U3D interatomic surface triangulations."),
    AIM_PARAM_FLT("ias.r_ball", "--ias-rball", "ias",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_ZERO_AUTO,
                  0.0, 0.2, 50.0, "0 (auto)", "bohr",
                  "Outer radius of exported IAS patch centered on each BCP",
                  "0 selects min(6.0, max(2.2, 1.4*d_AB)) bohr automatically; set explicitly for long noncovalent contacts."),
    AIM_PARAM_FLT("diag.time_au", "--diag-time", "diag",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0.0, -1e6, 1e6, "0.0", "a.u.",
                  "Instantaneous time t for RT-TDDFT continuity and Noether current diagnostics",
                  "0.0 evaluates the time slice stored in the WFX/AIM-H5 record."),
    AIM_PARAM_FLT("diag.flux_tol", "--diag-flux-tol", "diag",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-8, 0.0, 1.0, "1e-8", "e/a.u.",
                  "Absolute triangle-surface quadrature tolerance for Noether current flux",
                  "Tighten for sub-nanoampere induced ring-current diagnostics."),
    AIM_PARAM_FLT("diag.cont_tol", "--diag-cont-tol", "diag",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-8, 0.0, 1.0, "1e-8", "e/a.u.",
                  "Continuity-balance tolerance checking dN/dt + oint J.n dS",
                  "Directly gates time-dependent local conservation verification."),
    AIM_PARAM_FLT("diag.rel_tol", "--diag-rel-tol", "diag",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  1e-6, 0.0, 1.0, "1e-6", "dimensionless",
                  "Relative adaptive surface triangle tolerance in diagnostic flux integrals",
                  "Controls adaptive subdivision together with diag.max_depth."),
    AIM_PARAM_INT("diag.max_depth", "--diag-max-depth", "diag",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  4, 0, 12, "4", "levels",
                  "Maximum 4-way adaptive triangle subdivision depth on diagnostic surfaces",
                  "Depth k refines each coarse triangle up to 4^k sub-triangles."),

    /* obs */
    AIM_PARAM_ENM("obs.aom_mode", "--aom", "obs",
                  0, 2, "auto", "auto|on|off",
                  "Atomic Overlap Matrix (AOM), localization & delocalization computation",
                  "auto runs AOM when the atom count is no greater than aom_max_atoms and the natural-orbital count is no greater than aom_max_orbitals; on forces evaluation; off skips it."),
    AIM_PARAM_INT("obs.aom_max_atoms", "--aom-max-atoms", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  24, 1, 10000, "24", "atoms",
                  "Atom count threshold above which --aom auto defers AOM calculation",
                  "Pass --aom on or raise this threshold to compute AOMs for larger macromolecules automatically."),
    AIM_PARAM_INT("obs.aom_max_orbitals", "--aom-max-orbitals", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  200, 1, 46340, "200", "orbitals",
                  "Orbital count threshold above which --aom auto defers AOM calculation",
                  "Dynamically scales the O(N_occ^2) trace budget for large correlated wavefunctions."),
    AIM_PARAM_BLN("obs.partner_rotation", "--partner-rotation", "obs",
                  1, "on",
                  "Observables of symmetry-equivalent atoms, and pair terms of symmetry-equivalent pairs, from the "
                  "operation that maps one onto the other, not from their own grids",
                  "on evaluates the orbitals, and the response orbitals, on the grids of the orbit representatives only, "
                  "and on those only one point of each orbit of the stabilizer: "
                  "an atom that is the image of another gets U S U^T of its overlap matrix (U the representation matrix of "
                  "the operation on the occupied orbitals, used only when the active orbitals map onto themselves within "
                  "the state tolerance), the points left out of a grid are the images of those kept (a sample is classified "
                  "and compared at run time) and the response density and its vector of derivatives are rotated (checked "
                  "against direct evaluation at sample points); the coupling tensors J(A,B) and the four-component F(A,B) "
                  "are formed for one pair of each orbit of pairs and copied (rotated, transposed if the operation "
                  "exchanges the two sites); off evaluates every point of every atom's grid and every pair, which is "
                  "what the rotated values are tested against."),
    AIM_PARAM_FLT("obs.vxc_pair_tol", "--vxc-pair-tol", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-4, 1e-10, 1e-2, "1e-4", "dimensionless",
                  "Adaptive quadrature tolerance of the grid for interbasin exchange-correlation pair energies V_xc(A,B)",
                  "The six-dimensional pair term uses its own multicentre grid; the one-centre AOM grid follows quad.tol."),
    AIM_PARAM_FLT("obs.vxc_prune_mass", "--vxc-prune-mass", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-8, 0.0, 1e-3, "1e-8", "electrons",
                  "Largest weighted density mass per basin dropped from the V_xc(A,B) pair sum",
                  "Grid points are dropped in increasing order of w*rho until this mass per basin is reached; 0 keeps every point."),
    AIM_PARAM_FLT("obs.vxc_far_tol", "--vxc-far-tol", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-6, 0.0, 1e-2, "1e-6", "hartree",
                  "Acceptance bound for the second-order multipole term of a well-separated V_xc(A,B) pair",
                  "Pairs separated by more than obs.vxc_far_ratio (R_A + R_B) whose second-order term is below this bound use the basin multipole expansion; 0 disables it."),
    AIM_PARAM_FLT("obs.vxc_far_ratio", "--vxc-far-ratio", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  2.5, 1.0, 100.0, "2.5", "dimensionless",
                  "Separation factor for the V_xc(A,B) multipole expansion",
                  "A pair is expanded only when the distance of its centres exceeds this factor times the sum of the radii of the kept points of both basins."),
    AIM_PARAM_INT("obs.max_ring_size", "--max-ring-size", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  12, 3, 256, "12", "atoms",
                  "Maximum topological ring cycle length searched for aromaticity indices",
                  "Dynamically allocates ring member/energy vectors; raise to 18-32 for annulenes, porphyrins, and macrocycles."),
    AIM_PARAM_FLT("obs.gasscf_cutoff", "--gasscf-cutoff", "obs",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_OPEN,
                  0.20, 0.0, 1.0, "0.20", "dimensionless",
                  "Target-basin orbital localization threshold in AIM-guided GASSCF selection",
                  "Orbitals with S_ii(Omega_target) >= cutoff enter GAS2 boundary-entangled active space."),
    AIM_PARAM_INT("obs.gasscf_max_active", "--gasscf-max-active", "obs",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  12, 1, 256, "12", "orbitals",
                  "Maximum active-space orbitals selected by AIM GASSCF planner",
                  "Match to the host MCSCF/DMRG active-space capacity (e.g. 12-16 for CASSCF, higher for QCMaquis)."),

    /* quad */
    AIM_PARAM_FLT("quad.tol", "--quad-tol", "quad",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-6, 1e-13, 1e-2, "1e-6", "dimensionless",
                  "Target adaptive quadrature error tolerance",
                  "Default 1e-6 balances speed and accuracy; tighten to 1e-8..1e-11 for benchmark observables or relax to 1e-3 for previews."),
    AIM_PARAM_INT("quad.max_radial_panels", "--quad-max-radial-panels", "quad",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  256, 8, 65536, "256", "panels",
                  "Maximum adaptive 1D Gauss-Kronrod quadrature panels",
                  "Dynamically scales adaptive 1D radial/line panel subdivision; raise toward 65536 for oscillatory relativistic cores."),
    AIM_PARAM_INT("quad.max_lebedev", "--quad-max-lebedev", "quad",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1454, 14, 5810, "1454", "points",
                  "Maximum spherical angular quadrature ladder cap",
                  "Caps adaptive spherical refinement along the certified angular quadrature ladder (up to 5810 points / exact degree 131)."),

    /* grid */
    AIM_PARAM_FLT("grid.spacing", "--spacing", "grid",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0.5, 0.005, 10.0, "0.5", "bohr",
                  "Uniform 3D Cartesian volumetric grid spacing h in aim grid",
                  "Use 0.25-0.5 bohr for rapid orbital/density checks and 0.05-0.15 bohr for smooth isosurface cubes."),
    AIM_PARAM_FLT("grid.padding", "--grid-padding", "grid",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  3.5, 0.0, 100.0, "3.5", "bohr",
                  "Margin added around nuclear bounding box on all 6 faces of 3D grids",
                  "Increase to 6-12 bohr when plotting diffuse Rydberg orbitals or long-range ESP tails."),
    AIM_PARAM_INT("grid.max_points", "--max-grid-points", "grid",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  16777216, 27, 268435456, "16777216", "voxels",
                  "Dynamic voxel memory cap for aim grid Cartesian evaluation",
                  "Default 256^3 (~16.7M voxels); increase when exporting ultra-dense large-molecule Gaussian cubes."),

    /* scene */
    AIM_PARAM_INT("scene.layers", "--scene-layers", "scene",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  95, 1, 255, "95", "bitmask",
                  "Bitmask enabling scene layers (1=CPs,2=bond paths,4=gradient lines,8=IAS,16=density contours,32=basin sections,64=certified symmetry planes,128=finite -Laplacian(rho) nonbonding maxima)",
                  "Combine bits freely; 95 exports the established layers plus symmetry planes, 127 adds the bounded basin ownership section, and bit 128 opts into a finite nonbonding charge-concentration search."),
    AIM_PARAM_FLT("scene.path_max_step", "--scene-path-max-step", "scene",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0.02, 1e-4, 1.0, "0.02", "bohr",
                  "Maximum adaptive polyline step size for 3D scene bond-path curves",
                  "Smaller cap produces denser smooth U3D/SVG/WebGL spline polylines."),
    AIM_PARAM_INT("scene.flow_directions", "--scene-flow-directions", "scene",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  72, 24, 720, "72", "directions",
                  "Gradient lines leaving each attractor, at equal angles in the plane of the scene (rounded up to a multiple of 24)",
                  "The presentation fan of the molecular graph, started on the attractor's site-symmetry element (or its nearest bond): 72 is a line every pi/36 (5 degrees). A multiple of 24 puts a ray at every multiple of pi/12 (0, 30, 45, 60, 90 degrees) from that element and divides every in-plane rotation order of the certified groups. Every in-plane ring critical point also gets an exact ray; a direction towards a bond critical point is drawn by its bond path."),
    AIM_PARAM_INT("scene.flow_rings", "--scene-flow-rings", "scene",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1, 0, 1, "1", "flag",
                  "Add out-of-plane gradient lines (rings at +-45 degrees and the two poles) to the in-plane fan",
                  "On by default so that a 3D scene (js, json, u3d) is not confined to one plane; `aim scene --format svg` turns it off unless it is set explicitly, since a flat figure shows the regular in-plane fan only."),
    AIM_PARAM_INT("scene.path_max_steps", "--scene-path-max-steps", "scene",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1024, 16, 100000, "1024", "points",
                  "Dynamic vertex capacity per bond-path polyline in 3D scenes",
                  "Allocated on the heap; raise alongside smaller --scene-path-max-step for long noncovalent bonds."),

    /* crystal */
    AIM_PARAM_ENM("crystal.ias_mode", "--crystal-ias", "crystal",
                  0, 2, "voronoi_polish", "voronoi_polish|voronoi_only|owner_grid",
                  "Periodic T^3 crystalline zero-flux IAS solver strategy",
                  "voronoi_polish symmetry-locks exact mirror faces & relaxes curved faces; voronoi_only uses fast Wigner-Seitz/radical Voronoi; owner_grid cross-checks via periodic ascent."),
    AIM_PARAM_FLT("crystal.sym_tol", "--crystal-sym-tol", "crystal",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-6, 1e-12, 1e-2, "1e-6", "bohr",
                  "Space-group mirror/inversion invariance tolerance on periodic lattices",
                  "Controls automatic Class I exact-mirror locking and Class II inversion Wigner-Seitz face classification."),
    AIM_PARAM_FLT("crystal.rk_insulator", "--crystal-rk-insulator", "crystal",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  30.0, 5.0, 500.0, "30.0", "bohr",
                  "Automatic Monkhorst-Pack k-mesh density parameter R_k for insulators",
                  "Chooses N_k = ceil(R_k / |a_i|) snapped to crystal point-group symmetry."),
    AIM_PARAM_FLT("crystal.rk_metal", "--crystal-rk-metal", "crystal",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  50.0, 5.0, 500.0, "50.0", "bohr",
                  "Automatic Monkhorst-Pack k-mesh density parameter R_k for metals",
                  "Denser reciprocal-space sampling resolves Fermi-surface discontinuities cleanly."),
    AIM_PARAM_FLT("crystal.vacuum_gap", "--crystal-vacuum-gap", "crystal",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  12.0, 2.0, 200.0, "12.0", "bohr",
                  "Inter-image vacuum gap detecting 2D slabs, 1D wires, and 0D clusters",
                  "Cells exceeding vacuum_gap along an axis auto-enable isodensity vacuum clipping rather than artificial bulk Voronoi caps."),

    /* verify */
    AIM_PARAM_FLT("verify.audit_pop_tol", "--audit-pop-tol", "verify",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  2e-2, 0.0, 1.0, "2e-2", "e",
                  "Population closure tolerance |sum N_A - N_total| enforced by aim verify --audit",
                  "Tighten toward 1e-4 when gating benchmark archival publications."),
    AIM_PARAM_FLT("verify.audit_lap_tol", "--audit-lap-tol", "verify",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  5e-2, 0.0, 1.0, "5e-2", "Ha",
                  "Regional Laplacian residual tolerance |L(Omega_A)| enforced by aim verify --audit",
                  "Measures true integrated zero-flux quality per atom before any warning is suppressed."),
    AIM_PARAM_FLT("verify.audit_energy_tol", "--audit-energy-tol", "verify",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  5e-2, 0.0, 1.0, "5e-2", "Ha",
                  "Molecular vs summed regional BIE energy tolerance in aim verify --audit",
                  "Applies only when full Coulomb+XC regional BIE terms are populated."),

    /* fci */
    AIM_PARAM_INT("fci.n_roots", "--n-roots", "fci",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1, 1, 1024, "1", "roots",
                  "Number of lowest FCI / NEO-FCI eigenstates dynamically solved",
                  "Allocated dynamically on aim_fci_result; automatically capped by determinant space dimension n_det."),
    AIM_PARAM_INT("fci.charge", "--charge", "fci",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0, -64, 64, "0", "e",
                  "Total net molecular charge in elementary units",
                  "Integer charge determining total electron count alongside nuclear atomic numbers."),
    AIM_PARAM_INT("fci.multiplicity", "--mult", "fci",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_ZERO_AUTO,
                  0, 1, 65, "0 (auto)", "2S+1",
                  "Electronic spin multiplicity 2|M_S|+1 (0 selects minimum by electron parity)",
                  "1=singlet, 2=doublet, 3=triplet; 0 infers minimum physical spin sector automatically."),
    AIM_PARAM_FLT("fci.c_au", "--c-au", "fci",
                  AIM_PARAM_MIN_OPEN | AIM_PARAM_MAX_CLOSED,
                  AIM_C_AU, 0.0, 1e12, AIM_STRINGIFY(AIM_C_AU), "a.u.",
                  "Speed of light in atomic units for 4-component Dirac/Pauli Hamiltonians",
                  "Default c = " AIM_STRINGIFY(AIM_C_AU) " (1/alpha, CODATA " AIM_STRINGIFY(AIM_CODATA_EDITION) "); a state that declares its own c is evaluated with that value. Set c to at least 1e7 to verify smooth convergence toward the nonrelativistic Pauli limit as c grows without bound."),
    AIM_PARAM_BLN("fci.finite_nucleus", "--finite-nucleus", "fci",
                  0, "off",
                  "Enable Gaussian finite nuclear charge radius in relativistic FCI/ETO",
                  "Uses CODATA proton/deuteron RMS radii or empirical RMS formula for heavy nuclei."),

    /* jet */
    AIM_PARAM_INT("jet.max_order", "--jet-max-order", "jet",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  64, 2, 64, "64", "order",
                  "Maximum Cartesian spatial derivative jet order for analytic AO and density evaluators",
                  "Supports 0..64 dynamically; orders through 6 use fast stack scratch while 7..64 allocate heap tables."),

    /* eto */
    AIM_PARAM_INT("eto.n_xi", "--eto-n-xi", "eto",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  8, 2, 64, "8", "functions",
                  "Prolate-spheroidal radial basis size n_xi in one/two-electron ETO solvers",
                  "Dynamically allocated; raise to 12-20 for stretched-bond or high-field polarizability convergence."),
    AIM_PARAM_INT("eto.n_eta", "--eto-n-eta", "eto",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  5, 1, 64, "5", "functions",
                  "Prolate-spheroidal angular basis size n_eta in ETO solvers",
                  "Dynamically allocated; raise to 8-12 for asymmetric heteroatomic charges or strong axial fields."),
    AIM_PARAM_INT("eto.m_max", "--eto-m-max", "eto",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1, 0, 16, "1", "hbar",
                  "Maximum magnetic quantum number |m| in ETO transverse/magnetic calculations",
                  "0 solves sigma manifold only; >=1 captures pi mixing under transverse E or uniform B fields."),
    AIM_PARAM_FLT("eto.zeta_scale", "--eto-zeta-scale", "eto",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED | AIM_PARAM_ZERO_AUTO,
                  0.0, 0.05, 20.0, "0 (auto)", "dimensionless",
                  "Exponent scaling factor in ETO radial basis (0 adapts to R and Z)",
                  "0 optimizes orbital extent across internuclear distance R; override manually only for exponent sensitivity studies."),

    /* ion (nonadiabatic 3-body H2+ / HD+ QED precision) */
    AIM_PARAM_INT("ion.nr_grid", "--ion-nr-grid", "ion",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  38, 24, 64, "38", "points",
                  "Internuclear R quadrature/grid nodes in nonadiabatic H2+/HD+ QED solver",
                  "Controls vibrational coordinate resolution for finite-mass rovibrational eigenstates and transition frequencies."),
    AIM_PARAM_FLT("ion.ias_tol", "--ion-ias-tol", "ion",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-11, 1e-14, 1e-4, "1e-11", "bohr",
                  "Bisection/root tolerance on mass-conormal zero-flux surfaces in 3-body ions",
                  "Ensures sub-picobohr precision on z_BCP and isotopic polarization shifts in HD+."),

    /* sym */
    AIM_PARAM_FLT("sym.geom_tol", "--sym-geom-tol", "sym",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-7, 1e-14, 1e-2, "1e-7", "bohr",
                  "Geometric symmetry nuclear-position tolerance for O(3) and space-group detection",
                  "Tighten to 1e-10 for pristine idealized coordinates or relax slightly only for noisily rounded Cartesian inputs."),
    AIM_PARAM_FLT("sym.state_tol", "--sym-state-tol", "sym",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  1e-8, 1e-14, 1e-3, "1e-8", "dimensionless",
                  "Quantum-state symmetry certification tolerance on Wigner-rotated orbitals, RDMs, jets, and fields",
                  "Every symmetry operation must pass this quantum-state invariance check before projection is enabled. "
                  "When unset, a state that declares its SCF convergence is certified at 10 x that convergence if larger; "
                  "setting it overrides the declaration. Declared fields are always held to this value. When the certified group is smaller than "
                  "the nuclear frame's because the density misses this tolerance by less than a factor of 100, the run prints a NOTICE "
                  "with the value that certifies the larger group."),
    AIM_PARAM_FLT("sym.site_tol", "--sym-site-tol", "sym",
                  AIM_PARAM_MIN_CLOSED | AIM_PARAM_MAX_CLOSED,
                  0.0, 0.0, 1.0, "0 (derived)", "bohr",
                  "Tolerance for matching a numerically found site (attractor, bond point, critical point) to its symmetry image",
                  "0 derives it as the larger of 10 x sym.geom_tol and 100 x the state tolerance in use, so that the position "
                  "of a critical point may move with the density residual; set it to hold the sites tighter or looser."),
    AIM_PARAM_ENM("sym.mode", "--symmetry", "sym",
                  0, 2, "auto", "auto|report|off",
                  "Use of molecular symmetry: auto, report (detect and report, compute in C1) or off (C1)",
                  "auto certifies the group on the state once and projects what it certifies; report prints and stores the "
                  "certified group and its residuals but integrates every basin; off skips the certificate. --c1 is the alias of off.")
};

static int aim_param_tolower_ascii(int c)
{
    return (c >= 'A' && c <= 'Z') ? (c - 'A' + 'a') : c;
}

static int aim_param_eq_ci(const char *a, const char *b)
{
    if (!a || !b) return 0;
    while (*a && *b) {
        if (aim_param_tolower_ascii((unsigned char)*a) != aim_param_tolower_ascii((unsigned char)*b)) return 0;
        ++a;
        ++b;
    }
    return *a == '\0' && *b == '\0';
}

static void aim_param_write_err(char *err_buf, int32_t err_cap, const char *msg)
{
    if (err_buf && err_cap > 0 && msg) {
        snprintf(err_buf, (size_t)err_cap, "%s", msg);
    }
}

static int aim_param_trim_span(const char *s, const char **beg_out, const char **end_out)
{
    if (!s) return 0;
    while (*s && (*s == ' ' || *s == '\t' || *s == '\n' || *s == '\r')) ++s;
    const char *end = s + strlen(s);
    while (end > s && (end[-1] == ' ' || end[-1] == '\t' || end[-1] == '\n' || end[-1] == '\r')) --end;
    *beg_out = s;
    *end_out = end;
    return end > s;
}

static int aim_param_match_enum(const char *choices, const char *tok, size_t tok_len, int64_t *idx_out)
{
    if (!choices || !*choices || !tok || tok_len == 0u) return 0;
    const char *p = choices;
    int64_t idx = 0;
    while (*p) {
        const char *bar = strchr(p, '|');
        size_t len = bar ? (size_t)(bar - p) : strlen(p);
        if (len == tok_len) {
            size_t k = 0;
            while (k < len &&
                   aim_param_tolower_ascii((unsigned char)p[k]) ==
                   aim_param_tolower_ascii((unsigned char)tok[k])) {
                ++k;
            }
            if (k == len) {
                if (idx_out) *idx_out = idx;
                return 1;
            }
        }
        if (!bar) break;
        p = bar + 1;
        ++idx;
    }
    return 0;
}

static int aim_param_get_enum_token(const char *choices, int64_t idx, char *buf, int32_t buf_cap)
{
    if (!choices || idx < 0 || !buf || buf_cap <= 0) return 0;
    const char *p = choices;
    int64_t cur = 0;
    while (*p) {
        const char *bar = strchr(p, '|');
        size_t len = bar ? (size_t)(bar - p) : strlen(p);
        if (cur == idx) {
            size_t copy = len < (size_t)(buf_cap - 1) ? len : (size_t)(buf_cap - 1);
            memcpy(buf, p, copy);
            buf[copy] = '\0';
            return 1;
        }
        if (!bar) break;
        p = bar + 1;
        ++cur;
    }
    return 0;
}

static int aim_param_check_i64_bounds(const aim_param_spec *sp, int64_t val)
{
    if ((sp->bound_flags & AIM_PARAM_ZERO_AUTO) && val == 0) return 1;
    if ((sp->bound_flags & AIM_PARAM_MIN_CLOSED) && val < sp->min_i64) return 0;
    if ((sp->bound_flags & AIM_PARAM_MIN_OPEN) && val <= sp->min_i64) return 0;
    if ((sp->bound_flags & AIM_PARAM_MAX_CLOSED) && val > sp->max_i64) return 0;
    if ((sp->bound_flags & AIM_PARAM_MAX_OPEN) && val >= sp->max_i64) return 0;
    return 1;
}

static int aim_param_check_f64_bounds(const aim_param_spec *sp, double val)
{
    if (!isfinite(val)) return 0;
    if ((sp->bound_flags & AIM_PARAM_ZERO_AUTO) && val == 0.0) return 1;
    if ((sp->bound_flags & AIM_PARAM_MIN_CLOSED) && val < sp->min_f64) return 0;
    if ((sp->bound_flags & AIM_PARAM_MIN_OPEN) && val <= sp->min_f64) return 0;
    if ((sp->bound_flags & AIM_PARAM_MAX_CLOSED) && val > sp->max_f64) return 0;
    if ((sp->bound_flags & AIM_PARAM_MAX_OPEN) && val >= sp->max_f64) return 0;
    return 1;
}

static void aim_param_sync_ctx_field(aim_ctx *ctx, const aim_param_spec *sp, const aim_param_val *pv)
{
    if (!ctx || !sp || !pv) return;
    if (strcmp(sp->key, "exec.threads") == 0) {
        int32_t nt = (pv->i64 > INT32_MAX) ? INT32_MAX : (int32_t)pv->i64;
        int32_t b_idx = aim_param_find("exec.backend");
        int32_t be_raw = (b_idx >= 0 && ctx->params && ctx->params[b_idx].is_set)
                         ? (int32_t)ctx->params[b_idx].i64 : -1;
        int32_t be = (be_raw == 3) ? AIM_EXEC_GCD : (be_raw >= 0 ? be_raw : ctx->backend);
        if (be != AIM_EXEC_SERIAL && be != AIM_EXEC_OPENMP && be != AIM_EXEC_OSTHREAD && be != AIM_EXEC_GCD) {
            be = AIM_EXEC_OSTHREAD;
        }
        (void)aim_ctx_reconfigure_exec(ctx, be, nt);
        return;
    }
    if (strcmp(sp->key, "exec.backend") == 0) {
        int32_t be = (pv->i64 == 3) ? AIM_EXEC_GCD : (int32_t)pv->i64;
        int32_t t_idx = aim_param_find("exec.threads");
        int32_t nt = (t_idx >= 0 && ctx->params && ctx->params[t_idx].is_set)
                     ? (int32_t)ctx->params[t_idx].i64 : ctx->n_threads;
        (void)aim_ctx_reconfigure_exec(ctx, be, nt);
        return;
    }
    if (strcmp(sp->key, "df.mode") == 0) {
        ctx->df_mode = (int32_t)pv->i64;
        ctx->df_mode_explicit = 1;
        return;
    }
    if (strncmp(sp->key, "df.", 3) != 0) return;
    if (!ctx->has_df_options) {
        aim_gaussian_df_options_default(&ctx->df_options);
    }
    if (strcmp(sp->key, "df.max_l") == 0) {
        ctx->df_options.max_l_aux = (int32_t)pv->i64;
        ctx->df_options.max_l_aux_explicit = 1;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.aux_lindep") == 0) {
        ctx->df_options.aux_lindep = pv->f64;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.metric_lindep") == 0) {
        ctx->df_options.metric_lindep = pv->f64;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.sobolev_tau") == 0) {
        ctx->df_options.sobolev_tau_bohr2 = pv->f64;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.xc_eig_tol") == 0) {
        ctx->df_options.xc_eig_tol = pv->f64;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.tier2") == 0) {
        ctx->df_options.disable_tier2 = pv->i64 ? 0 : 1;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.tier2_occ_tol") == 0) {
        ctx->df_options.tier2_occ_tol = pv->f64;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.validate_samples") == 0) {
        ctx->df_options.validate_samples = (int32_t)pv->i64;
        ctx->has_df_options = 1;
    } else if (strcmp(sp->key, "df.max_candidates") == 0) {
        ctx->has_df_options = 1;
    }
}

int32_t aim_param_count(void)
{
    return (int32_t)(sizeof(aim_param_registry) / sizeof(aim_param_registry[0]));
}

int32_t aim_param_get_spec(int32_t index, aim_param_spec *out)
{
    int32_t n = aim_param_count();
    if (!out || index < 0 || index >= n) return AIM_ERR_ARG;
    *out = aim_param_registry[index];
    return AIM_OK;
}

int32_t aim_param_find(const char *key_or_flag)
{
    if (!key_or_flag || !*key_or_flag) return -1;
    int32_t n = aim_param_count();
    for (int32_t i = 0; i < n; ++i) {
        if (strcmp(aim_param_registry[i].key, key_or_flag) == 0 ||
            strcmp(aim_param_registry[i].cli_flag, key_or_flag) == 0) {
            return i;
        }
        if (strncmp(aim_param_registry[i].cli_flag, "--", 2) == 0 &&
            strcmp(aim_param_registry[i].cli_flag + 2, key_or_flag) == 0) {
            return i;
        }
    }
    return -1;
}

AIM_INTERNAL int32_t aim_params_init_ctx(aim_ctx *ctx)
{
    if (!ctx) return AIM_ERR_ARG;
    int32_t n = aim_param_count();
    ctx->params = (aim_param_val *)calloc((size_t)n, sizeof(aim_param_val));
    if (!ctx->params) return AIM_ERR_NOMEM;
    ctx->n_params = n;
    int32_t rc = aim_ctx_reset_params(ctx);
    int32_t b_idx = aim_param_find("exec.backend");
    if (rc == AIM_OK && b_idx >= 0 && b_idx < ctx->n_params && ctx->backend != AIM_EXEC_CUSTOM) {
        ctx->params[b_idx].i64 = (ctx->backend == AIM_EXEC_GCD) ? 3 : (int64_t)ctx->backend;
    }
    return rc;
}

AIM_INTERNAL void aim_params_free_ctx(aim_ctx *ctx)
{
    if (!ctx) return;
    free(ctx->params);
    ctx->params = NULL;
    ctx->n_params = 0;
}

int32_t aim_ctx_reset_params(aim_ctx *ctx)
{
    if (!ctx || !ctx->params) return AIM_ERR_ARG;
    int32_t n = aim_param_count();
    for (int32_t i = 0; i < n; ++i) {
        const aim_param_spec *sp = &aim_param_registry[i];
        ctx->params[i].i64 = sp->default_i64;
        ctx->params[i].f64 = sp->default_f64;
        ctx->params[i].is_set = 0u;
    }
    ctx->df_mode = AIM_DF_MODE_EXACT;
    ctx->df_mode_explicit = 0;
    ctx->has_df_options = 0;
    aim_gaussian_df_options_default(&ctx->df_options);
    return AIM_OK;
}

int32_t aim_ctx_param_is_set(const aim_ctx *ctx, int32_t index)
{
    if (!ctx || !ctx->params || index < 0 || index >= ctx->n_params) return 0;
    return ctx->params[index].is_set ? 1 : 0;
}

AIM_INTERNAL int32_t aim_ctx_param_is_set_key(const aim_ctx *ctx, const char *key)
{
    if (!ctx || !ctx->params || !key) return 0;
    int32_t idx = aim_param_find(key);
    if (idx < 0 || idx >= ctx->n_params) return 0;
    return ctx->params[idx].is_set ? 1 : 0;
}

AIM_INTERNAL int64_t aim_ctx_param_i64_or(const aim_ctx *ctx, const char *key, int64_t fallback)
{
    int32_t idx = aim_param_find(key);
    if (idx < 0) return fallback;
    if (ctx && ctx->params && idx < ctx->n_params && ctx->params[idx].is_set) {
        return ctx->params[idx].i64;
    }
    return aim_param_registry[idx].default_i64;
}

AIM_INTERNAL double aim_ctx_param_f64_or(const aim_ctx *ctx, const char *key, double fallback)
{
    int32_t idx = aim_param_find(key);
    if (idx < 0) return fallback;
    if (ctx && ctx->params && idx < ctx->n_params && ctx->params[idx].is_set) {
        return ctx->params[idx].f64;
    }
    return aim_param_registry[idx].default_f64;
}

/* The wall-clock budget, in seconds, of the BIE stage of one run; 0 means none. An explicit basin.max_seconds decides (0 and
 * "off" are explicit and mean none). Without it a BIE request of mode auto gets the default basin.bie_auto_seconds and sets
 * *from_default_out; a request of mode on gets none. (CONVENTIONS.md 4.15, item 9) */
#ifdef AIM_HAVE_HDF5
AIM_INTERNAL double aim_ctx_bie_budget_seconds(const aim_ctx *ctx, int32_t bie_mode_is_auto, int32_t *from_default_out)
{
    if (from_default_out) *from_default_out = 0;
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.max_seconds")) {
        const double v = aim_ctx_param_f64_or(ctx, "basin.max_seconds", 0.0);
        return (isfinite(v) && v > 0.0) ? v : 0.0;
    }
    if (!bie_mode_is_auto) return 0.0;
    const double d = aim_ctx_param_f64_or(ctx, "basin.bie_auto_seconds", 0.0);
    if (!isfinite(d) || !(d > 0.0)) return 0.0;
    if (from_default_out) *from_default_out = 1;
    return d;
}
#endif

AIM_INTERNAL void aim_params_sync_from_df_options(aim_ctx *ctx, const aim_gaussian_df_options *opt, int32_t is_set)
{
    if (!ctx || !ctx->params || !opt) return;
    struct {
        const char *key;
        int         is_real;
        int64_t     i64;
        double      f64;
    } map[8] = {
        {"df.max_l", 0, (int64_t)opt->max_l_aux, 0.0},
        {"df.aux_lindep", 1, 0, opt->aux_lindep},
        {"df.metric_lindep", 1, 0, opt->metric_lindep},
        {"df.sobolev_tau", 1, 0, opt->sobolev_tau_bohr2},
        {"df.xc_eig_tol", 1, 0, opt->xc_eig_tol},
        {"df.tier2", 0, opt->disable_tier2 ? 0 : 1, 0.0},
        {"df.tier2_occ_tol", 1, 0, opt->tier2_occ_tol},
        {"df.validate_samples", 0, (int64_t)opt->validate_samples, 0.0}
    };
    for (int k = 0; k < 8; ++k) {
        int32_t idx = aim_param_find(map[k].key);
        if (idx >= 0 && idx < ctx->n_params) {
            if (map[k].is_real) ctx->params[idx].f64 = map[k].f64;
            else ctx->params[idx].i64 = map[k].i64;
            ctx->params[idx].is_set = is_set ? 1u : 0u;
        }
    }
}

AIM_INTERNAL void aim_params_sync_df_mode(aim_ctx *ctx, int32_t df_mode)
{
    if (!ctx || !ctx->params) return;
    int32_t idx = aim_param_find("df.mode");
    if (idx >= 0 && idx < ctx->n_params) {
        ctx->params[idx].i64 = (int64_t)df_mode;
        ctx->params[idx].is_set = 1u;
    }
}

int32_t aim_ctx_set_param_str(
    aim_ctx *ctx,
    const char *key_or_flag,
    const char *value_str,
    char *err_buf,
    int32_t err_cap)
{
    if (err_buf && err_cap > 0) err_buf[0] = '\0';
    if (!ctx || !ctx->params || !key_or_flag || !value_str) {
        aim_param_write_err(err_buf, err_cap, "null argument passed to parameter setter");
        return AIM_ERR_ARG;
    }
    int32_t idx = aim_param_find(key_or_flag);
    if (idx < 0 || idx >= ctx->n_params) {
        char msg[640];
        snprintf(msg, sizeof(msg), "unknown parameter '%.128s'", key_or_flag);
        aim_param_write_err(err_buf, err_cap, msg);
        return AIM_ERR_ARG;
    }
    const aim_param_spec *sp = &aim_param_registry[idx];
    const char *beg = NULL, *end = NULL;
    if (!aim_param_trim_span(value_str, &beg, &end)) {
        char msg[640];
        snprintf(msg, sizeof(msg), "empty value for parameter %s (%s)", sp->cli_flag, sp->key);
        aim_param_write_err(err_buf, err_cap, msg);
        return AIM_ERR_ARG;
    }
    size_t tok_len = (size_t)(end - beg);
    char tok[256];
    if (tok_len >= sizeof(tok)) {
        aim_param_write_err(err_buf, err_cap, "parameter value exceeds maximum token length");
        return AIM_ERR_ARG;
    }
    memcpy(tok, beg, tok_len);
    tok[tok_len] = '\0';

    if (sp->type == AIM_PARAM_INT64) {
        size_t pos = (tok[0] == '+' || tok[0] == '-') ? 1u : 0u;
        if (pos >= tok_len) {
            char msg[640];
            snprintf(msg, sizeof(msg), "expected an integer for %s (%s), got '%s'",
                     sp->cli_flag, sp->key, tok);
            aim_param_write_err(err_buf, err_cap, msg);
            return AIM_ERR_ARG;
        }
        for (size_t j = pos; j < tok_len; ++j) {
            if (!isdigit((unsigned char)tok[j])) {
                char msg[640];
                snprintf(msg, sizeof(msg), "expected an integer for %s (%s), got '%s'",
                         sp->cli_flag, sp->key, tok);
                aim_param_write_err(err_buf, err_cap, msg);
                return AIM_ERR_ARG;
            }
        }
        char *pend = NULL;
        errno = 0;
        long long vll = strtoll(tok, &pend, 10);
        if (errno == ERANGE || !pend || *pend != '\0' || vll < INT64_MIN || vll > INT64_MAX) {
            char msg[640];
            snprintf(msg, sizeof(msg), "integer overflow for %s (%s): '%s'", sp->cli_flag, sp->key, tok);
            aim_param_write_err(err_buf, err_cap, msg);
            return AIM_ERR_RANGE;
        }
        int64_t val = (int64_t)vll;
        if (!aim_param_check_i64_bounds(sp, val)) {
            char msg[640];
            snprintf(msg, sizeof(msg),
                     "integer parameter %s (%s) = %lld out of physical bounds [%s%lld, %lld]",
                     sp->cli_flag, sp->key, (long long)val,
                     (sp->bound_flags & AIM_PARAM_ZERO_AUTO) ? "0 (auto) or " : "",
                     (long long)sp->min_i64, (long long)sp->max_i64);
            aim_param_write_err(err_buf, err_cap, msg);
            return AIM_ERR_RANGE;
        }
        ctx->params[idx].i64 = val;
        ctx->params[idx].is_set = 1u;
    } else if (sp->type == AIM_PARAM_REAL) {
        if ((tok[0] == '0' && (tok[1] == 'x' || tok[1] == 'X')) ||
            (tok_len >= 2u && (tok[0] == '+' || tok[0] == '-') && tok[1] == '0' &&
             (tok[2] == 'x' || tok[2] == 'X'))) {
            char msg[640];
            snprintf(msg, sizeof(msg), "expected decimal/scientific real number for %s (%s), got '%s'",
                     sp->cli_flag, sp->key, tok);
            aim_param_write_err(err_buf, err_cap, msg);
            return AIM_ERR_ARG;
        }
        char *pend = NULL;
        errno = 0;
        double val = 0.0;
        if ((sp->bound_flags & AIM_PARAM_OFF_ZERO) && (aim_param_eq_ci(tok, "off") || aim_param_eq_ci(tok, "none"))) {
            val = 0.0;
        } else {
            val = strtod(tok, &pend);
            if (!pend || *pend != '\0' || !isfinite(val)) {
                char msg[640];
                snprintf(msg, sizeof(msg), "expected finite real number%s for %s (%s), got '%s'",
                         (sp->bound_flags & AIM_PARAM_OFF_ZERO) ? " (or off)" : "", sp->cli_flag, sp->key, tok);
                aim_param_write_err(err_buf, err_cap, msg);
                return AIM_ERR_ARG;
            }
        }
        if (!aim_param_check_f64_bounds(sp, val)) {
            char msg[640];
            snprintf(msg, sizeof(msg),
                     "real parameter %s (%s) = %.15g out of physical bounds %s%s%.15g, %.15g%s",
                     sp->cli_flag, sp->key, val,
                     (sp->bound_flags & AIM_PARAM_ZERO_AUTO) ? "0 (auto) or " : "",
                     (sp->bound_flags & AIM_PARAM_MIN_OPEN) ? "(" : "[",
                     sp->min_f64, sp->max_f64,
                     (sp->bound_flags & AIM_PARAM_MAX_OPEN) ? ")" : "]");
            aim_param_write_err(err_buf, err_cap, msg);
            return AIM_ERR_RANGE;
        }
        ctx->params[idx].f64 = val;
        ctx->params[idx].is_set = 1u;
    } else if (sp->type == AIM_PARAM_BOOL) {
        int64_t bval = -1;
        if (aim_param_eq_ci(tok, "1") || aim_param_eq_ci(tok, "true") ||
            aim_param_eq_ci(tok, "on") || aim_param_eq_ci(tok, "yes")) {
            bval = 1;
        } else if (aim_param_eq_ci(tok, "0") || aim_param_eq_ci(tok, "false") ||
                   aim_param_eq_ci(tok, "off") || aim_param_eq_ci(tok, "no")) {
            bval = 0;
        } else {
            char msg[640];
            snprintf(msg, sizeof(msg), "expected boolean (on|off|true|false|1|0) for %s (%s), got '%s'",
                     sp->cli_flag, sp->key, tok);
            aim_param_write_err(err_buf, err_cap, msg);
            return AIM_ERR_ARG;
        }
        ctx->params[idx].i64 = bval;
        ctx->params[idx].is_set = 1u;
    } else if (sp->type == AIM_PARAM_ENUM) {
        int64_t eval = -1;
        if (!aim_param_match_enum(sp->enum_choices, tok, tok_len, &eval)) {
            char msg[640];
            snprintf(msg, sizeof(msg), "invalid choice '%s' for %s (%s); allowed: %s",
                     tok, sp->cli_flag, sp->key, sp->enum_choices);
            aim_param_write_err(err_buf, err_cap, msg);
            return AIM_ERR_ARG;
        }
        ctx->params[idx].i64 = eval;
        ctx->params[idx].is_set = 1u;
    } else {
        return AIM_ERR_UNSUPPORTED;
    }

    aim_param_sync_ctx_field(ctx, sp, &ctx->params[idx]);
    return AIM_OK;
}

int32_t aim_ctx_set_param_i64(aim_ctx *ctx, const char *key_or_flag, int64_t value)
{
    if (!ctx || !ctx->params || !key_or_flag) return AIM_ERR_ARG;
    int32_t idx = aim_param_find(key_or_flag);
    if (idx < 0 || idx >= ctx->n_params) return AIM_ERR_ARG;
    const aim_param_spec *sp = &aim_param_registry[idx];
    if (sp->type == AIM_PARAM_REAL) {
        double dv = (double)value;
        if (!aim_param_check_f64_bounds(sp, dv)) return AIM_ERR_RANGE;
        ctx->params[idx].f64 = dv;
        ctx->params[idx].is_set = 1u;
    } else {
        if (!aim_param_check_i64_bounds(sp, value)) return AIM_ERR_RANGE;
        ctx->params[idx].i64 = value;
        ctx->params[idx].is_set = 1u;
    }
    aim_param_sync_ctx_field(ctx, sp, &ctx->params[idx]);
    return AIM_OK;
}

int32_t aim_ctx_set_param_f64(aim_ctx *ctx, const char *key_or_flag, double value)
{
    if (!ctx || !ctx->params || !key_or_flag || !isfinite(value)) return AIM_ERR_ARG;
    int32_t idx = aim_param_find(key_or_flag);
    if (idx < 0 || idx >= ctx->n_params) return AIM_ERR_ARG;
    const aim_param_spec *sp = &aim_param_registry[idx];
    if (sp->type != AIM_PARAM_REAL) return AIM_ERR_ARG;
    if (!aim_param_check_f64_bounds(sp, value)) return AIM_ERR_RANGE;
    ctx->params[idx].f64 = value;
    ctx->params[idx].is_set = 1u;
    aim_param_sync_ctx_field(ctx, sp, &ctx->params[idx]);
    return AIM_OK;
}

int32_t aim_ctx_get_param_i64(const aim_ctx *ctx, const char *key_or_flag, int64_t *value_out)
{
    if (!value_out || !key_or_flag) return AIM_ERR_ARG;
    int32_t idx = aim_param_find(key_or_flag);
    if (idx < 0) return AIM_ERR_ARG;
    const aim_param_spec *sp = &aim_param_registry[idx];
    if (sp->type == AIM_PARAM_REAL) return AIM_ERR_ARG;
    *value_out = (ctx && ctx->params && idx < ctx->n_params) ? ctx->params[idx].i64 : sp->default_i64;
    return AIM_OK;
}

int32_t aim_ctx_get_param_f64(const aim_ctx *ctx, const char *key_or_flag, double *value_out)
{
    if (!value_out || !key_or_flag) return AIM_ERR_ARG;
    int32_t idx = aim_param_find(key_or_flag);
    if (idx < 0) return AIM_ERR_ARG;
    const aim_param_spec *sp = &aim_param_registry[idx];
    if (sp->type == AIM_PARAM_REAL) {
        *value_out = (ctx && ctx->params && idx < ctx->n_params) ? ctx->params[idx].f64 : sp->default_f64;
    } else {
        int64_t v = (ctx && ctx->params && idx < ctx->n_params) ? ctx->params[idx].i64 : sp->default_i64;
        *value_out = (double)v;
    }
    return AIM_OK;
}

int32_t aim_ctx_get_param_str(const aim_ctx *ctx, const char *key_or_flag, char *buf, int32_t buf_cap)
{
    if (!key_or_flag || !buf || buf_cap <= 0) return AIM_ERR_ARG;
    int32_t idx = aim_param_find(key_or_flag);
    if (idx < 0) return AIM_ERR_ARG;
    const aim_param_spec *sp = &aim_param_registry[idx];
    int64_t iv = (ctx && ctx->params && idx < ctx->n_params) ? ctx->params[idx].i64 : sp->default_i64;
    double  fv = (ctx && ctx->params && idx < ctx->n_params) ? ctx->params[idx].f64 : sp->default_f64;

    if (sp->type == AIM_PARAM_INT64) {
        snprintf(buf, (size_t)buf_cap, "%lld", (long long)iv);
        return AIM_OK;
    }
    if (sp->type == AIM_PARAM_REAL) {
        snprintf(buf, (size_t)buf_cap, "%.15g", fv);
        return AIM_OK;
    }
    if (sp->type == AIM_PARAM_BOOL) {
        snprintf(buf, (size_t)buf_cap, "%s", iv ? "on" : "off");
        return AIM_OK;
    }
    if (sp->type == AIM_PARAM_ENUM) {
        return aim_param_get_enum_token(sp->enum_choices, iv, buf, buf_cap) ? AIM_OK : AIM_ERR_RANGE;
    }
    return AIM_ERR_UNSUPPORTED;
}
