<!-- Copyright (C) 2026 Eric C. Brown -->
# Migrating a host bridge from aim 0.0.1 to aim 0.0.2

This note is for the author of a bridge that calls `libaim` or the hosted `aim.h` / `aim.c` pair (C, C++, or Fortran through
`ISO_C_BINDING`), or that reads and writes AIM-H5, AIM-WFX-3.0 and the CLI's text and JSON output. Hosts branch from the
`v0.0.2` tag, so every interface named here is frozen at that tag; later changes arrive in later releases.

Basis of the lists below: the difference of `include/` (and of the CLI, AIM-H5, WFX and JSON names) between the tag `v0.0.1`
and the commit `d431550`, the base of `release-0.0.2`. Branches merged after that commit and before the tag change headers
too; the final re-run of the commands in section 9 is part of the release (its result is recorded in the release notes).
CONVENTIONS.md, section 9, ledger item 12, is the normative table of the IQA to BIE renames; sections 2.3, 3 and 6 of this note
repeat it, so that one document is enough for a migration.

## 1. Version macros and the runtime version (new)

`include/aim/export.h` (and `hosted/aim.h`) define, as plain literals usable in `#if`, `static_assert` and `_Static_assert`:

| Macro | Meaning |
| --- | --- |
| `AIM_VERSION_MAJOR`, `AIM_VERSION_MINOR`, `AIM_VERSION_PATCH` | the release; 0.0.2 is the core release |
| `AIM_VERSION_TWEAK` | 0 for a release, `n` for a patch release `0.0.2.n` |
| `AIM_VERSION_NUMBER` | `1000000 * MAJOR + 10000 * MINOR + 100 * PATCH + TWEAK`, each part below 100: 0.0.2 is 200, 0.0.2.1 is 201 |
| `AIM_VERSION_ENCODE(ma, mi, pa, tw)` | the same encoding of four parts |
| `AIM_VERSION_AT_LEAST(ma, mi, pa)` | 1 when the header is of release `ma.mi.pa` or later |
| `AIM_VERSION_STRING` | `"0.0.2"`, or `"0.0.2.1"` when `AIM_VERSION_TWEAK` is not 0 |

```c
#include "aim.h"
#if !AIM_VERSION_AT_LEAST(0, 0, 2)
#  error "this bridge needs aim 0.0.2 or later"
#endif
_Static_assert(AIM_VERSION_NUMBER >= 200, "aim 0.0.2 or later");   /* C++17: static_assert */
/* a bridge linked to a shared libaim compares the header it was built with and the library it loaded */
if (aim_version() != AIM_VERSION_NUMBER) { /* refuse: header and library are different releases */ }
```

Runtime: `aim_version()` (the `AIM_VERSION_NUMBER` of the library), `aim_version_string()`, and the existing
`aim_version_major/minor/patch()` with the new `aim_version_tweak()`. `aim_version_string()` is the one formatter: `aim --version`,
the `engine_version` of the run summary and of `/aim`, the container JSON, the MCP and HTTP replies and the manual print it, so a
patch release `0.0.2.n` shows four parts everywhere and a release three (0.0.1 printed `%d.%d.%d` at each of these places). The version of `project(aim VERSION ...)` in
`CMakeLists.txt`, of the header and of the `aim.conventions.v1` block of CONVENTIONS.md is one version; CMake refuses to
configure when they differ. The shared library keeps `SOVERSION` equal to the major version, so 0.0.1 and 0.0.2 share
`libaim.so.0` while their ABIs differ (section 2 and 3): check `aim_version()` before trusting a library found on the path.

## 2. Functions whose arguments changed

None of these compiles against 0.0.2 with the 0.0.1 argument list in C or C++. A Fortran `interface` block or an `ISO_C_BINDING`
declaration is not checked by any compiler: update it, or the call passes the remaining arguments in the wrong places.

### 2.1 Fixed-quadrature arguments are gone

The angular and radial rules are adaptive; their budget is the tolerance and the parameters of `aim params --domain quad`
(`quad.tol`, `quad.max_radial_panels`, `quad.max_lebedev`; `aim_ctx_set_param_*`, section 7), not a mesh the caller picks. In 0.0.1 the
BK-flow entry points ignored the removed arguments and `n_rad` was validated and unused; the ray integrators used
`n_theta` and `n_phi` for the first mesh only. The tolerance governs the result now; a mesh cannot be selected.

| Function | Removed arguments (0.0.1 count -> 0.0.2 count) |
| --- | --- |
| `aim_integrate_basins`, `_flat`, `_zero_ode`, `_zero_ode_flat` | `n_theta, n_phi, n_rad` (9 -> 6, 8 -> 5, 8 -> 5, 8 -> 5) |
| `aim_integrate_basins_sym` | `n_theta, n_phi, n_rad` (12 -> 9) |
| `aim_integrate_basins_tol` | `n_theta, n_phi` (9 -> 7) |
| `aim_integrate_atom_adaptive`, `_flat` | `n_theta, n_phi` (11 -> 9) |
| `aim_integrate_attractor_basin`, `_flat`, `_ray`, `_ray_flat` | `n_theta, n_phi` (11 -> 9) |
| `aim_integrate_density_basins`, `_flat`, `_ray` | `n_theta, n_phi` (11 -> 9) |
| `aim_crystal_integrate_cell_flat` | `n_theta, n_phi, n_rad` (8 -> 5) |
| `aim_crystal_verify_ws_zero_flux` | `n_grid_per_face` (3 -> 2) |
| `aim_compute_aom_localization` | `radial_n, lebedev_n` (10 -> 8) |
| `aim_compute_aromaticity` | `radial_n, lebedev_n` (7 -> 5) |
| `aim_eval_magnetic_response` | `radial_n, lebedev_n` (7 -> 5) |
| `aim_eval_state_interaction` | `radial_n, lebedev_n` (9 -> 7) |

### 2.2 Finite-difference field steps are gone

Response and closure quantities are analytic perturbation theory at zero field; there is no step to choose.

| Function | Removed argument |
| --- | --- |
| `aim_eval_stark_closure` | `field_step_au` (10 -> 9) |
| `aim_eval_h2p_hd_series` | `field_step_au` (7 -> 6) |

### 2.3 IQA to BIE, as an argument name or an enumeration

The type and meaning are unchanged; the argument is a flag (0 or 1) for the basin integrators and an `AIM_H5_BIE_*` mode for the
AIM-H5 drivers. Source that passes the value by position still compiles; source that names the enumerators or struct fields does not.

| Function | 0.0.1 argument | 0.0.2 argument |
| --- | --- | --- |
| `aim_integrate_basins`, `_flat`, `_sym`, `_tol`, `_zero_ode`, `_zero_ode_flat`, `aim_integrate_atom_adaptive`, `_flat`, `aim_ray_basin_integrals` | `compute_iqa` | `compute_bie` |
| `aim_h5_run_project`, `aim_h5_run_all_molecules`, `aim_qc_compute_from_seed_wfx` | `compute_iqa` | `compute_bie` |
| `aim_h5_write_basins` | `has_iqa` | `has_bie` |
| `aim_h5_read_basins` | `has_iqa_out` | `has_bie_out` |
| `aim_eval_maxwell_fields_batch` | `u_iqa_A_out` | `u_bie_A_out` |
| `aim_trace_bond_path` | `step_bohr` | `max_step_bohr` (the path is traced with an adaptive step; this is its upper bound) |

## 3. Renamed or removed symbols, fields and enumerators

Every identifier of the 0.0.1 public headers that contained `iqa`, `IQA` or `Iqa` has the same name with `bie` / `BIE`. The
single exception is the literature method, which keeps its name: `AIM_LEGACY_WALL_OVIEDO_IQA`, `--legacy oviedo-iqa`.

| 0.0.1 | 0.0.2 |
| --- | --- |
| `aim_wfx_4c_iqa` | `aim_wfx_4c_bie` |
| `aim_h5_write_iqa`, `aim_h5_read_iqa_matrix` | `aim_h5_write_bie`, `aim_h5_read_bie_matrix` |
| types `aim_4c_iqa_options`, `aim_4c_atom_iqa`, `aim_4c_iqa_report`, `aim_h5_iqa_data` | `aim_4c_bie_options`, `aim_4c_atom_bie`, `aim_4c_bie_report`, `aim_h5_bie_data` |
| enumerators `AIM_4C_IQA_COULOMB`, `_GAUNT`, `_BREIT`, `_AOM` (`enum aim_4c_iqa_flags`) | `AIM_4C_BIE_COULOMB`, `_GAUNT`, `_BREIT`, `_AOM` |
| enumerators `AIM_H5_IQA_OFF`, `_ON`, `_AUTO` (`enum aim_h5_iqa_mode`) | `AIM_H5_BIE_OFF`, `_ON`, `_AUTO` |
| `aim_atom_result.V_IQA`, `.E_IQA` | `.V_BIE`, `.E_BIE` (same slots; `reserved_energy` keeps its slot) |
| `aim_h5_project_options.compute_iqa` | `.compute_bie` |
| `aim_h2p_lchem_result.E_IQA_atom1`, `.E_IQA_atom2`; `aim_h2p_lchem_diag.E_IQA_residual` | `.E_BIE_atom1`, `.E_BIE_atom2`; `.E_BIE_residual` |
| `aim_legacy_bader_reconcile.E_iqa_canonical`, `aim_legacy_oviedo_reconcile.E_iqa_canonical` | `.E_bie_canonical` |

A bundle older than the 0.0.1 tag that still has `E_virial` in `aim_atom_result` has had `reserved_energy` in that slot since
0.0.1: nothing is stored there.

## 4. Structures and macros that changed layout or value

Recompile everything that includes the headers; a structure is not binary compatible across these changes.

| Item | 0.0.1 | 0.0.2 |
| --- | --- | --- |
| `aim_ring_aromaticity` | `member_atoms[AIM_MAX_RING_MEMBERS]` and the five `per_atom_*` arrays are fixed arrays | `int32_t member_cap` and owned pointers `member_atoms`, `per_atom_E_xc_12`, `per_atom_E_xc_trans`, `per_atom_eta_eq`, `per_atom_E_arom`, `per_atom_weight`; free the rings with the new `aim_ring_aromaticity_free(n_rings, rings)` |
| `AIM_MAX_RING_MEMBERS` | 12 | 256 (`AIM_DEFAULT_MAX_RING_MEMBERS` is the old 12); `MCI` is NaN above 20 members |
| `aim_fci_result` | `energies_ha[AIM_FCI_MAX_ROOTS]`, `root_wfn[AIM_FCI_MAX_ROOTS]` | `int32_t roots_cap`, owned `double *energies_ha`, `aim_wfn **root_wfn`; release with `aim_fci_result_free` |
| `AIM_FCI_MAX_ROOTS` | 16 | 1024 |
| `aim_stark_closure_report` | had `field_step_au`, `E_par_plus_ha`, `E_par_minus_ha`, `E_perp_plus_ha`, `E_perp_minus_ha` | these five are removed |
| `aim_h2p_series_report` | had `field_step_au` | removed |
| `aim_scene` | | appended `int32_t eval_mode` (`enum aim_df_mode`) |
| `aim_h5_project_options` | | appended `double density_cutoff`, `double population_tolerance` (`<= 0` selects the mode default); zero them in a struct you do not memset |
| `aim_energy_breakdown` | | appended `double e_external_charge_self` and `int32_t n_external_charges`: the repulsion among external point charges, which `e_Vnn` and `e_total` no longer contain (section 5) |
| `aim_4c_atom_bie`, `aim_4c_bie_report` | | fields appended for the native host operator (`V_ee_native`, `V_ss_model_half`, `E_native`, `native_status`, `native_terms` ...); a caller that zeroes the structure with `memset` is unaffected |
| `AIM_MAX_ANGULAR_MOMENTUM` | 6 | 16 (shells and primitives to `l = 16` in memory, AIM-WFX-3.0 and AIM-H5; classic and wide `.wfn` stay at Keith types 1..84) |
| `AIM_AO_JET_MAX_ORDER` | 6 | 64 (`AIM_AO_JET_STACK_ORDER` is the old 6, the order evaluated on the stack) |
| `aim_wfn_create_*` angular-momentum rule | an occupied orbital limited to `l <= 6`, primitives of 7 and 8 allowed on unoccupied ones | any `l <= 16` anywhere; a total above `AIM_MAX_ANGULAR_MOMENTUM` is `AIM_ERR_UNSUPPORTED` |
| `include/aim.h` | | also includes `aim/params.h` and `aim/constants.h` |
| `aim_atom_result`, `aim_4c_atom_bie` | | appended `int32_t host_basin` (K3): 0 for a basin; `h > 0` for a nucleus that has no attractor of its own and lies in the basin of row `h - 1`; `h < 0` for a nucleus that no basin could be shown to contain. A row with `host_basin != 0` is not a basin: it has no population and no energy of its own, and a sum over basins skips it |
| `aim_stark_closure_report` | | also appended `N_outer`, `dN_outer_dFz`, `alpha_par_outer` and `u_zero_surface`: the electrons beyond the zero surfaces of a one-electron density, which the closure adds and no atom receives |
| `AIM_C_AU`, `AIM_LAMBDA_COMPTON_AU` | `137.035999084` (CODATA 2018) and its inverse | `137.035999177` (CODATA 2022) and its inverse, defined with every other constant in the new `aim/constants.h`: the speed of light that aim uses for a state that declares none (a state that declares `c` in `<Relativistic Hamiltonian>`, `<Speed of Light au>` or `/system/c_au` keeps it; `aim_wfn_speed_of_light` reads the value in use) |
| `aim_ion_constants_preset` | `AIM_ION_CONSTANTS_CODATA2018`, `AIM_ION_CONSTANTS_CODATA2014` | appended `AIM_ION_CONSTANTS_CODATA2022`, which `--codata 2022` selects; the default of the H2+ and HD+ benchmark (`aim_ion_precision_config_default`) stays `AIM_ION_CONSTANTS_CODATA2018`, the set of its published references, because no reference frequency exists for 2022 and the `nu01_*_ref_*` fields are NaN under it |

## 5. Behaviour that changed with the same signature

| Topic | 0.0.2 |
| --- | --- |
| Symmetry | `AIM_SYM_MAXIMAL` projects: `aim_integrate_basins_sym` integrates certified symmetry-unique orbit representatives only, and writes the partner rows only when `unfold_full_orbit != 0`; `AIM_SYM_C1` integrates every atom. `n_unique_computed_out` is the number integrated. Pass `unfold_full_orbit = 1` unless you want representatives only. `aim_integrate_basins_sym_tol` is the same call with explicit tolerances and per-basin reports. |
| Convergence | `aim_integrate_basins*` return `AIM_ERR_CONVERGE` (-6) with every output written when a basin is unconverged; `aim_integrate_density_basins*` write raw results on -6 too. Treat -6 as "result present, not certified", not as failure; the per-basin `aim_basin_report.converged` says which. |
| BIE availability | A handle whose pair density is unavailable (a Kohn-Sham determinant, a model without pair data) returns `AIM_ERR_UNSUPPORTED` (-8) for every BIE request; `AIM_H5_BIE_AUTO` then records `has_bie = 0` and continues. |
| Density-fitting mode | A fresh context evaluates exactly (`AIM_DF_MODE_EXACT`); `aim_ctx_set_df_mode` selects `AIM_DF_MODE_POLISH` or the non-research `AIM_DF_MODE_ONLY` (`eval_mode` `df_only`, `research_grade = 0`). |
| Runtime parameters | All tolerances and caps are in one registry (`aim/params.h`: `aim_param_count/find/get_spec`, `aim_ctx_set_param_f64/i64/str`, `aim_ctx_get_param_*`, `aim_ctx_param_is_set`, `aim_ctx_reset_params`); the CLI lists it with `aim params`. |
| Floating point | The public header (and so the hosted `aim.h` and `aim.c`) stops the compile with `#error` under `-ffast-math`, `-Ofast`, `-ffinite-math-only` and `/fp:fast`, and under icx unless it is told `/fp:precise` (Windows) or `-fp-model=precise` (Linux), because its default model is fast; a bridge that was built with any of them must be rebuilt without, and with icx with the flag. The CMake build also rejects `-funsafe-math-optimizations`, `-fp-model=fast` and the other fast-math options in its flags, and an executable linked with `-ffast-math` sets flush-to-zero for the whole process. The sources set no-contraction pragmas themselves (clang, icx, GCC). See HOST_SYNC_SPEC.md, "Floating-point requirement". |
| Centres | The role of a centre follows from its charge and the functions centred on it: charge zero is a ghost, a charge with no function (no basis function, no `<EDF>` primitive) is an external point charge, any other charged centre is a nucleus (`aim_wfn_center_role`). `e_Vnn`, the four-component nuclear term and the basin energies leave out the repulsion among external point charges, as the host's Hamiltonian does (DIRAC, PySCF QM/MM, Gaussian), and report it apart as `external_charge_self_energy`. CONVENTIONS.md 4.11.6. |
| Nuclear charge model | A handle that declares Gaussian nuclei (`<Nuclear Charge Distribution>` `GAUSSIAN` with `<Nuclear Gaussian Exponents>`) evaluates the nuclear attraction, the molecular energy and the regional nuclear field with them in a one-component file too; 0.0.1 used point charges there and read the model only for four-component states. `aim_ints_create_with_provider` refuses such a handle with `AIM_ERR_UNSUPPORTED`. CONVENTIONS.md 4.11.5. |
| `aim_recompute_total_energy` | Without a pair density (a Kohn-Sham state) it still returns `AIM_ERR_UNSUPPORTED`, but now fills `e_kinetic`, `e_Vnuc`, `e_1e`, `e_Vnn` and the external-charge energy and leaves the pair terms and the total NaN; with an effective-core density, a magnetic field or vector potential, or no density matrix it fills `e_Vnn` only. A caller that reads `out` after a failure must test for NaN. |
| Host energy manifest | A manifest that violates a rule is refused whole with `AIM_ERR_PARSE`, never silently dropped, and `aim_last_error_detail()` names the line (CONVENTIONS.md 4.11.1). |
| Multicomponent states | `aim verify` compares no energy of a state with quantum species against the host total: the audit says `native_terms_reason=multicomponent_operator_not_consumed` with `status=partial`, and `--qc-energy` is `unresolved` with no residual (CONVENTIONS.md 4.11.7). |
| Two-component Kramers files | `aim convert` and `aim_wfx_to_h5` read a file with a `<Quaternion Kramers Spinor Basis>` but no small component (Dalton `2C-BP1E`, X2C) as its scalar projection, as the loaders do, and write the scalar layout (`/system/is_four_component = 0`). 0.0.1 sent every file with that tag to the four-component writer, which refused it with `AIM_ERR_PARSE` (CONVENTIONS.md 4.11.10). |
| Density-grid routes | The periodic cell (`/periodic/rho_grid`) and the isolated box (`/fields/uniform_grid`) are experimental (blockers B18, B19). A run writes `/aim/route`, prints a `ROUTE` line and a `NOTICE [EXPERIMENTAL ROUTE]`, adds `grid_route` to its JSON, and `aim verify --audit` ends `reason=experimental_grid_route` with `status=partial`, never `passed`; the periodic cell returns `AIM_ERR_CONVERGE`. HOST_SYNC_SPEC.md, "Experimental density-grid routes". |
| Basins and nuclei (K3) | A basin holds exactly one attractor and a nucleus belongs to the basin that contains it. A nucleus whose density has no maximum of its own lies inside the basin of another attractor, which is then a multi-nuclear basin (`aim_h5_read_multinuclear_basins`, the `MULTINUCLEAR` line of the CLI, `/aim/basins/host_basin`); a nucleus on a zero-flux surface is reported and not assigned. `aim verify --audit` fails (`empty_basin_energy=`) when a basin without population carries energy. |
| A density with no isolated attractor | `aim run` refuses it: the library returns `AIM_ERR_UNSUPPORTED` after writing the critical-point graph, `/aim/status` is `refused` with a code and a reason (`aim_h5_read_project_refusal`), the CLI prints `REFUSED [code]: reason`, the summary's `status` is `refused`, and the exit status is 2. No basin table is written; its absence is not a molecule of N = 0. |
| One-electron states | The pair density of a one-electron state is unavailable when the file declares a functional other than Hartree-Fock, a pseudopotential, an ECP or the host's own statement (`aim_wfn_pair_density_unavailable`): basin interaction energies are refused or skipped and the audit is `partial` with `pair_density_reason=` (CONVENTIONS.md 4.11.11). 0.0.1 gave such a state basin energies and an audit that passed. |
| `.xyz` units | A unit is stated by a whole token (`bohr`, `bohrs`, `a.u.`, `units=au`, `units=bohr`, ...); letters inside a word state nothing (0.0.1 read "bohrium" as bohr and shrank the molecule by 1.89); a line that names both units, or two lines that name different ones, are refused with `AIM_ERR_PARSE` and `aim_last_error_detail()` names the line. |
| Built-in basis | `aim_wfn_from_geometry`, `aim_wfn_from_geometry_field`, `aim compute --driver internal` and an `.xyz` input use a built-in compact basis. 0.0.2 says what it is: a code-test basis, for partitioning a density and exercising the code, not for energies, states or response properties. Its integrals are exact (checked against PySCF), but the basis is poor, and the lowest RHF state in it is not the chemical one: HF and OH- are symmetry-broken sigma^8 pi^2 determinants 0.79 and 1.09 Ha below the closed-shell 1 pi^4 state, HCO+ breaks its cylindrical symmetry too, total energies are about 5 Ha above 6-31G*, and the negative magnetic rotation curvatures of HF and CO in Part II of the Keith-Bader example are those states. The recipe for Z = 3 to 10 is that of 0.0.1; Na and heavier have their own since 0.0.2 (0.0.1 used the Z = 3 to 10 recipe for them). Use a host-computed wavefunction for chemistry (CONVENTIONS.md, Section 5, item 3, Molecular Auto Mode). |
| Symmetry state | A run certifies its symmetry once and records the group, the tolerances (with where the state tolerance came from) and the residual of every operation in `/aim/symmetry`. New options and registry keys: `--symmetry` with `auto`, `report` or `off` (`sym.mode`; `--c1` is its alias for `off`, and is refused together with another mode), `--sym-site-tol` (`sym.site_tol`) and `--bie-sector-fold` (`basin.bie_sector_fold`); `sym.state_tol` when unset follows the SCF convergence that the state declares (CONVENTIONS.md 4.11.9, Principle 1). |
| Derivatives | Spatial jets of the basis functions and of the density go to order 64 (`jet.max_order`); no routine takes a finite-difference step. |
| Native host operator | A four-component file that carries the host operator record is partitioned with the operator the host solved (`aim_4c_bie_report.native_*`); see CONVENTIONS.md 4.4 and HOST_SYNC_SPEC.md. |

## 6. Files, tags and text output

Writers emit only the new names. Readers accept the old AIM-H5 paths, WFX tags and basin JSON keys, so an archive written by 0.0.1
still loads; a program that parses the new output must use the new names.

| Where | 0.0.1 | 0.0.2 |
| --- | --- | --- |
| CLI flags | `--iqa off\|on\|auto`, `--no-iqa`, `--iqa-curvature` | `--bie off\|on\|auto`, `--no-bie`, `--bie-curvature`; the old flags are refused by every subcommand with exit status 2 and the message "use --bie" |
| `aim bundle` positional argument | `<iqa_0_1_2>` | `<bie_0_1_2>` (same values) |
| parameter | `basin.iqa_mode` | `basin.bie_mode` |
| AIM-H5 | `/aim/iqa`, `/aim/basins/E_IQA`, `/aim/basins/V_IQA`, `has_iqa` | `/aim/bie`, `/aim/basins/E_BIE`, `/aim/basins/V_BIE`, `has_bie` |
| WFX | `<AIM IQA>`, `<AIM IQA e_intra>` ... `<AIM IQA 4c Report>` | `<AIM BIE>`, `<AIM BIE e_intra>` ... `<AIM BIE 4c Report>` |
| default output of `aim run` | `<stem>.h5` (`<stem>.aimh5` only when a host `<stem>.h5` existed, or with `--aimh5`); `--h5` selected `.h5` | `<stem>.aimh5` always, also with a bare `--h5` or `--h5 <stem>`; a path typed with `.h5` or `.aimh5` is kept as typed. `aim run <stem>.h5` (an AIM container) now leaves it alone and writes `<stem>.aimh5`; `aim run <stem>.aimh5` updates it in place |
| `aim run --json` | `iqa_requested`, `has_iqa`, `sum_E_IQA` | `bie_requested`, `has_bie`, `sum_E_BIE` |
| `aim run` summary line (`MOL`) | `has_iqa=<0\|1> ... E_IQA=<hartree>` | `has_bie=<0\|1> ... E_BIE=<hartree>` |
| source files and tests | `src/aim_wfx_4c_iqa.c`, `examples/example_h2_iqa.c`, `c_example_h2_iqa`; `example_bader_keith_revisited`; `test_bader_keith_oviedo_corpus` | `aim_wfx_4c_bie.c`, `example_h2_bie.c`, `c_example_h2_bie`; `example_keith_bader_revisited`; `test_keith_bader_oviedo_corpus` |

| `aim.result.v1` array storage (`schemas/aim-result-v1.schema.json`) | `storage.file` matched `^[A-Za-z0-9_.-]+\.h5$`, `storage.dataset` matched `^/arrays/<name>$` | `<name>.aimh5` and `/aim/arrays/<name>`, as CONVENTIONS.md 4.8 and HOST_SYNC_SPEC.md say; the old spelling is not accepted |

The schema row: the 0.0.1 schema disagreed with the specification (a sibling `.h5`, which invariant 6 forbids for an AIM-H5 file, and a
group `/arrays/` that `/aim` does not have), and no file of aim used it, because aim 0.0.1 (and 0.0.2) writes no envelope: the sources have no
`result_v1` writer and a run records `has_result_v1 = 0`. Envelopes that hosts assemble carry their arrays inline (`data`), which both schemas
accept; the two real envelopes of the LSDalton qualification (water, B3LYP, file and direct route) validate against the 0.0.2 schema with a Draft
2020-12 validator (jsonschema 4.26), the same envelope with an array in `<name>.aimh5` and `/aim/arrays/<name>` validates, and the 0.0.1
spelling is rejected. An envelope that a tool wrote with `storage` in the 0.0.1 spelling has to be rewritten; `c_result_schema` keeps the schema and
the specification together.

Exit statuses, the library status codes, the `aim verify --audit` verdicts (`passed`, `partial`, `failed`) and the documents that the
CLI writes are specified in HOST_SYNC_SPEC.md, section "The CLI and result contract".

### 6.1 Inputs that are now refused

A reader that took an input it could not read as written, and went on with another one, now stops and says so. Nothing is written when
one of these is refused. The list is that of the input review of 0.0.2 (B38 to B40).

| Input | 0.0.1 and before | 0.0.2 | Blocker |
| --- | --- | --- | --- |
| `aim bundle <out> <title> <id> <in.wfx> <bie> <ints> ...` with a BIE argument that is not `off`, `on`, `auto`, `0`, `1` or `2`, or an integrals argument that is not an integer from 0 to 2 | read with `atoi`: `banana` ran as 0, `3` and `-1` went on to the run | usage error, exit status 2, naming the molecule and the argument; every molecule is read before the bundle file is created, so a typo in the last one leaves no bundle | B38 |
| `/geometry/atomic_numbers` of an AIM-H5 file that is not finite, is not an integer to 1e-6, or is above 118 in magnitude (a negative number is a point charge with no basis functions, as DIRAC writes it for its embedding points; through `aim_h5_to_wfx`, `aim_wfn_load_file` of an `.aimh5`, and the four-component project loaders) | cast to `int` whatever it held (`NaN` gave -2147483648, 2.5 gave 3) | `AIM_ERR_PARSE`, nothing written. The converters from a WFX with no `<Atomic Numbers>` now record the nearest integer when it is at most 118 in magnitude and 0 otherwise (a point charge of -0.8 is -1 as before): a container written earlier with such a number is refused on reading, convert the WFX again | B39 |
| a classic or wide `.wfn` whose lines disagree with its counts: a repeated or missing line in the header, `CENTRE ASSIGNMENTS`, `TYPE ASSIGNMENTS` or `EXPONENTS`, an atom line without its `(CENTRE k)`, a value after the last one of a section | the reader skipped lines of another kind, a repeated line shifted what followed, and the file loaded as another molecule with `AIM_OK` | `AIM_ERR_PARSE`; the first offending line is kept for `aim_last_error_detail` | B40 |
| an `<AIM RDM Axis Dimension>` whose extents, or their running product, exceed what the tensor block can hold | `AIM_ERR_PARSE` or `AIM_ERR_NOMEM`, after sizing a buffer from the product (16 GiB for a block of a few hundred bytes) | `AIM_ERR_RANGE`, before anything is allocated | B40 |
| a classic `.wfn` atom line without `CHARGE = q`, or with no number after the `=` | the reader gave the atom the charge 1.0 (no `=`) or 0.0, a ghost centre (no number), and the file loaded as another molecule with `AIM_OK` | `AIM_ERR_PARSE`; a written charge of 0.0 is a ghost centre and still loads, `CHARGE=q` without spaces is the same file, and the free-form atom line of the Wide-WFN is not changed | B40 |
| an `<AIM RDM Basis Map>` whose counts (`<AIM RDM Parent Function Count>` times `<AIM RDM Function Count>`) exceed what the block can hold | `AIM_ERR_NOMEM` or `AIM_ERR_PARSE`, after sizing a buffer from the product (16 GiB for a block of a few hundred bytes) | `AIM_ERR_RANGE`, before anything is allocated; counts that do not fit in 64 bits are refused as before | B40b |

None of the 3,095 `.wfn` files, 477 RDM exports (450 load and 27 are refused, both before and after) and 15,367 WFX files found on the development machine changed status.

## 7. New in 0.0.2 (nothing to migrate; listed so that a bridge can use it)

- Runtime parameter registry and `aim params` (`aim/params.h`).
- Gaussian density-fitting accelerator: `aim_gaussian_df_*`, `aim_ctx_set_df_options`, `aim_h5_write_gaussian_df`, `aim_h5_load_gaussian_df`, `aim_gaussian_df_as_source`.
- Native host operator and energy manifest: `aim_4c_mol_ref_energy_native`, `aim_4c_mol_ref_native_terms`, `aim_h5_read_4c_native`, `aim_h5_read_native_energy_terms`, `aim_wfx_4c_bie`.
- BIE for a non-nuclear attractor: `aim_integrate_attractor_basin_bie`, `aim_integrate_density_basins_bie`; symmetry-aware `aim_integrate_basins_sym_tol`.
- AIM-H5 reads and writes: `aim_h5_write_bie`, `aim_h5_read_bie_matrix`, `aim_h5_read_eval_mode`, `aim_h5_read_project_tolerances`, uniform-grid fields (`aim_h5_write_uniform_grid`, `aim_h5_uniform_grid_info`, `aim_h5_eval_uniform_grid_density`).
- Spin-pure GASSCF and response: `aim_wfn_run_gasscf`, `aim_wfn_gasscf_from_geometry`, `aim_wfn_set_spin_1rdm`, `aim_wfn_get_spin_1rdm`, `aim_eval_electric_response`, `aim_eval_epr_hyperfine`, `aim_eval_4c_epr_hyperfine`, `aim_eval_nmr_j_coupling`, `aim_eval_nmr_abx_molecule`, `aim_solve_nmr_spin_spectrum`, `aim_nuclear_isotope_lookup`.
- Literature corpus: `aim_corpus_count/get/find/build_wfn/evaluate_entry`, `aim_corpus_eval_ch2_transferability`; `aim_legacy_reconcile_keith_polarizability`.
- Precision ions: `aim_eval_ion_precision_benchmark`, `aim_ion_precision_config_default`.
- Basins, refusals and one-electron states: `aim_h5_read_multinuclear_basins` with `aim_multinuclear_basin` and `AIM_MULTINUCLEAR_MAX_NUCLEI`, `aim_h5_read_project_refusal`, `aim_wfn_pair_density_unavailable`.
- Constants: `aim/constants.h` (`AIM_CODATA_EDITION`, the SI defining constants, the atomic units, the masses, g-factors and conversions: the one definition of every constant) and `aim_wfn_speed_of_light`.
- Run records: `aim_h5_read_grid_route` with `aim_h5_grid_route` (`/aim/route`, section 5), `aim_h5_read_symmetry` with `aim_h5_symmetry_report` and `aim_h5_read_symmetry_ops` with `aim_h5_symmetry_op` (`/aim/symmetry`), `aim_h5_read_species_count`.
- Failure detail: `aim_last_error_detail()` (`export.h`), a thread-local sentence that names what a parser or converter refused; the CLI prints it under its `ERROR` line.
- Host energy manifest and audit: `aim_h5_read_native_energy_terms` (any number of terms, names of any length; release with `aim_native_energy_terms_free`), `aim_h5_audit_native_terms` with `aim_native_terms_audit` and `AIM_NATIVE_TERMS_PASSED/FAILED/UNRESOLVED`, `aim_hamiltonian_one_electron_evaluated`, `aim_wfn_get_hamiltonian`, `aim_wfn_one_electron_operator_evaluated`, and the `status=passed|partial|failed` verdict of `aim verify --audit` (HOST_SYNC_SPEC.md, "The CLI and result contract").
- Declared approximations: `aim_h5_read_two_electron_approximation`, `aim_two_electron_approximation`, `AIM_TWO_ELECTRON_APPROX_MAX` (CONVENTIONS.md 4.11.4).
- Centres and nuclear model: `aim_wfn_center_role` with `AIM_CENTER_NUCLEUS`, `AIM_CENTER_GHOST`, `AIM_CENTER_EXTERNAL_CHARGE`; `aim_wfn_external_charge_self_energy`, `aim_wfx_4c_density_external_charge_self_energy`, `aim_h5_read_external_charge_self_energy`; `aim_wfn_set_nuclear_gaussian_exponents` and `aim_wfn_get_nuclear_gaussian_exponents` (CONVENTIONS.md 4.11.5 and 4.11.6).
- Environment: `AIM_SCRATCH_DIR` names the directory in which `aim verify` imports a WFX or JSON input (HOST_SYNC_SPEC.md, "The CLI and result contract").
- Build switches: `AIM_DISABLE_POSIX` (new; no `<unistd.h>`, `<sys/stat.h>` or POSIX feature macros, and it implies the older `AIM_DISABLE_PTHREADS` and `AIM_DISABLE_DLOPEN`) and the CMake option `AIM_ISO_ONLY`, which builds and tests the library as strict ISO C17 (CONVENTIONS.md, Section 1.6).
- Version macros and runtime version (section 1).

A bridge written against a 0.0.2 development header, before the tag, has two edits: `aim_native_energy_terms` holds `char **names` and `double *values` (it had fixed arrays of 32 names of 32 characters), so it is released with `aim_native_energy_terms_free` after a successful read, and `AIM_NATIVE_ENERGY_TERMS_MAX` is gone.

## 8. Hosted bundle

`hosted/aim.h` and `hosted/aim.c` are generated from the same sources; both carry the version macros and the floating-point guard. A host vendors them with
`tools/vendor_hosted_aim.sh` (HOST_SYNC_SPEC.md, "Vendoring the hosted bundle"), which records their digests, the MIT license text and the aim version next
to them and refuses a stale bundle. A bundle that was vendored before 0.0.2 must be replaced as a whole: a header from one release and a source from another
do not link, and a copy that nobody can verify against a manifest is not a qualified copy.

## 9. Checking this note against the tree

```sh
git diff v0.0.1 v0.0.2 -- include/            # every signature, structure and macro
git grep -n -i 'iqa' v0.0.2 -- include src    # what remains is the literature method only
build/bin/aim --version                       # aim 0.0.2 (hdf5=1)
```

The release re-runs the first command after the last header-changing merge and corrects this note before it tags.
