# Repository Engineering Harness (`aim` 1.0.0)

## Using AIM (start here if you want to analyze a calculation)

The numbered sections below are rules for developing AIM. To use AIM, this section and the linked parts of the manual are enough.

1. **Get AIM.** Clone `https://github.com/ecbrown/aim.git` (`master` is the latest release). It needs CMake 3.20 or later, Ninja, a C17 compiler and the HDF5 development files.
   ```sh
   cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DAIM_ENABLE_HDF5=ON
   cmake --build build --target aim_cli aim_static aim_hosted_bundle --parallel
   cmake --install build --prefix "$HOME/.local"
   ```
2. **Get a wavefunction.** The shortest route is `pip install pyscf` and `pyscf.tools.molden.from_scf(mf, "molecule.molden")` on a converged calculation (reading Molden files needs AIM 1.2.0 or later; check `aim --version`). AIM also reads WFX and WFN files from other programs. The manual (`manual/index.adoc`, "Where to get the quantum chemistry programs") says where to get PySCF, ChronusQ, LSDalton, Dalton, DIRAC and MADNESS, and which repository and branch has AIM built in.
3. **Analyze it.**
   ```sh
   aim run molecule.molden --h5 molecule.aimh5 --json molecule.json --bie off
   aim verify --audit molecule.aimh5
   aim scene molecule.aimh5 --format svg --out molecule.svg
   ```
4. **Know what the state allows.** Hartree–Fock, all electrons: graph, populations and, with `--declare-determinant hf --bie on`, interaction energies. Kohn–Sham from a Molden file: graph and populations only; never declare it as `hf`. Effective core potentials: refused. A refusal names its reason: report it, and do not work around it.

## 1. Scientific Scope, Canonical Specs, & Local Handoff State

`aim` implements proper Atoms in Molecules (AIM) and basin interaction energies (`BIE`; formerly called IQA, a name now reserved for the legacy Oviedo method) topology, adaptive zero-flux basin integration, natural-orbital/AOM analysis, punctured-Maxwell Coulomb/exchange-correlation/Gaunt/Breit energy decomposition, four-component relativistic and multicomponent (`MC-AIM`) field partitioning, and WFX-driven QC computation driving.

- **Authoritative technical contracts:** Read [CONVENTIONS.md](CONVENTIONS.md) (hard requirement; all exceptions must be recorded there), [HOST_SYNC_SPEC.md](HOST_SYNC_SPEC.md), and [QC_INTEGRATION_ROADMAP.md](QC_INTEGRATION_ROADMAP.md) before modifying public headers, signs, units, file formats, or QC bridges.
- **Canonical zero-flux boundary condition:** Field-variational regional stationarity on the density/four-current ($\nabla J^0 \cdot \mathbf{n} = 0$ on an instantaneous spatial slice and covariant dilation-flux vanishing on spacetime tubes). Core `aim` APIs refuse ill-posed partitioning and post-hoc residual rescaling; historical QTAIM / MC-QTAIM (`Keith–Bader`) and `Oviedo` IQA formulas live strictly behind walled-off literature-comparison APIs (`include/aim/legacy.h`, `AIM_ENABLE_LEGACY_LITERATURE`) paired with exact sum-closure reconciliation.
- **Local session handoff state:** Gitignored local handoff files under `upload/` (for example `upload/HANDOFF.md` and `upload/handoff_state.json`, when present) record active uncommitted work, QC campaign manifests, pinpointed solver diagnostics, and open verification steps (root `HANDOFF.md`, `STATE.md`, `NOTES.md`, and `PRIVATE.md` are forbidden by `c_conventions`); inspect them at session start and never stage them to git.
- **Official documentation & seed monograph:** [AIM primary site](https://ericcbrown.com/aim/), [GitHub Pages](https://ecbrown.github.io/aim/) and [GitLab Pages](https://ecbrown.gitlab.io/aim/), building upon [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) (`https://ericcbrown.com/QTAIM/`).

## 2. Engineering Harness & Zero-Attribution Policy

Automated engineering tools, independent reviewers, and verifiers operate cleanly through this repository harness (`AGENTS.md`, `CLAUDE.md`, and `.agents/skills/*/SKILL.md`).

- **Tool-neutral:** Workflows specify objective build, verification, and scientific requirements rather than vendor-specific UI mechanics.
- **Zero attribution in code, commits, and harness files:** Never add AI/model/tool attribution, generated-by notices, or `Co-authored-by:` trailers in commits, source files, headers, tests, or `AGENTS.md` (the manual's afterword describes how the work is done with AI).

## 3. Hard Repository & Scientific Reporting Invariants

1. **Out-of-source builds only:** Always build into `build/` or `build-*/` (never in-source). Keep the production `build/` tree of the main checkout untouched when active QC campaigns read from it until all `build-dev` checks pass and changes are committed.
2. **Pure ISO C17 implementation gate:** Committed project source uses **only** ISO C17 (`-std=c17 -Werror=vla -Werror`) in the library core, with one optional, removable system layer (OS threads, loading shared objects, POSIX.1-2008 calls) that CONVENTIONS.md Section 1.6 lists and `AIM_DISABLE_PTHREADS`, `AIM_DISABLE_DLOPEN` and `AIM_DISABLE_POSIX` remove (`-DAIM_ISO_ONLY=ON` builds and tests the library without it; the CLI, tests and examples use the system as they need), CMake, POSIX shell scripts (`*.sh`), and AsciiDoc/TeX/Lua/HTML/CSS documentation/site files. Python is permitted **solely** as an offline C-code generator in `tools/gen_*.py`; zero Wolfram Language (`.wl`, `.wls`, `.nb`) and zero non-codegen `.py` files may exist in tracked `aim` directories. External symbolic checks with `wolfram` (the Wolfram Language command) or read-only inspection of the QTAIM checkout (`$HOME/src/QTAIM`) happen ad-hoc outside the repository. Lean 4 is permitted **only** under `lean/` (maintainer, 2026-12-26): proofs of the exact identities behind the basin interaction energies, on Mathlib alone, with no `sorry`, added axiom or `native_decide`. The C build, the tests and the packages never need Lean.
3. **Hosted library parity:** `build/hosted/aim.h` and `build/hosted/aim.c` are generated by `tools/bundle_hosted_aim.cmake`; all public symbols declared in `include/aim/*.h` must link cleanly and compile warning-free in both modular (`aim`, `aim_static`) and hosted (`aim_hosted`, `aim_hosted_internal`) CTest targets.
4. **ILP64 default & explicit C-ABI width boundaries:** Default internal index/count width to `ILP64` for big-data workloads, falling back to `LP64` only when required by hosted embedding, with explicit range-checked conversions at every external system, HDF5, and BLAS/LAPACK interface.
5. **Generic naming (`aim`, never `qtaim` as an alias):** Keep all C symbols, suggested distro package names, CMake toggles, CLI commands, and config paths (`~/.config/<AIM_CLI_NAME>/config.toml`, default `~/.config/aim/config.toml`) free of `qtaim` (`QTAIM` refers solely to Bader's historical theory in manual prose). Support generic renaming via `-DAIM_CLI_NAME=<name>` / `-DAIM_LIB_NAME=<name>`.
6. **Non-colliding `.aimh5` container & CLI flags:** Standalone AIM HDF5 files use `.aimh5` (never colliding with host `.h5` files), accepted synonymously via `--h5`, `--aim_h5`, and `--aimh5` alongside `--wfx` (`.wfx`) and `--json` (`.json`), plus cartesian `(x, y, z[, t])` export on natural orbitals and IAS meshes for 3D/4D graphics consumers.
7. **External assets, QC branches, & clean `.gitignore`:** Mirror heavy assets under `AIM_EXTERNAL_STORE_DIR` (the local copy of `https://ftp.ericcbrown.com/pub/aim/`) bound by SHA-256 via `manual/aim_manual_gen.c`. Keep `build*/`, `upload/`, and private notes gitignored (and never leave root `HANDOFF.md`, `PRIVATE.md`, `NOTES.md`, or `STATE.md` in repo root); never write project scratch files to `/tmp`. External QC fixes in the host's own checkout (`<host-checkout>`) go on branch `aim` (using a separate `git worktree` directory for each experimental branch, for example `<host-checkout>-neo`, so active campaigns are untouched) and push to `ecbrown` forks (`github`, `gitlab`, `gitea`) for `AIM_QC_<PROG>` consumption.
8. **Git & Copyright discipline:** Carry `(C) 2026 Eric C. Brown` headers on authored files, commit with GPG signing (`git commit -S`), and never push this repository to a public remote unless explicitly instructed.
   - Keep `master` as the default AIM repository branch on Gitea, GitHub, and GitLab. For each authorized public release, fast-forward `master` to the signed release or a signed documentation-only descendant and verify that the default-branch README identifies the current release, links the rolling QC Zoo prominently, and matches on all three forges. Preserve signed release tags and keep development branches separate.
   - **Push to all** means publish the currently authorized scope to every maintained destination. An authorized public release includes synchronized publication of the exact signed release branch/tag and release records to Gitea, GitHub, and GitLab; their public default source branches and README; GitHub and GitLab Pages (`https://ecbrown.github.io/aim/` and `https://ecbrown.gitlab.io/aim/`); `https://ericcbrown.com/aim/`; the verified download mirror, asset manifests, latest links and manual; `gemini://gemini.ericcbrown.com/aim/`; `gopher://gopher.ericcbrown.com/1/aim/`; and the AIM release references on both QTAIM homepages (`https://ericcbrown.com/QTAIM/` and `https://ecbrown.github.io/QTAIM/`). Verify the exact forge revisions and release records, live versions, links, manifests and protocol responses before declaring publication complete. A website-only correction authorizes publication of the verified website assets across all three AIM websites and every affected mirror, guide, text-protocol landing page and QTAIM reference in the same publication pass. Verify that the corrected content or link resolves on each affected destination. Development sources and unrelated QTAIM research retain their own publication scope. Changes to each separately licensed QC host repository require independent verification and their own authorized publication scope.
9. **Mandatory 4-part multicomponent, relativistic, & spacetime reporting:** Every multicomponent (`MC-AIM`, `NEO-FCI`, joint 3-body ETO) and relativistic benchmark, CLI `--series` report, and manual analysis must explicitly report and distinguish:
   - (a) **3D Space vs. 4D Spacetime critical points:** `(n,b,r,c)` spatial signature vs. stationary `rank4 = 3` worldline ridge and driven/coherent `rank4 = 4, sig4 = -2` spacetime event;
   - (b) **Joint-manifold searches and mass-conormal zero-flux integrations** ($\sum_A N_A^{\mathrm{joint}} = 1$);
   - (c) **Classical comparator line** $\mathcal{C}_{\mathrm{cl}}(R_{\mathrm{cl}})$ slice observables against classical Born–Oppenheimer nuclei;
   - (d) **Explicit expectation-value definitions** (`full 3-body joint` $\langle\hat{O}\rangle_\Psi$ with Jensen inequality $\langle 1/R\rangle_\Psi > 1/\langle R\rangle_\Psi$, `comparator-line conditional`, `3D one-body marginal`, or `4D worldtube action`). Report the errors of all four rungs against the spectroscopic reference, including the increase at the first clamped step described in CONVENTIONS.md.
10. **QC host scope (v0.0.2 core release) & remote `RelWithDebInfo` matrix:** Release `v0.0.1` qualifies standalone AIM. Release `v0.0.2` is the core release with every QC bridge as a preview; host qualification comes after the core releases: ChronusQ first, then LSDalton, the other hosts later. Run cases in sequence and diagnose unexpected failures as they occur (`--stop-on-problem`). `DIRAC-NEO` and the four-code NEO comparison are separate research work. Run `RelWithDebInfo` experiments with detected host parallelism by default; use `AIM_TEST_THREAD_COUNT` and `AIM_TEST_BLAS_THREAD_COUNT` to tune AIM/OpenMP and BLAS pools independently, and `AIM_CTEST_JOBS` to cap CTest scheduling. Apple Clang remains the macOS default for `aim`. The four BSD KVM VMs (`aim_freebsd`, `aim_openbsd`, `aim_netbsd`, `aim_dragonflybsd`, `4` vCPUs / `8 GiB` RAM, addresses from `AIM_VM_<NAME>_IP`, see `tools/aim_bsd_vm.sh`) remain at `-j 1`.
11. **Certified symmetry, computed once:** a run certifies the group once on its state (`aim_sym_state`; `--symmetry auto|report|off`, `--c1` for off), every stage takes its group from that state, duplicate symmetry-equivalent computation is banned where an operation is certified, nothing is symmetrized silently, and every run reports the group, the rejected operations with their residuals, and the tolerance with its source (CONVENTIONS.md Principle 1). Use automatic symmetry for ordinary verification and timing. Reserve explicit C1 for small correctness-parity fixtures or focused diagnosis of a suspected symmetry defect. For costly expected-symmetric cases, verify the certified group or work reduction early where exposed and diagnose unexpected C1 before expensive computation.
12. **No radial integration outside the beta sphere; steepest ascent is the preferred integrator:** inside the beta sphere of a basin the integration is spherical polar (radius and angles about its centre), and it is used nowhere else. Outside it the preferred method is steepest ascent on adaptive boxes: a point climbs the partitioned field until it reaches a beta sphere, its value counts for that maximum and for no other, and a climb that fails is reported as unassigned. The Biegler–König natural flow is the cross check and second opinion, and gives the coordinates of a natural atom. Both report a converged result only with an error estimate, and a run whose state has a total energy checks the sum over the basins against it. This holds for the library, the CLI, the web tool, the examples and the tests. The routes that still break the rule are listed in CONVENTIONS.md under "Radial integration"; none is added.

## 4. Standard Build & Verification Commands

- **Configure (`RelWithDebInfo`, HDF5 + optional Notcurses + Manual):** Test AIM and BLAS budgets default to `min(8, detected CPUs)` and can be overridden at run time with `AIM_TEST_THREAD_COUNT` and `AIM_TEST_BLAS_THREAD_COUNT`. Each test's designated parallel pool owns its budget; the inactive or nested pools are serial. `tools/run_ctest.sh` defaults to one case at a time; set `AIM_CTEST_JOBS` explicitly for controlled parallel scheduling, with CMake-configured `PROCESSORS` reservations at least as large as the runtime pools. Larger runtime overrides work with sequential scheduling. Detected CPUs are those of the caller's affinity mask, which a desktop session may narrow (check `taskset -cp $$` and `lscpu`); on a hybrid CPU set `AIM_CTEST_CPUSET` (taskset list) so each run owns one homogeneous lane of performance or efficiency cores, and pin long campaigns the same way with `taskset -c`, since a pool that spans both kinds waits on its slowest workers and timed caps are only comparable on the same lane.
  ```bash
  cmake -S . -B build-dev -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DAIM_ENABLE_HDF5=ON -DAIM_ENABLE_MANUAL=ON
  ```
- **Build & Focused / Quick CTest Gates (`-j 8`):**
  ```bash
  cmake --build build-dev --parallel 8
  AIM_TEST_THREAD_COUNT=8 AIM_TEST_BLAS_THREAD_COUNT=8 AIM_CTEST_JOBS=1 tools/run_ctest.sh build-dev -R '^(c_conventions|c_lint|c_etags|c_header_cxx17(_hosted)?|c_test_threads(_blas|_(aim|blas)_leading_zero|_invalid_(aim|blas)_[a-z_]+)?)$' --output-on-failure
  AIM_TEST_THREAD_COUNT=8 AIM_TEST_BLAS_THREAD_COUNT=8 AIM_CTEST_JOBS=1 tools/run_ctest.sh build-dev -L '^quick$' --output-on-failure
  ```
- **Test labels:** every CTest case has exactly one of `quick` (normally at most 10 s), `slow` (above 10 s up to about 15 minutes), `long` (above about 15 minutes, on a quiet machine), or `experimental` (explicit `AIM_RUN_EXPERIMENTAL=1`). A hosted copy also carries `hosted`. Use matched symmetry-enabled timing receipts to refresh labels. `CMakeLists.txt` section 10 and `CONVENTIONS.md` Section 9 item 15 define the lists and policy.
- **Gitea verification:** the eight-core Linux runner uses one scheduled case, eight-worker AIM and BLAS budgets with a serial inactive pool, and the curated automatic short gate on pushes/PRs. Explicit manual selectors are medium (`quick`), slow, long, focused named test, experimental and sanitizer. Select individual costly FCI or symmetry diagnostics as needed. Keep experimental work independently opted in and the named cross-platform hosts out of ordinary Linux runs.
- **Skipped cases:** A case that cannot run part of itself (no HDF5, a fixture that is not there, one worker where two are compared) prints `SKIP: <reason>` and exits 77 (`tests/aim_test_skip.h`; every case has `SKIP_RETURN_CODE 77`). CTest lists it under `The following tests did not run` as `(Skipped)`, never as Passed. A release record lists those cases; none is expected in the `quick`, `slow` and `long` gates except `c_loader_4c_li2`, until its DIRAC Li2 fixture (`AIM_TEST_4C_LI2_WFX`) is supplied or the case is deleted (a TODO for a later release); the `experimental` cases are Skipped unless `AIM_RUN_EXPERIMENTAL=1`.
- **ASan & Valgrind Sanitizers (delete `build-asan` before commit):**
  ```bash
  cmake -S . -B build-asan -G Ninja -DCMAKE_C_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" -DAIM_ENABLE_HDF5=ON
  cmake --build build-asan -j 8 --target test_fci_stark_c test_response_si_c test_legacy_wall_c
  ctest --test-dir build-asan -R "^(c_fci_stark|c_response_si|c_legacy_wall)$" --output-on-failure
  ```
- **Cross-BSD KVM Verification (`aim_freebsd`, `aim_openbsd`, `aim_netbsd`, `aim_dragonflybsd`):**
  ```bash
  cmake --build build-dev --target aim_freebsd aim_openbsd aim_netbsd aim_dragonflybsd
  ```
- **Manual, 60 Program Guides, Provenance, & GitHub Pages Site (`docs/`):**
  ```bash
  cmake --build build-dev -j 8 --target aim_manual aim_manual_check aim_manual_guides aim_site test_manual_provenance_c
  ctest --test-dir build-dev -R "manual_" --output-on-failure
  ```

## 5. Project Skills

- [aim-verification-harness](.agents/skills/aim-verification-harness/SKILL.md)
- [aim-qc-host-integration](.agents/skills/aim-qc-host-integration/SKILL.md)
- [aim-manual-provenance](.agents/skills/aim-manual-provenance/SKILL.md)
