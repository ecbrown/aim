---
name: aim-qc-host-integration
description: Build, maintain, and synchronize external quantum chemistry host integrations on branch aim via isolated CMake AIM_QC_<PROG> toggles and tri-forge remotes.
---

# Quantum Chemistry Host Integration (`branch aim`)

## 1. Wavefunction & Deliverable Contract

Each external quantum chemistry host integration lives on branch `aim` and exports state-specific densities/wavefunctions cleanly without modifying host physics defaults:

- **Independent deliverables:** Maintain separately reviewable WFX interoperability, efficient AIM-H5 export, and optional in-process integration. Qualify each against the native state, with individual receipts and pinned AIM and host revisions. Update the host's own documentation for the exports and integration. Follow the independent-deliverable and licensing boundaries in [HOST_SYNC_SPEC.md](../../../HOST_SYNC_SPEC.md#independent-host-deliverables).

- **Containers:** Prefer `.aimh5` (`aim_h5` v1.0 schema: `/wavefunction`, `/integrals`, optional `/spacetime`) or `.wfx` with state-specific 1-RDM, `<Active 2-RDMs>`, `<SA-GASSCF>` / state-averaged metadata, four-component quaternion/Kramers spinors, or multicomponent nuclear-electronic (`MC-AIM`) particle blocks.
- **No extension collisions:** Never overwrite host `<job>.h5` checkpoint files; write `<job>.in.aimh5` and `<job>.out.aimh5`.
- **Rank-1 vs active 2-RDM:** Inactive doubly occupied orbitals and state-specific MO 1-RDM eigenvectors with eigenvalues below machine noise are canonicalized inside `libaim`; active space 2-RDMs preserve exact determinant/cumulant structure.

## 2. Isolated CMake Toggles (`AIM_QC_<PROG>`)

- `cmake/aim_qc_programs.cmake` exposes a strict ASCII-alphabetical list of 59 `option(AIM_QC_<PROG> ... OFF)` toggles (plus control flags `AIM_QC_ALL` and `AIM_QC_STAGE_ONLY`, `OFF` by default for public scientists building standalone `libaim`).
- Enabled hosts clone `${AIM_QC_GIT_BASE_URL}/<repo>.git` (`branch aim` by default) into `${AIM_QC_CACHE_DIR}` (`build/_qc_repos`) and build out-of-source with `-j ${AIM_QC_BUILD_JOBS}`, never mutating the host's own checkout.
- **Build Parallelism Caps:** Local Linux host builds use `-j 8` (`MPI OFF` where serial queue throughput is higher, e.g., `ChronusQ`); remote `RelWithDebInfo` QC builds use `-j 8` on the macOS arm64 host (Apple Clang for `aim`, MacPorts/system Fortran for QC hosts), `-j 4` on the WSL2 host, and `-j 1` on each BSD VM.

## 3. Host Qualification Roadmap, Worktree Isolation, & On-the-Fly Queue Fixing

- **Release scope:** `v0.0.1` qualifies standalone AIM, including its in-house solvers. `v0.0.2` is a tiered host release: each host is `qualified` (its campaign passes with term-by-term native-energy reconciliation) or `preview` (bridge present, gaps documented, nothing silently wrong); hosts move from preview to qualified after the core releases, ChronusQ first, then LSDalton, the other hosts later. Each host has an `aim-<host>` branch in aim and in the host repository. `DIRAC-NEO` and the four-code NEO comparison are separate research work. Do not launch unapproved additional QC queues while active queues are draining.
- **On-the-Fly Diagnosis (`--stop-on-problem`):** Campaign runners must inspect failures as they occur and fix `aim` bugs or upstream out-of-source CTest script bugs (e.g., relative `../../../utils/...` helper invocations in `dirac/test/*`) on branch `aim`, re-verify the failing test, clear stale manifest warnings, and resume.
- **Git Worktree Isolation for Experimental Host Branches:** When developing major host extensions (such as `DIRAC-NEO` on branch `aim-neo`) while a full campaign is running in the host's own checkout (`branch aim`), always create a separate `git worktree` (e.g., `<host-checkout>-neo`) so the active campaign tree and build are untouched.

## 4. License Visibility, Tri-Forge Sync, & `QTAIM` Webpage Boundary

- Host integration commits on `aim` (and `aim-neo`) are GPG-signed (`git commit -S`), zero-AI-attributed, and carry `Copyright (C) 2026 Eric C. Brown` on newly authored AIM bridge files without altering upstream copyright notices. During `0.0.2` development push reviewed `branch aim` commits to `gitea` only, as the exact reviewed commit (`git push gitea <sha>:aim`); pushing to `github` (the public issue tracker and `AIM_QC_GIT_BASE_URL`) or `gitlab` needs the maintainer's explicit word.
- Preserve the host's license, notices, and source-distribution obligations on every `aim` branch. AIM's C17 code is MIT. Include its copyright and permission notice with any vendored AIM files. Verify redistribution permission for the exact source and assets in a branch before mirroring them. Keep restricted sources and binary distributions local unless their terms explicitly permit the intended mirror, including private mirrors. A bridge or interoperable format can be distributed separately when its own inputs and terms permit it.
- **`ecbrown/QTAIM` Public vs. Private Split:** `github` and `gitlab` `ecbrown/QTAIM` `master` publish **only** the foundational research webpage and its assets (with prominent pointer to `https://github.com/ecbrown/aim` for the polished computing platform); full `QTAIM` research source remains local (`$HOME/src/QTAIM`) and on `gitea`.

## 5. Silent-Failure Classes: Check Every Host Against All Six

Each 0.0.2 host survey found results that looked valid and were not. Before a host is qualified, check every class below and record the outcome; the normative table with observed instances is in [HOST_SYNC_SPEC.md](../../../HOST_SYNC_SPEC.md#silent-failure-classes-in-host-exports).

1. **Operator label versus the operator solved.** Read the solver's final-iteration integral flags and approximation models, not the input deck or the label. Export `<AIM Two-Electron Integral Classes>` and `<AIM Small-Small Model>`; an operator the classes cannot express gets a non-DC label and no class record.
2. **Unnamed terms in the native total.** Capture every term where the host assembles its total (not where it prints it) and export `<AIM Native Energy Terms>` summing exactly to the reported total, only for the state it describes. Run `aim verify --audit`: every manifest term is reconciled or named unresolved.
3. **Undeclared integral approximations.** Density fitting, RI, Cholesky, ADMM: declare them with `<AIM Two-Electron Approximation>` and fix the two-electron tolerance beforehand from a convergence ladder.
4. **State identity and convergence.** Take method, root, symmetry, energy and `converged` from the solver; export the state's own 1-RDM and 2-RDM or keep the reference label; tag Kohn-Sham states pair-density unavailable.
5. **Exported density versus native density.** Compare at off-nucleus points on every export path and refuse to write on failure; declare the core treatment; prefer native analytic evaluators to sampled grids where cusps matter.
6. **Format.** Numeric blocks hold numbers only; field records describe Hamiltonian perturbations, not response settings; `aim inspect` and an AIM-H5 round trip run in the host's own tests.

Lessons on method: reconcile energies term by term against the host's own decomposition (a total-only comparison cannot locate a missing term, and regional closure against AIM's own molecular value cannot see it at all); verify an agent's or survey's headline claim at its cited line before acting; push the exact reviewed commit.

## 6. What Each Representation Can Supply

Gaussian scalar orbitals or density matrices give full topology, basins and, with a pair density, basin interaction energies. Gaussian spinors give J0 basins and native-operator energies once the operator record is present; X2C states are density-only without the picture-change operator. Multicomponent quantum nuclei need species RDMs and the four-part reporting of AGENTS.md item 9. Multiwavelet densities enter through `aim_density_source`. Plane-wave valence grids are declared valence-only until PAW reconstruction. All-electron LAPW needs a native evaluator; a sampled grid cannot close the population at the cusp. The table is in HOST_SYNC_SPEC.md.
