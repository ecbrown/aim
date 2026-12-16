---
name: aim-qc-host-integration
description: Build, maintain, and synchronize external quantum chemistry host integrations on branch aim via isolated CMake AIM_QC_<PROG> toggles and tri-forge remotes.
---

# Quantum Chemistry Host Integration (`branch aim`)

## 1. Wavefunction & Deliverable Contract

Each external quantum chemistry host integration lives on branch `aim` and exports state-specific densities/wavefunctions cleanly without modifying host physics defaults:

- **Containers:** Prefer `.aimh5` (`aim_h5` v1.0 schema: `/wavefunction`, `/integrals`, optional `/spacetime`) or `.wfx` with state-specific 1-RDM, `<Active 2-RDMs>`, `<SA-GASSCF>` / state-averaged metadata, four-component quaternion/Kramers spinors, or multicomponent nuclear-electronic (`MC-AIM`) particle blocks.
- **No extension collisions:** Never overwrite host `<job>.h5` checkpoint files; write `<job>.in.aimh5` and `<job>.out.aimh5`.
- **Rank-1 vs active 2-RDM:** Inactive doubly occupied orbitals and state-specific MO 1-RDM eigenvectors with eigenvalues below machine noise are canonicalized inside `libaim`; active space 2-RDMs preserve exact determinant/cumulant structure.

## 2. Isolated CMake Toggles (`AIM_QC_<PROG>`)

- `cmake/aim_qc_programs.cmake` exposes a strict ASCII-alphabetical list of 59 `option(AIM_QC_<PROG> ... OFF)` toggles (plus control flags `AIM_QC_ALL` and `AIM_QC_STAGE_ONLY`, `OFF` by default for public scientists building standalone `libaim`).
- Enabled hosts clone `${AIM_QC_GIT_BASE_URL}/<repo>.git` (`branch aim` by default) into `${AIM_QC_CACHE_DIR}` (`build/_qc_repos`) and build out-of-source with `-j ${AIM_QC_BUILD_JOBS}`, never mutating `/home/ecbrown/src/<repo>`.
- **Build Parallelism Caps:** Local Linux host builds use `-j 8` (`MPI OFF` where serial queue throughput is higher, e.g., `ChronusQ`); remote `RelWithDebInfo` QC builds use `-j 8` on `mac` (Apple Clang for `aim`, MacPorts/system Fortran for QC hosts), `-j 4` on `nuc`, and `-j 1` on each BSD VM.

## 3. `v0.0.1` Active Host Scope, Worktree Isolation, & On-the-Fly Queue Fixing

- **`v0.0.1` Target Hosts:** Qualify **`ChronusQ`** (`1c NEO-UHF/RHF`, `2c X2C-NEO-GHF`, `NEO-GIAO`), standard **`DIRAC`**, **`openLOWDIN`** (`APMO-RHF/UHF/FCI`), **`BAGEL`** (correlated four-component states), **`PyBERTHA`** (four-component Dirac–Kohn–Sham density and current), **`PySCF`** (four-component reference states and spinor RDMs), **`MADNESS`** (direct real-space multiwavelet density and same-state population comparison), **`QCMaquis`**, **`ElemCo.jl`**, **`LSDalton`**, **`Elk`**, **`Quantum ESPRESSO`**, and **`CP2K`** alongside AIM's in-house 4c ETO and GTO `4c-NEO-FCI` solvers. The default queue is `--programs "dirac chronusq openlowdin bagel pybertha pyscf madness qcmaquis elemco lsdalton elk q_e cp2k"`. `DIRAC-NEO` and the four-code NEO comparison are separate research work. Do not launch unapproved additional QC queues while active queues are draining.
- **On-the-Fly Diagnosis (`--stop-on-problem`):** Campaign runners must inspect failures as they occur and fix `aim` bugs or upstream out-of-source CTest script bugs (e.g., relative `../../../utils/...` helper invocations in `dirac/test/*`) on branch `aim`, re-verify the failing test, clear stale manifest warnings, and resume.
- **Git Worktree Isolation for Experimental Host Branches:** When developing major host extensions (such as `DIRAC-NEO` on branch `aim-neo`) while a full campaign is running on `/home/ecbrown/src/<repo>` (`branch aim`), always create a separate `git worktree` (e.g., `/home/ecbrown/src/dirac-neo`) so the active campaign tree and build are untouched.

## 4. License Visibility, Tri-Forge Sync, & `QTAIM` Webpage Boundary

- Host integration commits on `aim` (and `aim-neo`) are GPG-signed (`git commit -S`), zero-AI-attributed, and carry `Copyright (C) 2026 Eric Brown` on newly authored AIM bridge files without altering upstream copyright notices. Push `branch aim` updates to `ecbrown`'s `github` (primary public issue tracker / `AIM_QC_GIT_BASE_URL`), `gitlab`, and `gitea` remotes so CMake-pulled builds stay synchronized.
- Preserve the host's license, notices, and source-distribution obligations on every `aim` branch. AIM's C17 code is MIT. Include its copyright and permission notice with any vendored AIM files. Verify redistribution permission for the exact source and assets in a branch before mirroring them. Keep restricted sources and binary distributions local unless their terms explicitly permit the intended mirror, including private mirrors. A bridge or interoperable format can be distributed separately when its own inputs and terms permit it.
- **`ecbrown/QTAIM` Public vs. Private Split:** `github` and `gitlab` `ecbrown/QTAIM` `master` publish **only** the foundational research webpage and its assets (with prominent pointer to `https://github.com/ecbrown/aim` for the polished computing platform); full `QTAIM` research source remains local (`/home/ecbrown/src/QTAIM`) and on `gitea`.
