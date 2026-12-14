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

- `CMakeLists.txt` exposes an alphabetical list of `option(AIM_QC_<PROG> ... OFF)` toggles plus `AIM_QC_ALL` (`OFF` by default for public scientists building standalone `libaim`).
- Enabled hosts clone `${AIM_QC_GIT_BASE_URL}/<repo>.git` (`branch aim` by default) into `${AIM_QC_CACHE_DIR}` (`build/_qc_repos`) and build out-of-source with `-j ${AIM_QC_BUILD_JOBS}`, never mutating `/home/ecbrown/src/<repo>`.

## 3. License Visibility & Tri-Forge Synchronization

- Host integration commits on `aim` carry `Copyright (C) 2026 Eric Brown` on newly authored AIM bridge files without altering upstream copyright notices or staging unrelated build artifacts.
- Respect upstream redistribution rules when publishing forks: permissive/copyleft open-source forks mirror publicly on GitHub (`https://github.com/ecbrown/<repo>`) plus GitLab and Gitea; clickwrap/restricted codes (e.g., GAMESS, non-redistributable binaries) remain `--private`.
- Never mutate `/home/ecbrown/src/dirac` or `/home/ecbrown/src/QTAIM`.
