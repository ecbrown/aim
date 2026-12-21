# aim (0.0.5 development) — Atoms in Molecules

Eric C. Brown, Ph.D. (`ecbrown`).

[**Download the latest public release**](https://github.com/ecbrown/aim/releases/tag/v0.0.4) · [GitLab release](https://gitlab.com/ecbrown/aim/-/releases/v0.0.4) · [Gitea release](https://git.ericcbrown.com/ecbrown/aim/releases/tag/v0.0.4) · [**Rolling QC Zoo**](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/) · [Manual and program guides](https://ericcbrown.com/aim/) · [Interactive gallery](https://ericcbrown.com/aim/gallery/)

**Background theory:** [QTAIM — foundational theory and derivations](https://ecbrown.github.io/QTAIM/) introduces the selector postulate, field-variational regional partitioning, and the Dirac–Maxwell foundations of AIM.

[Analyze a WFX or WFN file in your browser](https://ericcbrown.com/aim/playground.html) to see its molecular graph and atomic basin properties and save an AIM-augmented WFX.

Portable **ISO C17 (`libaim`, `hosted/{aim.h,aim.c}`)** library, CLI (`aim`), and binary **AIM HDF5 (`aim_h5 v1.0`, `.aimh5`)**, **AIM-WFX-3.0 (`.wfx`)**, **flexible `.xyz`**, and streaming **JSON (`aim.container.v1` / `aim.result.v1`)** toolchain for real-space atomic partitioning across molecular and periodic quantum chemistry.

| [Water · density contours and basin boundaries](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/) | [Tetrahedrane · critical points and paths](https://ericcbrown.com/aim/gallery/#tetrahedrane) |
| :--: | :--: |
| [<img src="https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/visuals/molecular-plane-b2.svg" width="400" alt="Verified upright RHF water basin section, density contours, gradient paths and interatomic boundaries">](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/) | [<img src="https://ftp.ericcbrown.com/pub/aim/latest/gallery/tetrahedrane.svg" width="400" alt="Computed tetrahedrane molecular graph and critical points">](https://ericcbrown.com/aim/gallery/#tetrahedrane) |
| Inspect the molecular-plane basin section of RHF water, or [explore bending and O insertion](https://ericcbrown.com/aim/gallery/#water). | Rotate the computed graph and toggle bond, ring and cage connections and density contours. |

AIM 0.0.5 is in development. The latest published version is v0.0.4 ([GitHub release](https://github.com/ecbrown/aim/releases/tag/v0.0.4), [GitLab release](https://gitlab.com/ecbrown/aim/-/releases/v0.0.4)); [community feedback](https://github.com/ecbrown/aim/issues) is welcome. The QC program bridges ship as previews pending qualification. Each integration receipt identifies what the host computed and what AIM read and analyzed. Where a case provides a matching observable, AIM independently computes its molecular value and checks that the regional decomposition closes to the native result. The [rolling QC Zoo](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/) publishes individually verified cases with exact source revisions, inputs, results, and checksums.

The QC exporters are useful on their own. Take a compatible molecular WFX to AIMAll, critic2, or Multiwfn and run the analysis there. For periodic fields, use a native grid format supported by your chosen analyzer. Keep the native checkpoint or AIM-H5 when the analysis needs state identities, extra RDMs, spinors, currents, or time-dependent data. [AIMAll input formats](https://www.aim.tkgristmill.com/readme.html) · [critic2 input formats](https://aoterodelaroza.github.io/critic2/softwarecompat/) · [Multiwfn input formats](https://www.umsyar.com/multiwfn/overview.html)

## Scientific Scope

Legacy QTAIM established the clamped-nucleus, non-relativistic Born–Oppenheimer scalar density zero-flux condition $\nabla\rho\cdot\mathbf{n}=0$. `aim` places regional stationary partitioning on field-variational footing across four-component relativistic Dirac–Maxwell densities ($J^0 = \psi^\dagger\psi$, Coulomb/Gaunt/Breit `BIE`), non-Born–Oppenheimer multicomponent systems (`MC-AIM` via $\Gamma_{\mathrm{MC}}$), persistent-homology superbasins (`/approx_density/persistence`), external and time-dependent electromagnetic fields, AIM-guided GASSCF active-space selection (`aim gasscf`), and periodic solids—treating the stationary Born–Oppenheimer limit as one well-verified limit within a unified variational formulation.

- Dedicated manual, 59 standalone QC program guides, live WASM playground, and benchmark provenance are on [the AIM website](https://ericcbrown.com/aim/). [GitHub Pages](https://ecbrown.github.io/aim/) and [GitLab Pages](https://ecbrown.gitlab.io/aim/) mirror the site.
- The [Gitea project](https://git.ericcbrown.com/ecbrown/aim) hosts the signed development branches, pull requests, and mirrored site source. The [asset site](https://ftp.ericcbrown.com/pub/aim/) serves the manual PDF, wavefunction files, and test Zoo artifacts.
- Foundational derivations, proofs, and theoretical discussions are maintained at [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) (`https://ericcbrown.com/QTAIM/`), with the full historical `QTAIM` source tree preserved on Gitea while GitHub and GitLab mirror the webpage edition cleanly.

## v0.0.4 Release Scope and Qualification

The v0.0.4 qualification scope is the general canonical scalar and four-component basin-interaction-energy routes, verified native integral/libcint and finite-basis atomic/FCI controls, the symmetry foundation, bounded H4 experimental anchors and spatial DVR, the verification harness, and the rolling AIM Test Zoo. Individual receipts state which operator, basis, state, and observable they qualify; native finite-basis controls do not certify every host solver or relativistic regime.

The H4 anchors remain explicit about their limits. `c_h4_coulomb_explosion` records the experimental one-electron H4^3+ Coulomb-explosion anchor: a Td-symmetric one-dimensional breathing Born–Huang density, not a native adaptive quantum packet. That test also checks native clamped one-electron controls and a static clamped H4^2+ finite-basis FCI control. `c_h4_fedvr_internal` covers the scalar spatial Coulomb and Td A1 controls; `c_h4_fedvr_ladder_internal` and `c_h4_fedvr_physical_ladder_internal` keep h/p and compact physical-scale ladders separate. The adaptive physical packet is registered separately as `c_h4_fedvr_packet_internal` and requires `AIM_RUN_EXPERIMENTAL=1` plus `AIM_RUN_H4_PACKET=1`; it retains its own residual, time, and mesh convergence assertions and is not counted as qualified by the spatial controls.

Full nonlinear HF/GASSCF/KR qualification, complete relativistic atomic spectra, adaptive nuclear packet/EM/spacetime qualification, and sparse linear-scaling QC remain outside the v0.0.4 release scope.

## v0.0.5 Development Scope

The v0.0.5 release gates are the complete configured ChronusQ inventory and native AIM: analytic second-order HF, fully coupled CI/orbital state-averaged GASSCF including mixed multiplicities and supported Kramers-restricted regimes, full spatial and appropriate double-group symmetry, representative matched finite-basis and isotope controls, and measured adaptive BIE performance. Complete MADNESS, LSDalton, Dalton, DIRAC, openLOWDIN, PySCF, BAGEL and GRASP qualification and the full H–Og atomic campaign move to v0.0.6 or later. Existing verified cases remain in the rolling Zoo with exact source, state and observable scope. Broader adaptive H4 wavepacket, spacetime/EM, full relativistic spectra and advanced sparse linear-scaling research have separate milestones.

## Quick Build & Verification

To run a full native test suite and contribute a fix, [pick a host and copy its two commands](docs/qc-contributing.md).

```bash
cmake -S . -B build -G Ninja -DAIM_ENABLE_MANUAL=ON
cmake --build build -j 8
tools/run_ctest.sh build -L '^quick$' --output-on-failure
```

- Developer builds automatically select `ccache` as `CMAKE_C_COMPILER_LAUNCHER` when installed (`-DAIM_USE_CCACHE=OFF` to disable). The runtime `AIM_TEST_THREAD_COUNT` and `AIM_TEST_BLAS_THREAD_COUNT` budgets default to `min(8, CPUs)`. Tests use their designated parallel pool and keep the inactive pool serial. The launcher schedules one case at a time by default; `AIM_CTEST_JOBS` overrides scheduling. Normal verification uses automatic symmetry, with explicit C1 reserved for small parity tests and suspected symmetry defects.

- Single-file drop-in ISO C17/C++17 hosted distribution generated out-of-source at `build/hosted/{aim.h,aim.c}` (`tools/bundle_hosted_aim.cmake`).
- The 59 alphabetical `AIM_QC_<PROGRAM>` CMake toggles are in `cmake/aim_qc_programs.cmake`. For integration development, `tools/run_qc_cmake_queue.sh` defaults to standard **DIRAC**. The queue runs one native test case at a time. `--jobs` sets build parallelism, and `AIM_CTEST_JOBS` can override the CTest and Meson case count. `--all-programs` includes every source-based host. ReSpect is registered for future local-output qualification.
- The CLI exposes magnetic response, state interaction, McMurchie–Davidson one-electron integrals, and regional active-space selection through `aim magnetic`, `aim transition`, `aim integrals`, and `aim gasscf`. The integral inventory distinguishes implemented operations from provider capabilities.
- MIT-licensed ISO C17 static linter (`aim_lint`, `ctest -R c_lint`), `.clang-tidy`, native MIT Emacs `etags` (`aim_etags` -> `TAGS`, `ctest -R c_etags`), and `.dir-locals.el` (`compile_commands.json` + `clangd`/`eglot`).
- Renameable CLI/library targets (`-DAIM_CLI_NAME=<name>`, `-DAIM_LIB_NAME=<name>`), all-CPU default execution with explicit `--cpus`/`-j` controls, `.wfx`/`.xyz` QC driving (`aim compute`), stdio `aim mcp`, and the loopback HTTP summary server `aim serve`.
- Continuous cross-BSD verification across `aim_freebsd`, `aim_openbsd`, `aim_netbsd`, and `aim_dragonflybsd` KVM virtual machines via `cmake/aim_bsd_vms.cmake`.
- See [CONVENTIONS.md](./CONVENTIONS.md) for mathematical conventions, sign/unit definitions, exceptions ledger, and host sync contracts.

## Licensing

AIM is free software distributed under the [MIT License](./LICENSE). [Text, figures, and visualizations](./LICENSE-CONTENT.md) are distributed under CC BY 4.0. Quantum chemistry host programs retain their own licenses and notices. The hosted AIM files include the MIT notice for inclusion in those programs.
