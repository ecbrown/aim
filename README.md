# aim (0.0.1-dev) — Atoms in Molecules

Eric C. Brown, Ph.D. (`ecbrown`), credited as Eric Brown in the source notices.

[Analyze a WFX or WFN file in your browser](https://ecbrown.github.io/aim/playground.html) to see its molecular graph and atomic basin properties and save an AIM-augmented WFX.

Portable **ISO C17 (`libaim`, `hosted/{aim.h,aim.c}`)** library, CLI (`aim`), and binary **AIM HDF5 (`aim_h5 v1.0`, `.h5` / `.aimh5`)**, **AIM-WFX-3.0 (`.wfx`)**, **flexible `.xyz`**, and streaming **JSON (`aim.container.v1` / `aim.result.v1`)** toolchain for real-space atomic partitioning across molecular and periodic quantum chemistry.

| [Water · scissoring and O insertion](https://ftp.ericcbrown.com/pub/aim/gallery/#water) | [Tetrahedrane · critical points and paths](https://ftp.ericcbrown.com/pub/aim/gallery/#tetrahedrane) |
| :--: | :--: |
| [<img src="https://ftp.ericcbrown.com/pub/aim/gallery/water.svg" width="400" alt="Computed water molecular graph and density contours">](https://ftp.ericcbrown.com/pub/aim/gallery/#water) | [<img src="https://ftp.ericcbrown.com/pub/aim/gallery/tetrahedrane.svg" width="400" alt="Computed tetrahedrane molecular graph and critical points">](https://ftp.ericcbrown.com/pub/aim/gallery/#tetrahedrane) |
| Rotate water as it bends, then watch the H–H bond path disappear along a model insertion. | Rotate the computed graph and toggle bond, ring and cage connections and density contours. |

The `dev-0.0.1` preview makes the current tools available for practical use and [community feedback](https://github.com/ecbrown/aim/issues). For 0.0.1, AIM must process the first documented acceptance case for each of the thirteen selected quantum chemistry hosts. Each receipt identifies what the host computed and what AIM read and analyzed. Where a case provides a matching observable, AIM independently computes its molecular value and checks that the regional decomposition closes to the native result. Full host-suite campaigns follow on dedicated AIM integration branches and merge back into `master` as they are verified.

The QC exporters are useful on their own. Take a compatible molecular WFX to AIMAll, critic2, or Multiwfn and run the analysis there. For periodic fields, use a native grid format supported by your chosen analyzer. Keep the native checkpoint or AIM-H5 when the analysis needs state identities, extra RDMs, spinors, currents, or time-dependent data. [AIMAll input formats](https://www.aim.tkgristmill.com/readme.html) · [critic2 input formats](https://aoterodelaroza.github.io/critic2/softwarecompat/) · [Multiwfn input formats](https://www.umsyar.com/multiwfn/overview.html)

## Scientific Scope

Legacy QTAIM established the clamped-nucleus, non-relativistic Born–Oppenheimer scalar density zero-flux condition $\nabla\rho\cdot\mathbf{n}=0$. `aim` places regional stationary partitioning on field-variational footing across four-component relativistic Dirac–Maxwell densities ($J^0 = \psi^\dagger\psi$, Coulomb/Gaunt/Breit `IQA`), non-Born–Oppenheimer multicomponent systems (`MC-AIM` via $\Gamma_{\mathrm{MC}}$), persistent-homology superbasins (`/approx_density/persistence`), external and time-dependent electromagnetic fields, AIM-guided GASSCF active-space selection (`aim gasscf`), and periodic solids—treating the stationary Born–Oppenheimer limit as one well-verified limit within a unified variational formulation.

- Dedicated manual, 59 standalone QC program guides, live WASM playground, and benchmark provenance live at **https://ecbrown.github.com/aim/** (`https://ecbrown.github.io/aim/`), with out-of-repo campaign archives hosted at `https://ftp.ericcbrown.com/pub/aim/`.
- The [Gitea project](https://git.ericcbrown.com/ecbrown/aim) hosts the signed development branches, pull requests, and mirrored site source. The [asset site](https://ftp.ericcbrown.com/pub/aim/) serves the rendered manual, gallery, and test Zoo.
- Foundational derivations, proofs, and theoretical discussions are maintained at [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) (`https://ericcbrown.com/QTAIM/`), with the full historical `QTAIM` source tree preserved on Gitea (`omarchy.tailbb2783.ts.net:ecbrown/QTAIM.git`) while GitHub and GitLab mirror the webpage edition cleanly.

## Quick Build & Verification

To run a full native test suite and contribute a fix, [pick a host and copy its two commands](docs/qc-contributing.md).

```bash
cmake -S . -B build -G Ninja -DAIM_ENABLE_MANUAL=ON
cmake --build build -j 8
ctest --test-dir build -L quick --output-on-failure
```

- Single-file drop-in ISO C17/C++17 hosted distribution generated out-of-source at `build/hosted/{aim.h,aim.c}` (`tools/bundle_hosted_aim.cmake`).
- The 59 alphabetical `AIM_QC_<PROGRAM>` CMake toggles are in `cmake/aim_qc_programs.cmake`. For `v0.0.1`, `tools/run_qc_cmake_queue.sh` targets **DIRAC**, **ChronusQ**, **openLOWDIN**, **BAGEL**, **PyBERTHA**, **PySCF**, **MADNESS**, **QCMaquis**, **ElemCo.jl**, **LSDalton**, **Elk**, **Quantum ESPRESSO**, and **CP2K** by default. The queue runs one native test case at a time. `--jobs` sets build parallelism, and `AIM_CTEST_JOBS` can override the CTest and Meson case count. The remaining 46 entries are on the `v0.0.2+` roadmap. `--all-programs` includes every source-based host. ReSpect is registered for future local-output qualification.
- The CLI exposes magnetic response, state interaction, McMurchie–Davidson one-electron integrals, and regional active-space selection through `aim magnetic`, `aim transition`, `aim integrals`, and `aim gasscf`. The integral inventory distinguishes implemented operations from provider capabilities.
- MIT-licensed ISO C17 static linter (`aim_lint`, `ctest -R c_lint`), `.clang-tidy`, native MIT Emacs `etags` (`aim_etags` -> `TAGS`, `ctest -R c_etags`), and `.dir-locals.el` (`compile_commands.json` + `clangd`/`eglot`).
- Renameable CLI/library targets (`-DAIM_CLI_NAME=<name>`, `-DAIM_LIB_NAME=<name>`), all-CPU default execution with explicit `--cpus`/`-j` controls, `.wfx`/`.xyz` QC driving (`aim compute`), stdio `aim mcp`, and the loopback HTTP summary server `aim serve`.
- Continuous cross-BSD verification across `aim_freebsd`, `aim_openbsd`, `aim_netbsd`, and `aim_dragonflybsd` KVM virtual machines via `cmake/aim_bsd_vms.cmake`.
- See [CONVENTIONS.md](./CONVENTIONS.md) for mathematical conventions, sign/unit definitions, exceptions ledger, and host sync contracts.

## Licensing

AIM is free software distributed under the [MIT License](./LICENSE). [Text, figures, and visualizations](./LICENSE-CONTENT.md) are distributed under CC BY 4.0. Quantum chemistry host programs retain their own licenses and notices. The hosted AIM files include the MIT notice for inclusion in those programs.
