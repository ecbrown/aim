# aim (0.0.1) — Atoms in Molecules

Portable **ISO C17 (`libaim`, `hosted/{aim.h,aim.c}`)** library, CLI (`aim`), and binary **AIM HDF5 (`aim_h5 v1.0`, `.h5` / `.aimh5`)**, **AIM-WFX-3.0 (`.wfx`)**, and streaming **JSON (`aim.container.v1` / `aim.result.v1`)** toolchain for real-space atomic partitioning across molecular and periodic quantum chemistry.

## Scientific Scope

Legacy QTAIM established the clamped-nucleus, non-relativistic Born–Oppenheimer scalar density zero-flux condition $\nabla\rho\cdot\mathbf{n}=0$. `aim` places regional stationary partitioning on field-variational footing across four-component relativistic Dirac–Maxwell densities ($J^0 = \psi^\dagger\psi$, Coulomb/Gaunt/Breit `IQA`), non-Born–Oppenheimer multicomponent systems (`MC-AIM`), persistent-homology superbasins (`/approx_density/persistence`), external and time-dependent electromagnetic fields, and periodic solids—treating the stationary Born–Oppenheimer limit as one well-verified limit within a unified variational formulation.

- Dedicated manual, benchmark provenance, and documentation live at **https://ecbrown.github.com/aim/** (`https://ecbrown.github.io/aim/`), with out-of-repo campaign archives hosted at `https://ftp.ericcbrown.com/pub/aim/`.
- Foundational derivations, proofs, and theoretical discussions are maintained in [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) (`https://ericcbrown.com/QTAIM/`).

## Quick Build & Verification

```bash
cmake -S . -B build -G Ninja
cmake --build build -j 8
ctest --test-dir build -L quick --output-on-failure
```

- Single-file drop-in ISO C17/C++17 hosted distribution generated out-of-source at `build/hosted/{aim.h,aim.c}` (`tools/bundle_hosted_aim.cmake`).
- Renameable CLI/library targets (`-DAIM_CLI_NAME=<name>`, `-DAIM_LIB_NAME=<name>`), all-CPU default execution with explicit `--cpus` controls, WFX seed-input QC computation driving (`aim compute`), optional pure-C `Notcurses` terminal cockpit with SSH/Mosh/locale/ASCII smarts, ISO C17 `aim mcp`, and `aim serve` (HTTP & RFC 3875 CGI property server).
- Continuous cross-BSD verification across `aim_freebsd`, `aim_openbsd`, `aim_netbsd`, and `aim_dragonflybsd` KVM virtual machines via `cmake/aim_bsd_vms.cmake`.
- See [CONVENTIONS.md](./CONVENTIONS.md) for mathematical conventions, sign/unit definitions, and host sync contracts.