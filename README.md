# aim (0.0.1) — Atoms in Molecules

Portable **ISO C17 (`libaim`)**, native **Wolfram Language 15 (`AIM.wl` / `AIMC.wl`)**, and formal **Lean 4 (`AimProofs`)** library and binary **AIM HDF5 (`aim_h5 v1.0`, `.h5` / `.aimh5`)** toolchain for exploring real-space atomic partitioning across molecular and periodic quantum chemistry.

## Scientific Framing

Bader's **QTAIM** founded real-space quantum chemistry on the clamped-nucleus, non-relativistic Born–Oppenheimer scalar density zero-flux condition $\nabla\rho\cdot\mathbf{n}=0$. More broadly, the original physical question — ***Are there atoms in molecules, and when do atomic basins emerge, remain transferable, or bifurcate?*** — spans four-component relativistic Dirac–Maxwell densities ($J^0 = \psi^\dagger\psi$ vs. $\bar{\psi}\psi$, Coulomb/Gaunt/Breit IQA), non-Born–Oppenheimer multicomponent densities (`MC-AIM`), persistent-homology superbasins (`/approx_density/persistence`), external electromagnetic fields, and periodic solids. `aim` treats Bader's BO zero-flux limit as one rigorous regime within that broader landscape.

## Quick Build & Verification

```bash
cmake -S . -B build -G Ninja
cmake --build build -j 16
ctest --test-dir build -j 1 -L quick --output-on-failure
```

- Single-file drop-in ISO C17/C++17 amalgamation generated out-of-source at `build/amalgamation/{aim.h,aim.c}` (`tools/amalgamate_aim.cmake`).
- Native **AIM HDF5 (`aim_h5 v1.0`)** 14-group container (`libver V110`, serialized thread-safe HDF5 I/O, `/aim`, `/approx_density`, `/integrals`) with `.wfx` (`AIM-WFX-3.0`) lossless text fallback when `libhdf5` is absent.
- See [CONVENTIONS.md](./CONVENTIONS.md) for mathematical conventions, sign/unit definitions, and host sync contracts.
