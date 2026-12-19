# Upstream QC Patch & Clean-Build Triage Notes

Copyright (C) 2026 Eric C. Brown

When building the 58 `AIM_QC_<PROGRAM>` checkouts in `RelWithDebInfo` mode across macOS (Apple Clang + MacPorts), Linux (`gcc`/`clang`), WSL2 Ubuntu-24.04 (`nuc`), and the 4 BSD KVM VMs (`aim_freebsd`, `aim_openbsd`, `aim_netbsd`, `aim_dragonflybsd`), unrelated upstream build issues discovered on the `aim` branches (MPI assumptions, CMake policy minimums, Fortran ISO_C_BINDING strictness, LP64/ILP64 mismatches) are patched cleanly on each repo's `aim` branch and cataloged here for upstream PR submission:

- **Compiler/MPI portability:** Disable mandatory MPI in single-node CTest targets when openmpi/mpich is absent (`ChronusQ`, `CP2K`, `DIRAC`, `NWChem`).
- **Apple Clang / BSD `libaim` link rules:** Prefer pure `-std=c17 -ffp-contract=off` and avoid GCC-only `-fopenmp` flags on Apple Clang unless OpenMP is explicitly supplied.
- **License isolation:** `gamess`, `cpmd`, and `columbus` `aim` forks remain `--private` per upstream redistribution terms.
