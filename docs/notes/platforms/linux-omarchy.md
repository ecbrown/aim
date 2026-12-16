# Platform Note: Linux (Omarchy / Arch x86_64)

- **Role:** Primary development workstation, multi-host QC integration runner, native C17/HDF5/OpenMP/Valgrind reference, and WebAssembly (`zig cc`) host.
- **Toolchain:** GCC 16 / Clang + LLD, Ninja, CMake >= 3.20, HDF5 (`V110..V110`), System BLAS/LAPACK (`ILP64` default with `LP64` marshaling), Valgrind 3.25.1, Zig 0.17.1 (`wasm32-wasi`), Node 26.14.0 (`node:wasi`), LuaLaTeX (`texlive`), Asciidoctor.
- **CPU / Threading:** `--cpus N` / `-j N` / `AIM_CPUS` defaults to all online processors; hosted campaigns use isolated `build/` while development builds use `build-dev/` to prevent binary text overwrites (`SIGBUS`).
- **Caveats:** When running external multi-core QC campaigns (DIRAC, ChronusQ, CP2K, NWChem), bound `AIM_TEST_THREADS` cleanly so CTest runs remain predictable. Arch Linux strips `ld-linux-x86-64.so.2` (`memcmp` redirection unavailable to local Valgrind without custom `glibc-debug`), so local bounds/leak checking uses `-DAIM_ENABLE_SANITIZERS=ON` (ASan+LSan+UBSan) while full `/usr/bin/valgrind` memcheck runs natively on `nuc` WSL2 `Ubuntu-24.04` (`libc6-dbg`).
