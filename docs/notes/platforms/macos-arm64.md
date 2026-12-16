# Platform Note: macOS Apple Silicon arm64 (`mac`)

- **Host:** `ecbrown@100.75.131.5` (Tailscale; arm64, Apple clang 21.0.0 at `/usr/bin/clang`, MacPorts `/opt/local/bin/{cmake,ninja,git,gfortran,gfortran-mp-14}`).
- **Default CMake Compiler Policy:** `APPLE` builds in `CMakeLists.txt` default `CMAKE_C_COMPILER=/usr/bin/clang` and `CMAKE_CXX_COMPILER=/usr/bin/clang++` before `project(aim ...)` unless explicitly overridden.
- **External Toolchain Isolation:** MacPorts/Homebrew/Fink/Nix are optional and used mainly for external Fortran QC hosts (`AIM_QC_*`), Accelerate/OpenBLAS LP64/ILP64 detection (`AIM_BLAS_INT=AUTO`), and `MACOSX_RPATH`.
- **QC Build Queue Policy:** `-DCMAKE_BUILD_TYPE=RelWithDebInfo --jobs 8` with `CC=/usr/bin/clang`. Avoids GNU-only OpenMP assumptions if system Apple Clang omits `-fopenmp`.
