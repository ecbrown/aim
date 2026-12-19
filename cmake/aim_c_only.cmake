# Copyright (C) 2026 Eric C. Brown
# Initial cache for the C-only build: every optional part off, so only a C17 compiler, threads and CMake are used.
#   cmake -C cmake/aim_c_only.cmake -S . -B build-c
set(AIM_ENABLE_WOLFRAM          OFF CACHE BOOL "")
set(AIM_ENABLE_OPENMP           OFF CACHE BOOL "")
set(AIM_USE_SYSTEM_BLAS         OFF CACHE BOOL "")
set(AIM_FETCH_LAPACK            OFF CACHE BOOL "")
set(AIM_ENABLE_LIBCINT_PROVIDER OFF CACHE BOOL "")
