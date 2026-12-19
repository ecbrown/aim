#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build=${1:-"${root}/build-forge"}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake -S "${root}" -B "${build}" -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_C_COMPILER="${CC:-clang}" -DAIM_ENABLE_HDF5=ON
cmake --build "${build}" -j "${CMAKE_BUILD_PARALLEL_LEVEL:-2}"
ctest --test-dir "${build}" -j1 --output-on-failure --no-tests=error \
    --output-junit forge-checks.xml \
    -R '^c_(conventions|integrals|linalg(_hosted|_hosted_internal)?|rdm_archive(_hosted)?|h5(_hosted)?|iso_only_(build|smoke))$'
