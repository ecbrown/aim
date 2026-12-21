#!/usr/bin/env bash
# Copyright (C) 2026 Eric C. Brown
set -euo pipefail

: "${SRC_DIR:?conda source directory is not set}"
: "${PREFIX:?conda install prefix is not set}"
: "${BUILD_PREFIX:?conda build prefix is not set}"

build_dir="${BUILD_PREFIX}/build-aim"
cmake -S "${SRC_DIR}" -B "${build_dir}" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
  -DCMAKE_PREFIX_PATH="${PREFIX}" \
  -DAIM_ENABLE_HDF5=ON \
  -DAIM_ENABLE_MANUAL=OFF \
  -DAIM_ENABLE_OPENMP=ON \
  -DAIM_USE_SYSTEM_BLAS=ON \
  -DAIM_PREFER_MKL=OFF \
  -DAIM_FETCH_LAPACK=OFF \
  -DAIM_INT_MODEL=ILP64 \
  -DAIM_BLAS_INT=LP64 \
  -DAIM_ENABLE_WASM=OFF \
  -DAIM_USE_CCACHE=OFF

# CMake declares hundreds of test executables; build just the installable
# library, CLI, and hosted bundle. The script deliberately does not run CTest.
cmake --build "${build_dir}" \
  --target aim_cli aim_static aim_hosted_bundle \
  --parallel "${CPU_COUNT:-1}"
cmake --install "${build_dir}"
