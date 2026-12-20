#!/bin/sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
# The ordinary push/PR job is intentionally limited to short tests. Every
# other tier requires an explicit manual dispatch on the single Linux runner.
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
gate=${1:-short}
case $gate in
    short|medium|long) build=${2:-"$root/build-gitea"}; sanitizers=OFF ;;
    sanitizer) build=${2:-"$root/build-gitea-sanitizer"}; sanitizers=ON ;;
    *) printf '%s\n' "usage: $0 [short|medium|long|sanitizer] [BUILD_DIR]" >&2; exit 2 ;;
esac
export OMP_NUM_THREADS="${AIM_TEST_THREAD_COUNT:-8}"
export MKL_NUM_THREADS="${AIM_TEST_BLAS_THREAD_COUNT:-1}"
export OPENBLAS_NUM_THREADS="$MKL_NUM_THREADS"
export BLIS_NUM_THREADS="$MKL_NUM_THREADS"
export VECLIB_MAXIMUM_THREADS="$MKL_NUM_THREADS"

cmake -S "$root" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_C_COMPILER="${CC:-clang}" -DCMAKE_C_COMPILER_LAUNCHER=ccache \
    -DAIM_ENABLE_HDF5=ON -DAIM_ENABLE_MANUAL=OFF \
    -DAIM_ENABLE_SANITIZERS="$sanitizers" \
    -DAIM_TEST_THREAD_COUNT="$OMP_NUM_THREADS" -DAIM_TEST_BLAS_THREAD_COUNT="$MKL_NUM_THREADS"

case $gate in
    short)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}" --target \
            aim aim_static aim_hosted aim_hosted_internal aim_cli \
            test_conventions_c aim_lint aim_etags test_linalg_c test_linalg_hosted_c \
            test_linalg_hosted_internal_c test_h5_c test_h5_hosted_c \
            test_basin_exact_c test_basin_exact_hosted_c test_basin_flow_source_c \
            test_h5_topology_count_c test_diagnostic_current_c test_diagnostic_current_hosted_c test_gasscf_sym_c
        set -- -R '^(c_conventions|c_lint|c_etags|c_header_cxx17(_hosted)?|c_version_sites|c_vendor_hosted_aim|c_linalg(_hosted|_hosted_internal)?|c_h5(_hosted)?|c_basin_exact_attractor_wrapper_count(_hosted)?|c_basin_population_tolerance|c_h5_topology_count|c_diagnostic_current(_hosted)?|c_gasscf_sym_projection_error)$'
        ;;
    medium)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
        set -- -L '^quick$'
        ;;
    long)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
        set -- -L '^(slow|long)$'
        ;;
    sanitizer)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}" --target \
            test_fci_stark_c test_response_si_c test_legacy_wall_c test_diagnostic_current_c
        set -- -R '^(c_fci_stark|c_response_si|c_legacy_wall|c_diagnostic_current)$'
        ;;
esac
ctest --test-dir "$build" --parallel "${AIM_CTEST_JOBS:-1}" --no-tests=error \
    --output-on-failure --output-junit "$build/forge-$gate.xml" "$@"
