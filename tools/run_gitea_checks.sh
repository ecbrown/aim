#!/bin/sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
# The ordinary push/PR job is intentionally limited to short tests. Every
# other tier requires an explicit manual dispatch on the single Linux runner.
set -eu
root=$(CDPATH='' cd -- "$(dirname -- "$0")/.." && pwd)
gate=${1:-short}
case $gate in
    short|medium|slow|long|experimental|focused) build=${2:-"$root/build-gitea"}; sanitizers=OFF ;;
    sanitizer) build=${2:-"$root/build-gitea-sanitizer"}; sanitizers=ON ;;
    *) printf '%s\n' "usage: $0 [short|medium|slow|long|experimental|focused|sanitizer] [BUILD_DIR]" >&2; exit 2 ;;
esac
test_name=${AIM_FORGE_TEST_NAME:-}
test_regex=
if [ "$gate" = focused ]; then
    case $test_name in
        ''|*[!A-Za-z0-9_.-]*)
            printf '%s\n' 'focused gate requires AIM_FORGE_TEST_NAME with only letters, digits, underscore, dot, or hyphen' >&2
            exit 2
            ;;
    esac
    if [ "${#test_name}" -gt 128 ]; then
        printf '%s\n' 'focused CTest name is too long' >&2
        exit 2
    fi
    test_regex=$(printf '%s' "$test_name" | sed 's/\./\\./g')
elif [ -n "$test_name" ]; then
    printf '%s\n' 'AIM_FORGE_TEST_NAME is allowed only with the focused gate' >&2
    exit 2
fi
export OMP_NUM_THREADS="${AIM_TEST_THREAD_COUNT:-8}"
export MKL_NUM_THREADS="${AIM_TEST_BLAS_THREAD_COUNT:-8}"
export OPENBLAS_NUM_THREADS="$MKL_NUM_THREADS"
export BLIS_NUM_THREADS="$MKL_NUM_THREADS"
export VECLIB_MAXIMUM_THREADS="$MKL_NUM_THREADS"

cmake -S "$root" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_C_COMPILER="${CC:-clang}" -DCMAKE_C_COMPILER_LAUNCHER=ccache \
    -DAIM_ENABLE_HDF5=ON -DAIM_ENABLE_MANUAL=OFF \
    -DAIM_ENABLE_SANITIZERS="$sanitizers" \
    -DAIM_TEST_THREAD_COUNT="$OMP_NUM_THREADS" -DAIM_TEST_BLAS_THREAD_COUNT="$MKL_NUM_THREADS"

if [ "$gate" = focused ]; then
    discovery=$(ctest --test-dir "$build" --show-only -R "^${test_regex}$")
    selected_count=$(printf '%s\n' "$discovery" | sed -n 's/^[[:space:]]*Test #[0-9][0-9]*: //p' | wc -l | tr -d ' ')
    selected_name=$(printf '%s\n' "$discovery" | sed -n 's/^[[:space:]]*Test #[0-9][0-9]*: //p')
    if [ "$selected_count" != 1 ] || [ "$selected_name" != "$test_name" ]; then
        printf '%s\n' "focused selection did not resolve to exactly one test named '$test_name'" >&2
        exit 2
    fi
fi

case $gate in
    short)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}" --target \
            aim aim_static aim_hosted aim_hosted_internal aim_cli \
            test_conventions_c aim_lint aim_etags test_linalg_c test_linalg_hosted_c \
            test_linalg_hosted_internal_c test_h5_c test_h5_hosted_c \
            test_h5_native_mra_c test_h5_native_mra_hosted_c test_h5_native_mra_incident_c \
            test_basin_exact_c test_basin_exact_hosted_c test_basin_flow_source_c \
            test_h5_topology_count_c test_scene_saved_cps_c test_diagnostic_current_c test_diagnostic_current_hosted_c \
            test_gasscf_sym_c test_4c_pair_field_c test_4c_pair_modes_c test_maxwell_green_identity_c \
            test_4c_native_operator_c test_4c_native_operator_hosted_c test_4c_allspace_reference_c test_4c_h2_regional_c \
            test_regional_green_h2p_c test_scalar_tail_enclosure_c test_flow_scalar_field_volume_c test_logdensity_active_support_c \
            test_gasscf_multiroot_c test_sym_polyhedral_c \
            test_gasscf_symmetry_catalog_c test_gasscf_symmetry_catalog_hosted_c \
            test_atomic_ci_c test_atomic_ci_hosted_c \
            test_auto_scf_c test_auto_scf_hosted_c test_scf_hvp_dense_c test_scf_sym_c \
            test_gasscf_kr_c test_kr_gasscf_public_c test_kr_gasscf_public_hosted_c test_kr_gasscf_pair_reference_c \
            test_threads_env_c test_wfx_roundtrip_c test_wfx_roundtrip_hosted_c
        set -- -R '^(c_conventions|c_lint|c_etags|c_header_cxx17(_hosted)?|c_version_sites|c_vendor_hosted_aim|c_linalg(_hosted|_hosted_internal)?|c_h5(_hosted)?|c_h5_native_mra(_hosted|_incident)?|c_basin_exact_attractor_wrapper_count(_hosted)?|c_basin_population_tolerance|c_h5_topology_count|c_scene_saved_cps|c_diagnostic_current(_hosted)?|c_gasscf_sym_projection_error|c_gasscf_multiroot|c_sym_methane_td|c_gasscf_symmetry_catalog(_hosted)?|c_atomic_ci(_hosted)?|c_auto_scf(_hosted)?|c_scf_hvp_dense|c_scf_sym_methane|c_gasscf_kr|c_kr_gasscf_public(_hosted)?|c_kr_gasscf_pair_reference|c_4c_pair_field_internal|c_4c_pair_modes_internal|c_4c_native_operator(_hosted)?|c_4c_allspace_reference_internal|c_4c_h2_regional_internal|c_maxwell_green_identity|c_regional_green_h2p|c_scalar_tail_enclosure|c_flow_scalar_field_volume|c_logdensity_active_support|c_test_threads(_blas|_(aim|blas)_leading_zero|_invalid_(aim|blas)_[a-z_]+)?|c_wfx_roundtrip(_hosted)?|c_windows_macro_collision_guard|c_clang_no_hdf5)$'
        ;;
    medium)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
        # Bound stale quick labels to two minutes per case; CTest preserves
        # any explicit TIMEOUT already assigned to an individual test.
        set -- --timeout 120 -L '^quick$'
        ;;
    slow)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
        set -- -L '^slow$'
        ;;
    long)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
        set -- -L '^long$'
        ;;
    experimental)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
        export AIM_RUN_EXPERIMENTAL=1
        set -- -L '^experimental$'
        ;;
    focused)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}"
        set -- -R "^${test_regex}$"
        ;;
    sanitizer)
        cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-8}" --target \
            test_fci_stark_c test_response_si_c test_legacy_wall_c test_diagnostic_current_c
        set -- -R '^(c_fci_stark|c_response_si|c_legacy_wall|c_diagnostic_current)$'
        ;;
esac
if [ "$gate" != experimental ]; then
    unset AIM_RUN_EXPERIMENTAL || true
fi
ctest --test-dir "$build" --parallel "${AIM_CTEST_JOBS:-1}" --no-tests=error \
    --output-on-failure --output-junit "$build/forge-$gate.xml" "$@"
