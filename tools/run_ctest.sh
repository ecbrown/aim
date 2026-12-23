#!/bin/sh
# Run CTest with one case at a time by default. Runtime worker counts default to
# the values recorded in the configured build; parallel CTest needs matching
# configure-time PROCESSORS reservations.
# Copyright (C) 2026 Eric C. Brown

set -eu

if [ "$#" -lt 1 ]; then
  printf '%s\n' "usage: $0 BUILD_DIR [ctest options...]" >&2
  exit 2
fi

ctest_build_dir=$1
shift
for ctest_arg do
  case $ctest_arg in
    -j|--parallel|-j[0-9]*|--parallel=*)
      printf '%s\n' "CTest parallel options are controlled by AIM_CTEST_JOBS in this wrapper" >&2
      exit 2
      ;;
  esac
done
cache_file=$ctest_build_dir/CMakeCache.txt
if [ ! -r "$cache_file" ]; then
  printf '%s\n' "CTest build cache not found: $cache_file" >&2
  exit 2
fi

cache_setting() {
  awk -F= -v key="$1" '$1 == key ":STRING" { print substr($0, index($0, "=") + 1); exit }' "$cache_file"
}

normalize_pos_int() {
  var_name=$1
  var_val=$2
  case $var_val in
    ''|*[!0-9]*)
      printf '%s\n' "$var_name must be a positive integer <= INT32_MAX" >&2
      return 2
      ;;
  esac
  while [ "${var_val#0}" != "$var_val" ]; do
    var_val=${var_val#0}
  done
  if [ -z "$var_val" ] || ! awk -v n="$var_val" 'BEGIN { exit !(n >= 1 && n <= 2147483647) }'; then
    printf '%s\n' "$var_name must be a positive integer <= INT32_MAX" >&2
    return 2
  fi
  printf '%s\n' "$var_val"
}

configured_aim_raw=$(cache_setting AIM_TEST_THREAD_COUNT)
configured_blas_raw=$(cache_setting AIM_TEST_BLAS_THREAD_COUNT)
if [ -z "$configured_aim_raw" ] || [ -z "$configured_blas_raw" ]; then
  printf '%s\n' "AIM_TEST_THREAD_COUNT and AIM_TEST_BLAS_THREAD_COUNT must be present in $cache_file" >&2
  exit 2
fi
if ! configured_aim=$(normalize_pos_int AIM_TEST_THREAD_COUNT "$configured_aim_raw"); then exit 2; fi
if ! configured_blas=$(normalize_pos_int AIM_TEST_BLAS_THREAD_COUNT "$configured_blas_raw"); then exit 2; fi

runtime_aim_raw=${AIM_TEST_THREAD_COUNT:-$configured_aim}
runtime_blas_raw=${AIM_TEST_BLAS_THREAD_COUNT:-$configured_blas}
if ! AIM_TEST_THREAD_COUNT=$(normalize_pos_int AIM_TEST_THREAD_COUNT "$runtime_aim_raw"); then exit 2; fi
if ! AIM_TEST_BLAS_THREAD_COUNT=$(normalize_pos_int AIM_TEST_BLAS_THREAD_COUNT "$runtime_blas_raw"); then exit 2; fi

if [ "$configured_aim" -gt 1 ]; then
  aim_reservation=$configured_aim
else
  aim_reservation=2
fi

if [ -n "${AIM_CTEST_JOBS:-}" ]; then
  ctest_jobs_raw=$AIM_CTEST_JOBS
else
  ctest_jobs_raw=1
fi
if ! ctest_jobs=$(normalize_pos_int AIM_CTEST_JOBS "$ctest_jobs_raw"); then exit 2; fi

if [ "$ctest_jobs" -gt 1 ]; then
  if [ "$AIM_TEST_THREAD_COUNT" -gt "$aim_reservation" ]; then
    printf '%s\n' "AIM_TEST_THREAD_COUNT=$AIM_TEST_THREAD_COUNT exceeds the configured per-test PROCESSORS reservation ($aim_reservation); reconfigure the build before parallel CTest" >&2
    exit 2
  fi
  if [ "$AIM_TEST_BLAS_THREAD_COUNT" -gt "$configured_blas" ]; then
    printf '%s\n' "AIM_TEST_BLAS_THREAD_COUNT=$AIM_TEST_BLAS_THREAD_COUNT exceeds the configured per-test PROCESSORS reservation ($configured_blas); reconfigure the build before parallel CTest" >&2
    exit 2
  fi
fi

export AIM_TEST_THREAD_COUNT AIM_TEST_BLAS_THREAD_COUNT
export OMP_NUM_THREADS="$AIM_TEST_THREAD_COUNT"
export OPENBLAS_NUM_THREADS="$AIM_TEST_BLAS_THREAD_COUNT"
export MKL_NUM_THREADS="$AIM_TEST_BLAS_THREAD_COUNT"
export BLIS_NUM_THREADS="$AIM_TEST_BLAS_THREAD_COUNT"
export VECLIB_MAXIMUM_THREADS="$AIM_TEST_BLAS_THREAD_COUNT"

# AIM_CTEST_CPUSET pins the run to a CPU list (taskset syntax, e.g. 24-31 or 0,2,4,6). On a hybrid CPU keep one lane
# homogeneous (performance or efficiency cores only): a pool that spans both waits on its slowest workers.
if [ -n "${AIM_CTEST_CPUSET:-}" ]; then
  case $AIM_CTEST_CPUSET in
    *[!0-9,-]*|,*|-*)
      printf '%s\n' "AIM_CTEST_CPUSET must be a CPU list such as 24-31 or 0,2,4,6" >&2
      exit 2
      ;;
  esac
  if ! command -v taskset >/dev/null 2>&1; then
    printf '%s\n' "AIM_CTEST_CPUSET needs taskset (util-linux)" >&2
    exit 2
  fi
  exec taskset -c "$AIM_CTEST_CPUSET" ctest --test-dir "$ctest_build_dir" --parallel "$ctest_jobs" "$@"
fi
exec ctest --test-dir "$ctest_build_dir" --parallel "$ctest_jobs" "$@"
