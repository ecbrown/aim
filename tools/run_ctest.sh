#!/bin/sh
# Run CTest across the host's available processors, honoring an explicit cap.
# Copyright (C) 2026 Eric C. Brown

set -eu

if [ "$#" -lt 1 ]; then
  printf '%s\n' "usage: $0 BUILD_DIR [ctest options...]" >&2
  exit 2
fi

ctest_build_dir=$1
shift

if [ -n "${AIM_CTEST_JOBS:-}" ]; then
  ctest_jobs=$AIM_CTEST_JOBS
elif command -v nproc >/dev/null 2>&1; then
  ctest_jobs=$(nproc)
elif command -v getconf >/dev/null 2>&1; then
  ctest_jobs=$(getconf _NPROCESSORS_ONLN)
else
  ctest_jobs=1
fi

case $ctest_jobs in
  ''|*[!0-9]*) printf '%s\n' "AIM_CTEST_JOBS must be a positive integer" >&2; exit 2 ;;
esac
if [ "$ctest_jobs" -lt 1 ]; then
  printf '%s\n' "AIM_CTEST_JOBS must be a positive integer" >&2
  exit 2
fi

exec ctest --test-dir "$ctest_build_dir" --parallel "$ctest_jobs" "$@"
