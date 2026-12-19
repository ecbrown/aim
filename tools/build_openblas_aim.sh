#!/bin/sh
# Build the pinned, patched OpenBLAS shared library outside the AIM checkout.
# Copyright (C) 2026 Eric C. Brown

set -eu

if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
  printf '%s\n' "usage: $0 OPENBLAS_SOURCE_DIR INSTALL_PREFIX [CMAKE]" >&2
  exit 2
fi

openblas_source_dir=$1
openblas_install_prefix=$2
openblas_cmake=${3:-cmake}
openblas_build_dir="${openblas_install_prefix}-build"
openblas_generator=${AIM_OPENBLAS_GENERATOR:-Ninja}
openblas_jobs=${AIM_OPENBLAS_JOBS:-8}
openblas_threads=${AIM_OPENBLAS_THREADS:-}
openblas_commit=e0166008be8e466242aa76b2ff75ce3f0fbf574a
openblas_repo=https://github.com/OpenMathLib/OpenBLAS.git
aim_root=$(cd "$(dirname "$0")/.." && pwd)

if [ ! -d "$openblas_source_dir/.git" ]; then
  if [ -e "$openblas_source_dir" ]; then
    printf '%s\n' "OpenBLAS source path exists but is not a Git checkout: $openblas_source_dir" >&2
    exit 2
  fi
  git clone --depth 1 --branch v0.3.34 "$openblas_repo" "$openblas_source_dir"
fi

openblas_head=$(git -C "$openblas_source_dir" rev-parse HEAD)
if [ "$openblas_head" != "$openblas_commit" ]; then
  printf '%s\n' "Expected OpenBLAS v0.3.34 at $openblas_commit; found $openblas_head" >&2
  exit 2
fi
if ! git -C "$openblas_source_dir" diff --quiet -- . ':(exclude)interface/gemm_batch.c'; then
  printf '%s\n' "Refusing an OpenBLAS checkout with unrelated tracked edits" >&2
  exit 2
fi

"$openblas_cmake" "-DSOURCE_DIR=$openblas_source_dir" -P "$aim_root/cmake/aim_patch_openblas_batch.cmake"
set -- -S "$openblas_source_dir" -B "$openblas_build_dir" -G "$openblas_generator" \
  -DCMAKE_BUILD_TYPE=Release \
  "-DCMAKE_INSTALL_PREFIX=$openblas_install_prefix" \
  -DBUILD_SHARED_LIBS=ON -DBUILD_STATIC_LIBS=OFF \
  -DBUILD_WITHOUT_LAPACK=OFF -DBUILD_WITHOUT_LAPACKE=OFF -DBUILD_TESTING=OFF \
  -DBUILD_SINGLE=ON -DBUILD_DOUBLE=ON -DBUILD_COMPLEX=ON -DBUILD_COMPLEX16=ON \
  -DDYNAMIC_ARCH=ON -DUSE_OPENMP=OFF -DUSE_THREAD=ON -DUSE_LOCKING=ON
if [ -n "$openblas_threads" ]; then
  case $openblas_threads in
    *[!0-9]*) printf '%s\n' "AIM_OPENBLAS_THREADS must be a positive integer" >&2; exit 2 ;;
  esac
  if [ "$openblas_threads" -lt 1 ]; then
    printf '%s\n' "AIM_OPENBLAS_THREADS must be a positive integer" >&2
    exit 2
  fi
  set -- "$@" "-DNUM_THREADS=$openblas_threads"
fi
# Threaded OpenBLAS handles large standalone GEMMs. When AIM owns outer workers,
# the caller can set OPENBLAS_NUM_THREADS=1; the locking build remains safe for
# concurrent calls from those workers. The default maximum tracks this host's CPUs.
"$openblas_cmake" "$@"
"$openblas_cmake" --build "$openblas_build_dir" --target openblas_shared --parallel "$openblas_jobs"
"$openblas_cmake" --install "$openblas_build_dir" --prefix "$openblas_install_prefix"
