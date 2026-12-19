#!/bin/sh
# check_clang_no_hdf5.sh -- every library source compiles warning-free under clang without HDF5.
#
# The macOS hosted bundle is built by Apple clang, which warns about a file-scope static function no function of the
# build calls (-Wunused-function) where gcc does not, and a build without HDF5 leaves the functions of the HDF5 regions
# unused (B28). This is that configuration with the project warning flags, checked wherever a clang is installed.
#
# (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
# usage: check_clang_no_hdf5.sh <clang> <source directory>
set -u
clang_exe=${1:?usage: check_clang_no_hdf5.sh <clang> <source directory>}
src=${2:?usage: check_clang_no_hdf5.sh <clang> <source directory>}
status=0
for f in "$src"/src/*.c; do
  case $f in
    */aim_wasm.c) continue ;; # the WebAssembly front end has its own toolchain and headers
  esac
  if ! out=$("$clang_exe" -std=c17 -Wall -Wextra -Wpedantic -Werror=vla -Werror -ffp-contract=off -fsyntax-only \
             -D_POSIX_C_SOURCE=200809L '-DAIM_CLI_NAME="aim"' -I"$src/include" -I"$src/src" "$f" 2>&1); then
    printf 'FAIL %s\n%s\n' "$f" "$out"
    status=1
  fi
done
exit $status
