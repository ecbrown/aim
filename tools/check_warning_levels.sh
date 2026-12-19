#!/bin/sh
# check_warning_levels.sh -- the library compiles warning-free at -O0, -O1, -Os and -O3, not only at the build type's level.
#
# The product builds at -O2, where GCC's range analysis proves bounds that it cannot prove at other levels: GCC 16 stopped
# the -O0 build at -Werror=format-truncation, and -O1 and -O3 found three more (B32). The aim_check_<level> object
# libraries compile every library source with the flags and definitions of the library target and nothing is linked. The
# job count is the configured one, lowered by AIM_TEST_THREAD_COUNT when that is set (the CTest wrapper sets it).
#
# (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
# usage: check_warning_levels.sh <cmake> <build directory> <default job count>
set -u
cmake_exe=${1:?usage: check_warning_levels.sh <cmake> <build directory> <default job count>}
build=${2:?usage: check_warning_levels.sh <cmake> <build directory> <default job count>}
jobs=${AIM_TEST_THREAD_COUNT:-${3:-1}}
case $jobs in
  ''|*[!0-9]*|0) printf '%s\n' "job count must be a positive integer: $jobs" >&2; exit 2 ;;
esac
exec "$cmake_exe" --build "$build" --parallel "$jobs" --target aim_check_O0 aim_check_O1 aim_check_Os aim_check_O3
