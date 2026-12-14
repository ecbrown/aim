#!/bin/sh
# Copyright (C) 2026 Eric Brown
# Coverage of the library by the tests, from a build configured with -DAIM_ENABLE_COVERAGE=ON after ctest ran in it.
#
#   coverage/summary.txt               line, function, region and branch coverage of each file under src/
#   coverage/uncovered_functions.txt   the functions under src/ that no test runs
#   coverage/tests/<test>.lines        the lines under src/ that each test runs, as file:line (tools/select_tests.sh)
#
# Usage: tools/coverage_report.sh BUILD_DIR. Set LLVM_PROFDATA and LLVM_COV to use other versions of the tools.
# SPDX-License-Identifier: MIT
set -eu
B=${1:?usage: tools/coverage_report.sh BUILD_DIR}
cd "$B"
LLVM_PROFDATA=${LLVM_PROFDATA:-llvm-profdata}
LLVM_COV=${LLVM_COV:-llvm-cov}
SRC=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' CMakeCache.txt)
grep -q '^AIM_ENABLE_COVERAGE:BOOL=ON' CMakeCache.txt || { echo "$B is not a coverage build" >&2; exit 1; }
ls coverage/*.profraw >/dev/null 2>&1 || { echo "no profiles in $B/coverage: run ctest first" >&2; exit 1; }

# The library, then every test executable linked against it; the amalgamated twins carry their own copy of the
# library (build/amalgamation/aim.c), so they are left out of the coverage of src/.
lib=$(ls libaim.so.*.*.* libaim.*.*.*.dylib 2>/dev/null | head -n 1)
objects=""
for f in test_*_c example_*_c; do
    case "$f" in *_amalg_internal_c) continue ;; esac
    [ -f "$f" ] && [ -x "$f" ] && objects="$objects -object=$f"
done
ignore='(/tests/|/examples/|/amalgamation/|/_deps/)'

"$LLVM_PROFDATA" merge -sparse coverage/*.profraw -o coverage/all.profdata
# shellcheck disable=SC2086
"$LLVM_COV" report "$lib" $objects -instr-profile=coverage/all.profdata -ignore-filename-regex="$ignore" \
    > coverage/summary.txt
# shellcheck disable=SC2086
"$LLVM_COV" export -format=lcov "$lib" $objects -instr-profile=coverage/all.profdata \
    -ignore-filename-regex="$ignore" |
    awk -v src="$SRC/" '
        # A static function appears once per translation unit that compiles it, named "unit.c:name" (the static
        # inline helpers of aim_internal.h in every unit): it is uncovered only if no copy runs.
        /^SF:/ {file = substr($0, 4); if (index(file, src) == 1) file = substr(file, length(src) + 1); delete line}
        /^FN:/ {s = substr($0, 4); i = index(s, ","); line[substr(s, i + 1)] = substr(s, 1, i - 1)}
        /^FNDA:/ {s = substr($0, 6); i = index(s, ","); name = substr(s, i + 1); base = name; sub(/^.*:/, "", base)
                  key = file ":" base
                  if (!(key in runs)) {runs[key] = 0; where[key] = file ":" line[name] ": " base}
                  runs[key] += substr(s, 1, i - 1)}
        END {for (key in runs) if (runs[key] == 0) print where[key]}' |
    sort > coverage/uncovered_functions.txt

# The lines each test runs: one profile per test (several processes of one test are merged).
rm -rf coverage/tests
mkdir -p coverage/tests
for t in $(ls coverage/*.profraw | sed 's|^coverage/||; s|\.[0-9]*\.profraw$||' | sort -u); do
    case "$t" in *_amalgamated) continue ;; esac
    "$LLVM_PROFDATA" merge -sparse coverage/"$t".*.profraw -o coverage/tests/"$t".profdata
    # shellcheck disable=SC2086
    "$LLVM_COV" export -format=lcov "$lib" $objects -instr-profile=coverage/tests/"$t".profdata \
        -ignore-filename-regex="$ignore" |
        awk -v src="$SRC/" '
            /^SF:/ {file = substr($0, 4); if (index(file, src) == 1) file = substr(file, length(src) + 1)}
            /^DA:/ {split(substr($0, 4), a, ","); if (a[2] + 0 > 0) print file ":" a[1]}' > coverage/tests/"$t".lines
    rm -f coverage/tests/"$t".profdata
done
cat coverage/summary.txt
echo "uncovered functions: $(wc -l < coverage/uncovered_functions.txt) (coverage/uncovered_functions.txt)"
echo "per-test lines: $(ls coverage/tests | wc -l) tests (coverage/tests/)"
