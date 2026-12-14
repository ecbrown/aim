#!/bin/sh
# Copyright (C) 2026 Eric Brown
# The tests that run the lines a change touches, as an expression for ctest -R, from the per-test line maps of a
# coverage build (tools/coverage_report.sh). The maps hold the line numbers of the revision the coverage build was
# made from, so give that revision: changes are read with git diff against it, on its side of each hunk.
#
#   a change under src/*.c          the tests that run a changed line (or, for an insertion, a line next to it)
#   a change to a test's source     the tests built from it
#   a header, CMake or build tool   every test
#   anything else                   no test
#
# Each selected test brings its amalgamated twin. Example:
#   ctest --test-dir build/dev -R "$(tools/select_tests.sh build/coverage HEAD)"
#
# Usage: tools/select_tests.sh COVERAGE_BUILD_DIR [GIT_REVISION]   (default HEAD)
# SPDX-License-Identifier: MIT
set -eu
B=${1:?usage: tools/select_tests.sh COVERAGE_BUILD_DIR [GIT_REVISION]}
REV=${2:-HEAD}
SRC=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$B/CMakeCache.txt")
[ -d "$B/coverage/tests" ] || { echo "no per-test lines in $B: run tools/coverage_report.sh $B" >&2; exit 1; }

# file:line on the side of REV for every changed line of tracked files (the prefixes are given explicitly, since a
# user's diff.mnemonicPrefix or diff.noprefix would change them)
changed=$(git -C "$SRC" diff --no-ext-diff --no-color --no-renames --src-prefix=a/ --dst-prefix=b/ -U0 "$REV" -- . | awk '
    /^--- / {file = substr($0, 5); sub(/^a\//, "", file); next}
    /^@@ / {split($2, o, ","); start = substr(o[1], 2) + 0; n = (o[2] == "") ? 1 : o[2] + 0
            if (n == 0) {print file ":" start; print file ":" start + 1}
            else for (i = 0; i < n; ++i) print file ":" start + i}')
[ -n "$changed" ] || { echo "no changes against $REV" >&2; echo '^$'; exit 0; }

all=0
picked=""
for f in $(printf '%s\n' "$changed" | cut -d: -f1 | sort -u); do
    case "$f" in
        include/* | src/*.h | tests/*.h | CMakeLists.txt | cmake/* | tools/amalgamate_aim.cmake) all=1 ;;
        tests/*.c)
            stem=$(basename "$f" .c)
            picked="$picked $(ctest --test-dir "$B" -N -V 2>/dev/null | awk -v a="/${stem}_c" -v b="/${stem}_amalg_internal_c" '
                /Test command:/ {cmd = $4}
                /Test +#[0-9]+:/ {if (substr(cmd, length(cmd) - length(a) + 1) == a ||
                                      substr(cmd, length(cmd) - length(b) + 1) == b) print $3}')" ;;
    esac
done
if [ "$all" = 1 ]; then
    echo '.'
    exit 0
fi

patterns=$(mktemp)
trap 'rm -f "$patterns"' EXIT
printf '%s\n' "$changed" | grep '^src/.*\.c:' > "$patterns" || true
if [ -s "$patterns" ]; then
    picked="$picked $(grep -lxF -f "$patterns" "$B"/coverage/tests/*.lines 2>/dev/null | sed 's|.*/||; s|\.lines$||' || true)"
fi
names=$(for t in $picked; do echo "$t"; echo "${t%_amalgamated}_amalgamated"; done | sort -u)
if [ -z "$names" ]; then
    echo "no test runs the changed lines" >&2
    echo '^$'
    exit 0
fi
printf '^(%s)$\n' "$(printf '%s\n' "$names" | sed 's/\./\\./g' | paste -sd '|' -)"
