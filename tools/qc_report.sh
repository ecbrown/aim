# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Quote one shell argument as a JSON string. Preserve embedded and trailing
# newlines, quotes, backslashes and control characters in paths and notes.
qc_json_string() {
    printf '%s\n' "$1" | LC_ALL=C awk '
        BEGIN {
            printf "\""
            for (i = 1; i < 32; i++) escaped[sprintf("%c", i)] = sprintf("\\u%04x", i)
            escaped["\""] = "\\\""
            escaped["\\"] = "\\\\"
        }
        NR > 1 { printf "\\n" }
        {
            for (i = 1; i <= length($0); i++) {
                c = substr($0, i, 1)
                printf "%s", (c in escaped ? escaped[c] : c)
            }
        }
        END { printf "\"" }
    '
}

qc_check_jobs() {
    case "$1" in
        ''|0*|*[!0-9]*) echo "Expected a positive integer for --jobs" >&2; return 2 ;;
    esac
}
