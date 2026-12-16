#!/usr/bin/env sh
# tools/run_qc_cmake_queue.sh — Serialized CMake-Pulled QC Host RelWithDebInfo Build & Test Queue
# Usage: sh tools/run_qc_cmake_queue.sh [--build-dir DIR] [--jobs N] [--cc CC] [--build-type TYPE] [--programs "p1 p2"] [--all-programs] [--stage-only] [--stop-on-problem] [--cache-dir LOCAL_MIRRORS] [--status-json FILE]
# Default for v0.0.1: "dirac chronusq openlowdin bagel pybertha pyscf madness qcmaquis elemco lsdalton elk q_e cp2k" (use --all-programs for all source-based hosts).
# Copyright (C) 2026 Eric Brown
# SPDX-License-Identifier: MIT

set -efu

PATH="/opt/local/bin:/usr/local/bin:/usr/pkg/bin:${PATH}"
export PATH

SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
. "${SCRIPT_DIR}/qc_report.sh"
REPO_DIR="$(CDPATH= cd -- "${SCRIPT_DIR}/.." && pwd)"
BUILD_DIR="${REPO_DIR}/build-qc"
JOBS=1
CC_PREF="${CC:-}"
BUILD_TYPE="RelWithDebInfo"
STAGE_ONLY=OFF
PROGRAMS_FILTER="dirac chronusq openlowdin bagel pybertha pyscf madness qcmaquis elemco lsdalton elk q_e cp2k"
ALL_PROGRAMS=0
STATUS_JSON=""
STOP_ON_PROBLEM=0
CACHE_DIR=""

while [ "$#" -gt 0 ]; do
    case "$1" in
        --build-dir)    BUILD_DIR="$2"; shift 2 ;;
        --jobs|-j)      JOBS="$2"; shift 2 ;;
        --cc)           CC_PREF="$2"; shift 2 ;;
        --build-type)   BUILD_TYPE="$2"; shift 2 ;;
        --programs)     PROGRAMS_FILTER="$2"; ALL_PROGRAMS=0; shift 2 ;;
        --all-programs) ALL_PROGRAMS=1; shift 1 ;;
        --stop-on-problem) STOP_ON_PROBLEM=1; shift ;;
        --stage-only)   STAGE_ONLY=ON; shift 1 ;;
        --status-json)  STATUS_JSON="$2"; shift 2 ;;
        --cache-dir)    CACHE_DIR="$2"; shift 2 ;;
        *) echo "Unknown flag: $1" >&2; exit 2 ;;
    esac
done

qc_check_jobs "${JOBS}"
mkdir -p "${BUILD_DIR}/logs"
BUILD_DIR=$(CDPATH= cd -- "${BUILD_DIR}" && pwd)
STATUS_JSON=${STATUS_JSON:-"${BUILD_DIR}/qc_queue_status.json"}
mkdir -p "$(dirname -- "${STATUS_JSON}")"

if [ -z "${CC_PREF}" ]; then
    if [ "$(uname -s)" = "Darwin" ] && [ -x /usr/bin/clang ]; then
        CC_PREF="/usr/bin/clang"
    elif command -v clang >/dev/null 2>&1; then
        CC_PREF="clang"
    elif command -v gcc >/dev/null 2>&1; then
        CC_PREF="gcc"
    else
        CC_PREF="cc"
    fi
fi

GEN_FLAG=""
if command -v ninja >/dev/null 2>&1; then
    GEN_FLAG="-G Ninja"
fi

registry_file="${REPO_DIR}/cmake/aim_qc_programs.cmake"
OUTPUT_ONLY="$(sed -nE 's/^aim_register_qc_program\((AIM_QC_[A-Z0-9_]+).* OUTPUT_ONLY\)$/\1/p' "${registry_file}")"
TOGGLES="$(sed -nE 's/^aim_register_qc_program\((AIM_QC_[A-Z0-9_]+).*\)$/\1/p' "${registry_file}" |
    awk -v local_only="${OUTPUT_ONLY}" 'BEGIN { n = split(local_only, entries); for (i = 1; i <= n; ++i) skip[entries[i]] = 1 } !($0 in skip)')"
QUEUE=${TOGGLES}
if [ "${ALL_PROGRAMS}" -eq 0 ]; then
    QUEUE=""
    set -- ${PROGRAMS_FILTER}
    [ "$#" -gt 0 ] || { echo "No programs selected" >&2; exit 2; }
    for slug do
        opt="AIM_QC_$(printf '%s' "$slug" | LC_ALL=C tr '[:lower:]' '[:upper:]')"
        if printf '%s\n' "${OUTPUT_ONLY}" | grep -Fxq -- "${opt}"; then
            echo "${slug} is registered for future local-output qualification and has no source-build queue entry" >&2
            exit 2
        fi
        printf '%s\n' "${TOGGLES}" | grep -Fxq -- "${opt}" || { echo "Unknown host: ${slug}" >&2; exit 2; }
        case " ${QUEUE} " in
            *" ${opt} "*) ;;
            *) QUEUE="${QUEUE}${QUEUE:+ }${opt}" ;;
        esac
    done
fi

echo "=== AIM QC CMake Queue (build_type=${BUILD_TYPE}, stage_only=${STAGE_ONLY}, jobs=${JOBS}, cc=${CC_PREF}, host=$(uname -s)/$(uname -m)) ==="
echo "Build dir: ${BUILD_DIR}"

total=0
ok_count=0
fail_count=0
# Serialize writers of the per-host build trees, logs, and queue status.
entries_file="${BUILD_DIR}/.queue_entries.tmp"
if ! mkdir "${BUILD_DIR}/.queue.lock"; then
    echo "Queue already locked in ${BUILD_DIR}; check for a live runner before removing the lock." >&2
    exit 1
fi
trap 'rm -f "${entries_file}" "${STATUS_JSON}.tmp.$$"; rmdir "${BUILD_DIR}/.queue.lock"' 0
trap 'exit 1' HUP INT TERM
: > "${entries_file}"

flush_json() {
    tmp_json="${STATUS_JSON}.tmp.$$"
    {
        printf "{\n  \"host\": %s,\n  \"arch\": %s,\n  \"cc\": %s,\n  \"build_type\": %s,\n  \"stage_only\": \"%s\",\n  \"jobs\": %s,\n  \"total\": %d,\n  \"ok\": %d,\n  \"failed\": %d,\n  \"programs\": {\n" \
            "$(qc_json_string "$(uname -s)")" "$(qc_json_string "$(uname -m)")" "$(qc_json_string "${CC_PREF}")" "$(qc_json_string "${BUILD_TYPE}")" "${STAGE_ONLY}" "${JOBS}" "${total}" "${ok_count}" "${fail_count}"
        cat "${entries_file}"
        printf "\n  }\n}\n"
    } > "${tmp_json}"
    mv -f "${tmp_json}" "${STATUS_JSON}"
}

first=1
flush_json
for opt in ${QUEUE}; do
    slug="$(printf "%s" "${opt}" | sed 's/^AIM_QC_//' | tr '[:upper:]' '[:lower:]')"
    total=$((total + 1))
    bdir="${BUILD_DIR}/${slug}"
    logf="${BUILD_DIR}/logs/${slug}.log"
    repf="${bdir}/qc_external/${slug}/src/aim_qc_${slug}-build/qc_host_report.json"
    echo "[${total}] Configuring, building (${BUILD_TYPE}), & testing ${opt} (${slug}) with -j ${JOBS} ..."
    if cmake -S "${REPO_DIR}" -B "${bdir}" ${GEN_FLAG} \
        "-DCMAKE_C_COMPILER=${CC_PREF}" \
        "-DCMAKE_BUILD_TYPE=${BUILD_TYPE}" \
        "-DAIM_QC_BUILD_TYPE=${BUILD_TYPE}" \
        "-DAIM_QC_STAGE_ONLY=${STAGE_ONLY}" \
        "-DAIM_QC_BUILD_JOBS=${JOBS}" -DAIM_QC_ALL=OFF \
        -D"${opt}=ON" "-DAIM_QC_SOURCE_CACHE_DIR=${CACHE_DIR}" \
        > "${logf}" 2>&1 && \
       cmake --build "${bdir}" -j "${JOBS}" --target "aim_qc_${slug}" >> "${logf}" 2>&1; then
        st="passed"
        [ "${STAGE_ONLY}" = "ON" ] && st="staged_ok"
        ok_count=$((ok_count + 1))
    else
        st="failed"
        fail_count=$((fail_count + 1))
    fi
    echo "    -> ${opt}: ${st} (log: ${logf})"
    if [ "${first}" -eq 0 ]; then
        printf ",\n" >> "${entries_file}"
    fi
    first=0
    printf "    \"%s\": {\"option\": \"%s\", \"status\": \"%s\", \"log\": %s, \"report\": %s}" \
        "${slug}" "${opt}" "${st}" "$(qc_json_string "${logf}")" "$(qc_json_string "${repf}")" >> "${entries_file}"
    flush_json
    if [ "${STOP_ON_PROBLEM}" -eq 1 ] && [ "${fail_count}" -gt 0 ]; then break; fi
done

echo "=== Queue Complete: ${ok_count}/${total} succeeded, ${fail_count} failed ==="
[ "${fail_count}" -eq 0 ] && [ "${total}" -gt 0 ]
