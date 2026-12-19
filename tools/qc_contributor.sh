#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

set -eu

tool_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
aim_source=$(CDPATH= cd -- "${tool_dir}/.." && pwd)
. "${tool_dir}/qc_report.sh"

usage() {
    cat <<'EOF'
Usage: sh tools/qc_contributor.sh HOST [--jobs N] [--prepare]
       sh tools/qc_contributor.sh HOST --replay /path/to/state.wfx

Hosts: dirac chronusq openlowdin bagel pybertha pyscf madness qcmaquis elemco lsdalton
       elk quantum-espresso cp2k
The default builds AIM and the host, then runs the native tests one at a time.
--prepare fetches the integration source only. --replay analyzes one exported state.
Set AIM_QC_GIT_BASE_URL for a Git mirror or AIM_QC_SOURCE for your own checkout.
See docs/qc-contributing.md for prerequisites, results, and how to submit a fix.
EOF
}

case "${1:-}" in
    ''|--help|-h) usage; exit 0 ;;
    dirac|chronusq|bagel|pybertha|pyscf|madness|qcmaquis|lsdalton|elk|cp2k) repo=$1 ;;
    quantum-espresso) repo=q-e ;;
    openlowdin) repo=openLOWDIN ;;
    elemco) repo=ElemCo.jl ;;
    *) usage >&2; exit 2 ;;
esac
host=$1
slug=${host}
[ "${host}" != quantum-espresso ] || slug=q_e
shift
jobs=${AIM_QC_BUILD_JOBS:-1}
action=suite
input=
while [ "$#" -gt 0 ]; do
    case "$1" in
        --jobs) jobs=${2:?Specify a build job count}; shift 2 ;;
        --prepare) [ "${action}" = suite ] || { usage >&2; exit 2; }; action=prepare; shift ;;
        --replay)
            [ "${action}" = suite ] || { usage >&2; exit 2; }
            action=replay; input=${2:?Specify a native AIM export}; shift 2 ;;
        *) usage >&2; exit 2 ;;
    esac
done
qc_check_jobs "${jobs}"
threads=${AIM_QC_THREADS:-1}
qc_check_jobs "${threads}"

work="${aim_source}/build-qc-${host}"
aim_build="${work}/aim"
host_build="${work}/native"
mkdir -p "${work}"
if ! mkdir "${work}/.running"; then
    printf 'A run already owns %s. If it ended abruptly, remove the empty .running directory.\n' "${work}" >&2
    exit 1
fi
trap 'rmdir "${work}/.running"' 0
trap 'exit 1' HUP INT TERM

checkout=${AIM_QC_SOURCE:-"${work}/host"}
if [ "${action}" != replay ]; then
    if [ -z "${AIM_QC_SOURCE:-}" ]; then
        if [ ! -e "${checkout}/.git" ]; then
            base=${AIM_QC_GIT_BASE_URL:-https://github.com/ecbrown}
            GIT_TERMINAL_PROMPT=0 git clone --branch aim \
                "${base%/}/${repo}.git" "${checkout}"
        elif [ "$(git -C "${checkout}" rev-parse --is-shallow-repository)" = true ]; then
            GIT_TERMINAL_PROMPT=0 git -C "${checkout}" fetch --unshallow --tags origin \
                '+refs/heads/*:refs/remotes/origin/*'
            git -C "${checkout}" config --replace-all remote.origin.fetch \
                '+refs/heads/*:refs/remotes/origin/*'
        fi
        git -C "${checkout}" submodule update --init --recursive --no-recommend-shallow
    fi
    checkout=$(CDPATH= cd -- "${checkout}" && pwd)
    revision=$(git -C "${checkout}" rev-parse --verify HEAD)
    printf 'Host source %s at %s\n' "${checkout}" "${revision}"
    [ "${action}" != prepare ] || exit 0
fi

receipt=$(mktemp -d "${work}/run.XXXXXXXX")
printf 'Results will be written to %s\n' "${receipt}"
{
    printf 'action %s\nhost %s\n' "${action}" "${host}"
    printf 'aim_commit %s\n' "$(git -C "${aim_source}" rev-parse HEAD)"
    if [ "${action}" = suite ]; then
        printf 'host_commit %s\nhost_source %s\n' "${revision}" "${checkout}"
    fi
    printf 'build_jobs %s\nthreads_per_case %s\n' "${jobs}" "${threads}"
    uname -srm
} > "${receipt}/revisions.txt"
git -C "${aim_source}" status --short > "${receipt}/aim-worktree.txt"
if [ "${action}" = suite ]; then
    git -C "${checkout}" status --short > "${receipt}/host-worktree.txt"
fi

run_logged() {
    log=$1
    shift
    printf '%s\n' "Running $1. Log: ${log}"
    if "$@" > "${log}" 2>&1; then return 0; else result=$?; fi
    tail -n 30 "${log}" >&2
    printf 'Exit %d. Full log: %s\n' "${result}" "${log}" >&2
    return "${result}"
}

run_logged "${receipt}/aim-configure.log" cmake -S "${aim_source}" -B "${aim_build}" \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo -DAIM_ENABLE_HDF5=ON
run_logged "${receipt}/aim-build.log" cmake --build "${aim_build}" -j "${jobs}" \
    --config RelWithDebInfo --target aim_cli aim_hosted_bundle
aim_cli="${aim_build}/bin/aim"
"${aim_cli}" --version >> "${receipt}/revisions.txt"
cmake -E sha256sum "${aim_cli}" "${aim_build}/hosted/aim.c" "${aim_build}/hosted/aim.h" \
    > "${receipt}/aim.sha256"
export OMP_NUM_THREADS="${threads}" JULIA_NUM_THREADS="${threads}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 AIM_CTEST_JOBS=1

if [ "${action}" = replay ]; then
    case "${input}" in
        *.wfx|*.aimh5|*.h5) export_copy="${receipt}/input.${input##*.}" ;;
        *) printf 'Choose a .wfx, .aimh5, or .h5 state export.\n' >&2; exit 2 ;;
    esac
    cp -- "${input}" "${export_copy}"
    cmake -E sha256sum "${export_copy}" > "${receipt}/input.sha256"
    run_logged "${receipt}/input-inspect.log" "${aim_cli}" inspect "${export_copy}"
    run_logged "${receipt}/analysis.log" "${aim_cli}" run "${export_copy}" --cpus "${threads}" \
        --bie auto --aimh5 "${receipt}/result.aimh5" --json "${receipt}/result.json"
    run_logged "${receipt}/result-audit.log" "${aim_cli}" verify --audit "${receipt}/result.aimh5"
    printf 'AIM analysis and audit complete. See %s/result.json\n' "${receipt}"
    exit 0
fi

result=0
for file in qc_host_report.json qc_test_output.log qc_native_tests.xml; do
    rm -f "${host_build}/${file}"
done
run_logged "${receipt}/host.log" sh "${tool_dir}/build_and_test_qc_host.sh" \
    --slug "${slug}" --src-dir "${checkout}" --build-dir "${host_build}" \
    --aim-build "${aim_build}" --build-type RelWithDebInfo --jobs "${jobs}" --test-scope native \
    || result=$?
for file in qc_host_report.json qc_test_output.log qc_native_tests.xml; do
    if [ -f "${host_build}/${file}" ]; then cp "${host_build}/${file}" "${receipt}/${file}"; fi
done
printf 'Host run exit %d. Results: %s\n' "${result}" "${receipt}"
exit "${result}"
