#!/bin/sh
# Generate a CSV grid comparing AIM's selected BLAS provider with its internal C17 kernels.
# Copyright (C) 2026 Eric C. Brown

set -eu

root=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
build=${1:-"$root/build-dev"}
output=${2:-"$root/upload/blas_timing_grid.csv"}
external="$build/aim_linalg_bench_external"
internal="$build/aim_linalg_bench_internal"

if [ ! -x "$external" ] || [ ! -x "$internal" ]; then
    printf '%s\n' "Build with -DAIM_BUILD_LINALG_BENCH=ON before running this script." >&2
    exit 2
fi

if [ -r /sys/devices/system/cpu/online ]; then
    cpu_count=$(awk '{
        total = 0
        count = split($0, spans, ",")
        for (i = 1; i <= count; ++i) {
            bounds = split(spans[i], endpoints, "-")
            if (bounds == 2) total += endpoints[2] - endpoints[1] + 1
            else total += 1
        }
        print total
    }' /sys/devices/system/cpu/online)
else
    cpu_count=$(getconf _NPROCESSORS_ONLN 2>/dev/null || printf '1\n')
fi
case "$cpu_count" in
    ''|*[!0-9]*) cpu_count=1 ;;
esac
if [ "$cpu_count" -lt 1 ]; then cpu_count=1; fi

if [ -n "${AIM_BENCH_THREADS:-}" ]; then
    thread_list=$AIM_BENCH_THREADS
else
    thread_list=
    n=1
    while [ "$n" -lt "$cpu_count" ]; do
        thread_list="$thread_list $n"
        n=$((n * 2))
    done
    case " $thread_list " in
        *" $cpu_count "*) ;;
        *) thread_list="$thread_list $cpu_count" ;;
    esac
fi

mkdir -p "$(dirname "$output")"
{
    printf '# host=%s\n' "$(hostname 2>/dev/null || uname -n)"
    printf '# os=%s\n' "$(uname -srm)"
    if [ -r /etc/os-release ]; then
        os_name=$(sed -n 's/^PRETTY_NAME=//p' /etc/os-release | sed 's/^"//;s/"$//' | head -n 1)
        os_like=$(sed -n 's/^ID_LIKE=//p' /etc/os-release | sed 's/^"//;s/"$//' | head -n 1)
        if [ -n "$os_name" ]; then printf '# distribution=%s\n' "$os_name"; fi
        case "$os_like" in
            *arch*) printf '# base_distribution=Arch Linux\n' ;;
        esac
    fi
    if [ -r /proc/cpuinfo ]; then
        cpu_model=$(awk -F: '/^model name[[:space:]]*:/ { sub(/^[[:space:]]+/, "", $2); print $2; exit }' /proc/cpuinfo)
        if [ -n "$cpu_model" ]; then printf '# cpu_model=%s\n' "$cpu_model"; fi
    fi
    if [ -r "$build/aim_linalg_bench_metadata.txt" ]; then
        while IFS= read -r metadata_line; do
            printf '# %s\n' "$metadata_line"
        done < "$build/aim_linalg_bench_metadata.txt"
    else
        printf '# provider_metadata=unavailable; reconfigure with AIM_BUILD_LINALG_BENCH=ON\n'
    fi
    printf '# online_cpus=%s\n' "$cpu_count"
    printf '# thread_counts=%s\n' "$thread_list"
    printf '# timing=wall_clock; per-row duration target 75 ms, capped at 5e10 flop and 200000 calls\n'
    printf '# columns=tier,blas_int_bits,n,batch,threads,dynamic,iterations,ns_per_gemm,gflops,checksum\n'
    printf 'tier,blas_int_bits,n,batch,threads,dynamic,iterations,ns_per_gemm,gflops,checksum\n'
} > "$output"

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 AIM_BENCH_DYNAMIC=internal \
    OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE "$internal" 1 >> "$output"

for threads in $thread_list; do
    for dynamic in TRUE FALSE; do
        OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads" \
            AIM_BENCH_DYNAMIC="$dynamic" OMP_DYNAMIC="$dynamic" MKL_DYNAMIC="$dynamic" \
            "$external" "$threads" >> "$output"
    done
done

printf 'Wrote timing grid: %s\n' "$output"
