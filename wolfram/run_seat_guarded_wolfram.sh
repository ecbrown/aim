#!/usr/bin/env bash
# Copyright (C) 2026 Eric Brown
# Polite 4-seat WolframKernel license guard (wolfram-lualatex.md Section 1, CONVENTIONS.md Section 1)
# Never kills sibling kernels; waits while >= 4 WolframKernel processes are active and retries rc == 85.
set -euo pipefail

WOLFRAM_BIN="$1"
WLS_SCRIPT="$2"
shift 2

for attempt in 1 2 3 4 5; do
  # Count only kernels that hold a license seat: the -sandbox helper kernels that LLMSynthesize starts run on the
  # Player license and take no seat. ps -eo args= works on Linux, macOS and the BSDs; counted with wc, since grep
  # exits 1 when nothing matches.
  while [ "$(( $({ ps -eo args= | grep -E '^[^ ]*WolframKernel( |$)' | grep -v -- '-sandbox' || true; } | wc -l) ))" -ge 4 ]; do
    sleep 1
  done
  set +e
  "${WOLFRAM_BIN}" -noprompt -script "${WLS_SCRIPT}" "$@"
  rc=$?
  set -e
  if [ "${rc}" -eq 0 ]; then
    exit 0
  fi
  if [ "${rc}" -ne 85 ]; then
    exit "${rc}"
  fi
  sleep 2
done
exit 85
