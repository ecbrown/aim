#!/bin/sh
# aim_bsd_vm.sh — Manage and run CMake/CTest on aim BSD KVM virtual machines
# Supported guests: aim_freebsd, aim_openbsd, aim_netbsd, aim_dragonflybsd
# Hardware envelope: 4 vCPUs, 8192 MiB RAM, raw NOCOW + io_uring + virtio-blk/net
# Copyright (C) 2026 Eric Brown
# SPDX-License-Identifier: MIT

set -eu

VIRSH_URI="${AIM_VM_LIBVIRT_URI:-qemu:///system}"
REQ_VCPUS="${AIM_VM_VCPUS:-4}"
REQ_RAM_MIB="${AIM_VM_RAM_MIB:-8192}"
ALL_VMS="aim_freebsd aim_openbsd aim_netbsd aim_dragonflybsd"

usage() {
  cat <<'EOF' >&2
Usage: aim_bsd_vm.sh <command> [args...]
Commands:
  status [vm...]                       Show libvirt state, vCPU/RAM cap, and SSH reachability
  start [vm...]                        Enforce caps and start VM(s)
  stop [vm...]                         Gracefully shut down VM(s)
  ensure-up <vm> [timeout_s]           Ensure VM is running and SSH is ready
  ssh <vm> [cmd...]                    Run command over SSH on VM
  sync-and-test <vm> <src_dir> [jobs]  Rsync source, configure, build, and run CTest on VM
EOF
  exit 2
}

vm_ip() {
  case "$1" in
    aim_freebsd)      printf '%s\n' "192.168.122.201" ;;
    aim_openbsd)      printf '%s\n' "192.168.122.202" ;;
    aim_netbsd)       printf '%s\n' "192.168.122.203" ;;
    aim_dragonflybsd) printf '%s\n' "192.168.122.204" ;;
    *)
      echo "aim_bsd_vm.sh: unknown VM '$1'" >&2
      exit 1
      ;;
  esac
}

ssh_run() {
  vm="$1"
  shift
  ip=$(vm_ip "$vm")
  ssh \
    -o BatchMode=yes \
    -o ConnectTimeout=5 \
    -o StrictHostKeyChecking=accept-new \
    -o User=ecbrown \
    -o IdentityFile="${HOME}/.ssh/id_ed25519" \
    "$ip" "$@"
}

check_vm_caps() {
  vm="$1"
  info=$(virsh -c "$VIRSH_URI" dominfo "$vm" 2>/dev/null) || {
    echo "aim_bsd_vm.sh: libvirt domain '$vm' is not defined on $VIRSH_URI" >&2
    exit 1
  }
  vcpus=$(printf '%s\n' "$info" | awk -F: '/^CPU\(s\):/{gsub(/^[ \t]+/, "", $2); print $2; exit}')
  maxmem_kib=$(printf '%s\n' "$info" | awk -F: '/^Max memory:/{gsub(/[^0-9]/, "", $2); print $2; exit}')
  req_kib=$((REQ_RAM_MIB * 1024))
  if [ "${vcpus:-0}" -ne "$REQ_VCPUS" ] || [ "${maxmem_kib:-0}" -ne "$req_kib" ]; then
    echo "aim_bsd_vm.sh: $vm caps mismatch (got ${vcpus:-?} vCPU, ${maxmem_kib:-?} KiB; expected ${REQ_VCPUS} vCPU, ${req_kib} KiB)" >&2
    exit 1
  fi
}

vm_state() {
  virsh -c "$VIRSH_URI" domstate "$1" 2>/dev/null | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//'
}

ensure_net_default() {
  if ! virsh -c "$VIRSH_URI" net-info default 2>/dev/null | grep -q 'Active:[[:space:]]*yes'; then
    virsh -c "$VIRSH_URI" net-start default >/dev/null
  fi
}

ensure_up() {
  vm="$1"
  timeout_s="${2:-120}"
  check_vm_caps "$vm"
  ensure_net_default
  st=$(vm_state "$vm")
  if [ "$st" != "running" ]; then
    virsh -c "$VIRSH_URI" start "$vm" >/dev/null
  fi
  i=0
  while [ "$i" -lt "$timeout_s" ]; do
    if ssh_run "$vm" "true" >/dev/null 2>&1; then
      return 0
    fi
    sleep 2
    i=$((i + 2))
  done
  echo "aim_bsd_vm.sh: timed out waiting for SSH on $vm ($(vm_ip "$vm"))" >&2
  return 1
}

cmd_status() {
  targets="${*:-$ALL_VMS}"
  for vm in $targets; do
    if ! virsh -c "$VIRSH_URI" dominfo "$vm" >/dev/null 2>&1; then
      printf '%-18s state=undefined\n' "$vm"
      continue
    fi
    info=$(virsh -c "$VIRSH_URI" dominfo "$vm")
    st=$(printf '%s\n' "$info" | awk -F: '/^State:/{gsub(/^[ \t]+/, "", $2); print $2; exit}')
    vcpus=$(printf '%s\n' "$info" | awk -F: '/^CPU\(s\):/{gsub(/^[ \t]+/, "", $2); print $2; exit}')
    mem_kib=$(printf '%s\n' "$info" | awk -F: '/^Max memory:/{gsub(/[^0-9]/, "", $2); print $2; exit}')
    mem_mib=$((mem_kib / 1024))
    ip=$(vm_ip "$vm")
    if [ "$st" = "running" ] && u=$(ssh_run "$vm" "uname -srpm" 2>/dev/null); then
      printf '%-18s state=%-10s vcpus=%s ram=%sMiB ip=%-15s ssh=ok (%s)\n' "$vm" "$st" "$vcpus" "$mem_mib" "$ip" "$u"
    else
      printf '%-18s state=%-10s vcpus=%s ram=%sMiB ip=%-15s ssh=down\n' "$vm" "$st" "$vcpus" "$mem_mib" "$ip"
    fi
  done
}

cmd_start() {
  targets="${*:-$ALL_VMS}"
  for vm in $targets; do
    ensure_up "$vm" 120
    echo "$vm: running (4 vCPU, 8192 MiB RAM)"
  done
}

cmd_stop() {
  targets="${*:-$ALL_VMS}"
  for vm in $targets; do
    st=$(vm_state "$vm")
    if [ "$st" = "running" ]; then
      virsh -c "$VIRSH_URI" shutdown "$vm" >/dev/null || true
    fi
  done
}

cmd_sync_and_test() {
  vm="$1"
  src_dir="$2"
  jobs="${3:-$REQ_VCPUS}"
  ensure_up "$vm" 120
  ip=$(vm_ip "$vm")

  rsync -az --delete \
    --exclude='/build*' \
    --exclude='/upload' \
    --exclude='/.git' \
    --exclude='/_deps*' \
    -e "ssh -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o IdentityFile=${HOME}/.ssh/id_ed25519" \
    "${src_dir%/}/" "ecbrown@${ip}:~/aim-src/"

  ssh_run "$vm" "AIM_JOBS='${jobs}' /bin/sh -s" <<'REMOTE_EOF'
set -eu
export PATH="/usr/local/bin:/usr/pkg/bin:/usr/bin:/bin:/usr/local/sbin:/usr/pkg/sbin:/usr/sbin:/sbin:${PATH:-}"
JOBS="${AIM_JOBS:-4}"
OS=$(uname -s)

EXTRA_CMAKE=""
if [ "$OS" = "NetBSD" ]; then
  EXTRA_CMAKE="-DCMAKE_PREFIX_PATH=/usr/pkg;/usr/local"
elif [ "$OS" = "OpenBSD" ] || [ "$OS" = "FreeBSD" ] || [ "$OS" = "DragonFly" ]; then
  EXTRA_CMAKE="-DCMAKE_PREFIX_PATH=/usr/local"
fi

if command -v ninja >/dev/null 2>&1; then
  GEN="-G Ninja"
elif command -v ninja-build >/dev/null 2>&1; then
  GEN="-G Ninja -DCMAKE_MAKE_PROGRAM=$(command -v ninja-build)"
else
  GEN=""
fi

rm -rf "${HOME}/aim-build/CMakeCache.txt" "${HOME}/aim-build/CMakeFiles" 2>/dev/null || true
# shellcheck disable=SC2086
cmake -S "${HOME}/aim-src" -B "${HOME}/aim-build" ${GEN} ${EXTRA_CMAKE} \
  -DAIM_ENABLE_WOLFRAM=OFF -DAIM_ENABLE_MANUAL=OFF

TARGETS="aim aim_static aim_cli aim_hosted test_conventions_c test_linalg_c test_wfn_formats_c test_selector_c test_selector_hosted_internal_c"
if grep -q "AIM_HAVE_HDF5=1" "${HOME}/aim-build/build.ninja" "${HOME}/aim-build/CMakeCache.txt" 2>/dev/null ||
   grep -q "AIM_HDF5_FOUND:INTERNAL=ON" "${HOME}/aim-build/CMakeCache.txt" 2>/dev/null; then
  TARGETS="${TARGETS} test_h5_c test_h5_hosted_internal_c"
fi
if [ -f "${HOME}/aim-src/tests/test_cli_modes.c" ]; then
  TARGETS="${TARGETS} test_cli_modes_c"
fi

# shellcheck disable=SC2086
cmake --build "${HOME}/aim-build" -j "${JOBS}" --target ${TARGETS}

REGEX="^(c_conventions|c_linalg|c_selector|c_selector_(hosted|amalgamated)|c_wfn_formats)$"
if grep -q "AIM_HDF5_FOUND:INTERNAL=ON" "${HOME}/aim-build/CMakeCache.txt" 2>/dev/null; then
  REGEX="^(c_conventions|c_linalg|c_selector|c_selector_(hosted|amalgamated)|c_wfn_formats|c_h5|c_h5_(hosted|amalgamated))$"
fi
if [ -f "${HOME}/aim-src/tests/test_cli_modes.c" ]; then
  REGEX="${REGEX%$}|c_cli_modes)$"
  REGEX=$(printf '%s' "$REGEX" | sed 's/)\$|c_cli_modes)\$/|c_cli_modes)$/')
fi

ctest --test-dir "${HOME}/aim-build" -R "${REGEX}" --output-on-failure -j "${JOBS}"
REMOTE_EOF
}

[ "$#" -ge 1 ] || usage
cmd="$1"
shift

case "$cmd" in
  status)        cmd_status "$@" ;;
  start)         cmd_start "$@" ;;
  stop)          cmd_stop "$@" ;;
  ensure-up)     [ "$#" -ge 1 ] || usage; ensure_up "$1" "${2:-120}" ;;
  ssh)           [ "$#" -ge 1 ] || usage; cmd_vm="$1"; shift; ssh_run "$cmd_vm" "$@" ;;
  sync-and-test) [ "$#" -ge 2 ] || usage; cmd_sync_and_test "$1" "$2" "${3:-$REQ_VCPUS}" ;;
  *)             usage ;;
esac
