#!/bin/sh
# aim_bsd_vm.sh — Manage and run CMake/CTest on aim BSD KVM virtual machines
# Supported guests: aim_freebsd, aim_openbsd, aim_netbsd, aim_dragonflybsd
# Hardware envelope: 4 vCPUs, 8192 MiB RAM, raw NOCOW + io_uring + virtio-blk/net
# Copyright (C) 2026 Eric C. Brown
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
  sync-and-test <vm> <src_dir> [jobs]  Sync source, build RelWithDebInfo, and run quick CTests on VM
Environment:
  AIM_VM_FREEBSD_IP, AIM_VM_OPENBSD_IP, AIM_VM_NETBSD_IP, AIM_VM_DRAGONFLYBSD_IP  guest addresses (required, no defaults)
  AIM_VM_USER, AIM_VM_SSH_KEY          login and identity file on the guests (defaults: the ssh defaults)
  AIM_VM_LIBVIRT_URI, AIM_VM_VCPUS, AIM_VM_RAM_MIB   libvirt connection and the caps checked on each guest
EOF
  exit 2
}

# The address of each guest and the login on it come from the environment; there are no defaults.
#   AIM_VM_FREEBSD_IP, AIM_VM_OPENBSD_IP, AIM_VM_NETBSD_IP, AIM_VM_DRAGONFLYBSD_IP   address (or ssh host name) of the guest
#   AIM_VM_USER      login on the guests (default: the one ssh uses, the local user name)
#   AIM_VM_SSH_KEY   identity file (default: $HOME/.ssh/id_ed25519)
vm_ip() {
  case "$1" in
    aim_freebsd)      v=${AIM_VM_FREEBSD_IP-} ;;
    aim_openbsd)      v=${AIM_VM_OPENBSD_IP-} ;;
    aim_netbsd)       v=${AIM_VM_NETBSD_IP-} ;;
    aim_dragonflybsd) v=${AIM_VM_DRAGONFLYBSD_IP-} ;;
    *)
      echo "aim_bsd_vm.sh: unknown VM '$1'" >&2
      exit 1
      ;;
  esac
  if [ -z "$v" ]; then
    echo "aim_bsd_vm.sh: set AIM_VM_$(printf '%s' "${1#aim_}" | tr '[:lower:]' '[:upper:]')_IP to the address of $1" >&2
    exit 1
  fi
  printf '%s\n' "$v"
}

ssh_run() {
  vm="$1"
  shift
  ip=$(vm_ip "$vm")
  ssh \
    -o BatchMode=yes \
    -o ConnectTimeout=5 \
    -o StrictHostKeyChecking=accept-new \
    ${AIM_VM_USER:+-o User="$AIM_VM_USER"} \
    -o IdentityFile="${AIM_VM_SSH_KEY:-${HOME}/.ssh/id_ed25519}" \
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
  vm_ip "$vm" > /dev/null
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
    ip=$(vm_ip "$vm" 2> /dev/null || echo "(unset)")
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
  jobs="${3:-1}"
  case "$jobs" in
    ''|0*|*[!0-9]*) echo "expected a positive build job count" >&2; return 2 ;;
  esac
  ensure_up "$vm" 120
  ip=$(vm_ip "$vm")

  rsync -rlpz --checksum --delete \
    --exclude='/build*' \
    --exclude='/upload' \
    --exclude='/.git' \
    --exclude='/_deps*' \
    -e "ssh -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o IdentityFile=${AIM_VM_SSH_KEY:-${HOME}/.ssh/id_ed25519}" \
    "${src_dir%/}/" "${AIM_VM_USER:+${AIM_VM_USER}@}${ip}:~/aim-src/"

  ssh_run "$vm" "AIM_JOBS='${jobs}' /bin/sh -s" <<'REMOTE_EOF'
set -eu
export PATH="/usr/local/bin:/usr/pkg/bin:/usr/bin:/bin:/usr/local/sbin:/usr/pkg/sbin:/usr/sbin:/sbin:${PATH:-}"
# Use the same configuration and test label on every guest. CMake adds the
# native BSD package prefixes for HDF5 and BLAS discovery.
if command -v clang >/dev/null 2>&1; then
  CC=$(command -v clang)
  export CC
fi

set -- -S "${HOME}/aim-src" -B "${HOME}/aim-build" \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo -DAIM_ENABLE_MANUAL=OFF
if command -v ninja >/dev/null 2>&1; then
  set -- "$@" -G Ninja
elif command -v ninja-build >/dev/null 2>&1; then
  set -- "$@" -G Ninja "-DCMAKE_MAKE_PROGRAM=$(command -v ninja-build)"
fi

# Older rsync runs preserved host timestamps. A guest clock behind the host
# can make Ninja continually regenerate its manifest when a source is newer.
mkdir -p "${HOME}/aim-build"
touch "${HOME}/aim-build/.sync-time"
find "${HOME}/aim-src" -type f -newer "${HOME}/aim-build/.sync-time" -exec touch {} +

# The configured compiler and generator may have changed since the last run.
rm -rf "${HOME}/aim-build/CMakeCache.txt" "${HOME}/aim-build/CMakeFiles"
cmake "$@"
cmake --build "${HOME}/aim-build" -j "${AIM_JOBS}"
ctest --test-dir "${HOME}/aim-build" -L '^quick$' --no-tests=error \
  --output-on-failure -j "${AIM_JOBS}"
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
  sync-and-test) [ "$#" -ge 2 ] || usage; cmd_sync_and_test "$1" "$2" "${3:-1}" ;;
  *)             usage ;;
esac
