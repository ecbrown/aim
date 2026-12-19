# aim_bsd_vms.cmake — BSD KVM virtual machine targets & CTest integration (4 vCPU, 8 GiB RAM)
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

option(AIM_VM_BSD_ALL      "Enable CTest verification across all four BSD KVM VMs (4 vCPU, 8 GiB RAM)" OFF)
option(AIM_VM_DRAGONFLYBSD "Enable DragonFly BSD VM (aim_dragonflybsd, 4 vCPU, 8 GiB RAM) CTest target" OFF)
option(AIM_VM_FREEBSD      "Enable FreeBSD VM (aim_freebsd, 4 vCPU, 8 GiB RAM) CTest target" OFF)
option(AIM_VM_NETBSD       "Enable NetBSD VM (aim_netbsd, 4 vCPU, 8 GiB RAM) CTest target" OFF)
option(AIM_VM_OPENBSD      "Enable OpenBSD VM (aim_openbsd, 4 vCPU, 8 GiB RAM) CTest target" OFF)

set(AIM_VM_LIBVIRT_URI "qemu:///system" CACHE STRING "Libvirt connection URI for BSD VMs")
# The address of each guest and the login on it have no default (tools/aim_bsd_vm.sh refuses to run a guest whose address is not set).
# Set them here, or export the variables of the same names before the build: a cache variable that is not empty is passed to the script
# (and wins over the environment), an empty one is not.
set(AIM_VM_FREEBSD_IP      "" CACHE STRING "Address (or ssh host name) of the aim_freebsd guest")
set(AIM_VM_OPENBSD_IP      "" CACHE STRING "Address (or ssh host name) of the aim_openbsd guest")
set(AIM_VM_NETBSD_IP       "" CACHE STRING "Address (or ssh host name) of the aim_netbsd guest")
set(AIM_VM_DRAGONFLYBSD_IP "" CACHE STRING "Address (or ssh host name) of the aim_dragonflybsd guest")
set(AIM_VM_USER            "" CACHE STRING "Login on the guests (empty: the ssh default, the local user name)")
set(AIM_VM_SSH_KEY         "" CACHE FILEPATH "Identity file for the guests (empty: $HOME/.ssh/id_ed25519)")
set(_AIM_VM_GUEST_ENV "")
foreach(_aim_vm_var AIM_VM_FREEBSD_IP AIM_VM_OPENBSD_IP AIM_VM_NETBSD_IP AIM_VM_DRAGONFLYBSD_IP AIM_VM_USER AIM_VM_SSH_KEY)
  if(NOT "${${_aim_vm_var}}" STREQUAL "")
    list(APPEND _AIM_VM_GUEST_ENV "${_aim_vm_var}=${${_aim_vm_var}}")
  endif()
endforeach()
set(AIM_VM_VCPUS       "4" CACHE STRING "Strict vCPU limit per BSD VM")
set(AIM_VM_RAM_MIB     "8192" CACHE STRING "Strict RAM limit (MiB) per BSD VM (8 GiB)")
set(AIM_VM_BUILD_JOBS  "1" CACHE STRING "Parallel build jobs inside each BSD VM")

set(_AIM_BSD_VM_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/tools/aim_bsd_vm.sh")

add_custom_target(aim_bsd_vms_status
  COMMAND "${CMAKE_COMMAND}" -E env
    "AIM_VM_LIBVIRT_URI=${AIM_VM_LIBVIRT_URI}"
    "AIM_VM_VCPUS=${AIM_VM_VCPUS}"
    "AIM_VM_RAM_MIB=${AIM_VM_RAM_MIB}" ${_AIM_VM_GUEST_ENV}
    "${_AIM_BSD_VM_SCRIPT}" status
  COMMENT "Checking status of FreeBSD, OpenBSD, NetBSD, and DragonFly BSD VMs"
  USES_TERMINAL
)

add_custom_target(aim_bsd_vms_start
  COMMAND "${CMAKE_COMMAND}" -E env
    "AIM_VM_LIBVIRT_URI=${AIM_VM_LIBVIRT_URI}"
    "AIM_VM_VCPUS=${AIM_VM_VCPUS}"
    "AIM_VM_RAM_MIB=${AIM_VM_RAM_MIB}" ${_AIM_VM_GUEST_ENV}
    "${_AIM_BSD_VM_SCRIPT}" start
  COMMENT "Starting FreeBSD, OpenBSD, NetBSD, and DragonFly BSD VMs (4 vCPU, 8 GiB RAM)"
  USES_TERMINAL
)

add_custom_target(aim_bsd_vms_stop
  COMMAND "${CMAKE_COMMAND}" -E env
    "AIM_VM_LIBVIRT_URI=${AIM_VM_LIBVIRT_URI}"
    "${_AIM_BSD_VM_SCRIPT}" stop
  COMMENT "Gracefully shutting down BSD VMs"
  USES_TERMINAL
)

function(_aim_add_bsd_vm_target vm_name ctest_name opt_var label_name)
  add_custom_target(${vm_name}
    COMMAND "${CMAKE_COMMAND}" -E env
      "AIM_VM_LIBVIRT_URI=${AIM_VM_LIBVIRT_URI}"
      "AIM_VM_VCPUS=${AIM_VM_VCPUS}"
      "AIM_VM_RAM_MIB=${AIM_VM_RAM_MIB}" ${_AIM_VM_GUEST_ENV}
      "${_AIM_BSD_VM_SCRIPT}" sync-and-test "${vm_name}" "${CMAKE_CURRENT_SOURCE_DIR}" "${AIM_VM_BUILD_JOBS}"
    COMMENT "Syncing, building, and testing aim inside ${label_name} KVM VM (${vm_name}, ${AIM_VM_VCPUS} vCPU, ${AIM_VM_RAM_MIB} MiB RAM)"
    USES_TERMINAL
  )
  if(${opt_var} OR AIM_VM_BSD_ALL)
    add_test(NAME ${ctest_name}
      COMMAND "${CMAKE_COMMAND}" -E env
        "AIM_VM_LIBVIRT_URI=${AIM_VM_LIBVIRT_URI}"
        "AIM_VM_VCPUS=${AIM_VM_VCPUS}"
        "AIM_VM_RAM_MIB=${AIM_VM_RAM_MIB}" ${_AIM_VM_GUEST_ENV}
        "${_AIM_BSD_VM_SCRIPT}" sync-and-test "${vm_name}" "${CMAKE_CURRENT_SOURCE_DIR}" "${AIM_VM_BUILD_JOBS}"
    )
    set_tests_properties(${ctest_name} PROPERTIES LABELS "bsd_vm" TIMEOUT 0)
  endif()
endfunction()

_aim_add_bsd_vm_target(aim_freebsd      vm_freebsd      AIM_VM_FREEBSD      "FreeBSD")
_aim_add_bsd_vm_target(aim_openbsd      vm_openbsd      AIM_VM_OPENBSD      "OpenBSD")
_aim_add_bsd_vm_target(aim_netbsd       vm_netbsd       AIM_VM_NETBSD       "NetBSD")
_aim_add_bsd_vm_target(aim_dragonflybsd vm_dragonflybsd AIM_VM_DRAGONFLYBSD "DragonFly BSD")

add_custom_target(aim_bsd_vms
  DEPENDS aim_freebsd aim_openbsd aim_netbsd aim_dragonflybsd
  COMMENT "Verifying aim across all four BSD KVM VMs"
)
