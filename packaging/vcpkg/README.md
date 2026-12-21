# Copyright (C) 2026 Eric C. Brown

## vcpkg overlay port template

This directory is a single overlay port. Before using it, replace
`@SOURCE_SHA512@` in `portfile.cmake` with the verified 128-character SHA-512
digest of the signed v1.0.0 source archive. The placeholder is intentional; do
not use the port while it remains.

Use the directory as a vcpkg overlay after adding the port to your local
registry or overlay configuration. The port depends on HDF5 and OpenBLAS on
non-Apple targets. macOS and iOS use AIM's typed Accelerate selection when
available. AIM retains its ILP64 public integer model and uses the LP64 BLAS
ABI exposed by these providers.

The port configures CMake with manual generation and fetched dependencies off,
then explicitly builds `aim_cli`, `aim_static`, and `aim_hosted_bundle` before
installing and fixing up the exported CMake package. It does not run CTest.

The manifest and portfile follow the current vcpkg port model and CMake helper
functions: [vcpkg ports](https://learn.microsoft.com/en-us/vcpkg/concepts/ports),
[CMake configure](https://learn.microsoft.com/en-us/vcpkg/maintainers/functions/vcpkg_cmake_configure),
[CMake install](https://learn.microsoft.com/en-us/vcpkg/maintainers/functions/vcpkg_cmake_install),
and [CMake config fixup](https://learn.microsoft.com/en-us/vcpkg/maintainers/functions/vcpkg_cmake_config_fixup).
