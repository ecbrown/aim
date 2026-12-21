# Copyright (C) 2026 Eric C. Brown

## conda-forge recipe template

The feedstock recipe is in `recipe/recipe.yaml`, using conda-forge's v1
`recipe.yaml` format. Replace `@SOURCE_SHA256@` with the verified SHA-256 digest
of the signed v1.0.0 archive before submitting or building the recipe. The
marker is intentional; the source digest has not been supplied, and the
placeholder must not be treated as a checksum.

The recipe targets Linux and macOS. Its C compiler comes from conda-forge's C
compiler selector; macOS builds use the conda Clang toolchain and AIM's CMake
logic selects Apple's typed Accelerate interface when available. Linux uses
the conda-forge BLAS/LAPACK packages. Both platforms use HDF5 and OpenMP.

`recipe/build.sh` builds only `aim_cli`, `aim_static`, and
`aim_hosted_bundle`, then installs those targets. CTest, manual generation,
WebAssembly, fetched LAPACK, and compiler caching are disabled or not invoked.

Format and BLAS guidance: [conda-forge recipe formats](https://conda-forge.org/docs/maintainer/adding_pkgs/#the-recipe-recipe-yaml-or-meta-yaml)
and [conda-forge BLAS guidance](https://conda-forge.org/docs/maintainer/knowledge_base/#blas).
