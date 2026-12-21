# Copyright (C) 2026 Eric C. Brown

## Spack package template

`package.py.in` is the native Spack package DSL template. The repository keeps
it as `.py.in` because tracked Python files are reserved for the offline C
generators. Before using it in a local Spack repository, replace
`@SOURCE_SHA256@` with the verified 64-character SHA-256 digest of the signed
v1.0.0 source archive, then copy the rendered file to
`<spack-repo>/packages/aim/package.py` and register that repository with Spack.
For example, create a local repository and copy the template:

```sh
spack repo create /path/to/aim-packages
mkdir -p /path/to/aim-packages/packages/aim
cp packaging/spack/package.py.in /path/to/aim-packages/packages/aim/package.py
```

Replace the marker in that copied `package.py`, then run
`spack repo add /path/to/aim-packages`. Do not install from the template while
the marker remains.

The recipe enables HDF5, system BLAS/LAPACK, and OpenMP. It keeps AIM's public
integer model at ILP64 while selecting the LP64 BLAS ABI used by common system
providers. On Apple builds, CMake selects its typed Accelerate interface when
available. It disables manual generation and fetched dependencies, and builds
only `aim_cli`, `aim_static`, and `aim_hosted_bundle`; it does not invoke CTest.

The package follows Spack's `CMakePackage` conventions for target selection
and dependency types: [Spack CMake package documentation](https://spack.readthedocs.io/en/latest/build_systems/cmakepackage.html)
and [Spack dependency types](https://spack.readthedocs.io/en/latest/packaging_guide_creation.html#dependency-types).
