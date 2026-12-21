<!-- Copyright (C) 2026 Eric C. Brown -->

# Nix

The checkout recipe builds directly from this repository. From its root, run:

```sh
nix-build -E 'with import <nixpkgs> {}; callPackage ./packaging/nix {}'
```

The result contains `bin/aim`, the shared and static libraries, the public headers, and the hosted single-file library. The recipe enables HDF5, system BLAS/LAPACK through OpenBLAS, OpenMP, and C17. Texinfo is a native build input for the installed Info manual. It builds `aim_cli`, `aim_static`, and `aim_hosted_bundle`; it does not run CTest.

For the v1.0.0 release archive, use `release.nix` after the signed tag and GitHub source archive are finalized. Replace `@SOURCE_SHA256_SRI@` with the archive's actual SHA-256 SRI value, then the rendered directory can be built without a source checkout:

```sh
nix-build -E 'import /path/to/rendered/packaging/nix/release.nix {}'
```

The release source URL is `https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`. No archive digest is recorded yet. The release recipe is therefore a template until the real archive hash is available.

**Verification:** not built or evaluated here. `nix`/`nix-build` are not installed in this environment.
