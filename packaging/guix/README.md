<!-- Copyright (C) 2026 Eric C. Brown -->

# GNU Guix

The checkout recipe uses the current local source tree. From the repository root, run:

```sh
guix build -f packaging/guix/aim.scm
```

The package builds `aim_cli`, `aim_static`, and `aim_hosted_bundle`, then installs the CLI, shared and static libraries, public headers, and hosted single-file library. It enables HDF5, system BLAS/LAPACK through OpenBLAS, OpenMP, and C17. Texinfo is a native build input for the installed Info manual. CTest is disabled for this package build.

For a build independent of the checkout, use `release.scm` after the signed v1.0.0 tag and GitHub source archive are finalized. Replace `@SOURCE_SHA256@` with the archive's actual 64-digit SHA-256 hex digest, then the rendered directory can be built on its own:

```sh
guix build -f /path/to/rendered/packaging/guix/release.scm
```

The release source URL is `https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`. No archive digest is recorded yet. The release recipe is therefore a template until the real archive hash is available.

**Verification:** the Scheme file was syntax-parsed with Guile. It was not evaluated or built because Guix is not installed in this environment.
