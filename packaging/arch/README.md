<!-- Copyright (C) 2026 Eric C. Brown -->
# Arch Linux package

This PKGBUILD packages AIM 1.0.0 from the official tagged source archive:

`https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`

Before building, fetch that archive and calculate its SHA-256 digest:

```sh
curl --fail --location \
  https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz \
  --output aim-1.0.0.tar.gz
sha256sum aim-1.0.0.tar.gz
```

Replace `@SOURCE_SHA256@` in `PKGBUILD` with the resulting 64-character hexadecimal digest. The placeholder is deliberate; no checksum is claimed before it is calculated from the published archive.

From this directory, build the package and install the built package:

```sh
makepkg -s
makepkg -i
```

The package installs the CLI, shared and static libraries, public headers, CMake and pkg-config metadata, hosted C distribution, manual pages, and Info page. It enables system HDF5 and BLAS/LAPACK, disables optional manual generation, and builds only `aim_cli`, `aim_static`, and `aim_hosted_bundle`. Texinfo is a build dependency so the Info page is generated. The scientific CTest suite is not run as part of this package build.
