<!-- Copyright (C) 2026 Eric C. Brown -->
# RPM package

`aim.spec` builds AIM 1.0.0 from the official tagged source archive:

`https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`

The RPM spec format has no source checksum field, so the recipe does not invent one. If the target distribution's source service requires a digest, compute it from the downloaded archive with `sha256sum` and record it in that service's source metadata.

Build requirements are CMake 3.20 or newer, a C17 compiler, system BLAS/LAPACK, HDF5, and Texinfo. Texinfo ensures the installed Info page is generated. The build disables optional manual generation and builds only `aim_cli`, `aim_static`, and `aim_hosted_bundle`. It has no `%check` section; the scientific CTest suite is run separately from package builds.

The package includes the CMake configuration and static archive. It therefore requires the HDF5 and OpenBLAS development packages so downstream CMake and static-library consumers can resolve the configured dependencies. The file list also covers both public header install paths, pkg-config metadata, compressed manual-page paths, and the Info page.

Stage the archive under the basename taken from `Source0`, copy the spec to the RPM build tree, then build the binary and source RPMs:

```sh
mkdir -p ~/rpmbuild/SOURCES ~/rpmbuild/SPECS
curl --fail --location \
  https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz \
  --output ~/rpmbuild/SOURCES/v1.0.0.tar.gz
cp aim.spec ~/rpmbuild/SPECS/
rpmbuild -ba ~/rpmbuild/SPECS/aim.spec
```
