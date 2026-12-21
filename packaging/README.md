# AIM distribution recipes

The AIM 1.0 release includes source packaging recipes for distribution maintainers and scientific computing environments. These recipes install the standalone C17 library, command-line frontend, public headers, CMake and pkg-config metadata, hosted `aim.h` / `aim.c` pair, example WFX inputs, and reference documentation.

| Ecosystem | Recipe directory |
| --- | --- |
| Arch Linux | [arch](arch/) |
| Debian, Ubuntu and APT-based systems | [debian](debian/) |
| Fedora, RHEL and other RPM-based systems | [rpm](rpm/) |
| Alpine Linux | [alpine](alpine/) |
| Gentoo | [gentoo](gentoo/) |
| Nix | [nix](nix/) |
| GNU Guix | [guix](guix/) |
| FreeBSD ports | [freebsd](freebsd/) |
| DragonFly BSD DPorts | [dragonfly](dragonfly/) |
| OpenBSD ports | [openbsd](openbsd/) |
| NetBSD pkgsrc | [pkgsrc](pkgsrc/) |
| Ravenports | [ravenports](ravenports/) |
| Homebrew | [homebrew](homebrew/) |
| MacPorts | [macports](macports/) |
| Fink | [fink](fink/) |
| Spack | [spack](spack/) |
| conda-forge | [conda-forge](conda-forge/) |
| vcpkg | [vcpkg](vcpkg/) |
| Microsoft Visual C++ (native Windows) | [msvc](msvc/) |

## Build and installation

The recipes target the signed AIM release source, using the archive at `https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`. Release archive checksums are filled in from the actual published archive. Each recipe's accompanying instructions specify its native tools and validation steps. Distribution maintainers can adapt the recipes to their package repository's naming and dependency policies.

Once the tag is published, download that archive and render the checksums into a separate directory with OpenSSL installed:

```sh
curl --fail --location \
  https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz \
  --output aim-1.0.0.tar.gz
sh packaging/render-recipes.sh aim-1.0.0.tar.gz build-package-recipes
```

The rendered directory includes the source SHA-256 manifest. Keep the published source archive together with the rendered recipes. Native tools such as `makepkg`, `dpkg-buildpackage`, `rpmbuild`, `abuild`, the ports frameworks and the corresponding package-manager validators can then create and check their packages.

A typical package build enables HDF5 and uses the distribution's BLAS and LAPACK libraries. On macOS, AIM itself uses system Apple Clang and the Accelerate framework. Release binary archives can also incorporate a static HDF5 library. Package-manager recipes declare their own HDF5 dependency so the package manager can maintain that dependency.

The normal build and install targets are:

```sh
cmake -S . -B build-package -DCMAKE_BUILD_TYPE=Release \
  -DAIM_ENABLE_HDF5=ON -DAIM_ENABLE_MANUAL=OFF \
  -DAIM_USE_SYSTEM_BLAS=ON -DAIM_FETCH_LAPACK=OFF
cmake --build build-package --target aim_cli aim_static aim_hosted_bundle --parallel 8
cmake --install build-package --prefix /path/to/install-prefix
```

Change the job count for the build machine. The three explicit build targets provide the installed artifacts without compiling the full CTest inventory. AIM's scientific regression campaigns are run separately.

Run `aim --version` from the installed package and check that `hdf5=1` is present. An installed library can be consumed through `find_package(aim 1.0.0 EXACT CONFIG REQUIRED)` and target `aim::aim` or `aim::aim_static`. For shared-library clients, `pkg-config --cflags --libs aim` reports the configured include and link flags. The hosted source is installed under `share/aim/hosted/` relative to the installation prefix. Water and tetrahedrane WFX files and their provenance are in `share/aim/examples/`. The man pages and, with Texinfo available at configuration, GNU Info reference are installed in the distribution's documentation directories.

These are maintainer recipes. Availability through each distribution's public package repository depends on its submission and review process. The collection has been checked with the available shell, Ruby, Tcl, Scheme, JSON, YAML and CMake syntax tools, Arch source metadata generation, and the archive-checksum renderer. Individual native package builds and installation tests remain distribution-specific. See the recipe notes for their validation status.
