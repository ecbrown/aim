# Copyright (C) 2026 Eric C. Brown
Name:           aim
Version:        1.0.0
Release:        1%{?dist}
Summary:        C17 Atoms in Molecules library and command-line tools
License:        MIT AND CC-BY-4.0
URL:            https://github.com/ecbrown/aim
Source0:        https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz

BuildRequires:  cmake >= 3.20
BuildRequires:  gcc
BuildRequires:  hdf5-devel
BuildRequires:  make
BuildRequires:  openblas-devel
BuildRequires:  texinfo
Requires:       hdf5-devel
Requires:       openblas-devel

%description
AIM provides a C17 library and command-line tools for molecular field
topology and basin analysis. The package includes the shared and static
libraries, public headers, CMake package configuration, generated hosted C
distribution, and the aim command.

%prep
%autosetup -n aim-%{version}

%build
CFLAGS="%{optflags}" cmake -S . -B build \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=%{_prefix} \
    -DCMAKE_INSTALL_LIBDIR=%{_lib} \
    -DCMAKE_C_STANDARD=17 \
    -DCMAKE_C_STANDARD_REQUIRED=ON \
    -DAIM_ENABLE_HDF5=ON \
    -DAIM_ENABLE_MANUAL=OFF \
    -DAIM_ENABLE_OPENMP=ON \
    -DAIM_USE_SYSTEM_BLAS=ON \
    -DAIM_PREFER_MKL=OFF \
    -DAIM_FETCH_LAPACK=OFF \
    -DAIM_USE_CCACHE=OFF
CMAKE_BUILD_PARALLEL_LEVEL=%{_smp_build_ncpus} \
    cmake --build build --target aim_cli aim_static aim_hosted_bundle

%install
DESTDIR="%{buildroot}" cmake --install build

%files
%license %{_datadir}/aim/hosted/LICENSE
%license %{_datadir}/aim/examples/LICENSE-CONTENT.md
%{_bindir}/aim
%{_includedir}/aim.h
%{_includedir}/aim/
%{_libdir}/cmake/aim/
%{_libdir}/libaim_static.a
%{_libdir}/libaim.so
%{_libdir}/libaim.so.*
%{_libdir}/pkgconfig/aim.pc
%{_infodir}/aim.info*
%{_mandir}/man1/aim.1*
%{_mandir}/man3/aim.3*
%{_datadir}/aim/hosted/aim.c
%{_datadir}/aim/hosted/aim.h
%{_datadir}/aim/examples/README.md
%{_datadir}/aim/examples/h2o.wfx
%{_datadir}/aim/examples/c4h4.wfx

%changelog
* Mon Dec 21 2026 Eric C. Brown <ecbrown@ericcbrown.com> - 1.0.0-1
- Package AIM 1.0.0 from the official source archive.
