# Copyright (C) 2026 Eric C. Brown
# Source package template for the v1.0.0 GitHub release archive.
# Update packaging/gentoo/Manifest from the published archive before use.

EAPI=8
CMAKE_MAKEFILE_GENERATOR="ninja"
inherit cmake

DESCRIPTION="Atoms in Molecules scientific library and command-line analyzer"
HOMEPAGE="https://github.com/ecbrown/aim"
SRC_URI="https://github.com/ecbrown/aim/archive/refs/tags/v${PV}.tar.gz -> ${P}.tar.gz"
S="${WORKDIR}/aim-${PV}"

LICENSE="MIT CC-BY-4.0"
SLOT="0"
KEYWORDS="~amd64 ~arm64"

DEPEND="
	sci-libs/hdf5
	sci-libs/openblas
"
RDEPEND="${DEPEND}"
BDEPEND="sys-apps/texinfo"

mycmakeargs=(
	-DCMAKE_INSTALL_LIBDIR="$(get_libdir)"
	-DCMAKE_C_STANDARD=17
	-DCMAKE_C_STANDARD_REQUIRED=ON
	-DCMAKE_C_EXTENSIONS=OFF
	-DAIM_ENABLE_HDF5=ON
	-DAIM_ENABLE_MANUAL=OFF
	-DAIM_ENABLE_OPENMP=OFF
	-DAIM_USE_SYSTEM_BLAS=ON
	-DAIM_INT_MODEL=ILP64
	-DAIM_BLAS_INT=LP64
	-DAIM_OPENBLAS_ROOT=/usr
	-DAIM_FETCH_LAPACK=OFF
	-DAIM_USE_CCACHE=OFF
)

# Avoid the default "all" target, which also compiles the scientific test suite.
src_compile() {
	cmake_src_compile aim_cli aim_static aim_hosted_bundle
}

# Stage the files declared by CMake's install rules into the package image.
src_install() {
	cmake_src_install
}

# The package build intentionally does not run AIM's broad CTest suite.
src_test() {
	einfo "Skipping the full CTest suite in the distribution package build."
}
