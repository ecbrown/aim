# Copyright (C) 2026 Eric C. Brown

vcpkg_download_distfile(ARCHIVE
    URLS "https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz"
    FILENAME "aim-v1.0.0.tar.gz"
    SHA512 @SOURCE_SHA512@
)

vcpkg_extract_source_archive(SOURCE_PATH
    ARCHIVE "${ARCHIVE}"
    SOURCE_BASE "aim-v1.0.0"
)

if(VCPKG_TARGET_IS_OSX OR VCPKG_TARGET_IS_IOS)
    # AIM's CMake resolver prefers the typed Apple Accelerate interface for LP64.
    set(_aim_openblas_root "")
else()
    set(_aim_openblas_root "${CURRENT_INSTALLED_DIR}")
endif()

vcpkg_cmake_configure(
    SOURCE_PATH "${SOURCE_PATH}"
    OPTIONS
        -DAIM_ENABLE_HDF5=ON
        -DAIM_ENABLE_MANUAL=OFF
        -DAIM_ENABLE_OPENMP=ON
        -DAIM_USE_SYSTEM_BLAS=ON
        -DAIM_PREFER_MKL=OFF
        -DAIM_FETCH_LAPACK=OFF
        -DAIM_INT_MODEL=ILP64
        -DAIM_BLAS_INT=LP64
        "-DAIM_OPENBLAS_ROOT=${_aim_openblas_root}"
        -DAIM_ENABLE_WASM=OFF
        -DAIM_USE_CCACHE=OFF
)

# The upstream build defines many test executables unconditionally. Build only
# the installed CLI, static library, and hosted single-file bundle.
vcpkg_cmake_build(TARGET aim_cli)
vcpkg_cmake_build(TARGET aim_static)
vcpkg_cmake_build(TARGET aim_hosted_bundle)
vcpkg_cmake_install()

vcpkg_cmake_config_fixup(PACKAGE_NAME aim CONFIG_PATH lib/cmake/aim)
file(REMOVE_RECURSE "${CURRENT_PACKAGES_DIR}/debug/include")
vcpkg_install_copyright(FILE_LIST "${SOURCE_PATH}/LICENSE" "${SOURCE_PATH}/LICENSE-CONTENT.md")
