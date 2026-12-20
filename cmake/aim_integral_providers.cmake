# cmake/aim_integral_providers.cmake — Optional External Integral Providers (libcint, libint2, gen1int)
# libcint has a loadable adapter; the other switches only locate or stage dependencies.
# Copyright (C) 2026 Eric C. Brown

option(AIM_ENABLE_LIBCINT_PROVIDER "Build the libcint integral provider plugin" OFF)
if(AIM_ENABLE_LIBCINT_PROVIDER)
  if(AIM_ISO_ONLY)
    message(FATAL_ERROR
      "AIM_ENABLE_LIBCINT_PROVIDER requires AIM's dynamic loader; configure with AIM_ISO_ONLY=OFF")
  endif()
  include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_libcint_provider.cmake")
endif()

option(AIM_ENABLE_LIBINT2_PROVIDER "Locate or stage Libint2 (adapter not yet implemented)" OFF)
option(AIM_FETCH_LIBINT2 "Download pinned Libint2 release when enabling AIM_ENABLE_LIBINT2_PROVIDER" OFF)
set(AIM_LIBINT2_LIBRARY "" CACHE FILEPATH "Path to libint2 static or shared library")
set(AIM_LIBINT2_INCLUDE_DIR "" CACHE PATH "Path to libint2 headers (libint2.hpp / libint2.h)")

if(AIM_ENABLE_LIBINT2_PROVIDER)
  set(_libint2_found FALSE)
  if(EXISTS "${AIM_LIBINT2_LIBRARY}" AND IS_DIRECTORY "${AIM_LIBINT2_INCLUDE_DIR}")
    set(_libint2_lib "${AIM_LIBINT2_LIBRARY}")
    set(_libint2_inc "${AIM_LIBINT2_INCLUDE_DIR}")
    set(_libint2_found TRUE)
  else()
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
      pkg_check_modules(AIM_PKG_LIBINT2 QUIET libint2)
      if(AIM_PKG_LIBINT2_FOUND)
        set(_libint2_lib "${AIM_PKG_LIBINT2_LINK_LIBRARIES}")
        set(_libint2_inc "${AIM_PKG_LIBINT2_INCLUDE_DIRS}")
        set(_libint2_found TRUE)
      endif()
    endif()
  endif()
  if(NOT _libint2_found AND AIM_FETCH_LIBINT2)
    include(ExternalProject)
    set(_libint2_prefix "${CMAKE_CURRENT_BINARY_DIR}/_deps/libint2")
    ExternalProject_Add(aim_external_libint2
      URL "https://github.com/evaleev/libint/releases/download/v2.9.0/libint-2.9.0.tgz"
      URL_HASH SHA256=75a0de0fa0e83c62243d5a10561a09cb169645e077ad00ce50b3b01aefa1b935
      PREFIX "${_libint2_prefix}"
      CMAKE_ARGS
        -DCMAKE_INSTALL_PREFIX=${_libint2_prefix}/install
        -DCMAKE_BUILD_TYPE=RelWithDebInfo
        -DBUILD_SHARED_LIBS=OFF
        -DLIBINT2_INSTALL_LIBDIR=lib
        -DBUILD_TESTING=OFF
    )
    set(_libint2_lib "${_libint2_prefix}/install/lib/libint2.a")
    set(_libint2_inc "${_libint2_prefix}/install/include")
    set(_libint2_found TRUE)
  endif()
  if(_libint2_found)
    message(STATUS "Libint2 dependency selected (no AIM adapter) (${_libint2_inc}; ${_libint2_lib})")
  else()
    message(WARNING "AIM_ENABLE_LIBINT2_PROVIDER=ON but libint2 not found (pass -DAIM_FETCH_LIBINT2=ON or AIM_LIBINT2_LIBRARY/INCLUDE_DIR)")
  endif()
endif()

option(AIM_ENABLE_GEN1INT_PROVIDER "Locate or stage Gen1Int (adapter not yet implemented)" OFF)
option(AIM_ENABLE_GENINT_PROVIDER  "Alias for AIM_ENABLE_GEN1INT_PROVIDER" OFF)
option(AIM_FETCH_GEN1INT "Download Gen1Int source repository when enabling AIM_ENABLE_GEN1INT_PROVIDER" OFF)
option(AIM_FETCH_GENINT  "Alias for AIM_FETCH_GEN1INT" OFF)
set(AIM_GEN1INT_LIBRARY "" CACHE FILEPATH "Path to libgen1int library")
set(AIM_GEN1INT_INCLUDE_DIR "" CACHE PATH "Path to gen1int headers")

if(AIM_ENABLE_GEN1INT_PROVIDER OR AIM_ENABLE_GENINT_PROVIDER)
  if(EXISTS "${AIM_GEN1INT_LIBRARY}" AND IS_DIRECTORY "${AIM_GEN1INT_INCLUDE_DIR}")
    message(STATUS "Gen1Int dependency selected (no AIM adapter) (${AIM_GEN1INT_LIBRARY})")
  elseif(AIM_FETCH_GEN1INT OR AIM_FETCH_GENINT)
    include(ExternalProject)
    set(_gen1int_prefix "${CMAKE_CURRENT_BINARY_DIR}/_deps/gen1int")
    ExternalProject_Add(aim_external_gen1int
      GIT_REPOSITORY "https://gitlab.com/bingao/gen1int.git"
      GIT_TAG 36e3d3c3aa1762828ed9020394c3904705ccd795
      PREFIX "${_gen1int_prefix}"
      CMAKE_ARGS
        -DCMAKE_INSTALL_PREFIX=${_gen1int_prefix}/install
        -DCMAKE_BUILD_TYPE=RelWithDebInfo
      INSTALL_COMMAND ""
    )
    message(STATUS "AIM Gen1Int ExternalProject staged under ${_gen1int_prefix}")
  else()
    message(WARNING "AIM_ENABLE_GEN1INT_PROVIDER=ON but gen1int not found (pass -DAIM_FETCH_GEN1INT=ON or AIM_GEN1INT_LIBRARY/INCLUDE_DIR)")
  endif()
endif()
