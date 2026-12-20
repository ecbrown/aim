# Copyright (C) 2026 Eric C. Brown
# Optional external integral provider backed by libcint (https://github.com/sunqm/libcint, Apache License 2.0).
# Off by default. It builds a separate shared library that callers load explicitly with aim_ints_provider_load;
# libaim itself never links libcint. libcint is taken, in this order, from
#   AIM_LIBCINT_LIBRARY + AIM_LIBCINT_INCLUDE_DIR   an installed or already built library
#   AIM_LIBCINT_SOURCE_DIR                            a local source tree (built out of source, not modified)
#   AIM_FETCH_LIBCINT=ON                              download of the pinned release below, checked by SHA-256
set(AIM_LIBCINT_LIBRARY "" CACHE FILEPATH "libcint library to link the provider against")
set(AIM_LIBCINT_INCLUDE_DIR "" CACHE PATH "directory containing cint.h")
set(AIM_LIBCINT_SOURCE_DIR "" CACHE PATH "libcint source tree to build")
option(AIM_FETCH_LIBCINT "Download the pinned libcint release (network access)" OFF)

set(AIM_LIBCINT_PIN_URL "https://github.com/sunqm/libcint/archive/refs/tags/v6.1.3.tar.gz")
set(AIM_LIBCINT_PIN_SHA256 "e4d977d4aeb4d5b87639ea57a2d2f1d5c1001f3f94e480b08c297a6cbc186f27")

include(CheckLibraryExists)
add_library(aim_provider_libcint MODULE "${CMAKE_CURRENT_SOURCE_DIR}/src/providers/aim_provider_libcint.c")

if(AIM_LIBCINT_LIBRARY AND AIM_LIBCINT_INCLUDE_DIR)
  set(_cint_lib "${AIM_LIBCINT_LIBRARY}")
  set(_cint_inc "${AIM_LIBCINT_INCLUDE_DIR}")
elseif(AIM_LIBCINT_SOURCE_DIR OR AIM_FETCH_LIBCINT)
  include(ExternalProject)
  if(AIM_LIBCINT_SOURCE_DIR)
    set(_cint_origin SOURCE_DIR "${AIM_LIBCINT_SOURCE_DIR}")
  else()
    set(_cint_origin URL "${AIM_LIBCINT_PIN_URL}" URL_HASH "SHA256=${AIM_LIBCINT_PIN_SHA256}")
  endif()
  set(_cint_bin "${CMAKE_CURRENT_BINARY_DIR}/libcint")
  set(_cint_lib "${_cint_bin}/${CMAKE_STATIC_LIBRARY_PREFIX}cint${CMAKE_STATIC_LIBRARY_SUFFIX}")
  set(_cint_inc "${_cint_bin}/include")
  ExternalProject_Add(aim_external_libcint
    ${_cint_origin}
    BINARY_DIR "${_cint_bin}"
    CMAKE_ARGS -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON
               -DWITH_FORTRAN=OFF -DWITH_CINT2_INTERFACE=OFF -DENABLE_EXAMPLE=OFF -DENABLE_TEST=OFF
               -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
    BUILD_BYPRODUCTS "${_cint_lib}"
    INSTALL_COMMAND ""
  )
  add_dependencies(aim_provider_libcint aim_external_libcint)
else()
  message(FATAL_ERROR "AIM_ENABLE_LIBCINT_PROVIDER needs AIM_LIBCINT_LIBRARY and AIM_LIBCINT_INCLUDE_DIR, "
                      "or AIM_LIBCINT_SOURCE_DIR, or AIM_FETCH_LIBCINT=ON")
endif()

target_include_directories(aim_provider_libcint PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_include_directories(aim_provider_libcint SYSTEM PRIVATE "${_cint_inc}")
target_compile_definitions(aim_provider_libcint PRIVATE AIM_BUILD_SHARED=1)
set_target_properties(aim_provider_libcint PROPERTIES C_VISIBILITY_PRESET hidden)
if(NOT MSVC)
  target_compile_options(aim_provider_libcint PRIVATE -Wall -Wextra -Werror=vla -Werror)
endif()
if(UNIX AND NOT APPLE)
  # an unresolved libcint symbol must fail the build, not the later load
  target_link_options(aim_provider_libcint PRIVATE "LINKER:--no-undefined")
endif()
target_link_libraries(aim_provider_libcint PRIVATE "${_cint_lib}")
if(UNIX)
  check_library_exists(quadmath sqrtq "" AIM_HAVE_LIBQUADMATH)
  if(AIM_HAVE_LIBQUADMATH)
    target_link_libraries(aim_provider_libcint PRIVATE quadmath)
  endif()
  target_link_libraries(aim_provider_libcint PRIVATE m)
endif()

foreach(_target IN ITEMS test_ints_provider_c test_ints_provider_hosted_c)
  add_executable(${_target} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ints_provider.c")
  target_compile_definitions(${_target} PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  aim_apply_c_flags(${_target} FALSE)
  add_dependencies(${_target} aim_provider_libcint)
endforeach()
target_link_libraries(test_ints_provider_c PRIVATE aim)
target_link_libraries(test_ints_provider_hosted_c PRIVATE aim_hosted)
add_test(NAME c_integrals_provider_libcint COMMAND test_ints_provider_c "$<TARGET_FILE:aim_provider_libcint>")
add_test(NAME c_integrals_provider_libcint_hosted COMMAND test_ints_provider_hosted_c "$<TARGET_FILE:aim_provider_libcint>")

# Manual timing only: no CTest registration or speed gate. Uses internal symmetry-aware direct J/K to compare the
# native reference with this provider on compact symmetric fixtures.
add_executable(bench_ints_provider_c EXCLUDE_FROM_ALL "${CMAKE_CURRENT_SOURCE_DIR}/tests/bench_ints_provider.c")
target_include_directories(bench_ints_provider_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(bench_ints_provider_c PRIVATE aim_static)
aim_apply_c_flags(bench_ints_provider_c FALSE)
add_dependencies(bench_ints_provider_c aim_provider_libcint)
