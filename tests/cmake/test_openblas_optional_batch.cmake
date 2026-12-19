# Copyright (C) 2026 Eric C. Brown
# Verify that an OpenBLAS install without the optional grouped-GEMM declaration
# still configures and selects AIM's scalar GEMM fallback.

foreach(required AIM_SOURCE_DIR AIM_BINARY_DIR OPENBLAS_LIBRARY OPENBLAS_INCLUDE_DIR TEST_GENERATOR)
  if(NOT DEFINED ${required} OR "${${required}}" STREQUAL "")
    message(FATAL_ERROR "${required} is required")
  endif()
endforeach()

set(test_root "${AIM_BINARY_DIR}/cmake-tests/openblas-optional-batch")
set(positive_probe_root "${test_root}/positive-probe")
set(fake_root "${test_root}/openblas")
set(fake_include "${fake_root}/include/openblas")
set(fake_library "${fake_root}/lib")
set(nested_build "${test_root}/build")
file(REMOVE_RECURSE "${test_root}")
file(MAKE_DIRECTORY "${positive_probe_root}" "${fake_include}" "${fake_library}")

# Establish that the selected provider's original header and library expose a
# usable declaration and linkable symbol before removing only that declaration.
file(WRITE "${positive_probe_root}/CMakeLists.txt" [[
cmake_minimum_required(VERSION 3.20)
project(openblas_batch_positive_probe C)
include(CheckCSourceCompiles)
set(CMAKE_REQUIRED_FLAGS "-Werror=implicit-function-declaration")
set(CMAKE_REQUIRED_INCLUDES "${OPENBLAS_INCLUDE_DIR}")
set(CMAKE_REQUIRED_LIBRARIES "${OPENBLAS_LIBRARY}")
check_c_source_compiles([=[
#include <cblas.h>
int main(void) {
  enum CBLAS_TRANSPOSE trans[1] = { CblasNoTrans };
  blasint dim[1] = { 1 }, group_size[1] = { 1 }, lda[1] = { 1 };
  double alpha[1] = { 1.0 }, beta[1] = { 0.0 };
  double av[1] = { 2.0 }, bv[1] = { 3.0 }, cv[1] = { 0.0 };
  const double *a[1] = { av }, *b[1] = { bv }; double *c[1] = { cv };
  cblas_dgemm_batch(CblasRowMajor, trans, trans, dim, dim, dim, alpha,
                    a, lda, b, lda, beta, c, lda, 1, group_size);
  return 0;
}
]=] OPENBLAS_BATCH_DECL_LINKS)
if(NOT OPENBLAS_BATCH_DECL_LINKS)
  message(FATAL_ERROR "The original OpenBLAS batch declaration did not compile and link")
endif()
]])
execute_process(
  COMMAND "${CMAKE_COMMAND}" -S "${positive_probe_root}" -B "${positive_probe_root}/build"
    -G "${TEST_GENERATOR}"
    "-DOPENBLAS_INCLUDE_DIR=${OPENBLAS_INCLUDE_DIR}"
    "-DOPENBLAS_LIBRARY=${OPENBLAS_LIBRARY}"
  RESULT_VARIABLE positive_probe_result
  OUTPUT_VARIABLE positive_probe_output
  ERROR_VARIABLE positive_probe_error)
if(NOT positive_probe_result EQUAL 0)
  message(FATAL_ERROR "OpenBLAS's original grouped-GEMM declaration is not usable:\n${positive_probe_output}\n${positive_probe_error}")
endif()

# Preserve the provider's complete matching header set (notably
# openblas_config.h, included by cblas.h) in the synthetic install.
file(COPY "${OPENBLAS_INCLUDE_DIR}/" DESTINATION "${fake_include}")
file(READ "${fake_include}/cblas.h" cblas_header)
string(REPLACE "cblas_dgemm_batch(" "aim_openblas_without_optional_dgemm_batch("
       cblas_header_without_batch "${cblas_header}")
if(cblas_header_without_batch STREQUAL cblas_header)
  message(FATAL_ERROR "the selected OpenBLAS CBLAS header did not expose the expected grouped-GEMM declaration")
endif()
file(WRITE "${fake_include}/cblas.h" "${cblas_header_without_batch}")
file(CREATE_LINK "${OPENBLAS_LIBRARY}" "${fake_library}/libopenblas.so" SYMBOLIC RESULT link_result)
if(NOT link_result STREQUAL "0")
  message(FATAL_ERROR "could not link the selected OpenBLAS library into the probe root: ${link_result}")
endif()

execute_process(
  COMMAND "${CMAKE_COMMAND}" -S "${AIM_SOURCE_DIR}" -B "${nested_build}" -G "${TEST_GENERATOR}"
    -DCMAKE_BUILD_TYPE=RelWithDebInfo
    -DCMAKE_REQUIRED_FLAGS=-Werror=implicit-function-declaration
    -DAIM_ENABLE_HDF5=OFF
    -DAIM_ENABLE_MANUAL=OFF
    -DAIM_BUILD_LINALG_BENCH=OFF
    -DAIM_OPENBLAS_ROOT=${fake_root}
    -DAIM_BLAS_INT=LP64
  RESULT_VARIABLE configure_result
  OUTPUT_VARIABLE configure_output
  ERROR_VARIABLE configure_error)
if(NOT configure_result EQUAL 0)
  message(FATAL_ERROR "CMake rejected OpenBLAS without grouped GEMM:\n${configure_output}\n${configure_error}")
endif()
if(NOT "${configure_output}" MATCHES "batch GEMM FALSE")
  message(FATAL_ERROR "CMake did not select the scalar fallback for optional grouped GEMM:\n${configure_output}")
endif()

execute_process(
  COMMAND "${CMAKE_COMMAND}" --build "${nested_build}" --config RelWithDebInfo --parallel 4 --target test_linalg_c
  RESULT_VARIABLE build_result
  OUTPUT_VARIABLE build_output
  ERROR_VARIABLE build_error)
if(NOT build_result EQUAL 0)
  message(FATAL_ERROR "AIM did not build with the optional grouped-GEMM declaration removed:\n${build_output}\n${build_error}")
endif()

get_filename_component(cmake_bin_dir "${CMAKE_COMMAND}" DIRECTORY)
find_program(CTEST_EXECUTABLE NAMES ctest HINTS "${cmake_bin_dir}")
if(NOT CTEST_EXECUTABLE)
  message(FATAL_ERROR "Could not locate ctest alongside ${CMAKE_COMMAND}")
endif()
execute_process(
  COMMAND "${CTEST_EXECUTABLE}" --test-dir "${nested_build}" -C RelWithDebInfo
    -R "^c_linalg$" --output-on-failure
  RESULT_VARIABLE test_result
  OUTPUT_VARIABLE test_output
  ERROR_VARIABLE test_error)
if(NOT test_result EQUAL 0)
  message(FATAL_ERROR "AIM's scalar GEMM fallback failed with the optional grouped-GEMM declaration removed:\n${test_output}\n${test_error}")
endif()
