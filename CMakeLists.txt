# Copyright (C) 2026 Eric C. Brown
cmake_minimum_required(VERSION 3.20)

if("${CMAKE_EXPORT_COMPILE_COMMANDS}" STREQUAL "" AND NOT DEFINED ENV{CMAKE_EXPORT_COMPILE_COMMANDS})
  set(CMAKE_EXPORT_COMPILE_COMMANDS ON CACHE BOOL "Generate a compilation database for editor tools" FORCE)
endif()
# Prefer the system SDK compiler for native macOS builds. A caller-selected
# compiler or cross toolchain always controls its own compiler selection.
if(CMAKE_HOST_APPLE AND NOT DEFINED CMAKE_TOOLCHAIN_FILE AND NOT DEFINED ENV{CMAKE_TOOLCHAIN_FILE}
   AND NOT DEFINED CMAKE_SYSTEM_NAME AND NOT DEFINED CMAKE_C_COMPILER AND NOT DEFINED ENV{CC}
   AND EXISTS "/usr/bin/clang")
  set(CMAKE_C_COMPILER "/usr/bin/clang" CACHE FILEPATH "C compiler")
endif()
project(aim VERSION 1.2.0 LANGUAGES C)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(AIM_USE_CCACHE "Use ccache as CMAKE_C_COMPILER_LAUNCHER for developer builds when available" ON)
if(AIM_USE_CCACHE AND NOT MSVC AND NOT DEFINED CMAKE_C_COMPILER_LAUNCHER
   AND "$ENV{CMAKE_C_COMPILER_LAUNCHER}" STREQUAL "")
  find_program(AIM_CCACHE_EXE NAMES ccache)
  if(AIM_CCACHE_EXE)
    set(CMAKE_C_COMPILER_LAUNCHER "${AIM_CCACHE_EXE}" CACHE STRING "C compiler launcher" FORCE)
    message(STATUS "AIM: using ccache compiler launcher (${AIM_CCACHE_EXE})")
  endif()
endif()

# One version: project(aim VERSION ...) is the version of the public header (AIM_VERSION_* of include/aim/export.h,
# tested at compile time by host bridges). A fourth part is the number of a 0.0.2.n patch release and is omitted when 0.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/include/aim/export.h" _aim_version_lines
     REGEX "^#define AIM_VERSION_(MAJOR|MINOR|PATCH|TWEAK) [0-9]+$")
foreach(_part MAJOR MINOR PATCH TWEAK)
  set(_aim_header_${_part} "")
  foreach(_line IN LISTS _aim_version_lines)
    if(_line MATCHES "^#define AIM_VERSION_${_part} ([0-9]+)$")
      set(_aim_header_${_part} "${CMAKE_MATCH_1}")
    endif()
  endforeach()
endforeach()
if(_aim_header_MAJOR STREQUAL "" OR _aim_header_MINOR STREQUAL "" OR _aim_header_PATCH STREQUAL "" OR _aim_header_TWEAK STREQUAL "")
  message(FATAL_ERROR "include/aim/export.h must define AIM_VERSION_MAJOR, _MINOR, _PATCH and _TWEAK as integer literals")
endif()
set(_aim_header_version "${_aim_header_MAJOR}.${_aim_header_MINOR}.${_aim_header_PATCH}")
if(_aim_header_TWEAK GREATER 0)
  string(APPEND _aim_header_version ".${_aim_header_TWEAK}")
endif()
if(NOT PROJECT_VERSION STREQUAL _aim_header_version)
  message(FATAL_ERROR "project(aim VERSION ${PROJECT_VERSION}) differs from AIM_VERSION_* of include/aim/export.h "
                      "(${_aim_header_version}); change both together, with CONVENTIONS.md and CITATION.cff")
endif()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/include/aim/export.h")

# aim needs IEEE floating point (CONVENTIONS.md Section 1.5; include/aim/export.h refuses a fast-math model at compile time
# and cannot see the options that define no macro). Refuse them here, in the flags given to CMake, naming the flag. A
# linked executable with -ffast-math sets flush-to-zero for the whole process (GCC links crtfastmath.o), so the linker
# flags are checked too.
set(_aim_unsafe_math_flags -Ofast -fast -ffast-math -ffinite-math-only -funsafe-math-optimizations -fassociative-math
    -freciprocal-math -fno-signed-zeros -fno-honor-nans -fno-honor-infinities -menable-unsafe-fp-math
    /fp:fast /fp:fast=2 -fp:fast -fp:fast=2 -fp-model=fast -ffp-model=fast -ffp-model=aggressive)
set(_aim_flag_variables CMAKE_C_FLAGS CMAKE_C_FLAGS_DEBUG CMAKE_C_FLAGS_RELEASE CMAKE_C_FLAGS_RELWITHDEBINFO
    CMAKE_C_FLAGS_MINSIZEREL CMAKE_EXE_LINKER_FLAGS CMAKE_SHARED_LINKER_FLAGS CMAKE_MODULE_LINKER_FLAGS
    CMAKE_C_COMPILER_ARG1)
foreach(_config IN LISTS CMAKE_CONFIGURATION_TYPES)
  string(TOUPPER "${_config}" _config_upper)
  list(APPEND _aim_flag_variables CMAKE_C_FLAGS_${_config_upper})
endforeach()
list(REMOVE_DUPLICATES _aim_flag_variables)
foreach(_variable IN LISTS _aim_flag_variables)
  if(NOT "${${_variable}}" STREQUAL "")
    separate_arguments(_aim_tokens NATIVE_COMMAND "${${_variable}}")
    set(_aim_previous "")
    foreach(_token IN LISTS _aim_tokens)
      set(_aim_bad "")
      if(_token IN_LIST _aim_unsafe_math_flags)
        set(_aim_bad "${_token}")
      elseif(_token MATCHES "^-fp-model=fast" OR _token MATCHES "^-ffp-model=fast")
        set(_aim_bad "${_token}")
      elseif(_aim_previous STREQUAL "-fp-model" AND _token MATCHES "^fast")
        set(_aim_bad "-fp-model ${_token}")
      endif()
      if(NOT _aim_bad STREQUAL "")
        message(FATAL_ERROR "aim needs IEEE floating point: ${_aim_bad} in ${_variable} selects a fast-math model, which "
                "assumes that no NaN or infinity occurs, reorders sums and flushes subnormals. Remove it (-O2 or -O3 keep "
                "IEEE semantics); see CONVENTIONS.md Section 1.5.")
      endif()
      set(_aim_previous "${_token}")
    endforeach()
  endif()
endforeach()

# icx compiles in a fast floating-point model unless it is told otherwise, and include/aim/export.h refuses that model
# (CONVENTIONS.md Section 1.5): an icx build says /fp:precise (Windows) or -fp-model=precise (Linux) for every target, so that a
# plain CMake build with icx works. A host that compiles the hosted aim.c with icx does the same in its own build. On Linux the
# contraction flag follows the model flag: -fp-model=precise contracts a * b + c by itself, -ffp-contract=off after it turns
# that off (before it, the model silently turns it back on), and the driver warns that it overrides the model, which -Werror
# would make an error (measured with icx 2026.0).
if(CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
  if(MSVC)
    add_compile_options(/fp:precise)
  else()
    add_compile_options(-fp-model=precise -ffp-contract=off -Wno-overriding-option)
  endif()
endif()

# Strictly out-of-source build guard (CONVENTIONS.md Section 1: build products & .nb never in source)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR "In-source builds are forbidden by CONVENTIONS.md. Use: cmake -B build -G Ninja")
endif()

set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# Build optimized with debug symbols unless a build type is given; use Debug only to debug.
# Multi-config generators (e.g. Visual Studio) choose per build.
get_property(AIM_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT AIM_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type: Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

# CTest reserves the declared per-test worker count and schedules independent
# cases across the configured processor budget. Default each pool to min(8, CPUs)
# so concurrent developer runs do not oversubscribe large hosts; AIM_TEST_THREAD_COUNT
# and AIM_TEST_BLAS_THREAD_COUNT in the environment override these defaults at test time.
include(ProcessorCount)
ProcessorCount(AIM_TEST_PROCESSORS)
if(NOT AIM_TEST_PROCESSORS OR AIM_TEST_PROCESSORS LESS 1)
  set(AIM_TEST_PROCESSORS 1)
endif()
if(AIM_TEST_PROCESSORS GREATER 8)
  set(AIM_TEST_DEFAULT_THREADS 8)
else()
  set(AIM_TEST_DEFAULT_THREADS "${AIM_TEST_PROCESSORS}")
endif()
set(AIM_TEST_THREAD_COUNT "${AIM_TEST_DEFAULT_THREADS}" CACHE STRING
    "Default AIM/OpenMP worker threads per threaded CTest case (overridden at test time by ENV{AIM_TEST_THREAD_COUNT})")
set(AIM_TEST_BLAS_THREAD_COUNT "${AIM_TEST_DEFAULT_THREADS}" CACHE STRING
    "Default BLAS worker threads per BLAS-dominated CTest case (overridden at test time by ENV{AIM_TEST_BLAS_THREAD_COUNT})")
foreach(_aim_thread_setting AIM_TEST_THREAD_COUNT AIM_TEST_BLAS_THREAD_COUNT)
  if(NOT ${_aim_thread_setting} MATCHES "^[0-9]+$")
    message(FATAL_ERROR "${_aim_thread_setting} must be a positive integer no greater than INT32_MAX")
  endif()
  string(REGEX REPLACE "^0+" "" _aim_thread_normalized "${${_aim_thread_setting}}")
  string(LENGTH "${_aim_thread_normalized}" _aim_thread_digits)
  if(_aim_thread_normalized STREQUAL "")
    message(FATAL_ERROR "${_aim_thread_setting} must be a positive integer no greater than INT32_MAX")
  elseif(_aim_thread_digits GREATER 10)
    message(FATAL_ERROR "${_aim_thread_setting} must be a positive integer no greater than INT32_MAX")
  elseif(_aim_thread_normalized GREATER 2147483647)
    message(FATAL_ERROR "${_aim_thread_setting} must be a positive integer no greater than INT32_MAX")
  endif()
  set(${_aim_thread_setting} "${_aim_thread_normalized}")
endforeach()
unset(_aim_thread_setting)
unset(_aim_thread_normalized)
unset(_aim_thread_digits)
if(AIM_TEST_THREAD_COUNT GREATER 1)
  set(AIM_TEST_THREAD_RESERVATION "${AIM_TEST_THREAD_COUNT}")
else()
  # Some determinism checks use a two-worker comparison when the primary pool is one.
  set(AIM_TEST_THREAD_RESERVATION 2)
endif()

option(AIM_ENABLE_OPENMP "Enable OpenMP parallel backend alongside native OS threads" ON)
option(AIM_USE_SYSTEM_BLAS "Tier 1: Use system BLAS and LAPACK when available" ON)
option(AIM_PREFER_MKL "Prefer Intel oneMKL over OpenBLAS and other system BLAS/LAPACK providers" ON)
set(AIM_OPENBLAS_ROOT "" CACHE PATH "Root of an external OpenBLAS install; takes precedence over discovered BLAS providers")
option(AIM_FETCH_LAPACK "Tier 2: Fetch Reference-LAPACK when system BLAS/LAPACK is absent" OFF)
option(AIM_ACCELERATE_NEW_LAPACK "Use Apple's typed Accelerate LAPACK interface (macOS 13.3 or newer)" ON)
option(AIM_ACCELERATE_ILP64 "Use Apple's ILP64 Accelerate LAPACK interface (macOS 26.0 or newer)" OFF)
option(AIM_ENABLE_HDF5 "Enable aim_h5 v1.0 HDF5 storage support when libhdf5 is available" ON)
option(AIM_ENABLE_LEGACY_LITERATURE "Enable explicit Bader-1990/Oviedo/Keith literature comparisons" OFF)
option(AIM_ENABLE_COVERAGE "Instrument the library and the tests for Clang source-based coverage" OFF)
option(AIM_BUILD_LINALG_BENCH "Build the optional AIM linear-algebra timing grid tools" OFF)
set(AIM_CLI_NAME "aim" CACHE STRING "Installed/built CLI executable base name")
set(AIM_LIB_NAME "aim" CACHE STRING "Shared library base name")
set(AIM_INT_MODEL "ILP64" CACHE STRING "Default AIM integer model: ILP64 (64-bit default) or LP64 (32-bit hosted compatibility)")
set_property(CACHE AIM_INT_MODEL PROPERTY STRINGS ILP64 LP64)
option(AIM_HOSTED_LP64_COMPAT "Configure single-file hosted library compatibility defaults for LP64 hosts" OFF)
set(AIM_BLAS_INT "AUTO" CACHE STRING "BLAS/LAPACK Fortran integer ABI: AUTO, LP64, or ILP64")
set_property(CACHE AIM_BLAS_INT PROPERTY STRINGS AUTO LP64 ILP64)
set(AIM_BLAS_SYMBOL_SUFFIX "" CACHE STRING "Optional BLAS/LAPACK symbol suffix: empty, 64_, or _64")
set_property(CACHE AIM_BLAS_SYMBOL_SUFFIX PROPERTY STRINGS "" "64_" "_64")

if(NOT AIM_INT_MODEL MATCHES "^(LP64|ILP64)$")
  message(FATAL_ERROR "AIM_INT_MODEL must be LP64 or ILP64")
endif()
if(AIM_OPENBLAS_ROOT AND NOT AIM_USE_SYSTEM_BLAS)
  message(FATAL_ERROR "AIM_OPENBLAS_ROOT requires AIM_USE_SYSTEM_BLAS=ON")
endif()
if(NOT AIM_BLAS_INT MATCHES "^(AUTO|LP64|ILP64)$" OR NOT AIM_BLAS_SYMBOL_SUFFIX MATCHES "^(64_|_64)?$")
  message(FATAL_ERROR "Invalid AIM_BLAS_INT or AIM_BLAS_SYMBOL_SUFFIX")
endif()
if(AIM_ACCELERATE_ILP64 AND (NOT APPLE OR NOT AIM_USE_SYSTEM_BLAS))
  message(FATAL_ERROR "AIM_ACCELERATE_ILP64 requires an Apple build with AIM_USE_SYSTEM_BLAS=ON")
endif()
if(AIM_ACCELERATE_ILP64 AND AIM_BLAS_INT STREQUAL "LP64")
  message(FATAL_ERROR "AIM_ACCELERATE_ILP64 conflicts with AIM_BLAS_INT=LP64")
endif()
if(AIM_ACCELERATE_ILP64 AND AIM_BLAS_SYMBOL_SUFFIX)
  message(FATAL_ERROR "AIM_ACCELERATE_ILP64 cannot be combined with AIM_BLAS_SYMBOL_SUFFIX")
endif()
if(AIM_ACCELERATE_ILP64 AND NOT AIM_ACCELERATE_NEW_LAPACK)
  message(FATAL_ERROR "AIM_ACCELERATE_ILP64 requires AIM_ACCELERATE_NEW_LAPACK=ON")
endif()
if(AIM_ACCELERATE_ILP64 AND
   (NOT CMAKE_OSX_DEPLOYMENT_TARGET OR CMAKE_OSX_DEPLOYMENT_TARGET VERSION_LESS "26.0"))
  message(FATAL_ERROR "Accelerate ILP64 requires an explicit macOS 26.0-or-newer CMAKE_OSX_DEPLOYMENT_TARGET")
endif()

# Consumers must see the same public types and declarations as the linked library.
function(aim_apply_public_abi tgt hosted)
  if(AIM_INT_MODEL STREQUAL "LP64" OR (hosted AND AIM_HOSTED_LP64_COMPAT))
    target_compile_definitions(${tgt} PUBLIC AIM_HOSTED_LP64=1)
  endif()
  if(AIM_ENABLE_LEGACY_LITERATURE)
    target_compile_definitions(${tgt} PUBLIC AIM_ENABLE_LEGACY_LITERATURE=1)
  endif()
endfunction()

if(CMAKE_SYSTEM_NAME MATCHES "^(FreeBSD|OpenBSD|NetBSD|DragonFly)$")
  list(APPEND CMAKE_PREFIX_PATH /usr/local /usr/pkg)
endif()

# Coverage: every target is instrumented, and each test writes its own profile (see the CTest labels at the end);
# tools/coverage_report.sh merges them into a report and into the lines each test runs.
if(AIM_ENABLE_COVERAGE)
  if(NOT CMAKE_C_COMPILER_ID MATCHES "Clang")
    message(FATAL_ERROR "AIM_ENABLE_COVERAGE needs Clang's source-based coverage: configure with CC=clang")
  endif()
  add_compile_options(-fprofile-instr-generate -fcoverage-mapping)
  add_link_options(-fprofile-instr-generate)
endif()

option(AIM_ENABLE_SANITIZERS "Enable AddressSanitizer + UndefinedBehaviorSanitizer checks" OFF)
if(AIM_ENABLE_SANITIZERS AND NOT MSVC)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()

# Strict ISO C17 configuration (CONVENTIONS.md Section 1.6): the library modules and the hosted copy are compiled with
# AIM_DISABLE_POSIX (no OS threads, no dynamic loading, no unistd.h, sys/stat.h or _POSIX_C_SOURCE), with a directory of
# stub headers in front of the system ones that stops the compile when a POSIX header is included, and with no OpenMP,
# no HDF5 and no system BLAS. It is a conformance check: the CLI and most of the tests need the system layer and are not
# built. CTest runs it from the normal build (c_iso_only_build, c_iso_only_smoke), and tools/run_forge_checks.sh from CI.
option(AIM_ISO_ONLY "Compile the library as strict ISO C17, without the POSIX layer (CONVENTIONS.md Section 1.6)" OFF)
if(AIM_ISO_ONLY)
  foreach(_aim_iso_opt AIM_ENABLE_HDF5 AIM_ENABLE_OPENMP AIM_USE_SYSTEM_BLAS AIM_FETCH_LAPACK)
    set(${_aim_iso_opt} OFF CACHE BOOL "Off in the strict ISO C17 configuration (AIM_ISO_ONLY)" FORCE)
  endforeach()
  message(STATUS "AIM_ISO_ONLY: strict ISO C17 library, without the POSIX layer (HDF5, OpenMP and system BLAS are off)")
  set(AIM_ISO_STUB_DIR "${CMAKE_CURRENT_BINARY_DIR}/iso_only/posix_headers")
  foreach(_aim_iso_header pthread.h dlfcn.h unistd.h strings.h fcntl.h dirent.h sched.h semaphore.h poll.h libgen.h
                          sys/stat.h sys/time.h sys/resource.h sys/wait.h sys/socket.h sys/mman.h netinet/in.h arpa/inet.h)
    set(_aim_iso_refusal
        "#error \"POSIX header <${_aim_iso_header}> in the strict ISO C17 configuration (CONVENTIONS.md Section 1.6)\"\n")
    if(APPLE)
      # The macOS SDK's own <stdlib.h> includes <sys/wait.h>, and that <sys/resource.h>, whatever -std says: the SDK
      # hides them only under _ANSI_SOURCE, which hides C99's snprintf as well. The stub therefore lets an inclusion
      # through to the SDK while a standard header is being read (the wrappers below define AIM_ISO_SDK_WINDOW for that
      # time and no other) and refuses every other, so a library source that includes the header itself still stops.
      string(CONCAT _aim_iso_stub
             "#if defined(AIM_ISO_SDK_WINDOW)\n#pragma GCC system_header\n#include_next <${_aim_iso_header}>\n#else\n"
             "${_aim_iso_refusal}#endif\n")
      file(GENERATE OUTPUT "${AIM_ISO_STUB_DIR}/${_aim_iso_header}" CONTENT "${_aim_iso_stub}")
    else()
      file(WRITE "${AIM_ISO_STUB_DIR}/${_aim_iso_header}" "${_aim_iso_refusal}")
    endif()
  endforeach()
  if(APPLE)
    # A wrapper for each header of the C17 library that the SDK supplies (the compiler's own <stddef.h>, <stdarg.h> and
    # <stdbool.h> need none): it opens the window around the SDK's own header, nested wrappers restore the state they
    # found, and the header is read exactly as without the wrapper. Both kinds of file are generated, not written, so
    # that a second configure leaves them (and the objects that include them) alone.
    foreach(_aim_iso_std_header assert.h complex.h ctype.h errno.h fenv.h float.h inttypes.h limits.h locale.h math.h
                                setjmp.h signal.h stdint.h stdio.h stdlib.h string.h tgmath.h time.h wchar.h wctype.h)
      string(CONCAT _aim_iso_wrapper
             "#pragma GCC system_header\n#pragma push_macro(\"AIM_ISO_SDK_WINDOW\")\n#undef AIM_ISO_SDK_WINDOW\n"
             "#define AIM_ISO_SDK_WINDOW 1\n#include_next <${_aim_iso_std_header}>\n"
             "#pragma pop_macro(\"AIM_ISO_SDK_WINDOW\")\n")
      file(GENERATE OUTPUT "${AIM_ISO_STUB_DIR}/${_aim_iso_std_header}" CONTENT "${_aim_iso_wrapper}")
    endforeach()
  endif()
endif()

find_package(Threads REQUIRED)
if(AIM_ENABLE_OPENMP)
  find_package(OpenMP)
endif()

# Three-Tier BLAS/LAPACK Resolution (CONVENTIONS.md Section 1.5)
set(AIM_LINALG_LIBS "")
set(AIM_LINALG_DEFS "")
set(AIM_CBLAS_INCLUDE_DIR "")
set(AIM_OPENBLAS_CBLAS_INCLUDE_DIR "")
set(AIM_LINALG_PROVIDER "")
set(_aim_linalg_integer_bits "")
set(AIM_LINALG_ACCELERATE OFF)
if(AIM_USE_SYSTEM_BLAS)
  if(AIM_ACCELERATE_ILP64 AND NOT APPLE)
    message(FATAL_ERROR "AIM_ACCELERATE_ILP64 is available only with Apple's Accelerate framework")
  endif()
  # A BLAS library name alone does not establish that LAPACK is present, or
  # that its Fortran symbols use the same suffix as BLAS.
  include(CheckCSourceCompiles)
  include(CheckCSourceRuns)
  function(aim_check_linalg_symbols libs suffix result)
    set(CMAKE_REQUIRED_LIBRARIES "${libs}")
    unset(AIM_LINKS_LINALG CACHE)
    check_c_source_compiles("extern void dgemm${suffix}(void); extern void dgemv${suffix}(void);
      extern void daxpy${suffix}(void); extern void ddot${suffix}(void); extern void dnrm2${suffix}(void);
      extern void dscal${suffix}(void); extern void dcopy${suffix}(void); extern void dger${suffix}(void);
      extern void dsyev${suffix}(void); extern void dgetrf${suffix}(void);
      extern void dgetrs${suffix}(void); extern void dpotrf${suffix}(void);
      extern void dpotrs${suffix}(void);
      int main(void) { dgemm${suffix}(); dgemv${suffix}(); daxpy${suffix}(); (void)ddot${suffix}();
        (void)dnrm2${suffix}(); dscal${suffix}(); dcopy${suffix}(); dger${suffix}(); dsyev${suffix}();
        dgetrf${suffix}(); dgetrs${suffix}(); dpotrf${suffix}(); dpotrs${suffix}(); return 0; }" AIM_LINKS_LINALG)
    set(${result} "${AIM_LINKS_LINALG}" PARENT_SCOPE)
  endfunction()
  function(aim_check_accelerate_typed_api framework use_new_lapack use_ilp64 result)
    set(CMAKE_REQUIRED_LIBRARIES "${framework}")
    set(CMAKE_REQUIRED_DEFINITIONS)
    if(use_new_lapack)
      list(APPEND CMAKE_REQUIRED_DEFINITIONS -DACCELERATE_NEW_LAPACK=1)
    endif()
    if(use_ilp64)
      list(APPEND CMAKE_REQUIRED_DEFINITIONS -DACCELERATE_LAPACK_ILP64=1)
    endif()
    unset(AIM_ACCELERATE_TYPED_API CACHE)
    check_c_source_compiles("#include <Accelerate/Accelerate.h>
      #if defined(ACCELERATE_NEW_LAPACK)
      typedef __LAPACK_int aim_accelerate_int;
      #else
      typedef __CLPK_integer aim_accelerate_int;
      #endif
      #if defined(ACCELERATE_LAPACK_ILP64)
      _Static_assert(sizeof(aim_accelerate_int) == 8, \"Accelerate ILP64 must use 64-bit integers\");
      #else
      _Static_assert(sizeof(aim_accelerate_int) == 4, \"Accelerate LP64 must use 32-bit integers\");
      #endif
      int main(void) {
        aim_accelerate_int n = 0, lda = 1, lwork = -1, info = 0;
        double a = 0.0, w = 0.0, work = 0.0, alpha = 1.0, beta = 0.0;
        char job = 'N', uplo = 'U';
        cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, n, n,
                    alpha, &a, lda, &a, lda, beta, &a, lda);
        dsyev_(&job, &uplo, &n, &a, &lda, &w, &work, &lwork, &info);
        return (int)sizeof(aim_accelerate_int);
      }" AIM_ACCELERATE_TYPED_API)
    set(${result} "${AIM_ACCELERATE_TYPED_API}" PARENT_SCOPE)
  endfunction()
  function(aim_check_mkl_dgemm_batch result)
    set(CMAKE_REQUIRED_LIBRARIES MKL::MKL)
    unset(AIM_LINKS_MKL_DGEMM_BATCH CACHE)
    if(MKL_INTERFACE STREQUAL "lp64")
      set(_aim_mkl_integer_bits 32)
    elseif(MKL_INTERFACE STREQUAL "ilp64")
      set(_aim_mkl_integer_bits 64)
    else()
      set(${result} FALSE PARENT_SCOPE)
      return()
    endif()
    if(CMAKE_CROSSCOMPILING)
      set(AIM_LINKS_MKL_DGEMM_BATCH FALSE)
    else()
      check_c_source_runs("#include <limits.h>
      #include <stdint.h>
      #include <mkl.h>
      _Static_assert(sizeof(MKL_INT) * CHAR_BIT == ${_aim_mkl_integer_bits}, \"oneMKL CBLAS integer width must match its configured interface\");
      extern double ddot_(const void *, const double *, const void *, const double *, const void *);
      static int aim_mkl_integer_abi_matches(void) {
        if (CHAR_BIT != 8) return 0;
        uint32_t marker = UINT32_C(0x01020304);
        const unsigned char *bytes = (const unsigned char *)&marker;
        int little_endian;
        if (bytes[0] == 0x04 && bytes[1] == 0x03 && bytes[2] == 0x02 && bytes[3] == 0x01)
          little_endian = 1;
        else if (bytes[0] == 0x01 && bytes[1] == 0x02 && bytes[2] == 0x03 && bytes[3] == 0x04)
          little_endian = 0;
        else
          return 0;
        int64_t n = little_endian ? -INT64_C(4294967295) : INT64_C(1), inc = 1;
        const double x = 2.0, y = 3.0;
        double dot = ddot_(&n, &x, &inc, &y, &inc);
        if (${_aim_mkl_integer_bits} == 32) return little_endian ? dot == 6.0 : dot == 0.0;
        return little_endian ? dot == 0.0 : dot == 6.0;
      }
      int main(void) {
        if (!aim_mkl_integer_abi_matches()) return 1;
        (void)sizeof(&cblas_dgemm_batch);
        CBLAS_TRANSPOSE t[1] = { CblasNoTrans };
        MKL_INT d[1] = { 1 }, groups[1] = { 1 }, lda[1] = { 1 };
        double alpha[1] = { 1.0 }, beta[1] = { 0.0 };
        double av[1] = { 2.0 }, bv[1] = { 3.0 }, cv[1] = { 0.0 };
        const double *a[1] = { av }, *b[1] = { bv }; double *c[1] = { cv };
        cblas_dgemm_batch(CblasRowMajor, t, t, d, d, d, alpha, a, lda, b, lda, beta, c, lda, 1, groups);
        return cv[0] == 6.0 ? 0 : 1;
      }" AIM_LINKS_MKL_DGEMM_BATCH)
    endif()
    if(AIM_LINKS_MKL_DGEMM_BATCH STREQUAL "1" OR AIM_LINKS_MKL_DGEMM_BATCH STREQUAL "TRUE" OR
       AIM_LINKS_MKL_DGEMM_BATCH STREQUAL "ON")
      set(${result} TRUE PARENT_SCOPE)
    else()
      set(${result} FALSE PARENT_SCOPE)
    endif()
  endfunction()
  function(aim_check_cblas_dgemm_batch libs includes symbol_suffix expected_bits result)
    set(CMAKE_REQUIRED_LIBRARIES "${libs}")
    set(CMAKE_REQUIRED_INCLUDES "${includes}")
    set(_aim_saved_required_link_options "${CMAKE_REQUIRED_LINK_OPTIONS}")
    if(UNIX)
      foreach(_aim_required_library IN LISTS libs)
        if(IS_ABSOLUTE "${_aim_required_library}")
          get_filename_component(_aim_required_library_dir "${_aim_required_library}" DIRECTORY)
          list(APPEND CMAKE_REQUIRED_LINK_OPTIONS "-Wl,-rpath,${_aim_required_library_dir}")
        endif()
      endforeach()
    endif()
    unset(AIM_OPENBLAS_BATCH_ABI_PROBE)
    unset(AIM_OPENBLAS_BATCH_ABI_PROBE CACHE)
    if(CMAKE_CROSSCOMPILING)
      set(AIM_OPENBLAS_BATCH_ABI_PROBE FALSE)
    else()
      check_c_source_runs("#include <limits.h>
      #include <stdint.h>
      #include <cblas.h>
      extern double ddot${symbol_suffix}(const void *, const double *, const void *, const double *, const void *);
      _Static_assert(sizeof(blasint) * CHAR_BIT == ${expected_bits}, \"OpenBLAS CBLAS header integer width must match the selected provider ABI\");
      static int aim_openblas_integer_abi_matches(void) {
        if (CHAR_BIT != 8) return 0;
        uint32_t marker = UINT32_C(0x01020304);
        const unsigned char *bytes = (const unsigned char *)&marker;
        int little_endian;
        if (bytes[0] == 0x04 && bytes[1] == 0x03 && bytes[2] == 0x02 && bytes[3] == 0x01)
          little_endian = 1;
        else if (bytes[0] == 0x01 && bytes[1] == 0x02 && bytes[2] == 0x03 && bytes[3] == 0x04)
          little_endian = 0;
        else
          return 0;
        int64_t n = little_endian ? -INT64_C(4294967295) : INT64_C(1), inc = 1;
        const double x = 2.0, y = 3.0;
        double dot = ddot${symbol_suffix}(&n, &x, &inc, &y, &inc);
        if (${expected_bits} == 32) return little_endian ? dot == 6.0 : dot == 0.0;
        return little_endian ? dot == 0.0 : dot == 6.0;
      }
      int main(void) {
        if (!aim_openblas_integer_abi_matches()) return 1;
        (void)sizeof(&cblas_dgemm_batch);
        enum CBLAS_TRANSPOSE t[1] = { CblasNoTrans };
        blasint d[1] = { 1 }, groups[1] = { 1 }, lda[1] = { 1 };
        double alpha[1] = { 1.0 }, beta[1] = { 0.0 };
        double av[1] = { 2.0 }, bv[1] = { 3.0 }, cv[1] = { 0.0 };
        const double *a[1] = { av }, *b[1] = { bv }; double *c[1] = { cv };
        cblas_dgemm_batch(CblasRowMajor, t, t, d, d, d, alpha, a, lda, b, lda, beta, c, lda, 1, groups);
        return cv[0] == 6.0 ? 0 : 1;
      }" AIM_OPENBLAS_BATCH_ABI_PROBE)
    endif()
    set(CMAKE_REQUIRED_LINK_OPTIONS "${_aim_saved_required_link_options}")
    if(AIM_OPENBLAS_BATCH_ABI_PROBE STREQUAL "1" OR AIM_OPENBLAS_BATCH_ABI_PROBE STREQUAL "TRUE" OR
       AIM_OPENBLAS_BATCH_ABI_PROBE STREQUAL "ON")
      set(${result} TRUE PARENT_SCOPE)
    else()
      set(${result} FALSE PARENT_SCOPE)
    endif()
  endfunction()
  function(aim_path_is_within_root path root result)
    if(NOT EXISTS "${path}" OR NOT IS_DIRECTORY "${root}")
      set(${result} FALSE PARENT_SCOPE)
      return()
    endif()
    # Preserve an intentional library symlink in the pinned prefix; the
    # compile-and-run probe below verifies the resolved header/library ABI pair.
    get_filename_component(_aim_path_abs "${path}" ABSOLUTE)
    get_filename_component(_aim_root_abs "${root}" ABSOLUTE)
    if(NOT _aim_root_abs STREQUAL "/")
      string(REGEX REPLACE "/+$" "" _aim_root_abs "${_aim_root_abs}")
    endif()
    if(_aim_root_abs STREQUAL "/")
      set(_aim_within_root TRUE)
    else()
      string(FIND "${_aim_path_abs}/" "${_aim_root_abs}/" _aim_root_prefix_position)
      if("${_aim_path_abs}" STREQUAL "${_aim_root_abs}" OR _aim_root_prefix_position EQUAL 0)
        set(_aim_within_root TRUE)
      else()
        set(_aim_within_root FALSE)
      endif()
    endif()
    set(${result} "${_aim_within_root}" PARENT_SCOPE)
  endfunction()

  # Prefer oneMKL when installed. Match its integer interface to the AIM BLAS
  # ABI choice so the same range checks protect both Fortran and CBLAS calls.
  if(AIM_PREFER_MKL AND NOT AIM_OPENBLAS_ROOT AND NOT AIM_ACCELERATE_ILP64 AND NOT AIM_BLAS_SYMBOL_SUFFIX)
    if(AIM_BLAS_INT STREQUAL "LP64" OR (AIM_BLAS_INT STREQUAL "AUTO" AND AIM_INT_MODEL STREQUAL "LP64"))
      set(MKL_INTERFACE lp64)
    else()
      set(MKL_INTERFACE ilp64)
    endif()
    if(AIM_ENABLE_OPENMP AND OpenMP_C_FOUND AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
      set(MKL_THREADING gnu_thread)
    else()
      set(MKL_THREADING sequential)
    endif()
    set(_aim_mkl_hints)
    if(DEFINED ENV{MKLROOT})
      list(APPEND _aim_mkl_hints "$ENV{MKLROOT}/lib/cmake/mkl")
    endif()
    list(APPEND _aim_mkl_hints "/opt/intel/oneapi/mkl/latest/lib/cmake/mkl")
    find_package(MKL CONFIG QUIET HINTS ${_aim_mkl_hints})
    if(TARGET MKL::MKL)
      aim_check_linalg_symbols("MKL::MKL" "_" _aim_mkl_symbols)
      if(_aim_mkl_symbols)
        set(AIM_LINALG_LIBS MKL::MKL)
        set(AIM_LINALG_DEFS AIM_HAVE_SYSTEM_BLAS_LAPACK=1 AIM_HAVE_MKL=1)
        set(_aim_blas_suffix "_")
        set(AIM_LINALG_MKL TRUE)
        if(MKL_INTERFACE STREQUAL "lp64")
          set(_aim_linalg_integer_bits 32)
        else()
          set(_aim_linalg_integer_bits 64)
        endif()
      endif()
    endif()
  endif()

  set(_aim_blas_suffix "_")
  if(AIM_BLAS_SYMBOL_SUFFIX STREQUAL "64_")
    set(_aim_blas_suffix "_64_")
  elseif(AIM_BLAS_SYMBOL_SUFFIX STREQUAL "_64")
    set(_aim_blas_suffix "_64")
  endif()
  # Accelerate is present on Apple platforms even when no third-party BLAS is
  # installed. Use its typed CBLAS/LAPACK headers rather than treating its
  # Fortran symbols as a generic compiler-dependent ABI. It precedes OpenBLAS
  # when the requested ABI permits this interface.
  if(NOT AIM_LINALG_LIBS AND NOT AIM_OPENBLAS_ROOT AND APPLE AND NOT AIM_BLAS_SYMBOL_SUFFIX AND
     (NOT AIM_BLAS_INT STREQUAL "ILP64" OR AIM_ACCELERATE_ILP64))
    find_library(AIM_ACCELERATE_FRAMEWORK Accelerate)
    if(AIM_ACCELERATE_FRAMEWORK)
      set(_aim_accelerate_sdk_ok TRUE)
      if(AIM_ACCELERATE_NEW_LAPACK AND CMAKE_OSX_DEPLOYMENT_TARGET AND
         CMAKE_OSX_DEPLOYMENT_TARGET VERSION_LESS "13.3")
        set(_aim_accelerate_sdk_ok FALSE)
        message(STATUS "Skipping Accelerate's new LAPACK API: deployment target is below macOS 13.3")
      endif()
      set(_aim_accelerate_typed_api FALSE)
      if(_aim_accelerate_sdk_ok)
        aim_check_accelerate_typed_api("${AIM_ACCELERATE_FRAMEWORK}"
                                       "${AIM_ACCELERATE_NEW_LAPACK}"
                                       "${AIM_ACCELERATE_ILP64}"
                                       _aim_accelerate_typed_api)
      endif()
      if(_aim_accelerate_typed_api)
        set(AIM_LINALG_LIBS "${AIM_ACCELERATE_FRAMEWORK}")
        set(AIM_LINALG_PROVIDER "Apple Accelerate")
        set(AIM_LINALG_ACCELERATE ON)
        if(AIM_ACCELERATE_ILP64)
          set(AIM_LINALG_ACCELERATE_ABI "ILP64")
          set(_aim_linalg_integer_bits 64)
        else()
          set(AIM_LINALG_ACCELERATE_ABI "LP64")
          set(_aim_linalg_integer_bits 32)
        endif()
        set(AIM_LINALG_DEFS AIM_HAVE_SYSTEM_BLAS_LAPACK=1 AIM_HAVE_ACCELERATE=1)
        if(AIM_ACCELERATE_NEW_LAPACK)
          list(APPEND AIM_LINALG_DEFS ACCELERATE_NEW_LAPACK=1)
        endif()
        if(AIM_ACCELERATE_ILP64)
          list(APPEND AIM_LINALG_DEFS ACCELERATE_LAPACK_ILP64=1 AIM_ACCELERATE_ILP64=1)
        endif()
      else()
        message(STATUS "Apple Accelerate's requested typed interface is unavailable; continuing provider search")
      endif()
    endif()
  endif()
  if(AIM_ACCELERATE_ILP64 AND NOT AIM_LINALG_ACCELERATE)
    message(FATAL_ERROR "AIM_ACCELERATE_ILP64 was requested, but Apple's Accelerate provider was not selected")
  endif()
  if(NOT AIM_LINALG_LIBS AND NOT AIM_ACCELERATE_ILP64 AND
     (AIM_BLAS_INT STREQUAL "ILP64" OR (AIM_INT_MODEL STREQUAL "ILP64" AND AIM_BLAS_INT STREQUAL "AUTO")))
    if(AIM_OPENBLAS_ROOT)
      unset(AIM_OPENBLAS_ROOT_ILP64_LIB CACHE)
      find_library(AIM_OPENBLAS_ROOT_ILP64_LIB NAMES openblas64 openblas64_ openblas_ilp64
                   HINTS "${AIM_OPENBLAS_ROOT}" PATH_SUFFIXES lib lib64 NO_DEFAULT_PATH)
      set(_aim_ilp64_openblas_lib "${AIM_OPENBLAS_ROOT_ILP64_LIB}")
    else()
      find_library(AIM_ILP64_BLAS_LIB NAMES openblas64 openblas64_ openblas_ilp64)
      set(_aim_ilp64_openblas_lib "${AIM_ILP64_BLAS_LIB}")
    endif()
    if(_aim_ilp64_openblas_lib)
      set(_aim_candidates "${_aim_blas_suffix}")
      if(NOT AIM_BLAS_SYMBOL_SUFFIX)
        list(APPEND _aim_candidates "_64_" "_64")
      endif()
      foreach(_suffix IN LISTS _aim_candidates)
        aim_check_linalg_symbols("${_aim_ilp64_openblas_lib}" "${_suffix}" _links)
        if(_links)
          set(AIM_LINALG_LIBS "${_aim_ilp64_openblas_lib}")
          set(_aim_blas_suffix "${_suffix}")
          set(AIM_LINALG_PROVIDER "OpenBLAS ILP64")
          set(_aim_linalg_integer_bits 64)
          break()
        endif()
      endforeach()
    endif()
  endif()
  # Prefer Apple's native typed backend over an incidental OpenBLAS install;
  # an explicit AIM_OPENBLAS_ROOT selects that external provider instead.
  if(NOT AIM_LINALG_LIBS AND NOT AIM_ACCELERATE_ILP64 AND
     NOT AIM_BLAS_INT STREQUAL "ILP64" AND NOT AIM_BLAS_SYMBOL_SUFFIX)
    if(AIM_OPENBLAS_ROOT)
      unset(AIM_OPENBLAS_ROOT_LP64_LIB CACHE)
      find_library(AIM_OPENBLAS_ROOT_LP64_LIB NAMES openblas
                   HINTS "${AIM_OPENBLAS_ROOT}" PATH_SUFFIXES lib lib64 NO_DEFAULT_PATH)
      set(_aim_lp64_openblas_lib "${AIM_OPENBLAS_ROOT_LP64_LIB}")
    else()
      find_library(AIM_OPENBLAS_LP64_LIB NAMES openblas)
      set(_aim_lp64_openblas_lib "${AIM_OPENBLAS_LP64_LIB}")
    endif()
    if(_aim_lp64_openblas_lib)
      aim_check_linalg_symbols("${_aim_lp64_openblas_lib}" "_" _aim_openblas_symbols)
      if(_aim_openblas_symbols)
        set(AIM_LINALG_LIBS "${_aim_lp64_openblas_lib}")
        set(_aim_blas_suffix "_")
        set(AIM_LINALG_PROVIDER "OpenBLAS")
        set(_aim_linalg_integer_bits 32)
      endif()
    endif()
  endif()
  if(NOT AIM_LINALG_LIBS AND NOT AIM_OPENBLAS_ROOT)
    find_package(BLAS QUIET)
    find_package(LAPACK QUIET)
    if(BLAS_FOUND AND LAPACK_FOUND)
      set(_aim_generic_accelerate FALSE)
      if(APPLE AND AIM_ACCELERATE_FRAMEWORK AND
         "${LAPACK_LIBRARIES};${BLAS_LIBRARIES}" MATCHES "[Aa]ccelerate|[Vv]ec[Ll]ib")
        set(_aim_generic_accelerate TRUE)
      endif()
      if(NOT _aim_generic_accelerate)
        aim_check_linalg_symbols("${LAPACK_LIBRARIES};${BLAS_LIBRARIES}" "${_aim_blas_suffix}" _links)
      else()
        set(_links FALSE)
        message(STATUS "Skipping Accelerate's generic Fortran ABI; AIM requires its typed adapter")
      endif()
      if(_links)
        set(AIM_LINALG_LIBS ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
        if("${AIM_LINALG_LIBS}" MATCHES "[Oo]pen[Bb][Ll][Aa][Ss]")
          set(AIM_LINALG_PROVIDER "OpenBLAS")
        else()
          set(AIM_LINALG_PROVIDER "System BLAS/LAPACK")
        endif()
        if(AIM_BLAS_INT STREQUAL "ILP64" OR _aim_blas_suffix MATCHES "64")
          set(_aim_linalg_integer_bits 64)
        else()
          set(_aim_linalg_integer_bits 32)
        endif()
      endif()
    endif()
  endif()
  if(AIM_OPENBLAS_ROOT AND NOT AIM_LINALG_LIBS)
    message(FATAL_ERROR
      "AIM_OPENBLAS_ROOT=${AIM_OPENBLAS_ROOT} does not contain an OpenBLAS library compatible with the requested ABI and AIM symbols")
  endif()
  if(AIM_LINALG_LIBS)
    if(AIM_LINALG_PROVIDER MATCHES "OpenBLAS")
      list(APPEND AIM_LINALG_DEFS AIM_HAVE_OPENBLAS=1)
    endif()
    if(AIM_LINALG_ACCELERATE)
      message(STATUS "AIM Linear Algebra: Tier 1 (${AIM_LINALG_PROVIDER}; typed ${AIM_LINALG_ACCELERATE_ABI})")
    elseif(NOT AIM_LINALG_MKL)
      list(APPEND AIM_LINALG_DEFS AIM_HAVE_SYSTEM_BLAS_LAPACK=1
      "AIM_BLAS_DGEMM_SYMBOL=dgemm${_aim_blas_suffix}" "AIM_BLAS_DGEMV_SYMBOL=dgemv${_aim_blas_suffix}"
      "AIM_BLAS_DAXPY_SYMBOL=daxpy${_aim_blas_suffix}" "AIM_BLAS_DDOT_SYMBOL=ddot${_aim_blas_suffix}"
      "AIM_BLAS_DNRM2_SYMBOL=dnrm2${_aim_blas_suffix}" "AIM_BLAS_DSCAL_SYMBOL=dscal${_aim_blas_suffix}"
      "AIM_BLAS_DCOPY_SYMBOL=dcopy${_aim_blas_suffix}" "AIM_BLAS_DGER_SYMBOL=dger${_aim_blas_suffix}"
      "AIM_BLAS_DSYEV_SYMBOL=dsyev${_aim_blas_suffix}"
      "AIM_BLAS_DGETRF_SYMBOL=dgetrf${_aim_blas_suffix}" "AIM_BLAS_DGETRS_SYMBOL=dgetrs${_aim_blas_suffix}"
      "AIM_BLAS_DPOTRF_SYMBOL=dpotrf${_aim_blas_suffix}" "AIM_BLAS_DPOTRS_SYMBOL=dpotrs${_aim_blas_suffix}")
    endif()

    # The grouped CBLAS GEMM extension is not part of standard BLAS. Detect it
    # with the selected provider and header instead of assuming a vendor API.
    if(AIM_LINALG_ACCELERATE)
      # Accelerate currently exposes the standard CBLAS calls but not the
      # vendor grouped-GEMM extension detected below.
      set(AIM_LINKS_CBLAS_DGEMM_BATCH FALSE)
    elseif(AIM_LINALG_MKL)
      aim_check_mkl_dgemm_batch(AIM_LINKS_MKL_DGEMM_BATCH)
      if(AIM_LINKS_MKL_DGEMM_BATCH)
        list(APPEND AIM_LINALG_DEFS AIM_HAVE_CBLAS_DGEMM_BATCH=1)
      endif()
      set(AIM_LINALG_PROVIDER "oneMKL ${MKL_INTERFACE}")
      message(STATUS "AIM Linear Algebra: Tier 1 (${AIM_LINALG_PROVIDER}; batch GEMM ${AIM_LINKS_MKL_DGEMM_BATCH})")
    else()
      set(AIM_LINKS_CBLAS_DGEMM_BATCH FALSE)
      if(AIM_OPENBLAS_ROOT AND AIM_LINALG_PROVIDER MATCHES "OpenBLAS")
        unset(AIM_OPENBLAS_ROOT_CBLAS_INCLUDE_DIR CACHE)
        find_path(AIM_OPENBLAS_ROOT_CBLAS_INCLUDE_DIR NAMES cblas.h
                  HINTS "${AIM_OPENBLAS_ROOT}/include" "${AIM_OPENBLAS_ROOT}/include/openblas"
                  NO_DEFAULT_PATH)
        set(_aim_openblas_batch_library "")
        foreach(_aim_provider_library IN LISTS AIM_LINALG_LIBS)
          if(IS_ABSOLUTE "${_aim_provider_library}" AND EXISTS "${_aim_provider_library}" AND
             "${_aim_provider_library}" MATCHES "[Oo]pen[Bb][Ll][Aa][Ss]")
            set(_aim_openblas_batch_library "${_aim_provider_library}")
            break()
          endif()
        endforeach()
        if(AIM_OPENBLAS_ROOT_CBLAS_INCLUDE_DIR AND _aim_openblas_batch_library AND
           _aim_linalg_integer_bits MATCHES "^(32|64)$")
          aim_path_is_within_root("${_aim_openblas_batch_library}" "${AIM_OPENBLAS_ROOT}" _aim_openblas_library_is_pinned)
          aim_path_is_within_root("${AIM_OPENBLAS_ROOT_CBLAS_INCLUDE_DIR}/cblas.h" "${AIM_OPENBLAS_ROOT}"
                                  _aim_openblas_header_is_pinned)
          if(_aim_openblas_library_is_pinned AND _aim_openblas_header_is_pinned)
            set(AIM_OPENBLAS_CBLAS_INCLUDE_DIR "${AIM_OPENBLAS_ROOT_CBLAS_INCLUDE_DIR}")
            aim_check_cblas_dgemm_batch("${_aim_openblas_batch_library}"
                                        "${AIM_OPENBLAS_CBLAS_INCLUDE_DIR}"
                                        "${_aim_blas_suffix}" "${_aim_linalg_integer_bits}"
                                        _aim_openblas_batch_supported)
            if(_aim_openblas_batch_supported)
              set(AIM_LINKS_CBLAS_DGEMM_BATCH TRUE)
              set(AIM_CBLAS_INCLUDE_DIR "${AIM_OPENBLAS_CBLAS_INCLUDE_DIR}")
              list(APPEND AIM_LINALG_DEFS AIM_HAVE_CBLAS_DGEMM_BATCH=1)
            endif()
          else()
            message(STATUS "Disabling OpenBLAS grouped GEMM: selected CBLAS header and library must resolve inside AIM_OPENBLAS_ROOT")
          endif()
        endif()
      endif()
      message(STATUS "AIM Linear Algebra: Tier 1 (${AIM_LINALG_PROVIDER}; grouped CBLAS enabled only for a pinned, ABI-matched OpenBLAS provider; batch GEMM ${AIM_LINKS_CBLAS_DGEMM_BATCH})")
    endif()
  endif()
endif()
if(NOT AIM_LINALG_DEFS AND AIM_FETCH_LAPACK)
  include(CheckLanguage)
  check_language(Fortran)
  if(CMAKE_Fortran_COMPILER)
    enable_language(Fortran)
    include(FetchContent)
    FetchContent_Declare(
      reflapack
      GIT_REPOSITORY https://github.com/Reference-LAPACK/lapack.git
      GIT_TAG v3.12.0
    )
    set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(reflapack)
    list(APPEND AIM_LINALG_LIBS lapack blas)
    list(APPEND AIM_LINALG_DEFS AIM_HAVE_FETCH_LAPACK=1)
    message(STATUS "AIM Linear Algebra: Tier 2 (Fetched Reference-LAPACK)")
  endif()
endif()
if(NOT AIM_LINALG_DEFS)
  message(STATUS "AIM Linear Algebra: Tier 3 (Built-in pure-C17 mathlib)")
endif()

set(AIM_HDF5_LIBS "")
set(AIM_HDF5_INCS "")
set(AIM_HDF5_FOUND OFF)
set(AIM_PACKAGE_HDF5_STATIC OFF)
set(AIM_PACKAGE_HDF5_NEEDS_ZLIB OFF)
set(AIM_PACKAGE_HDF5_NEEDS_LIBAEC OFF)
if(AIM_ENABLE_HDF5)
  find_package(HDF5 QUIET COMPONENTS C)
  if(HDF5_FOUND)
    set(AIM_HDF5_FOUND ON)
    if(HDF5_USE_STATIC_LIBRARIES)
      set(AIM_PACKAGE_HDF5_STATIC ON)

      # Some static HDF5 CMake exports refer to imported compression targets
      # without loading their package configs. Resolve just those targets before
      # CMake validates the final link interfaces during generation.
      set(_aim_hdf5_target_candidates
        HDF5::HDF5
        ${HDF5_C_LIBRARIES}
        ${HDF5_LIBRARIES}
      )
      list(REMOVE_DUPLICATES _aim_hdf5_target_candidates)
      set(_aim_hdf5_link_interface "")
      foreach(_aim_hdf5_target IN LISTS _aim_hdf5_target_candidates)
        if(TARGET "${_aim_hdf5_target}")
          get_target_property(_aim_hdf5_target_links "${_aim_hdf5_target}" INTERFACE_LINK_LIBRARIES)
          if(_aim_hdf5_target_links AND NOT _aim_hdf5_target_links MATCHES "-NOTFOUND$")
            string(APPEND _aim_hdf5_link_interface ";${_aim_hdf5_target_links}")
          endif()
        endif()
      endforeach()

      string(FIND "${_aim_hdf5_link_interface}" "ZLIB::ZLIB" _aim_hdf5_zlib_ref)
      if(NOT _aim_hdf5_zlib_ref EQUAL -1)
        set(AIM_PACKAGE_HDF5_NEEDS_ZLIB ON)
        if(NOT TARGET ZLIB::ZLIB)
          find_package(ZLIB QUIET)
        endif()
        if(NOT TARGET ZLIB::ZLIB)
          message(FATAL_ERROR "The selected static HDF5 package requires ZLIB::ZLIB, but ZLIB was not found")
        endif()
      endif()

      set(_aim_hdf5_libaec_target_names
        libaec::aec-shared
        libaec::sz-shared
        libaec::aec-static
        libaec::sz-static
        libaec::aec
        libaec::sz
      )
      set(_aim_hdf5_required_libaec_targets "")
      foreach(_aim_hdf5_libaec_target IN LISTS _aim_hdf5_libaec_target_names)
        string(FIND "${_aim_hdf5_link_interface}" "${_aim_hdf5_libaec_target}" _aim_hdf5_libaec_ref)
        if(NOT _aim_hdf5_libaec_ref EQUAL -1)
          list(APPEND _aim_hdf5_required_libaec_targets "${_aim_hdf5_libaec_target}")
        endif()
      endforeach()
      if(_aim_hdf5_required_libaec_targets)
        set(AIM_PACKAGE_HDF5_NEEDS_LIBAEC ON)
        foreach(_aim_hdf5_libaec_target IN LISTS _aim_hdf5_required_libaec_targets)
          if(NOT TARGET "${_aim_hdf5_libaec_target}")
            find_package(libaec CONFIG QUIET)
            break()
          endif()
        endforeach()
        foreach(_aim_hdf5_libaec_target IN LISTS _aim_hdf5_required_libaec_targets)
          if(NOT TARGET "${_aim_hdf5_libaec_target}")
            message(FATAL_ERROR
              "The selected static HDF5 package requires ${_aim_hdf5_libaec_target}, but libaec was not found")
          endif()
        endforeach()
      endif()
      unset(_aim_hdf5_libaec_target)
      unset(_aim_hdf5_libaec_target_names)
      unset(_aim_hdf5_required_libaec_targets)
      unset(_aim_hdf5_libaec_ref)
      unset(_aim_hdf5_zlib_ref)
      unset(_aim_hdf5_target)
      unset(_aim_hdf5_target_links)
      unset(_aim_hdf5_target_candidates)
      unset(_aim_hdf5_link_interface)
    endif()
    if(TARGET HDF5::HDF5)
      set(AIM_HDF5_LIBS HDF5::HDF5)
    else()
      set(AIM_HDF5_LIBS ${HDF5_C_LIBRARIES} ${HDF5_LIBRARIES})
      set(AIM_HDF5_INCS ${HDF5_INCLUDE_DIRS})
    endif()
    message(STATUS "AIM aim_h5 Storage: enabled (HDF5 found)")
  else()
    message(STATUS "AIM aim_h5 Storage: disabled (libhdf5 not found; .wfx / text fallback active)")
  endif()
else()
  message(STATUS "AIM aim_h5 Storage: disabled via AIM_ENABLE_HDF5=OFF (.wfx / text fallback active)")
endif()

function(aim_apply_c_flags tgt use_ext_linalg)
  if(MSVC)
    target_compile_options(${tgt} PRIVATE /W4 /WX)
    # standard C file functions are used deliberately; MSVC's *_s variants are not portable C
    target_compile_definitions(${tgt} PRIVATE _CRT_SECURE_NO_WARNINGS)
  else()
    target_compile_options(${tgt} PRIVATE -Wall -Wextra -Wpedantic -Werror=vla -Werror)
    # no fused multiply-add contraction: on targets with FMA (arm64) it breaks exact symmetry cancellations
    # (tests/test_basin_flow_signed_permutations.c), so every platform rounds the same way
    target_compile_options(${tgt} PRIVATE -ffp-contract=off)
  endif()
  # icx defaults to a fast floating-point model that flushes subnormals to zero and reorders sums; the library needs
  # IEEE semantics (tests/test_inertia.c fails without them).
  if(CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    if(MSVC)
      target_compile_options(${tgt} PRIVATE /fp:precise)
    else()
      target_compile_options(${tgt} PRIVATE -fp-model=precise -ffp-contract=off -Wno-overriding-option)
    endif()
  endif()
  if(AIM_ISO_ONLY)
    # the library and the hosted copy: no system layer at all, and no POSIX header may be included (the tests keep theirs)
    if(tgt MATCHES "^aim(_static|_hosted|_hosted_internal)?$")
      target_compile_definitions(${tgt} PRIVATE AIM_DISABLE_POSIX=1)
      target_include_directories(${tgt} BEFORE PRIVATE "${AIM_ISO_STUB_DIR}")
    endif()
  else()
    target_link_libraries(${tgt} PRIVATE Threads::Threads)
    if(APPLE)
      target_compile_definitions(${tgt} PRIVATE AIM_HAVE_GCD=1)
    endif()
  endif()
  if(UNIX)
    # macOS supplies the C math functions in libSystem.
    if(NOT APPLE)
      target_link_libraries(${tgt} PRIVATE m)
    endif()
    if(NOT AIM_ISO_ONLY)
      target_link_libraries(${tgt} PRIVATE ${CMAKE_DL_LIBS})
    endif()
  endif()
  if(AIM_ENABLE_OPENMP AND OpenMP_C_FOUND)
    target_link_libraries(${tgt} PRIVATE OpenMP::OpenMP_C)
  endif()
  if(use_ext_linalg AND AIM_LINALG_LIBS)
    target_compile_definitions(${tgt} PRIVATE ${AIM_LINALG_DEFS})
    if(AIM_CBLAS_INCLUDE_DIR)
      target_include_directories(${tgt} SYSTEM PRIVATE "${AIM_CBLAS_INCLUDE_DIR}")
    endif()
    if(AIM_BLAS_INT STREQUAL "LP64")
      target_compile_definitions(${tgt} PRIVATE AIM_BLAS_LP64=1)
    elseif(AIM_BLAS_INT STREQUAL "ILP64")
      target_compile_definitions(${tgt} PRIVATE AIM_BLAS_ILP64=1)
    endif()
    target_link_libraries(${tgt} PRIVATE ${AIM_LINALG_LIBS})
  endif()
  if(AIM_HDF5_FOUND)
    target_compile_definitions(${tgt} PRIVATE AIM_HAVE_HDF5=1)
    if(AIM_HDF5_INCS)
      target_include_directories(${tgt} SYSTEM PRIVATE ${AIM_HDF5_INCS})
    endif()
    target_link_libraries(${tgt} PRIVATE ${AIM_HDF5_LIBS})
  endif()
endfunction()

set(AIM_MODULE_RELPATHS
  "src/aim_linalg.c"
  "src/aim_newton.c"
  "src/aim_gasscf_joint.c"
  "src/aim_gasscf_ci_manifold.c"
  "src/aim_lebedev.c"
  "src/aim_ode.c"
  "src/aim_quad.c"
  "src/aim_ctx.c"
  "src/aim_params.c"
  "src/aim_wfn_core.c"
  "src/aim_ks_dft.c"
  "src/aim_ks_wfn.c"
  "src/aim_jet_maxwell.c"
  "src/aim_london.c"
  "src/aim_scalar_tail.c"
  "src/aim_basin_ray.c"
  "src/aim_energy_table.c"
  "src/aim_basin.c"
  "src/aim_basin_flow.c"
  "src/aim_flow_wedge.c"
  "src/aim_ints_md.c"
  "src/aim_sparse_coulomb.c"
  "src/aim_sparse_ao.c"
  "src/aim_ints_sym.c"
  "src/aim_sym_rep.c"
  "src/aim_wfx_parse.c"
  "src/aim_wfx_4c.c"
  "src/aim_wfx_write.c"
  "src/aim_wfx_em_frames.c"
  "src/aim_molden.c"
  "src/aim_h5_io.c"
  "src/aim_h5_native_mra.c"
  "src/aim_h5_wfx.c"
  "src/aim_h5_project.c"
  "src/aim_h5_magnetic.c"
  "src/aim_h5_diagnostics.c"
  "src/aim_h5_symmetry.c"
  "src/aim_theory_cell.c"
  "src/aim_solid_h5.c"
  "src/aim_grid_sym.c"
  "src/aim_uniform_grid.c"
  "src/aim_observables.c"
  "src/aim_pi_space.c"
  "src/aim_corpus.c"
  "src/aim_diagnostic_current.c"
  "src/aim_diagnostic_force.c"
  "src/aim_scene.c"
  "src/aim_json_codec.c"
  "src/aim_qc_driver.c"
  "src/aim_selector_eval.c"
  "src/aim_xyz.c"
  "src/aim_gasscf.c"
  "src/aim_gasscf_kr.c"
  "src/aim_gasscf_kr_public.c"
  "src/aim_gasscf_multiroot.c"
  "src/aim_gasscf_ensemble.c"
  "src/aim_gasscf_export.c"
  "src/aim_gasscf_electric.c"
  "src/aim_gasscf_magnetic.c"
  "src/aim_gasscf_symmetric.c"
  "src/aim_atomic_spectrum.c"
  "src/aim_gasscf_sym.c"
  "src/aim_gasscf_spin_projector.c"
  "src/aim_local_sym_domain.c"
  "src/aim_ints_inventory.c"
  "src/aim_legacy.c"
  "src/aim_legacy_mc_iqa.c"
  "src/aim_mc_iqa_engine.c"
  "src/aim_wfx_4c_engine.c"
  "src/aim_wfx_4c_pair_modes.c"
  "src/aim_wfx_4c_fast.c"
  "src/aim_dd.c"
  "src/aim_wfx_4c_allspace.c"
  "src/aim_wfx_4c_regional.c"
  "src/aim_wfx_4c_bie.c"
  "src/aim_mc.c"
  "src/aim_mc_bie.c"
  "src/aim_fci_4c_density.c"
  "src/aim_sym_crystal.c"
  "src/aim_ga44_plugin.c"
  "src/aim_zero_ode.c"
  "src/aim_h2p_lchem.c"
  "src/aim_nuclear_mass.c"
  "src/aim_cps.c"
  "src/aim_approx_density_build.c"
  "src/aim_approx_density_persistence.c"
  "src/aim_gaussian_df.c"
  "src/aim_inertia.c"
  "src/aim_state_check.c"
  "src/aim_selector.c"
  "src/aim_response_si.c"
  "src/aim_spin_coupling.c"
  "src/aim_fci_eto.c"
  "src/aim_eto_mixed_jet.c"
  "src/aim_h4_fedvr.c"
  "src/aim_eto_kramers_jet.c"
  "src/aim_eto_kramers_pencil_jet.c"
  "src/aim_eto_biot_savart_jet.c"
  "src/aim_eto_current_jet.c"
  "src/aim_eto_magnetic_integrand_jet.c"
  "src/aim_fci_eto_magnetic.c"
  "src/aim_ion_precision.c"
  "src/aim_fci.c"
  "src/aim_tp_ci.c"
  "src/aim_h4_scale_fedvr.c"
  "src/aim_rdm.c"
  "src/aim_sym.c"
  "src/aim_sym_state.c"
  "src/aim_wfx_4c_partner.c"
  "src/aim_sym_orbital.c"
  "src/aim_sym_double_group.c"
  "src/aim_atomic_angular.c"
  "src/aim_atomic_ci.c"
  "src/aim_sym_pairs.c"
  "src/aim_sym_det_action.c"
  "src/aim_sym_axial.c"
)

# 1. Shared library (linked by external QC codes)
add_library(aim SHARED ${AIM_MODULE_RELPATHS})
target_include_directories(aim
  PUBLIC  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
          $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src
)
add_library(aim::aim ALIAS aim)
target_compile_features(aim PUBLIC c_std_17)
target_compile_definitions(aim PRIVATE AIM_BUILD_SHARED=1)
set_target_properties(aim PROPERTIES
  OUTPUT_NAME "${AIM_LIB_NAME}"
  VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION_MAJOR}
  POSITION_INDEPENDENT_CODE ON
  INSTALL_RPATH_USE_LINK_PATH TRUE
)
aim_apply_public_abi(aim FALSE)
aim_apply_c_flags(aim TRUE)

# 2. Static library
add_library(aim_static STATIC ${AIM_MODULE_RELPATHS})
target_include_directories(aim_static
  PUBLIC  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
          $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src
)
add_library(aim::aim_static ALIAS aim_static)
target_compile_features(aim_static PUBLIC c_std_17)
set_target_properties(aim_static PROPERTIES OUTPUT_NAME "${AIM_LIB_NAME}_static" POSITION_INDEPENDENT_CODE ON)
aim_apply_public_abi(aim_static FALSE)
aim_apply_c_flags(aim_static TRUE)

# 3. Single-File Drop-In Hosted Target (build/hosted/{aim.h,aim.c})
set(AIM_HOSTED_DIR "${CMAKE_CURRENT_BINARY_DIR}/hosted")
set(AIM_BUNDLE_LP64 "${AIM_HOSTED_LP64_COMPAT}")
if(AIM_INT_MODEL STREQUAL "LP64")
  set(AIM_BUNDLE_LP64 ON)
endif()
set(AIM_HOSTED_H   "${AIM_HOSTED_DIR}/aim.h")
set(AIM_HOSTED_C   "${AIM_HOSTED_DIR}/aim.c")
string(REPLACE ";" "," AIM_MODS_CSV "${AIM_MODULE_RELPATHS}")

file(GLOB AIM_PUBLIC_SUBHEADERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/include/aim/*.h")
file(GLOB AIM_PRIVATE_HEADERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.h")
list(APPEND AIM_PRIVATE_HEADERS "${CMAKE_CURRENT_SOURCE_DIR}/src/aim_nuclear_mass_ame2020.inc"
     "${CMAKE_CURRENT_SOURCE_DIR}/src/aim_gasscf_magnetic_glue.inc")

set(AIM_HOSTED_STAMP "${AIM_HOSTED_DIR}/aim_bundle_inputs.txt")
add_custom_command(
  OUTPUT "${AIM_HOSTED_H}" "${AIM_HOSTED_C}" "${AIM_HOSTED_STAMP}"
  COMMAND "${CMAKE_COMMAND}"
          "-DSRC_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
          "-DOUT_DIR=${AIM_HOSTED_DIR}"
          "-DMODULE_FILES=${AIM_MODS_CSV}"
          "-DHOSTED_LP64=${AIM_BUNDLE_LP64}"
          "-DAIM_VERSION=${PROJECT_VERSION}"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/tools/bundle_hosted_aim.cmake"
  DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/include/aim.h"
          "${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt"
          "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE"
          ${AIM_PUBLIC_SUBHEADERS}
          ${AIM_PRIVATE_HEADERS}
          "${CMAKE_CURRENT_SOURCE_DIR}/tools/bundle_hosted_aim.cmake"
          ${AIM_MODULE_RELPATHS}
  COMMENT "Generating single-file ISO C17 hosted copy ${AIM_HOSTED_C}"
  VERBATIM
)
add_custom_target(aim_hosted_bundle ALL DEPENDS "${AIM_HOSTED_H}" "${AIM_HOSTED_C}" "${AIM_HOSTED_STAMP}")

# 4. Standalone C17 Example & First-Class CLI Binary (build/bin/aim)
add_executable(example_h2_bie_c examples/example_h2_bie.c)
target_link_libraries(example_h2_bie_c PRIVATE aim)
aim_apply_c_flags(example_h2_bie_c FALSE)

# the states of the annulenes are GASSCF of the pi space, placed by an internal entry of 1.1.1 (src/aim_pi_space.c): static library, private header
add_executable(example_annulene_aromaticity_c examples/example_annulene_aromaticity.c)
target_link_libraries(example_annulene_aromaticity_c PRIVATE aim_static)
target_include_directories(example_annulene_aromaticity_c PRIVATE src)
aim_apply_c_flags(example_annulene_aromaticity_c FALSE)

add_executable(example_keith_bader_revisited_c examples/example_keith_bader_revisited.c)
target_link_libraries(example_keith_bader_revisited_c PRIVATE aim)
aim_apply_c_flags(example_keith_bader_revisited_c FALSE)

add_executable(example_atomless_basins_vs_mulliken_c examples/example_atomless_basins_vs_mulliken.c)
target_link_libraries(example_atomless_basins_vs_mulliken_c PRIVATE aim)
aim_apply_c_flags(example_atomless_basins_vs_mulliken_c FALSE)

include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_notcurses.cmake")

add_executable(aim_cli src/aim_cli.c src/aim_cli_mcp_host.c)
target_link_libraries(aim_cli PRIVATE aim)
target_compile_definitions(aim_cli PRIVATE AIM_CLI_NAME="${AIM_CLI_NAME}")
if(AIM_HAVE_NOTCURSES)
  target_compile_definitions(aim_cli PRIVATE AIM_HAVE_NOTCURSES=1)
  if(AIM_NOTCURSES_INCLUDE_DIRS)
    target_include_directories(aim_cli PRIVATE ${AIM_NOTCURSES_INCLUDE_DIRS})
  endif()
  target_link_libraries(aim_cli PRIVATE ${AIM_NOTCURSES_LIBRARIES})
  if(TARGET aim_notcurses_ext)
    add_dependencies(aim_cli aim_notcurses_ext)
  endif()
endif()
set_target_properties(aim_cli PROPERTIES
  OUTPUT_NAME "${AIM_CLI_NAME}"
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin"
  INSTALL_RPATH_USE_LINK_PATH TRUE
)
if(WIN32)
  # Windows does not search the build-tree library directory when aim is launched
  # from the CLI output directory. Keep an up-to-date DLL beside the executable.
  add_custom_command(TARGET aim POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E make_directory "$<TARGET_FILE_DIR:aim_cli>"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different
      "$<TARGET_FILE:aim>"
      "$<TARGET_FILE_DIR:aim_cli>/$<TARGET_FILE_NAME:aim>"
    VERBATIM
    COMMENT "Copying the build-tree AIM DLL beside the CLI"
  )
  add_custom_target(aim_cli_runtime_dll
    COMMAND "${CMAKE_COMMAND}" -E make_directory "$<TARGET_FILE_DIR:aim_cli>"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different
      "$<TARGET_FILE:aim>"
      "$<TARGET_FILE_DIR:aim_cli>/$<TARGET_FILE_NAME:aim>"
    DEPENDS aim
    VERBATIM
    COMMENT "Synchronizing the build-tree AIM DLL beside the CLI"
  )
  add_dependencies(aim_cli aim_cli_runtime_dll)
endif()
if(IS_ABSOLUTE "${CMAKE_INSTALL_BINDIR}")
  set(_aim_install_bindir "${CMAKE_INSTALL_BINDIR}")
else()
  set(_aim_install_bindir "${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR}")
endif()
if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
  set(_aim_install_libdir "${CMAKE_INSTALL_LIBDIR}")
else()
  set(_aim_install_libdir "${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}")
endif()
file(RELATIVE_PATH _aim_cli_to_libdir "${_aim_install_bindir}" "${_aim_install_libdir}")
if(APPLE)
  set_target_properties(aim_cli PROPERTIES
    INSTALL_RPATH "@loader_path/${_aim_cli_to_libdir}")
elseif(UNIX)
  set_target_properties(aim_cli PROPERTIES
    INSTALL_RPATH "$ORIGIN/${_aim_cli_to_libdir}")
endif()
aim_apply_c_flags(aim_cli FALSE)

# Install the modular libraries, CLI, public headers and the generated hosted pair.
# The shared library DLL and CLI share the runtime directory on Windows; on ELF,
# BSD and macOS the CLI uses a prefix-relative loader path to find the installed AIM
# library after the install tree is moved.
list(FIND AIM_LINALG_DEFS "AIM_HAVE_FETCH_LAPACK=1" _aim_fetched_lapack_index)
if(_aim_fetched_lapack_index EQUAL -1)
  set(AIM_PACKAGE_STATIC_TARGET_AVAILABLE TRUE)
  install(TARGETS aim aim_static EXPORT aimTargets
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  )
else()
  # The fetched Reference-LAPACK targets are build-tree dependencies and are
  # not installed by AIM. Keep installing the archive, but do not publish an
  # imported target whose link interface would name missing LAPACK targets.
  set(AIM_PACKAGE_STATIC_TARGET_AVAILABLE FALSE)
  install(TARGETS aim EXPORT aimTargets
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  )
  install(TARGETS aim_static ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}")
endif()
install(TARGETS aim_cli RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")

if(NOT AIM_ISO_ONLY)
  set(AIM_PACKAGE_NEEDS_THREADS TRUE)
else()
  set(AIM_PACKAGE_NEEDS_THREADS FALSE)
endif()
if(AIM_ENABLE_OPENMP AND OpenMP_C_FOUND)
  set(AIM_PACKAGE_NEEDS_OPENMP TRUE)
else()
  set(AIM_PACKAGE_NEEDS_OPENMP FALSE)
endif()
if(AIM_HDF5_FOUND AND TARGET HDF5::HDF5)
  set(AIM_PACKAGE_NEEDS_HDF5_TARGET TRUE)
else()
  set(AIM_PACKAGE_NEEDS_HDF5_TARGET FALSE)
endif()
if(AIM_LINALG_MKL)
  set(AIM_PACKAGE_NEEDS_MKL TRUE)
else()
  set(AIM_PACKAGE_NEEDS_MKL FALSE)
endif()

set(AIM_PACKAGE_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/aim")
configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aimConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/aimConfig.cmake"
  INSTALL_DESTINATION "${AIM_PACKAGE_DIR}"
  PATH_VARS CMAKE_INSTALL_DATADIR CMAKE_INSTALL_LIBDIR
)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/aimConfigVersion.cmake"
  VERSION "${PROJECT_VERSION}"
  COMPATIBILITY ExactVersion
)
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/aimConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/aimConfigVersion.cmake"
  DESTINATION "${AIM_PACKAGE_DIR}"
)
install(EXPORT aimTargets
  FILE aimTargets.cmake
  NAMESPACE aim::
  DESTINATION "${AIM_PACKAGE_DIR}"
)
install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/"
  DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
  FILES_MATCHING PATTERN "*.h"
)

# pkg-config metadata describes the shared library only. The static target can
# carry provider-specific HDF5, BLAS/LAPACK, OpenMP, and thread dependencies;
# consumers needing it should use the exported aim::aim_static CMake target
# where the configured dependency set allows that target to be exported.
set(AIM_PC_INSTALL_DIR "${CMAKE_INSTALL_LIBDIR}/pkgconfig")
get_filename_component(_aim_pc_prefix_full "${CMAKE_INSTALL_PREFIX}" ABSOLUTE)
if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
  get_filename_component(_aim_pc_file_dir_full "${CMAKE_INSTALL_LIBDIR}/pkgconfig" ABSOLUTE)
else()
  get_filename_component(_aim_pc_file_dir_full "${_aim_pc_prefix_full}/${CMAKE_INSTALL_LIBDIR}/pkgconfig" ABSOLUTE)
endif()
file(RELATIVE_PATH _aim_pc_prefix_from_file_dir "${_aim_pc_file_dir_full}" "${_aim_pc_prefix_full}")
file(TO_CMAKE_PATH "${_aim_pc_prefix_from_file_dir}" _aim_pc_prefix_from_file_dir)
if(IS_ABSOLUTE "${_aim_pc_prefix_from_file_dir}")
  file(TO_CMAKE_PATH "${_aim_pc_prefix_full}" AIM_PC_PREFIX)
else()
  set(AIM_PC_PREFIX "\${pcfiledir}/${_aim_pc_prefix_from_file_dir}")
endif()

function(aim_pc_install_dir out_var install_dir full_dir)
  if(IS_ABSOLUTE "${install_dir}")
    file(RELATIVE_PATH _aim_pc_dir_from_prefix "${_aim_pc_prefix_full}" "${full_dir}")
    file(TO_CMAKE_PATH "${_aim_pc_dir_from_prefix}" _aim_pc_dir_from_prefix)
    if(IS_ABSOLUTE "${_aim_pc_dir_from_prefix}" OR _aim_pc_dir_from_prefix MATCHES "^\\.\\.(/|$)")
      file(TO_CMAKE_PATH "${full_dir}" _aim_pc_dir_value)
    elseif(_aim_pc_dir_from_prefix STREQUAL ".")
      set(_aim_pc_dir_value "\${prefix}")
    else()
      set(_aim_pc_dir_value "\${prefix}/${_aim_pc_dir_from_prefix}")
    endif()
  else()
    file(TO_CMAKE_PATH "${install_dir}" _aim_pc_dir_relative)
    set(_aim_pc_dir_value "\${prefix}/${_aim_pc_dir_relative}")
  endif()
  set(${out_var} "${_aim_pc_dir_value}" PARENT_SCOPE)
endfunction()

aim_pc_install_dir(AIM_PC_LIBDIR "${CMAKE_INSTALL_LIBDIR}" "${CMAKE_INSTALL_FULL_LIBDIR}")
aim_pc_install_dir(AIM_PC_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}" "${CMAKE_INSTALL_FULL_INCLUDEDIR}")
aim_pc_install_dir(AIM_PC_DATADIR "${CMAKE_INSTALL_DATADIR}" "${CMAKE_INSTALL_FULL_DATADIR}")
set(AIM_PC_EXAMPLESDIR "${AIM_PC_DATADIR}/aim/examples")

set(AIM_PC_ABI_FLAGS "")
if(AIM_INT_MODEL STREQUAL "LP64")
  string(APPEND AIM_PC_ABI_FLAGS " -DAIM_HOSTED_LP64=1")
endif()
if(AIM_ENABLE_LEGACY_LITERATURE)
  string(APPEND AIM_PC_ABI_FLAGS " -DAIM_ENABLE_LEGACY_LITERATURE=1")
endif()
set(AIM_PC_FILE "${CMAKE_CURRENT_BINARY_DIR}/${AIM_LIB_NAME}.pc")
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim.pc.in" "${AIM_PC_FILE}" @ONLY)
install(FILES "${AIM_PC_FILE}" DESTINATION "${AIM_PC_INSTALL_DIR}")

install(FILES "${AIM_HOSTED_H}" "${AIM_HOSTED_C}"
  DESTINATION "${CMAKE_INSTALL_DATADIR}/aim/hosted"
)
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE"
  DESTINATION "${CMAKE_INSTALL_DATADIR}/aim/hosted"
)

set(AIM_EXAMPLES_DIR "${CMAKE_INSTALL_DATADIR}/aim/examples")
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/h2o_rhf_631gs.wfx"
  DESTINATION "${AIM_EXAMPLES_DIR}" RENAME h2o.wfx COMPONENT Examples)
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/h2o_4c_dcb_sto3g.wfx"
  DESTINATION "${AIM_EXAMPLES_DIR}" RENAME h2o_4c_dcb.wfx COMPONENT Examples)
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/tetrahedrane_rhf_def2tzvp.wfx"
  DESTINATION "${AIM_EXAMPLES_DIR}" RENAME c4h4.wfx COMPONENT Examples)
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/examples/wavefunctions.md"
  DESTINATION "${AIM_EXAMPLES_DIR}" RENAME README.md COMPONENT Examples)
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE-CONTENT.md"
  DESTINATION "${AIM_EXAMPLES_DIR}" COMPONENT Examples)

include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_cli_docs.cmake")

find_program(AIM_VALGRIND_EXECUTABLE NAMES valgrind)
if(AIM_VALGRIND_EXECUTABLE)
  add_custom_target(aim_memcheck
    COMMAND "${AIM_VALGRIND_EXECUTABLE}" --leak-check=full --errors-for-leak-kinds=definite --error-exitcode=1
            "$<TARGET_FILE:test_h5_graph_refine_c>"
    COMMAND "${AIM_VALGRIND_EXECUTABLE}" --leak-check=full --errors-for-leak-kinds=definite --error-exitcode=1
            "$<TARGET_FILE:test_selector_fields_c>"
    COMMAND "${AIM_VALGRIND_EXECUTABLE}" --leak-check=full --errors-for-leak-kinds=definite --error-exitcode=1
            "$<TARGET_FILE:test_gasscf_xyz_ints_c>"
    COMMAND "${AIM_VALGRIND_EXECUTABLE}" --leak-check=full --errors-for-leak-kinds=definite --error-exitcode=1
            "$<TARGET_FILE:test_response_si_c>"
    COMMAND "${AIM_VALGRIND_EXECUTABLE}" --leak-check=full --errors-for-leak-kinds=definite --error-exitcode=1
            "$<TARGET_FILE:test_fci_stark_c>"
    DEPENDS test_h5_graph_refine_c test_selector_fields_c test_gasscf_xyz_ints_c test_response_si_c test_fci_stark_c
    COMMENT "Running Valgrind memcheck on core AIM test targets"
    VERBATIM
  )
endif()

# 5. Pure ISO C17 CTest Suite (including forced Tier-3 internal mathlib + single-file hosted copy test)
enable_testing()

add_executable(test_conventions_c tests/test_conventions.c)
target_link_libraries(test_conventions_c PRIVATE aim)
target_compile_definitions(test_conventions_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_conventions_c FALSE)
add_test(NAME c_conventions COMMAND test_conventions_c)

add_executable(test_loader_c tests/test_loader.c)
target_link_libraries(test_loader_c PRIVATE aim)
target_compile_definitions(test_loader_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_loader_c FALSE)
add_test(NAME c_loader COMMAND test_loader_c)

add_executable(test_rdm_archive_c tests/test_rdm_archive.c)
target_link_libraries(test_rdm_archive_c PRIVATE aim)
target_compile_definitions(test_rdm_archive_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_rdm_archive_c FALSE)
add_test(NAME c_rdm_archive COMMAND test_rdm_archive_c)

add_executable(test_rdm_archive_hosted_c tests/test_rdm_archive.c)
target_link_libraries(test_rdm_archive_hosted_c PRIVATE aim_hosted)
target_compile_definitions(test_rdm_archive_hosted_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_rdm_archive_hosted_c FALSE)
add_test(NAME c_rdm_archive_hosted COMMAND test_rdm_archive_hosted_c)

add_library(aim_demo_plugin SHARED tests/demo_sector_plugin.c)
target_link_libraries(aim_demo_plugin PRIVATE aim)
target_compile_definitions(aim_demo_plugin PRIVATE AIM_BUILD_SHARED=1)
aim_apply_c_flags(aim_demo_plugin FALSE)

# The single-file hosted library follows the same optional system BLAS/LAPACK selection as libaim.
# Keep an internal-only copy so the portable fallback remains compiled and exercised independently.
add_library(aim_hosted OBJECT "${AIM_HOSTED_C}")
target_include_directories(aim_hosted PUBLIC "${AIM_HOSTED_DIR}")
aim_apply_public_abi(aim_hosted TRUE)
aim_apply_c_flags(aim_hosted TRUE)

add_library(aim_hosted_internal OBJECT "${AIM_HOSTED_C}")
target_include_directories(aim_hosted_internal PUBLIC "${AIM_HOSTED_DIR}")
target_compile_definitions(aim_hosted_internal PUBLIC AIM_FORCE_INTERNAL_MATHLIB=1)
aim_apply_public_abi(aim_hosted_internal TRUE)
aim_apply_c_flags(aim_hosted_internal FALSE)

if(AIM_BUILD_LINALG_BENCH)
  set(_aim_bench_provider "${AIM_LINALG_PROVIDER}")
  set(_aim_bench_provider_version "unknown")
  set(_aim_bench_abi "n/a")
  if(NOT _aim_bench_provider)
    set(_aim_bench_provider "AIM C17 internal kernels")
    set(_aim_bench_provider_version "built in")
  elseif(AIM_LINALG_MKL)
    if(MKL_INTERFACE STREQUAL "ilp64")
      set(_aim_bench_abi "ILP64")
    else()
      set(_aim_bench_abi "LP64")
    endif()
    set(_aim_mkl_version_hints)
    if(DEFINED ENV{MKLROOT})
      list(APPEND _aim_mkl_version_hints "$ENV{MKLROOT}/include")
    endif()
    list(APPEND _aim_mkl_version_hints "/opt/intel/oneapi/mkl/latest/include")
    find_file(_aim_mkl_version_header NAMES mkl_version.h HINTS ${_aim_mkl_version_hints})
    if(_aim_mkl_version_header)
      file(STRINGS "${_aim_mkl_version_header}" _aim_mkl_version_line
           REGEX "^#define INTEL_MKL_VERSION[ \t]+[0-9]+")
      if(_aim_mkl_version_line MATCHES "INTEL_MKL_VERSION[ \t]+([0-9]+)")
        math(EXPR _aim_mkl_version_year "${CMAKE_MATCH_1} / 10000")
        set(_aim_bench_provider_version "${_aim_mkl_version_year}.0")
      endif()
    endif()
  elseif(AIM_LINALG_PROVIDER MATCHES "OpenBLAS")
    if(AIM_BLAS_INT STREQUAL "LP64")
      set(_aim_bench_abi "LP64")
    elseif(AIM_BLAS_INT STREQUAL "ILP64" OR _aim_blas_suffix MATCHES "64")
      set(_aim_bench_abi "ILP64")
    else()
      set(_aim_bench_abi "LP64")
    endif()
    if(AIM_OPENBLAS_CBLAS_INCLUDE_DIR AND
       EXISTS "${AIM_OPENBLAS_CBLAS_INCLUDE_DIR}/openblas_config.h")
      file(STRINGS "${AIM_OPENBLAS_CBLAS_INCLUDE_DIR}/openblas_config.h" _aim_openblas_version_line
           REGEX "^#define OPENBLAS_VERSION \"")
      if(_aim_openblas_version_line MATCHES "OPENBLAS_VERSION \"([^\"]+)\"")
        set(_aim_bench_provider_version "${CMAKE_MATCH_1}")
      endif()
    endif()
  elseif(AIM_LINALG_LIBS)
    if(AIM_BLAS_INT STREQUAL "ILP64" OR _aim_blas_suffix MATCHES "64")
      set(_aim_bench_abi "ILP64")
    else()
      set(_aim_bench_abi "LP64")
    endif()
  endif()
  file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/aim_linalg_bench_metadata.txt"
       "provider=${_aim_bench_provider}\nprovider_version=${_aim_bench_provider_version}\n"
       "blas_abi=${_aim_bench_abi}\ncompiler=${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}\n")

  add_executable(aim_linalg_bench_external tools/bench_linalg.c)
  target_link_libraries(aim_linalg_bench_external PRIVATE aim_static)
  aim_apply_c_flags(aim_linalg_bench_external FALSE)

  add_executable(aim_linalg_bench_internal tools/bench_linalg.c)
  target_link_libraries(aim_linalg_bench_internal PRIVATE aim_hosted_internal)
  aim_apply_c_flags(aim_linalg_bench_internal FALSE)
endif()

# Large-molecule size ladder (n-alkanes, 11/50/101 atoms): wavefunction load and `aim run --bie auto` wall time and
# peak memory. Experimental in 0.0.2 (CTest label experimental): the near-linear gate (the growth exponent of the peak memory
# at most 1.5) is deferred (B1/B15, F2), so the case is Skipped unless AIM_RUN_EXPERIMENTAL=1 is set; it is built and the tool
# runs as it did. Not a quick case either: the built-in RHF of the longer chains alone takes minutes.
if(UNIX AND NOT EMSCRIPTEN)
  add_executable(aim_bench_scaling_ladder tools/bench_scaling_ladder.c)
  target_link_libraries(aim_bench_scaling_ladder PRIVATE aim)
  aim_apply_c_flags(aim_bench_scaling_ladder FALSE)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/scaling_ladder")
  add_test(NAME bench_scaling_ladder
           COMMAND aim_bench_scaling_ladder $<TARGET_FILE:aim_cli> "${CMAKE_CURRENT_BINARY_DIR}/scaling_ladder"
                   --run-max-atoms 50 --experimental "near-linear ladder gate deferred (B1/B15, F2)" 3 16 33)
  set_tests_properties(bench_scaling_ladder PROPERTIES LABELS "experimental" TIMEOUT 21600
                       RESOURCE_LOCK scaling_ladder)
endif()

# Exercise the always-available pure-C17 fallback in addition to the hosted system-linalg path.
add_executable(test_linalg_hosted_internal_c tests/test_linalg.c)
target_link_libraries(test_linalg_hosted_internal_c PRIVATE aim_hosted_internal)
aim_apply_c_flags(test_linalg_hosted_internal_c FALSE)
add_test(NAME c_linalg_hosted_internal COMMAND test_linalg_hosted_internal_c)

# aim_add_c_test_pair(<test name> <stem> [PLUGIN] [LOCK <resource>] [CASES <case>...]) builds tests/test_<stem>.c
# into test_<stem>_c and test_<stem>_hosted_c, run as <test name> and <test name>_hosted. PLUGIN passes
# the demo plugin's path (the hosted build skips that check); LOCK names a resource both use, such as a scratch
# file. With CASES, each case is a test of its own, <test name>_<case>, that passes the case's name to the program.
function(aim_add_c_test_pair name stem)
  cmake_parse_arguments(PARSE_ARGV 2 ARG "PLUGIN" "LOCK" "CASES")
  add_executable(test_${stem}_c tests/test_${stem}.c)
  target_link_libraries(test_${stem}_c PRIVATE aim)
  add_executable(test_${stem}_hosted_c tests/test_${stem}.c)
  target_link_libraries(test_${stem}_hosted_c PRIVATE aim_hosted)
  foreach(tgt test_${stem}_c test_${stem}_hosted_c)
    target_compile_definitions(${tgt} PRIVATE
      AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
      AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
    if(ARG_PLUGIN)
      add_dependencies(${tgt} aim_demo_plugin)
      target_compile_definitions(${tgt} PRIVATE AIM_DEMO_PLUGIN_PATH="$<TARGET_FILE:aim_demo_plugin>")
    endif()
    aim_apply_c_flags(${tgt} FALSE)
  endforeach()
  if(ARG_CASES)
    set(tests)
    foreach(c IN LISTS ARG_CASES)
      add_test(NAME ${name}_${c} COMMAND test_${stem}_c ${c})
      add_test(NAME ${name}_${c}_hosted COMMAND test_${stem}_hosted_c ${c})
      list(APPEND tests ${name}_${c} ${name}_${c}_hosted)
    endforeach()
  else()
    add_test(NAME ${name} COMMAND test_${stem}_c)
    add_test(NAME ${name}_hosted COMMAND test_${stem}_hosted_c)
    set(tests ${name} ${name}_hosted)
  endif()
  if(ARG_LOCK)
    set_tests_properties(${tests} PROPERTIES RESOURCE_LOCK ${ARG_LOCK})
  endif()
endfunction()

aim_add_c_test_pair(c_atomic_spectrum atomic_spectrum)
add_executable(test_atomic_ci_gas_ladder_c tests/test_atomic_ci_gas_ladder.c)
target_link_libraries(test_atomic_ci_gas_ladder_c PRIVATE aim_static)
target_include_directories(test_atomic_ci_gas_ladder_c PRIVATE src tests)
aim_apply_c_flags(test_atomic_ci_gas_ladder_c FALSE)
add_test(NAME c_atomic_ci_gas_ladder_quick COMMAND test_atomic_ci_gas_ladder_c quick)
add_test(NAME c_atomic_ci_gas_ladder_slow COMMAND test_atomic_ci_gas_ladder_c slow)
add_executable(test_atomic_gasscf_canary_c tests/test_atomic_gasscf_canary.c)
target_link_libraries(test_atomic_gasscf_canary_c PRIVATE aim_static)
target_include_directories(test_atomic_gasscf_canary_c PRIVATE src tests)
aim_apply_c_flags(test_atomic_gasscf_canary_c FALSE)
add_test(NAME c_atomic_gasscf_canary COMMAND test_atomic_gasscf_canary_c)
# The hosted copy repeats all public atomic/GASSCF checks; only private HVP instrumentation stays modular.
add_executable(test_atomic_gasscf_canary_hosted_c tests/test_atomic_gasscf_canary.c)
target_link_libraries(test_atomic_gasscf_canary_hosted_c PRIVATE aim_hosted)
target_include_directories(test_atomic_gasscf_canary_hosted_c PRIVATE tests)
target_compile_definitions(test_atomic_gasscf_canary_hosted_c PRIVATE AIM_ATOMIC_GASSCF_CANARY_HOSTED=1)
aim_apply_c_flags(test_atomic_gasscf_canary_hosted_c FALSE)
add_test(NAME c_atomic_gasscf_canary_hosted COMMAND test_atomic_gasscf_canary_hosted_c radial)

aim_add_c_test_pair(c_linalg linalg)
aim_add_c_test_pair(c_lp64_ilp64 lp64_ilp64)
foreach(_probe_case "lp64;32;AUTO" "ilp64;64;AUTO" "mismatch;32;ILP64")
  list(GET _probe_case 0 _p_name)
  list(GET _probe_case 1 _p_bits)
  list(GET _probe_case 2 _p_abi)
  add_executable(test_blas_probe_${_p_name}_c tests/test_blas_probe.c src/aim_linalg.c)
  target_include_directories(test_blas_probe_${_p_name}_c PRIVATE include src)
  target_compile_definitions(test_blas_probe_${_p_name}_c PRIVATE
    AIM_HAVE_SYSTEM_BLAS_LAPACK=1 AIM_MOCK_BLAS_BITS=${_p_bits} AIM_TEST_PROBE_MODE="${_p_abi}")
  if(_p_abi STREQUAL "ILP64")
    target_compile_definitions(test_blas_probe_${_p_name}_c PRIVATE AIM_BLAS_ILP64=1)
  endif()
  aim_apply_c_flags(test_blas_probe_${_p_name}_c FALSE)
  add_test(NAME c_blas_probe_${_p_name} COMMAND test_blas_probe_${_p_name}_c)
endforeach()
foreach(_split_case "split_ddot_lp64;32;32;64;64" "split_ddot_ilp64;64;64;32;32")
  list(GET _split_case 0 _split_name)
  list(GET _split_case 1 _split_default_bits)
  list(GET _split_case 2 _split_ddot_bits)
  list(GET _split_case 3 _split_dsyev_bits)
  list(GET _split_case 4 _split_dgemm_bits)
  add_executable(test_blas_probe_${_split_name}_c tests/test_blas_probe.c src/aim_linalg.c)
  target_include_directories(test_blas_probe_${_split_name}_c PRIVATE include src)
  target_compile_definitions(test_blas_probe_${_split_name}_c PRIVATE
    AIM_HAVE_SYSTEM_BLAS_LAPACK=1
    AIM_MOCK_BLAS_BITS=${_split_default_bits}
    AIM_MOCK_DDOT_BITS=${_split_ddot_bits}
    AIM_MOCK_DSYEV_BITS=${_split_dsyev_bits}
    AIM_MOCK_DGEMM_BITS=${_split_dgemm_bits}
    AIM_TEST_PROBE_MODE="${_split_name}"
    AIM_EXPECT_INTERNAL_ABI_MISMATCH=1
    AIM_MOCK_DGEMM_MUST_NOT_BE_CALLED=1)
  aim_apply_c_flags(test_blas_probe_${_split_name}_c FALSE)
  add_test(NAME c_blas_probe_${_split_name} COMMAND test_blas_probe_${_split_name}_c)
endforeach()

if((AIM_LINKS_MKL_DGEMM_BATCH OR AIM_LINKS_CBLAS_DGEMM_BATCH) AND AIM_LINALG_LIBS)
  add_executable(test_cblas_dgemm_batch_c tests/test_cblas_dgemm_batch.c)
  if(AIM_LINALG_MKL)
    target_compile_definitions(test_cblas_dgemm_batch_c PRIVATE AIM_TEST_BATCH_MKL=1)
  else()
    target_include_directories(test_cblas_dgemm_batch_c SYSTEM PRIVATE "${AIM_CBLAS_INCLUDE_DIR}")
  endif()
  target_link_libraries(test_cblas_dgemm_batch_c PRIVATE ${AIM_LINALG_LIBS})
  aim_apply_c_flags(test_cblas_dgemm_batch_c FALSE)
  add_test(NAME c_cblas_dgemm_batch COMMAND test_cblas_dgemm_batch_c)
  set_tests_properties(c_cblas_dgemm_batch PROPERTIES
    LABELS "quick;blas"
    ENVIRONMENT "OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;OMP_NUM_THREADS=1")
endif()

if(AIM_OPENBLAS_ROOT AND AIM_LINALG_PROVIDER MATCHES "OpenBLAS" AND
   _aim_linalg_integer_bits EQUAL 32 AND AIM_LINKS_CBLAS_DGEMM_BATCH AND
   CMAKE_C_COMPILER_ID MATCHES "GNU|Clang" AND NOT CMAKE_CROSSCOMPILING AND
   AIM_OPENBLAS_CBLAS_INCLUDE_DIR)
  set(_aim_openblas_batch_test_library "")
  foreach(_aim_provider_library IN LISTS AIM_LINALG_LIBS)
    if(_aim_provider_library MATCHES "[Oo]pen[Bb][Ll][Aa][Ss]")
      set(_aim_openblas_batch_test_library "${_aim_provider_library}")
      break()
    endif()
  endforeach()
  if(_aim_openblas_batch_test_library)
    add_test(NAME c_cmake_openblas_optional_batch
      COMMAND "${CMAKE_COMMAND}"
        "-DAIM_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
        "-DAIM_BINARY_DIR=${CMAKE_CURRENT_BINARY_DIR}"
        "-DOPENBLAS_LIBRARY=${_aim_openblas_batch_test_library}"
        "-DOPENBLAS_INCLUDE_DIR=${AIM_OPENBLAS_CBLAS_INCLUDE_DIR}"
        "-DTEST_GENERATOR=${CMAKE_GENERATOR}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/cmake/test_openblas_optional_batch.cmake")
    set_tests_properties(c_cmake_openblas_optional_batch PROPERTIES LABELS "quick;blas")
  endif()
endif()

aim_add_c_test_pair(c_basis basis)
aim_add_c_test_pair(c_integrals_h2p integrals_h2p)
aim_add_c_test_pair(c_wfn_formats wfn_formats LOCK wfn_formats_scratch)
aim_add_c_test_pair(c_h5 h5 LOCK h5_scratch)
aim_add_c_test_pair(c_h5_native_mra h5_native_mra LOCK h5_native_mra_scratch)
if(AIM_HDF5_FOUND)
  # Private one-sided native-MRA leaf-jet diagnostics; no public ABI is introduced.
  add_executable(test_h5_native_mra_incident_c tests/test_h5_native_mra.c)
  target_link_libraries(test_h5_native_mra_incident_c PRIVATE aim_static)
  target_include_directories(test_h5_native_mra_incident_c PRIVATE src)
  target_compile_definitions(test_h5_native_mra_incident_c PRIVATE
    AIM_HAVE_HDF5=1
    AIM_NATIVE_MRA_INTERNAL_TEST=1
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  aim_apply_c_flags(test_h5_native_mra_incident_c FALSE)
  add_test(NAME c_h5_native_mra_incident COMMAND test_h5_native_mra_incident_c)
  set_tests_properties(c_h5_native_mra_incident PROPERTIES RESOURCE_LOCK h5_native_mra_scratch)
endif()
aim_add_c_test_pair(c_solid_h5 solid_h5 LOCK solid_h5_scratch)
aim_add_c_test_pair(c_legacy_wall legacy_wall)
aim_add_c_test_pair(c_legacy_mc_iqa legacy_mc_iqa CASES refusals neo_fci neo_hf neo_hf_ll kinetic_forms single_component)
aim_add_c_test_pair(c_observables_aromaticity observables_aromaticity)
# The [4], [6] and [8]annulene states of the aromaticity analysis: the complete pi space by GASSCF, with the correlated AOM indices of the
# exact pair density (internal functions: static library, no hosted twin). Each state is a case of its own and writes its numbers to the binary
# directory; "ordering" reads them (the fixture annulene_states) and asserts the physical order of the indices.
add_executable(test_annulene_gasscf_c tests/test_annulene_gasscf.c)
target_link_libraries(test_annulene_gasscf_c PRIVATE aim_static)
target_include_directories(test_annulene_gasscf_c PRIVATE src)
target_compile_definitions(test_annulene_gasscf_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_annulene_gasscf_c FALSE)
set(AIM_ANNULENE_GASSCF_STATES rectangle_d2h square_d4h benzene_d6h octagon_d8h octagon_d4h tub_d2d)
set(AIM_ANNULENE_GASSCF_TESTS)
foreach(_aim_annulene_case ${AIM_ANNULENE_GASSCF_STATES})
  add_test(NAME c_annulene_gasscf_${_aim_annulene_case} COMMAND test_annulene_gasscf_c ${_aim_annulene_case})
  set_tests_properties(c_annulene_gasscf_${_aim_annulene_case} PROPERTIES FIXTURES_SETUP annulene_states TIMEOUT 43200)
  list(APPEND AIM_ANNULENE_GASSCF_TESTS c_annulene_gasscf_${_aim_annulene_case})
endforeach()
unset(_aim_annulene_case)
add_test(NAME c_annulene_gasscf_ordering COMMAND test_annulene_gasscf_c ordering)
set_tests_properties(c_annulene_gasscf_ordering PROPERTIES FIXTURES_REQUIRED annulene_states)
list(APPEND AIM_ANNULENE_GASSCF_TESTS c_annulene_gasscf_ordering)
# the correlated AOM path against what the natural occupations and the AOM of a two-electron state say by themselves (minutes)
add_test(NAME c_annulene_gasscf_h2_correlated COMMAND test_annulene_gasscf_c h2_correlated)
aim_add_c_test_pair(c_nuclear_mass nuclear_mass)
# Kohn-Sham semilocal energy densities: the seven leaf functionals against the published formulas, the hosts' libxc and the limits.
aim_add_c_test_pair(c_ks_dft ks_dft)
# The basin energy partition of a Kohn-Sham state against the host's own terms (ChronusQ exports with the functional definition).
aim_add_c_test_pair(c_ks_partition ks_partition LOCK ks_partition_scratch
  CASES definition b3lyp_water lsda_water pbe0_water ublyp_atom ublyp_oh ub3lyp_oh)
aim_add_c_test_pair(c_vxc_pair vxc_pair)
aim_add_c_test_pair(c_keith_bader_oviedo_corpus keith_bader_oviedo_corpus)
# A test that can run for minutes reports its progress (CONVENTIONS.md, Section 9, item 15): the program flushes a line to stderr when a
# piece and each of its evaluations and stages begins and ends, and appends the same lines to the file AIM_TEST_PROGRESS_FILE, which
# is <build>/Testing/progress/<test>.log, because CTest holds the output of a test until it ends: `tail -f` follows a running one.
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/Testing/progress")
foreach(_corpus_full c_keith_bader_oviedo_corpus c_keith_bader_oviedo_corpus_hosted)
  set_property(TEST ${_corpus_full} APPEND PROPERTY ENVIRONMENT
               "AIM_TEST_PROGRESS_FILE=${CMAKE_CURRENT_BINARY_DIR}/Testing/progress/${_corpus_full}.log")
endforeach()
# The same test in independent pieces, so that CTest runs them side by side: ctest -L corpus_split -j N (the full run above stays as it
# is, in the long list). The program takes --class N, --molecule NAME, --stage bie|response|legacy and --basis compact|cc-pvdz
# (tests/test_keith_bader_oviedo_corpus.c, --help): a piece builds every wavefunction it needs, prints a row for each evaluation, and
# exits 0, 1, or 77 (a piece for the legacy stage alone, with AIM_ENABLE_LEGACY_LITERATURE OFF). `test_keith_bader_oviedo_corpus_c
# --list` prints the pieces of the program, and c_corpus_pieces_registered fails if what is registered here leaves a stage of one of
# them out. Each piece is registered for the modular library (c_corpus_<tag>) and the hosted one (c_corpus_<tag>_hosted, which also has
# the label hosted). Section 10 gives each piece its labels (corpus_split here, slow or long there) and SKIP_RETURN_CODE 77. WORKERS is
# the pool of a piece (and so its PROCESSORS), the default is AIM_CORPUS_PIECE_WORKERS; COST (seconds) starts the longest first;
# TIMEOUT is in seconds (1800 unless the piece says otherwise: a piece that hits it names its last progress line in
# <build>/Testing/progress/<test>.log); BASIS is the basis of the piece (the compact built-in basis when it is left out); LONG gives the
# piece the label long (section 10) in place of slow, for a piece that takes more than about 15 minutes at its pool.
function(aim_add_corpus_piece tag cls mol)
  cmake_parse_arguments(PARSE_ARGV 3 ARG "LONG" "STAGE;BASIS;COST;WORKERS;TIMEOUT" "")
  if(NOT ARG_BASIS)
    set(ARG_BASIS compact)
  endif()
  set(_corpus_args --class ${cls} --molecule ${mol} --basis ${ARG_BASIS})
  set(_corpus_spec "${cls}:${mol}:${ARG_STAGE}:${ARG_BASIS}")
  if(ARG_STAGE)
    list(APPEND _corpus_args --stage ${ARG_STAGE})
  endif()
  foreach(_corpus_form IN ITEMS "" "_hosted")
    set(_corpus_test c_corpus_${tag}${_corpus_form})
    add_test(NAME ${_corpus_test} COMMAND test_keith_bader_oviedo_corpus${_corpus_form}_c ${_corpus_args})
    set_tests_properties(${_corpus_test} PROPERTIES LABELS corpus_split)
    set_property(TEST ${_corpus_test} APPEND PROPERTY ENVIRONMENT
                 "AIM_TEST_PROGRESS_FILE=${CMAKE_CURRENT_BINARY_DIR}/Testing/progress/${_corpus_test}.log")
    if(ARG_COST)
      set_tests_properties(${_corpus_test} PROPERTIES COST ${ARG_COST})
    endif()
    if(ARG_TIMEOUT)
      set_tests_properties(${_corpus_test} PROPERTIES TIMEOUT ${ARG_TIMEOUT})
    else()
      set_tests_properties(${_corpus_test} PROPERTIES TIMEOUT 1800)
    endif()
  endforeach()
  set_property(GLOBAL APPEND PROPERTY AIM_CORPUS_SPLIT_TESTS c_corpus_${tag})
  set_property(GLOBAL APPEND PROPERTY AIM_CORPUS_SPLIT_SPECS "${_corpus_spec}")
  if(ARG_LONG)
    set_property(GLOBAL APPEND PROPERTY AIM_CORPUS_LONG_TESTS c_corpus_${tag})
  endif()
  if(ARG_WORKERS)
    set_property(GLOBAL PROPERTY AIM_CORPUS_WORKERS_c_corpus_${tag} ${ARG_WORKERS})
  endif()
endfunction()
# Class 1
aim_add_corpus_piece(c1_H2 1 H2 WORKERS 2 TIMEOUT 300 COST 20)
aim_add_corpus_piece(c1_LiH 1 LiH WORKERS 4 TIMEOUT 400 COST 150)
aim_add_corpus_piece(c1_HF 1 HF WORKERS 4 TIMEOUT 400 COST 190)
aim_add_corpus_piece(c1_HCl 1 HCl WORKERS 4 TIMEOUT 800 COST 400)
aim_add_corpus_piece(c1_H2O_bie 1 H2O STAGE bie WORKERS 8 TIMEOUT 1800 COST 800)
aim_add_corpus_piece(c1_H2O_resp 1 H2O STAGE response WORKERS 4 TIMEOUT 300 COST 61)
aim_add_corpus_piece(c1_HF_ccpvdz 1 HF BASIS cc-pvdz WORKERS 4 TIMEOUT 500 COST 230)
# Class 2 (HCN and HNC are one piece, as are propane and butane below: one clause compares the two; the stages of a molecule are pieces of their own where one of them takes minutes)
aim_add_corpus_piece(c2_C2H4_bie 2 C2H4 STAGE bie WORKERS 4 TIMEOUT 700 COST 250)
aim_add_corpus_piece(c2_C2H4_resp 2 C2H4 STAGE response WORKERS 4 TIMEOUT 1000 COST 500)
aim_add_corpus_piece(c2_C2H2_bie 2 C2H2 STAGE bie WORKERS 4 TIMEOUT 600 COST 220)
aim_add_corpus_piece(c2_C2H2_resp 2 C2H2 STAGE response WORKERS 4 TIMEOUT 900 COST 424)
aim_add_corpus_piece(c2_CS2_bie 2 CS2 STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 3000)
aim_add_corpus_piece(c2_CS2_resp 2 CS2 STAGE response WORKERS 4 TIMEOUT 800 COST 395)
aim_add_corpus_piece(c2_HCN_HNC_bie 2 HCN STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 3000)
aim_add_corpus_piece(c2_HCN_HNC_resp 2 HCN STAGE response WORKERS 4 TIMEOUT 900 COST 451)
aim_add_corpus_piece(c2_C2H4_ccpvdz 2 C2H4 BASIS cc-pvdz WORKERS 4 TIMEOUT 1000 COST 471)
aim_add_corpus_piece(c2_C2H2_ccpvdz 2 C2H2 BASIS cc-pvdz WORKERS 4 TIMEOUT 300 COST 95)
aim_add_corpus_piece(c2_HCN_HNC_ccpvdz 2 HCN BASIS cc-pvdz WORKERS 4 TIMEOUT 300 COST 62)
# Class 3 (the stages of every molecule are pieces of their own: the energies of the basins take most of the time)
aim_add_corpus_piece(c3_CH4_bie 3 CH4 STAGE bie LONG WORKERS 8 TIMEOUT 7200 COST 2000)
aim_add_corpus_piece(c3_CH4_resp 3 CH4 STAGE response WORKERS 4 TIMEOUT 300 COST 91)
aim_add_corpus_piece(c3_C2H6_bie 3 C2H6 STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 6000)
aim_add_corpus_piece(c3_C2H6_resp 3 C2H6 STAGE response WORKERS 8 TIMEOUT 3600 COST 700)
aim_add_corpus_piece(c3_C3H8_nC4H10_resp 3 C3H8 STAGE response LONG WORKERS 8 TIMEOUT 14400 COST 3000)
aim_add_corpus_piece(c3_C3H8_nC4H10_bie 3 C3H8 STAGE bie LONG WORKERS 8 TIMEOUT 43200 COST 27000)
aim_add_corpus_piece(c3_C6H6_resp 3 C6H6 STAGE response LONG WORKERS 8 TIMEOUT 14400 COST 2000)
aim_add_corpus_piece(c3_C6H6_bie 3 C6H6 STAGE bie LONG WORKERS 8 TIMEOUT 43200 COST 7200)
# Class 4
aim_add_corpus_piece(c4_Li2 4 Li2 WORKERS 4 TIMEOUT 800 COST 390)
aim_add_corpus_piece(c4_Na2_bie 4 Na2 STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 3600)
aim_add_corpus_piece(c4_Na2_resp 4 Na2 STAGE response WORKERS 4 TIMEOUT 600 COST 255)
aim_add_corpus_piece(c4_LiF 4 LiF WORKERS 4 TIMEOUT 1100 COST 530)
aim_add_corpus_piece(c4_NaCl_bie 4 NaCl STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 3600)
aim_add_corpus_piece(c4_NaCl_resp 4 NaCl STAGE response WORKERS 4 TIMEOUT 400 COST 174)
aim_add_corpus_piece(c4_F2 4 F2 WORKERS 4 TIMEOUT 400 COST 153)
aim_add_corpus_piece(c4_F2_ccpvdz 4 F2 BASIS cc-pvdz WORKERS 2 TIMEOUT 300 COST 12)
# Class 5 (the legacy stage of CN- is its own piece: Skipped, not Passed, when AIM_ENABLE_LEGACY_LITERATURE is OFF)
aim_add_corpus_piece(c5_NH4p_bie 5 NH4+ STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 3600)
aim_add_corpus_piece(c5_NH4p_resp 5 NH4+ STAGE response WORKERS 4 TIMEOUT 500 COST 241)
aim_add_corpus_piece(c5_H3Op_bie 5 H3O+ STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 3600)
aim_add_corpus_piece(c5_H3Op_resp 5 H3O+ STAGE response WORKERS 4 TIMEOUT 500 COST 231)
aim_add_corpus_piece(c5_CNm_bie 5 CN- STAGE bie LONG WORKERS 8 TIMEOUT 14400 COST 3600)
aim_add_corpus_piece(c5_CNm_resp 5 CN- STAGE response WORKERS 4 TIMEOUT 300 COST 103)
aim_add_corpus_piece(c5_CNm_legacy 5 CN- STAGE legacy WORKERS 4 TIMEOUT 300 COST 72)
aim_add_corpus_piece(c5_OHm 5 OH- STAGE response WORKERS 2 TIMEOUT 300 COST 3)
aim_add_corpus_piece(c5_HCOp 5 HCO+ STAGE response WORKERS 2 TIMEOUT 300 COST 11)
aim_add_corpus_piece(c5_OHm_ccpvdz 5 OH- BASIS cc-pvdz WORKERS 4 TIMEOUT 400 COST 190)
aim_add_corpus_piece(c5_HCOp_ccpvdz 5 HCO+ BASIS cc-pvdz WORKERS 4 TIMEOUT 700 COST 340)
get_property(_corpus_specs GLOBAL PROPERTY AIM_CORPUS_SPLIT_SPECS)
add_test(NAME c_corpus_pieces_registered COMMAND test_keith_bader_oviedo_corpus_c --verify-registered ${_corpus_specs})
aim_add_c_test_pair(c_spin_coupling_abx spin_coupling_abx)
aim_add_c_test_pair(c_params params LOCK params_scratch)
aim_add_c_test_pair(c_h5_workflows h5_workflows LOCK h5_workflows_scratch)
# The records of a ChronusQ WFX that the import to AIM-H5 has to keep: <Nuclear Velocities AU> (the host's spelling of
# <Nuclear Velocities>) and <AIM Active 2-RDM Provenance> (CONVENTIONS.md 4.4).
aim_add_c_test_pair(c_wfx_import_records wfx_import_records LOCK wfx_import_records_scratch)
aim_add_c_test_pair(c_4c_native_operator 4c_native_operator LOCK 4c_native_operator_scratch)
# The local 4c pair-field contraction is an internal kernel; link a modular static test so no
# public symbol or hosted test-only route is introduced.
add_executable(test_4c_pair_field_c tests/test_4c_pair_field.c)
target_include_directories(test_4c_pair_field_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_pair_field_c PRIVATE aim_static)
aim_apply_c_flags(test_4c_pair_field_c FALSE)
add_test(NAME c_4c_pair_field_internal COMMAND test_4c_pair_field_c)
add_executable(test_dd_c tests/test_dd.c)
target_include_directories(test_dd_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_dd_c PRIVATE aim_static)
aim_apply_c_flags(test_dd_c FALSE)
add_test(NAME c_dd_internal COMMAND test_dd_c)
add_executable(test_4c_fast_fields_c tests/test_4c_fast_fields.c)
target_include_directories(test_4c_fast_fields_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_fast_fields_c PRIVATE aim_static)
target_compile_definitions(test_4c_fast_fields_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_4c_fast_fields_c FALSE)
add_test(NAME c_4c_fast_fields_internal COMMAND test_4c_fast_fields_c)
if(AIM_HDF5_FOUND)
  # The axial meridian route of the field partition (H2 against the full azimuthal cubature; the certificate and its refusals).
  add_executable(test_4c_axial_meridian_c tests/test_4c_axial_meridian.c)
  target_include_directories(test_4c_axial_meridian_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
  target_link_libraries(test_4c_axial_meridian_c PRIVATE aim_static)
  target_compile_definitions(test_4c_axial_meridian_c PRIVATE
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
  add_dependencies(test_4c_axial_meridian_c aim_cli)
  aim_apply_c_flags(test_4c_axial_meridian_c FALSE)
  add_test(NAME c_4c_axial_meridian_internal COMMAND test_4c_axial_meridian_c)
  set_tests_properties(c_4c_axial_meridian_internal PROPERTIES
    TIMEOUT 1800
    ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
endif()
add_executable(test_sparse_coulomb_c tests/test_sparse_coulomb.c)
target_include_directories(test_sparse_coulomb_c PRIVATE src)
target_link_libraries(test_sparse_coulomb_c PRIVATE aim_static)
aim_apply_c_flags(test_sparse_coulomb_c FALSE)
add_test(NAME c_sparse_coulomb_internal COMMAND test_sparse_coulomb_c)
add_executable(test_4c_pair_modes_c tests/test_4c_pair_modes.c)
target_include_directories(test_4c_pair_modes_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_pair_modes_c PRIVATE aim_static)
target_compile_definitions(test_4c_pair_modes_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_4c_pair_modes_c FALSE)
add_test(NAME c_4c_pair_modes_internal COMMAND test_4c_pair_modes_c)
add_executable(test_4c_spinor_integrals_c tests/test_4c_spinor_integrals.c)
target_include_directories(test_4c_spinor_integrals_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_spinor_integrals_c PRIVATE aim_static)
target_compile_definitions(test_4c_spinor_integrals_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_4c_spinor_integrals_c FALSE)
add_test(NAME c_4c_spinor_integrals_internal COMMAND test_4c_spinor_integrals_c)
add_executable(test_4c_native_span_c tests/test_4c_native_span.c)
target_include_directories(test_4c_native_span_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_native_span_c PRIVATE aim_static)
aim_apply_c_flags(test_4c_native_span_c FALSE)
add_test(NAME c_4c_native_span_internal COMMAND test_4c_native_span_c)
add_executable(test_4c_allspace_reference_c tests/test_4c_allspace_reference.c)
target_include_directories(test_4c_allspace_reference_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_allspace_reference_c PRIVATE aim_static)
target_compile_definitions(test_4c_allspace_reference_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_4c_allspace_reference_c aim_cli)
aim_apply_c_flags(test_4c_allspace_reference_c FALSE)
add_test(NAME c_4c_allspace_reference_internal COMMAND test_4c_allspace_reference_c)
set_tests_properties(c_4c_allspace_reference_internal PROPERTIES
  TIMEOUT 120
  RESOURCE_LOCK aim_4c_allspace_reference_files
  ENVIRONMENT "AIM_TEST_4C_HE_WFX=;AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
add_executable(test_4c_h2_regional_c tests/test_4c_h2_regional.c)
target_include_directories(test_4c_h2_regional_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_h2_regional_c PRIVATE aim_static)
target_compile_definitions(test_4c_h2_regional_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_4c_h2_regional_c aim_cli)
aim_apply_c_flags(test_4c_h2_regional_c FALSE)
add_test(NAME c_4c_h2_regional_internal COMMAND test_4c_h2_regional_c)
set_tests_properties(c_4c_h2_regional_internal PROPERTIES
  TIMEOUT 120
  RESOURCE_LOCK aim_4c_h2_regional_files
  ENVIRONMENT "AIM_TEST_4C_H2_WFX=;AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
# The two quick internal tests that build a field plan (aim_4c_field_plan_init), with the fast field engine forced (AIM_4C_FIELD_ENGINE=fast):
# the engine of aim_wfx_4c_fast.c is then the primary one for every point of their fixtures, and each must pass as it does with the legacy engine.
foreach(_aim_4c_fast_twin allspace_reference h2_regional)
  add_test(NAME c_4c_${_aim_4c_fast_twin}_internal_fast COMMAND test_4c_${_aim_4c_fast_twin}_c)
  set_tests_properties(c_4c_${_aim_4c_fast_twin}_internal_fast PROPERTIES
    TIMEOUT 240
    RESOURCE_LOCK aim_4c_${_aim_4c_fast_twin}_files
    ENVIRONMENT "AIM_4C_FIELD_ENGINE=fast;AIM_TEST_4C_H2_WFX=;AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
endforeach()
# The adaptive regional driver on the correlated one-centre fixture of c_4c_cumulant_field: an internal test, so it links
# the static library and has no hosted twin.
add_executable(test_4c_cumulant_regional_c tests/test_4c_cumulant_regional.c)
target_include_directories(test_4c_cumulant_regional_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_cumulant_regional_c PRIVATE aim_static)
target_compile_definitions(test_4c_cumulant_regional_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_4c_cumulant_regional_c FALSE)
add_test(NAME c_4c_cumulant_regional_internal COMMAND test_4c_cumulant_regional_c)
set_tests_properties(c_4c_cumulant_regional_internal PROPERTIES
  TIMEOUT 300
  ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
add_executable(test_4c_adaptive_regional_c tests/test_4c_adaptive_regional.c)
target_include_directories(test_4c_adaptive_regional_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_adaptive_regional_c PRIVATE aim_static)
target_compile_definitions(test_4c_adaptive_regional_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_4c_adaptive_regional_c FALSE)
add_test(NAME c_4c_adaptive_two_internal COMMAND test_4c_adaptive_regional_c two)
add_test(NAME c_4c_adaptive_three_internal COMMAND test_4c_adaptive_regional_c three)
add_test(NAME c_4c_adaptive_held_internal COMMAND test_4c_adaptive_regional_c held)
# These supported adaptive controls take minutes, including on the efficiency
# core lane. Keep the held-row case bounded without truncating its refinement.
set_tests_properties(c_4c_adaptive_two_internal c_4c_adaptive_held_internal PROPERTIES
  TIMEOUT 480
  ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
set_tests_properties(c_4c_adaptive_three_internal PROPERTIES
  TIMEOUT 900
  ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
if(AIM_HDF5_FOUND)
  # The public project route runs once per library. Only the modular case invokes the CLI.
  aim_add_c_test_pair(c_4c_adaptive_project 4c_adaptive_project LOCK 4c_adaptive_project_scratch)
  target_compile_definitions(test_4c_adaptive_project_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
  add_dependencies(test_4c_adaptive_project_c aim_cli)
  set_tests_properties(c_4c_adaptive_project c_4c_adaptive_project_hosted PROPERTIES
    TIMEOUT 180
    ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
endif()
if(AIM_HDF5_FOUND)
  # The exact active-space cumulant through the public automatic field route, on a one-centre J = 0 CI state with a
  # radial known answer. Only the modular case invokes the CLI audit.
  aim_add_c_test_pair(c_4c_cumulant_field 4c_cumulant_field LOCK 4c_cumulant_field_scratch)
  target_compile_definitions(test_4c_cumulant_field_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
  add_dependencies(test_4c_cumulant_field_c aim_cli)
  set_tests_properties(c_4c_cumulant_field c_4c_cumulant_field_hosted PROPERTIES
    TIMEOUT 300
    ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
endif()
if(AIM_HDF5_FOUND)
  # The installed 4C-DCB water example through the automatic field partition (about 6 minutes on 8 workers; the
  # timeout leaves room for a loaded machine, since the gate is correctness, not time).
  # Only the modular case invokes the CLI audit.
  aim_add_c_test_pair(c_4c_h2o_dcb_bie_auto 4c_h2o_dcb_bie_auto LOCK 4c_h2o_dcb_bie_auto_scratch)
  target_compile_definitions(test_4c_h2o_dcb_bie_auto_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
  add_dependencies(test_4c_h2o_dcb_bie_auto_c aim_cli)
  set_tests_properties(c_4c_h2o_dcb_bie_auto c_4c_h2o_dcb_bie_auto_hosted PROPERTIES
    TIMEOUT 1800
    ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
endif()
add_executable(test_4c_adaptive_regional_d3h_c tests/test_4c_adaptive_regional_d3h.c)
target_include_directories(test_4c_adaptive_regional_d3h_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_4c_adaptive_regional_d3h_c PRIVATE aim_static)
target_compile_definitions(test_4c_adaptive_regional_d3h_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_4c_adaptive_regional_d3h_c FALSE)
add_test(NAME c_4c_adaptive_regional_d3h_internal COMMAND test_4c_adaptive_regional_d3h_c)
# The certified nested angular estimator evaluates independent child rules.
# The corrected D3h control took approximately 381 s on an eight-worker
# correctness lane; keep this slow test bounded without truncating its refinement.
set_tests_properties(c_4c_adaptive_regional_d3h_internal PROPERTIES
  TIMEOUT 600
  ENVIRONMENT "AIM_SCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}")
aim_add_c_test_pair(c_nuclear_model nuclear_model LOCK nuclear_model_scratch)
aim_add_c_test_pair(c_external_charges external_charges LOCK external_charges_scratch)
# the audit test also drives the CLI (aim run, aim verify --audit) in its modular build
# The coupled-cluster density kinds (CONVENTIONS.md 4.9) through both loaders, the rewrite and the AIM-H5 conversion;
# the audit of the converged flag is c_cc_density_kinds_cli.
aim_add_c_test_pair(c_cc_density_kinds cc_density_kinds LOCK cc_density_kinds_scratch)
# The pair density of a coupled-cluster state: the fixtures are ChronusQ exports (tests/data/cc_*_pair.wfx), the energy of
# the pair with aim's own integrals is the host's coupled-cluster energy, and the archive records what its Hermitian part
# dropped (CONVENTIONS.md 4.9). The audit and the BIE closure of the same fixtures are c_cc_pair_density_cli.
aim_add_c_test_pair(c_cc_pair_density cc_pair_density LOCK cc_pair_density_scratch)
aim_add_c_test_pair(c_native_terms_audit native_terms_audit LOCK native_terms_audit_scratch)
target_compile_definitions(test_native_terms_audit_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_native_terms_audit_c aim_cli)
# the X2C one-electron operator a host names (CONVENTIONS.md 4.11.14) and what the audit says of it, in the same way
aim_add_c_test_pair(c_x2c_operator_audit x2c_operator_audit LOCK x2c_operator_audit_scratch)
target_compile_definitions(test_x2c_operator_audit_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_x2c_operator_audit_c aim_cli)
# The theory stamp (CONVENTIONS.md 4.13): the records of every kind of state, the pure classification, /aim/theory_cell, and
# the lines of aim inspect and aim verify --audit (the command-line part is built for the modular twin only).
aim_add_c_test_pair(c_theory_cell theory_cell LOCK theory_cell_scratch)
target_compile_definitions(test_theory_cell_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_theory_cell_c aim_cli)
# The theory census (CONVENTIONS.md 4.14): tools/build_theory_census.sh stamps fixtures with the CLI, one at a time, and writes
# the census document, the AsciiDoc tables and the page of the rolling Zoo; tools/publish_aim_zoo_theory_census.sh adds a
# revision of it to a scratch Zoo. The test needs jq and an HDF5 build of aim, and reports a skip without them.
if(UNIX)
  add_test(NAME c_theory_census
           COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_theory_census.sh" "$<TARGET_FILE:aim_cli>"
                   "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/test_theory_census_scratch")
  set_tests_properties(c_theory_census PROPERTIES RESOURCE_LOCK theory_census_scratch)
endif()
aim_add_c_test_pair(c_gaussian_df gaussian_df LOCK gaussian_df_scratch)
aim_add_c_test_pair(c_auto_scf auto_scf)
# the lowest RHF state of the compact basis where the cylindrical state is a saddle (HF, CO, HCO+), public API, both library forms
aim_add_c_test_pair(c_scf_broken_lowest scf_broken_lowest)
target_include_directories(test_auto_scf_c PRIVATE src)
target_include_directories(test_auto_scf_hosted_c PRIVATE src)
set_tests_properties(c_auto_scf c_auto_scf_hosted PROPERTIES RESOURCE_LOCK auto_scf_wfx)
add_executable(test_scf_hvp_dense_c tests/test_scf_hvp_dense.c)
target_include_directories(test_scf_hvp_dense_c PRIVATE src)
target_link_libraries(test_scf_hvp_dense_c PRIVATE aim_static)
aim_apply_c_flags(test_scf_hvp_dense_c FALSE)
add_test(NAME c_scf_hvp_dense COMMAND test_scf_hvp_dense_c)
set_tests_properties(c_scf_hvp_dense PROPERTIES TIMEOUT 120)
aim_add_c_test_pair(c_geometry_basis geometry_basis CASES hydrogen h2 methane c20-sto3g large-tangent)
aim_add_c_test_pair(c_state_checks state_checks CASES accessor rdm spectral scf scf_gauge scf_ties scf_input)
set_tests_properties(c_state_checks_accessor c_state_checks_accessor_hosted PROPERTIES RESOURCE_LOCK state_checks_wfx)
aim_add_c_test_pair(c_selector selector)
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
  add_test(NAME py_selector_registry_check
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_selector_registry.py" --check)
  add_test(NAME py_lebedev_table_check
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_lebedev.py" --check)
  add_test(NAME py_dyall_v2z_table_check
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_dyall_v2z.py" --check)
endif()
aim_add_c_test_pair(c_crystals crystals)
aim_add_c_test_pair(c_crystal_ias_grid crystal_ias_grid LOCK crystal_ias_grid_scratch)
aim_add_c_test_pair(c_mc_aim mc_aim LOCK mc_aim_wfx)
# Gamma_MC^rel = sum_s (m_e/m_s) J_s^0 of a four-component NEO state of the DIRAC-NEO driver (H2 with one quantum proton) through the
# file route: the loader, the field label and registry status, the sum rules of every species, the c -> infinity limit, the
# partition of J_e^0 with the protons removed, and the project of the same file.
aim_add_c_test_pair(c_mc_rel mc_rel LOCK mc_rel_scratch)
# Canonical basin interaction energies of the multicomponent selector fields (punctured_maxwell_mc_field): the sum over the basins
# against the analytic energy of the state, term by term, on Hartree-product, NEO-FCI, clamped-limit and synthetic states, and the
# named refusals.
aim_add_c_test_pair(c_mc_bie mc_bie CASES refusals product_ll single_component identical positron_file neo_fci clamped synthetic four_component four_component_speed references_dcb)
aim_add_c_test_pair(c_fci_neo_4c fci_neo_4c CASES density nr_limit refusals bie_refs flux_h2p flux_hdp flux_hdp_dz flux_scaling bie_h2p bie_hdp)
# The same file route from the command line: `aim mc` and the refusal of the RED selector by `aim run`.
add_executable(test_mc_rel_cli_c tests/test_mc_rel_cli.c)
target_link_libraries(test_mc_rel_cli_c PRIVATE aim)
target_compile_definitions(test_mc_rel_cli_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_mc_rel_cli_c aim_cli)
aim_apply_c_flags(test_mc_rel_cli_c FALSE)
add_test(NAME c_mc_rel_cli COMMAND test_mc_rel_cli_c)
# A bond path is dashed where the Laplacian is positive at its bond critical point (the bridges of diborane).
aim_add_c_test_pair(c_scene_bond_style scene_bond_style LOCK scene_bond_style_scratch)
# A multicomponent state in the spinor layout keeps its quantum species through the .wfx conversion.
if(AIM_HDF5_FOUND)
  aim_add_c_test_pair(c_h5_mc_spinor h5_mc_spinor LOCK h5_mc_spinor_scratch)
  # The scene of a project from what it stores (nuclei, critical points, bond paths), for four-component projects.
  aim_add_c_test_pair(c_scene_stored scene_stored LOCK scene_stored_scratch)
  # London (GIAO) orbitals in a magnetic field: the topology and populations are those of the phased orbitals, and what needs
  # more is refused with its own code.
  aim_add_c_test_pair(c_london_refusal london_refusal LOCK london_refusal_scratch)
  # London orbitals against closed forms: the phased density, G and K of the mechanical momentum, the electron count.
  aim_add_c_test_pair(c_london_density london_density LOCK london_density_scratch)
endif()
aim_add_c_test_pair(c_ga44 ga44 PLUGIN)
aim_add_c_test_pair(c_h2p_lchem h2p_lchem)
aim_add_c_test_pair(c_lchem_comprehensive lchem_comprehensive LOCK lchem_comprehensive_scratch)
aim_add_c_test_pair(c_basins_h2p basins_h2p)
aim_add_c_test_pair(c_basins_h2o basins_h2o)
aim_add_c_test_pair(c_shared_setup shared_setup)
aim_add_c_test_pair(c_basins_lih basins_lih)
aim_add_c_test_pair(c_basins_ethane basins_ethane)
aim_add_c_test_pair(c_basins_li2 basins_li2)
aim_add_c_test_pair(c_basins_he basins_he)
aim_add_c_test_pair(c_zero_ode zero_ode LOCK zero_ode_wfx)
aim_add_c_test_pair(c_zero_ode_h2co_critic2 zero_ode_h2co_critic2)

add_test(NAME c_example_h2_bie COMMAND example_h2_bie_c)
add_test(NAME c_example_annulene_aromaticity COMMAND example_annulene_aromaticity_c)
add_test(NAME c_example_keith_bader_revisited COMMAND example_keith_bader_revisited_c)
# The same example in independent pieces, so that CTest runs them side by side: ctest -L kb_split -j N (the full run above stays as it
# is, in the long list). The program takes --part N and --molecule NAME (examples/example_keith_bader_revisited.c, --help): a piece
# builds every wavefunction it needs, prints the lines that the full run prints for it, and exits 0, 1, or 77 (its checks passed and
# its legacy literature comparisons are not built: the ions of Part III and Part IV with AIM_ENABLE_LEGACY_LITERATURE OFF). The
# pieces together are the full run: `example_keith_bader_revisited_c --list` prints them. Section 10 gives each piece its labels
# (kb_split here, slow or long there) and SKIP_RETURN_CODE 77. WORKERS is the pool of a piece (and so its PROCESSORS); the default
# is AIM_KB_PIECE_WORKERS, and COST (seconds) starts the longest first.
function(aim_add_kb_piece name)
  cmake_parse_arguments(PARSE_ARGV 1 ARG "" "COST;WORKERS" "")
  add_test(NAME ${name} COMMAND example_keith_bader_revisited_c ${ARG_UNPARSED_ARGUMENTS})
  set_tests_properties(${name} PROPERTIES LABELS kb_split)
  if(ARG_COST)
    set_tests_properties(${name} PROPERTIES COST ${ARG_COST})
  endif()
  set_property(GLOBAL APPEND PROPERTY AIM_KB_SPLIT_TESTS ${name})
  if(ARG_WORKERS)
    set_property(GLOBAL PROPERTY AIM_KB_WORKERS_${name} ${ARG_WORKERS})
  endif()
endfunction()
aim_add_kb_piece(c_example_kb_p1_H2O COST 430 WORKERS 4 --part 1 --molecule H2O)
aim_add_kb_piece(c_example_kb_p4_H2p COST 355 WORKERS 1 --part 4 --molecule H2+)
aim_add_kb_piece(c_example_kb_p4_HDp COST 360 WORKERS 1 --part 4 --molecule HD+)
aim_add_kb_piece(c_example_kb_p3_H3O COST 320 --part 3 --molecule H3O+)
aim_add_kb_piece(c_example_kb_p3_NH4 COST 310 --part 3 --molecule NH4+)
aim_add_kb_piece(c_example_kb_p2_CO COST 550 WORKERS 4 --part 2 --molecule CO)
aim_add_kb_piece(c_example_kb_p2_H2O COST 125 --part 2 --molecule H2O)
aim_add_kb_piece(c_example_kb_p3_Li2 COST 110 --part 3 --molecule Li2)
aim_add_kb_piece(c_example_kb_p2_LiH COST 70 --part 2 --molecule LiH)
aim_add_kb_piece(c_example_kb_p1_LiH COST 15 --part 1 --molecule LiH)
aim_add_kb_piece(c_example_kb_p2_H2 COST 8 --part 2 --molecule H2)
aim_add_kb_piece(c_example_kb_p1_H2 COST 3 --part 1 --molecule H2)
aim_add_kb_piece(c_example_kb_p1_HF COST 20 --part 1 --molecule HF)
aim_add_kb_piece(c_example_kb_p1_CO COST 360 WORKERS 4 --part 1 --molecule CO)
aim_add_kb_piece(c_example_kb_p2_HF COST 210 --part 2 --molecule HF)
aim_add_kb_piece(c_example_kb_p3_CN --part 3 --molecule CN-)
add_test(NAME c_example_atomless_basins_vs_mulliken COMMAND example_atomless_basins_vs_mulliken_c)

# 6. Cross-Repo Hosted Synchronizer (DIRAC, Dalton, OpenMolcas, PySCF, CP2K): the five sibling checkouts take the bundle the
#    way every host does, through tools/vendor_hosted_aim.sh (HOST_SYNC_SPEC.md, "Vendoring the hosted bundle"), which
#    copies aim.h, aim.c, the license text and a manifest, and refuses a stale bundle. It writes into those checkouts:
#    run it only when the maintainer has asked for the sync.
set(AIM_HOST_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/..")
find_program(AIM_POSIX_SH sh)
if(AIM_POSIX_SH)
  set(_aim_vendor "${AIM_POSIX_SH}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/vendor_hosted_aim.sh"
      --build-dir "${CMAKE_CURRENT_BINARY_DIR}" --source-dir "${CMAKE_CURRENT_SOURCE_DIR}")
  add_custom_target(sync_hosted_library
    COMMAND ${_aim_vendor} "${AIM_HOST_ROOT}/dirac/src/aim"
    COMMAND ${_aim_vendor} "${AIM_HOST_ROOT}/dalton/DALTON/aim"
    COMMAND ${_aim_vendor} "${AIM_HOST_ROOT}/OpenMolcas/src/aim_util"
    COMMAND ${_aim_vendor} "${AIM_HOST_ROOT}/pyscf/pyscf/lib/aim"
    COMMAND ${_aim_vendor} "${AIM_HOST_ROOT}/cp2k/src/aim"
    DEPENDS aim_hosted_bundle
    COMMENT "Vendoring the hosted bundle into DIRAC, Dalton, OpenMolcas, PySCF, and CP2K (tools/vendor_hosted_aim.sh)"
    VERBATIM
  )
endif()

# 8. Native integrals engine against stored libcint reference data
aim_add_c_test_pair(c_integrals ints)
# The loop vectorizers in Apple Clang and upstream Clang 21.1.8
# crash on the reference contractions in this single test at -O2.
if(CMAKE_C_COMPILER_ID STREQUAL "AppleClang" OR
   (CMAKE_C_COMPILER_ID STREQUAL "Clang" AND
    CMAKE_C_COMPILER_VERSION VERSION_EQUAL "21.1.8"))
  set_source_files_properties(tests/test_ints.c PROPERTIES COMPILE_OPTIONS "-fno-vectorize")
endif()

# 10. Critical-point search against independently computed point sets (C17 modules and the hosted copy)
add_executable(test_cps_c tests/test_cps.c)
target_link_libraries(test_cps_c PRIVATE aim)
target_compile_definitions(test_cps_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_cps_c FALSE)
add_test(NAME c_critical_points COMMAND test_cps_c)

add_executable(test_cps_hosted_c tests/test_cps.c)
target_link_libraries(test_cps_hosted_c PRIVATE aim_hosted)
target_compile_definitions(test_cps_hosted_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_cps_hosted_c FALSE)
add_test(NAME c_critical_points_hosted COMMAND test_cps_hosted_c)
set_tests_properties(c_critical_points c_critical_points_hosted PROPERTIES RESOURCE_LOCK cps_wfx)

add_executable(test_inertia_c tests/test_inertia.c)
target_link_libraries(test_inertia_c PRIVATE aim)
target_compile_definitions(test_inertia_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_inertia_c FALSE)
if(UNIX)
  target_link_libraries(test_inertia_c PRIVATE m)
endif()
add_test(NAME c_symmetric_inertia COMMAND test_inertia_c)

# 11. Basins of the maxima listed by the critical-point search (C17 modules and the hosted copy), one test per case
aim_add_c_test_pair(c_density_basins density_basins CASES
  lih_grazing_ray li2 h2o pitchfork_0.0003 pitchfork_0.002 pitchfork_near tail_lif_631gd tail_lih_631gs tail_lih_def2tzvp
  flow_ring_lif flow_two_poles_c2h2 separated_he2_8bohr separated_he2_34bohr separated_he3_far)

# 11a. The field energy of the basins on the natural flow, where the ray route refuses the molecule
aim_add_c_test_pair(c_field_flow_bie field_flow_bie CASES lif c2h2 starved truncated)

# 11b. The multipole approximate density and the critical-point search it seeds (C17 modules and the hosted copy), one test per
#      case: the multipole approximate density against analytic and numerical derivatives, and the seeded search against the exact search on
#      every wavefunction file of tests/data
aim_add_c_test_pair(c_multipole_approx_density multipole_approx_density CASES
  analytic derivatives ethane h2co h2o he2_8bohr he2_34bohr he2_34bohr_floor he3_far he3_far_floor li2 lif lih_631gs
  lih_def2tzvp tetrahedrane zone_toy_0.0003 zone_toy_0.002 lih_631gs_lmax2 lih_def2tzvp_lmax2 h2o_lmax3
  tetrahedrane_lmax1 he3_far_floor_lmax1 fallback_floor determinism args counts source failures invalid_source nodal box
  huge bragg local_flag hidden_bump pair_fallback tail persistence_superbasins superbasin_pair_op
  superbasin_pair_2rdm superbasin_screened_pair random)

add_executable(test_basin_flow_symmetry_c tests/test_basin_flow_symmetry.c)
target_link_libraries(test_basin_flow_symmetry_c PRIVATE aim)
aim_apply_c_flags(test_basin_flow_symmetry_c FALSE)
add_test(NAME c_basin_flow_symmetry COMMAND test_basin_flow_symmetry_c)

add_executable(test_signed_occupation_support_c tests/test_signed_occupation_support.c)
target_link_libraries(test_signed_occupation_support_c PRIVATE aim_static)
target_include_directories(test_signed_occupation_support_c PRIVATE src)
aim_apply_c_flags(test_signed_occupation_support_c FALSE)
add_test(NAME c_signed_occupation_support COMMAND test_signed_occupation_support_c)

add_executable(test_basin_flow_reflections_c tests/test_basin_flow_reflections.c)
target_link_libraries(test_basin_flow_reflections_c PRIVATE aim)
target_include_directories(test_basin_flow_reflections_c PRIVATE src)
target_compile_definitions(test_basin_flow_reflections_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_basin_flow_reflections_c FALSE)
add_test(NAME c_basin_flow_reflections COMMAND test_basin_flow_reflections_c)

add_executable(test_basin_vector_fold_c tests/test_basin_vector_fold.c)
target_link_libraries(test_basin_vector_fold_c PRIVATE aim_static)
target_include_directories(test_basin_vector_fold_c PRIVATE src)
aim_apply_c_flags(test_basin_vector_fold_c FALSE)
add_test(NAME c_basin_vector_fold COMMAND test_basin_vector_fold_c)

add_executable(test_basin_axial_c tests/test_basin_axial.c)
target_link_libraries(test_basin_axial_c PRIVATE aim_static)
target_include_directories(test_basin_axial_c PRIVATE src)
aim_apply_c_flags(test_basin_axial_c FALSE)
add_test(NAME c_basin_axial COMMAND test_basin_axial_c)

add_executable(test_ascent_saddle_c tests/test_ascent_saddle.c)
target_link_libraries(test_ascent_saddle_c PRIVATE aim_static)
target_include_directories(test_ascent_saddle_c PRIVATE src)
aim_apply_c_flags(test_ascent_saddle_c FALSE)
add_test(NAME c_ascent_saddle COMMAND test_ascent_saddle_c)
add_executable(test_corpus_shapes_c tests/test_corpus_shapes.c)
target_link_libraries(test_corpus_shapes_c PRIVATE aim_static)
target_include_directories(test_corpus_shapes_c PRIVATE src)
aim_apply_c_flags(test_corpus_shapes_c FALSE)
add_test(NAME c_corpus_shapes COMMAND test_corpus_shapes_c)

add_executable(test_mirror_guard_c tests/test_mirror_guard.c)
target_link_libraries(test_mirror_guard_c PRIVATE aim_static)
target_include_directories(test_mirror_guard_c PRIVATE src)
aim_apply_c_flags(test_mirror_guard_c FALSE)
add_test(NAME c_mirror_guard COMMAND test_mirror_guard_c)

add_executable(test_basin_flow_signed_permutations_c tests/test_basin_flow_signed_permutations.c)
target_link_libraries(test_basin_flow_signed_permutations_c PRIVATE aim)
target_include_directories(test_basin_flow_signed_permutations_c PRIVATE src)
target_compile_definitions(test_basin_flow_signed_permutations_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_basin_flow_signed_permutations_c FALSE)
add_test(NAME c_basin_flow_signed_permutations COMMAND test_basin_flow_signed_permutations_c)

# 12. Angular momentum bounds of the wavefunction constructors and pair-density setters
add_executable(test_angular_bounds_c tests/test_angular_bounds.c)
target_link_libraries(test_angular_bounds_c PRIVATE aim)
aim_apply_c_flags(test_angular_bounds_c FALSE)
add_test(NAME c_angular_bounds COMMAND test_angular_bounds_c)

add_executable(test_angular_bounds_hosted_c tests/test_angular_bounds.c)
target_link_libraries(test_angular_bounds_hosted_c PRIVATE aim_hosted)
aim_apply_c_flags(test_angular_bounds_hosted_c FALSE)
add_test(NAME c_angular_bounds_hosted COMMAND test_angular_bounds_hosted_c)
# both write the same scratch file in the build directory
set_tests_properties(c_angular_bounds c_angular_bounds_hosted PROPERTIES RESOURCE_LOCK angular_bounds_wfx)

# 13. No symmetry shortcut in 1.7.1: cases that the two-point symmetry test of 1.6.0 and 1.7.0 got wrong
add_executable(test_symmetry_c tests/test_symmetry.c)
target_link_libraries(test_symmetry_c PRIVATE aim)
target_compile_definitions(test_symmetry_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_symmetry_c FALSE)
add_test(NAME c_symmetry_off COMMAND test_symmetry_c)

add_executable(test_sym_state_c tests/test_sym_state.c)
target_link_libraries(test_sym_state_c PRIVATE aim_static)
target_include_directories(test_sym_state_c PRIVATE src)
target_compile_definitions(test_sym_state_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_sym_state_c FALSE)
add_test(NAME c_sym_state COMMAND test_sym_state_c)

add_executable(test_sym_inversion_c tests/test_sym_inversion.c)
target_link_libraries(test_sym_inversion_c PRIVATE aim_static)
target_include_directories(test_sym_inversion_c PRIVATE src)
target_compile_definitions(test_sym_inversion_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_sym_inversion_c FALSE)
add_test(NAME c_sym_inversion COMMAND test_sym_inversion_c)

add_executable(test_sym_double_group_c tests/test_sym_double_group.c)
target_link_libraries(test_sym_double_group_c PRIVATE aim_static)
target_include_directories(test_sym_double_group_c PRIVATE src)
aim_apply_c_flags(test_sym_double_group_c FALSE)
add_test(NAME c_sym_double_group COMMAND test_sym_double_group_c)

# 14. Hermitian and quaternion eigensolvers on matrices with repeated eigenvalues (three of them crystal overlap
#     matrices that the selection of 1.7.0 decomposed wrongly with AIM_OK)
add_executable(test_eigensolvers_c tests/test_eigensolvers.c)
target_link_libraries(test_eigensolvers_c PRIVATE aim)
aim_apply_c_flags(test_eigensolvers_c FALSE)
if(UNIX)
  target_link_libraries(test_eigensolvers_c PRIVATE m)
endif()
add_test(NAME c_eigensolvers COMMAND test_eigensolvers_c)

# 15. The toy density model (TOY_MODEL.md), a few-parameter test density with its scan program and the test beds of the
#     critical-point search and of the basin integrator. It is not part of libaim, its header or the hosted copy, and
#     the test links no library of the project, so it has no hosted twin. The test is registered here, not in toy/,
#     so that the label loop at the end sees it.
add_subdirectory(toy)
add_test(NAME c_toy_model COMMAND test_toy_c)

# 16. Basis-function jets to sixth order (aim_eval_ao_jet): against differences and a polynomial recursion
aim_add_c_test_pair(c_ao_jets ao_jets)

# 17. Judged density derivatives (aim_eval_density_jet): the batch's bits, the criterion of CONVENTIONS.md 4.6,
#     cancellation in the orbital coefficients, and derivatives that vanish
aim_add_c_test_pair(c_density_jet density_jet)

# 18. The judged density leaves out an orbital only when its occupation is exactly zero, as the batch does
aim_add_c_test_pair(c_density_jet_occupation density_jet_occupation)

# 19. The region report (aim_cp_regions, AIM_CPS_SEPARATE_REGIONS): the steps that keep a path and a capture ball on the
#     near side of a zero of the density (they call internal functions, so the test links the static library and has no
#     hosted twin), and the report at density scales down to 1e-300
add_executable(test_cps_guards_c tests/test_cps_guards.c)
target_link_libraries(test_cps_guards_c PRIVATE aim_static)
target_include_directories(test_cps_guards_c PRIVATE src)
aim_apply_c_flags(test_cps_guards_c FALSE)
add_test(NAME c_cps_guards COMMAND test_cps_guards_c)
aim_add_c_test_pair(c_cps_regions_scale cps_regions_scale)
aim_add_c_test_pair(c_cps_bounded_source cps_bounded_source)

# 20. The public header compiles as C++17. No C++ source is committed: the compiler reads the header, as it is and as the
#     hosted copy has it, as C++17 with warnings as errors. A GNU build needs g++ beside gcc; with no C++ front end the
#     tests are not registered.
set(AIM_HEADER_CXX_CMD "")
if(MSVC)
  set(AIM_HEADER_CXX_CMD "${CMAKE_C_COMPILER}" /nologo /TP /std:c++17 /W4 /WX /Zs)
  # cl finds the standard headers through the environment that MSBuild sets up for a build, which a test does not have.
  # Under a Visual Studio generator the test names the two directories the header needs: the include directory of the
  # compiler (stdint.h, vcruntime.h) and the Universal CRT of the Windows SDK in use (stddef.h, corecrt.h).
  if(CMAKE_C_COMPILER_ID STREQUAL "MSVC" AND CMAKE_GENERATOR MATCHES "^Visual Studio")
    get_filename_component(AIM_MSVC_ROOT "${CMAKE_C_COMPILER}" DIRECTORY)
    get_filename_component(AIM_MSVC_ROOT "${AIM_MSVC_ROOT}/../../.." ABSOLUTE)
    get_filename_component(AIM_KITS10
      "[HKEY_LOCAL_MACHINE\\SOFTWARE\\Microsoft\\Windows Kits\\Installed Roots;KitsRoot10]" ABSOLUTE)
    set(AIM_UCRT_INCLUDE "${AIM_KITS10}/Include/${CMAKE_VS_WINDOWS_TARGET_PLATFORM_VERSION}/ucrt")
    if(EXISTS "${AIM_MSVC_ROOT}/include/stdint.h" AND EXISTS "${AIM_UCRT_INCLUDE}/stddef.h")
      list(APPEND AIM_HEADER_CXX_CMD "/I${AIM_MSVC_ROOT}/include" "/I${AIM_UCRT_INCLUDE}")
    else()
      message(WARNING "C++17 header tests: no MSVC or UCRT include directory found under ${AIM_MSVC_ROOT} "
        "and ${AIM_UCRT_INCLUDE}")
    endif()
  endif()
elseif(CMAKE_C_COMPILER_ID MATCHES "Clang|IntelLLVM")
  # a launcher such as "zig cc" is the compiler "zig" with the first argument "cc"
  separate_arguments(AIM_C_COMPILER_ARG1 UNIX_COMMAND "${CMAKE_C_COMPILER_ARG1}")
  set(AIM_HEADER_CXX_CMD "${CMAKE_C_COMPILER}" ${AIM_C_COMPILER_ARG1} -x c++ -std=c++17 -fsyntax-only -Wall -Wextra -Wpedantic -Werror)
  if(AIM_C_COMPILER_ARG1)
    # "zig cc" always compiles to an object (-fsyntax-only is rejected), so check by compiling to the null device
    list(REMOVE_ITEM AIM_HEADER_CXX_CMD -fsyntax-only)
    list(APPEND AIM_HEADER_CXX_CMD -c -o /dev/null)
  endif()
elseif(CMAKE_C_COMPILER_ID STREQUAL "GNU")
  get_filename_component(AIM_C_COMPILER_DIR "${CMAKE_C_COMPILER}" DIRECTORY)
  find_program(AIM_GXX NAMES g++ c++ HINTS "${AIM_C_COMPILER_DIR}")
  if(AIM_GXX)
    set(AIM_HEADER_CXX_CMD "${AIM_GXX}" -x c++ -std=c++17 -fsyntax-only -Wall -Wextra -Wpedantic -Werror)
  endif()
endif()
if(AIM_HEADER_CXX_CMD AND CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
  # the header refuses icx's default (fast) model, for C++ as for C
  if(MSVC)
    list(APPEND AIM_HEADER_CXX_CMD /fp:precise)
  else()
    list(APPEND AIM_HEADER_CXX_CMD -fp-model=precise)
  endif()
endif()
if(AIM_HEADER_CXX_CMD)
  if(MSVC)
    set(_aim_cxx_inc "/I${CMAKE_CURRENT_SOURCE_DIR}/include")
  else()
    set(_aim_cxx_inc "-I${CMAKE_CURRENT_SOURCE_DIR}/include")
  endif()
  add_test(NAME c_header_cxx17 COMMAND ${AIM_HEADER_CXX_CMD} "${_aim_cxx_inc}" "${CMAKE_CURRENT_SOURCE_DIR}/include/aim.h")
  add_test(NAME c_header_cxx17_hosted COMMAND ${AIM_HEADER_CXX_CMD} "${AIM_HOSTED_H}")
else()
  message(STATUS "No C++ front end found: the C++17 header tests are not registered")
endif()

# Host-facing housekeeping for 0.0.2 (one block): the version macros of the public header, in the modular and the
# hosted build and as C++17.
aim_add_c_test_pair(c_version version)
foreach(_version_test test_version_c test_version_hosted_c)
  target_compile_definitions(${_version_test} PRIVATE AIM_CMAKE_PROJECT_VERSION="${PROJECT_VERSION}")
endforeach()
# Output names and refusals of the CLI: .aimh5 by default, a typed path as typed, --iqa says "use --bie".
add_executable(test_cli_defaults_c tests/test_cli_defaults.c)
target_link_libraries(test_cli_defaults_c PRIVATE aim)
target_compile_definitions(test_cli_defaults_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
aim_apply_c_flags(test_cli_defaults_c FALSE)
add_dependencies(test_cli_defaults_c aim_cli)
add_test(NAME c_cli_defaults COMMAND test_cli_defaults_c)
# The contract a host runner relies on: status code values, exit statuses, --iqa refused with "use --bie", the audit
# status token and the run summary keys.
add_executable(test_cli_contract_c tests/test_cli_contract.c)
target_link_libraries(test_cli_contract_c PRIVATE aim)
target_compile_definitions(test_cli_contract_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
aim_apply_c_flags(test_cli_contract_c FALSE)
add_dependencies(test_cli_contract_c aim_cli)
add_test(NAME c_cli_contract COMMAND test_cli_contract_c)
# Vendoring: tools/vendor_hosted_aim.sh copies the bundle, the license text and a manifest, and refuses a stale or edited
# bundle. The test copies out of the build directory into a scratch directory below it; nothing is written into a host
# tree. It runs under the system sh and, where they exist, under bash --posix and zsh in sh emulation.
if(UNIX)
  add_test(NAME c_vendor_hosted_aim
           COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_vendor_hosted_aim.sh"
                   "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}")
  find_program(AIM_TEST_BASH bash)
  if(AIM_TEST_BASH)
    add_test(NAME c_vendor_hosted_aim_bash_posix
             COMMAND "${AIM_TEST_BASH}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_vendor_hosted_aim.sh"
                     "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}")
    set_tests_properties(c_vendor_hosted_aim_bash_posix PROPERTIES ENVIRONMENT "AIM_TEST_SH=${AIM_TEST_BASH} --posix")
  endif()
  find_program(AIM_TEST_ZSH zsh)
  if(AIM_TEST_ZSH)
    add_test(NAME c_vendor_hosted_aim_zsh_sh
             COMMAND "${AIM_TEST_ZSH}" --emulate sh "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_vendor_hosted_aim.sh"
                     "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}")
    set_tests_properties(c_vendor_hosted_aim_zsh_sh PROPERTIES ENVIRONMENT "AIM_TEST_SH=${AIM_TEST_ZSH} --emulate sh")
  endif()
  # the three runs share one scratch name per process, but not the build tree: run them one at a time
  set_tests_properties(c_vendor_hosted_aim PROPERTIES RESOURCE_LOCK vendor_hosted_aim_scratch)
  if(AIM_TEST_BASH)
    set_tests_properties(c_vendor_hosted_aim_bash_posix PROPERTIES RESOURCE_LOCK vendor_hosted_aim_scratch)
  endif()
  if(AIM_TEST_ZSH)
    set_tests_properties(c_vendor_hosted_aim_zsh_sh PROPERTIES RESOURCE_LOCK vendor_hosted_aim_scratch)
  endif()
endif()
# IEEE floating point: the header refuses a fast-math model, and the sources switch contraction off. The compile-fail
# tests need the compiler to succeed on the control and to fail, with the diagnostic, under each flag.
if(MSVC)
  set(_aim_fast_math_test_flags "/fp:fast")
else()
  set(_aim_fast_math_test_flags "-ffast-math|-ffinite-math-only")
endif()
# icx builds say /fp:precise (Windows) or -fp-model=precise (Linux) for every compile, and the tests of the guard refuse its
# default model as well: the base flags are what a build passes, the extra case compiles without them
set(_aim_guard_base_flags "")
if(CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
  # under -fp-model=precise icx keeps its precise model against -ffinite-math-only (measured: it defines no macro for it), and
  # a later -ffast-math or -fp-model=fast=2 overrides the model, as /fp:fast and /fp:fast=2 do on Windows
  if(MSVC)
    set(_aim_guard_base_flags "/fp:precise")
    set(_aim_fast_math_test_flags "/fp:fast|/fp:fast=2")
  else()
    set(_aim_guard_base_flags "-fp-model=precise")
    set(_aim_fast_math_test_flags "-ffast-math|-fp-model=fast=2")
  endif()
endif()
foreach(_variant modular hosted)
  if(_variant STREQUAL "modular")
    set(_aim_guard_name c_fast_math_refused)
    set(_aim_table_name c_fp_model_table)
    set(_aim_guard_include "${CMAKE_CURRENT_SOURCE_DIR}/include")
  else()
    set(_aim_guard_name c_fast_math_refused_hosted)
    set(_aim_table_name c_fp_model_table_hosted)
    set(_aim_guard_include "${AIM_HOSTED_DIR}")
  endif()
  # the macros of every compiler and mode that was measured (MSVC, clang-cl, icx, gcc, clang), against the guard
  add_test(NAME ${_aim_table_name}
           COMMAND "${CMAKE_COMMAND}" "-DAIM_CC=${CMAKE_C_COMPILER}" "-DAIM_CC_ARG1=${CMAKE_C_COMPILER_ARG1}"
                   "-DAIM_MSVC=${MSVC}" "-DAIM_INCLUDE_DIR=${_aim_guard_include}"
                   "-DAIM_SOURCE=${CMAKE_CURRENT_SOURCE_DIR}/tests/test_fast_math_guard.c"
                   "-DAIM_TABLE=${CMAKE_CURRENT_SOURCE_DIR}/tests/data/fp_model_table.txt"
                   "-DAIM_WORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/fp_model_table_${_variant}"
                   -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_fp_model_table.cmake")
  add_test(NAME ${_aim_guard_name}
           COMMAND "${CMAKE_COMMAND}" "-DAIM_CC=${CMAKE_C_COMPILER}" "-DAIM_CC_ARG1=${CMAKE_C_COMPILER_ARG1}"
                   "-DAIM_MSVC=${MSVC}" "-DAIM_INCLUDE_DIR=${_aim_guard_include}"
                   "-DAIM_SOURCE=${CMAKE_CURRENT_SOURCE_DIR}/tests/test_fast_math_guard.c"
                   "-DAIM_FLAGS=${_aim_fast_math_test_flags}" "-DAIM_BASE_FLAGS=${_aim_guard_base_flags}"
                   "-DAIM_WORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/fast_math_guard_${_variant}"
                   -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_expect_compile_fail.cmake")
endforeach()
if(NOT MSVC)
  # worst case for a host: gnu17 (contraction across statements by default on gcc) and -march=native, no -ffp-contract=off
  include(CheckCCompilerFlag)
  check_c_compiler_flag(-march=native _aim_has_march_native)
  add_executable(test_contract_probe_c tests/test_contract_probe.c)
  target_include_directories(test_contract_probe_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src" "${CMAKE_CURRENT_SOURCE_DIR}/include")
  set_target_properties(test_contract_probe_c PROPERTIES C_EXTENSIONS ON)
  target_compile_options(test_contract_probe_c PRIVATE -O2 -Wall -Wextra -Werror)
  if(_aim_has_march_native)
    target_compile_options(test_contract_probe_c PRIVATE -march=native)
  endif()
  target_link_libraries(test_contract_probe_c PRIVATE m)
  add_test(NAME c_fp_contract_off COMMAND test_contract_probe_c)
endif()
if(AIM_HEADER_CXX_CMD)
  if(MSVC)
    set(_aim_cxx_hosted_inc "/I${AIM_HOSTED_DIR}")
  else()
    set(_aim_cxx_hosted_inc "-I${AIM_HOSTED_DIR}")
  endif()
  add_test(NAME c_version_cxx17 COMMAND ${AIM_HEADER_CXX_CMD} "${_aim_cxx_inc}"
           "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_version_cxx17.h")
  add_test(NAME c_version_cxx17_hosted COMMAND ${AIM_HEADER_CXX_CMD} "${_aim_cxx_hosted_inc}"
           "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_version_cxx17.h")
endif()

# A patch release 0.0.2.n has a tweak n and a version string of four parts. The real header of a release has tweak 0, so
# copies of it with the tweak set are compiled against tests/test_version_tweak.c (the macros that only a tweak reaches), and
# a script finds any source that formats the version itself, which drops the tweak: the library, the CLI and the manual
# generator print AIM_VERSION_STRING through aim_version_string() and nothing else.
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/aim/export.h" _aim_export_text)
foreach(_tweak 1 12)
  string(REGEX REPLACE "#define AIM_VERSION_TWEAK [0-9]+\n" "#define AIM_VERSION_TWEAK ${_tweak}\n" _aim_export_tweaked "${_aim_export_text}")
  if(NOT _aim_export_tweaked MATCHES "#define AIM_VERSION_TWEAK ${_tweak}\n")
    message(FATAL_ERROR "include/aim/export.h must define AIM_VERSION_TWEAK as an integer on a line of its own (tests/test_version_tweak.c)")
  endif()
  set(_aim_tweak_dir "${CMAKE_CURRENT_BINARY_DIR}/version_tweak_${_tweak}")
  file(WRITE "${_aim_tweak_dir}/aim/export.h" "${_aim_export_tweaked}")
  math(EXPR _aim_tweak_number
       "${_aim_header_MAJOR} * 1000000 + ${_aim_header_MINOR} * 10000 + ${_aim_header_PATCH} * 100 + ${_tweak}")
  add_executable(test_version_tweak_${_tweak}_c tests/test_version_tweak.c)
  # the tweaked copy of export.h first; the headers it includes (aim/constants.h) come from the tree
  target_include_directories(test_version_tweak_${_tweak}_c PRIVATE "${_aim_tweak_dir}" "${CMAKE_CURRENT_SOURCE_DIR}/include")
  target_compile_definitions(test_version_tweak_${_tweak}_c PRIVATE EXPECT_TWEAK=${_tweak}
    EXPECT_NUMBER=${_aim_tweak_number}
    "EXPECT_STRING=\"${_aim_header_MAJOR}.${_aim_header_MINOR}.${_aim_header_PATCH}.${_tweak}\"")
  aim_apply_c_flags(test_version_tweak_${_tweak}_c FALSE)
  add_test(NAME c_version_tweak_${_tweak} COMMAND test_version_tweak_${_tweak}_c)
endforeach()
add_test(NAME c_version_sites
         COMMAND "${CMAKE_COMMAND}" "-DSRC_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_check_version_sites.cmake")

# The strict ISO C17 configuration (CONVENTIONS.md Section 1.6). In an AIM_ISO_ONLY tree the test below, built against
# the library without the system layer, is registered as c_iso_only (and c_iso_only_hosted). In any other tree two cases
# configure a second tree with AIM_ISO_ONLY=ON in the build directory and build the library, the hosted copy and the
# smoke set there (c_iso_only_build: a POSIX header, a call outside its guard or a warning fails it), then run the smoke
# set (c_iso_only_smoke). Slow, because the library and the hosted copy are compiled again; CI runs both through
# tools/run_forge_checks.sh.
if(AIM_ISO_ONLY)
  aim_add_c_test_pair(c_iso_only iso_only)
  foreach(_iso_test test_iso_only_c test_iso_only_hosted_c)
    target_compile_definitions(${_iso_test} PRIVATE AIM_ISO_ONLY_BUILD=1)
  endforeach()
elseif(UNIX)
  set(AIM_ISO_ONLY_TREE "${CMAKE_CURRENT_BINARY_DIR}/iso_only_tree")
  set(AIM_ISO_ONLY_TARGETS test_version_c test_version_hosted_c test_linalg_c test_basis_c test_basis_hosted_c
      test_auto_scf_c test_density_jet_c test_density_jet_hosted_c test_iso_only_c test_iso_only_hosted_c)
  set(AIM_ISO_ONLY_TESTS "^(c_version|c_version_hosted|c_linalg|c_basis|c_basis_hosted|c_auto_scf|c_density_jet|c_density_jet_hosted|c_iso_only|c_iso_only_hosted)$")
  set(_iso_only_args "-DSRC=${CMAKE_CURRENT_SOURCE_DIR}" "-DBIN=${AIM_ISO_ONLY_TREE}" "-DCC=${CMAKE_C_COMPILER}"
      "-DGENERATOR=${CMAKE_GENERATOR}" "-DCTEST=${CMAKE_CTEST_COMMAND}" "-DJOBS=${AIM_TEST_THREAD_COUNT}"
      "-DINT_MODEL=${AIM_INT_MODEL}" "-DBUILD_TYPE=${CMAKE_BUILD_TYPE}" "-DC_FLAGS=${CMAKE_C_FLAGS}")
  add_test(NAME c_iso_only_build
           COMMAND "${CMAKE_COMMAND}" -DMODE=build ${_iso_only_args} "-DTARGETS=${AIM_ISO_ONLY_TARGETS}"
                   -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_iso_only_run.cmake")
  add_test(NAME c_iso_only_smoke
           COMMAND "${CMAKE_COMMAND}" -DMODE=smoke ${_iso_only_args} "-DTESTS=${AIM_ISO_ONLY_TESTS}"
                   -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_iso_only_run.cmake")
  set_tests_properties(c_iso_only_build PROPERTIES FIXTURES_SETUP aim_iso_only RESOURCE_LOCK aim_iso_only_tree)
  set_tests_properties(c_iso_only_smoke PROPERTIES FIXTURES_REQUIRED aim_iso_only RESOURCE_LOCK aim_iso_only_tree)
endif()

# The array storage of the aim.result.v1 envelope: the schema and the specification both say <name>.aimh5 and /aim/arrays
add_executable(test_result_schema_c tests/test_result_schema.c)
target_compile_definitions(test_result_schema_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_result_schema_c FALSE)
add_test(NAME c_result_schema COMMAND test_result_schema_c)

# 21. Basin integrals of the explicit ray entries against exact and independently computed references, and listed
#     points that are no maximum: models that reported converged while wrong. One test per case.
aim_add_c_test_pair(c_basin_exact basin_exact CASES
  no_maximum attractor_wrapper_count planar_pair_1 planar_pair_0.015625 planar_pair_8 planar_pitchfork_0.001
  unequal_pair_2 unequal_pair_0.12 unequal_pair_0.044 unequal_pair_0.012
  pitchfork_2.5e-4_x3.5_tilted pitchfork_3e-5 pitchfork_3e-6 pitchfork_3e-6_x10)

# 22. A worker of a batch evaluator that cannot allocate its scratch is reported (AIM_ERR_NOMEM), on every backend. The
#     test replaces the context's scratch allocator, an internal function, so it links the static library and has no
#     hosted twin.
add_executable(test_batch_alloc_c tests/test_batch_alloc.c)
target_link_libraries(test_batch_alloc_c PRIVATE aim_static)
target_include_directories(test_batch_alloc_c PRIVATE src)
aim_apply_c_flags(test_batch_alloc_c FALSE)
add_test(NAME c_batch_alloc COMMAND test_batch_alloc_c)

# 23. The workers of the OS-thread backend: a context starts them once and every loop reuses them; a loop nested in a
#     loop of the same context runs on the calling thread, and a loop from a second host thread on threads of its own.
#     The test calls the internal aim_parallel_for, so it links the static library and has no hosted twin.
add_executable(test_basin_flow_source_c tests/test_basin_flow_source.c)
target_link_libraries(test_basin_flow_source_c PRIVATE aim_static)
target_include_directories(test_basin_flow_source_c PRIVATE src)
target_compile_definitions(test_basin_flow_source_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_basin_flow_source_c FALSE)
add_test(NAME c_basin_flow_source COMMAND test_basin_flow_source_c)
add_test(NAME c_basin_flow_cancellation COMMAND test_basin_flow_source_c cancellation)
add_test(NAME c_basin_population_tolerance COMMAND test_basin_flow_source_c population_tolerance)
aim_add_c_test_pair(c_basin_flow_bounded_source basin_flow_bounded_source)

# The strict azimuthal cell comparison retains a fine child-sum estimate, separates its error components, and unions
# hard statuses from every sampled level. This source-only arithmetic regression uses the same internal helper.
add_executable(test_basin_pcell_fine_c tests/test_basin_pcell_fine.c)
target_link_libraries(test_basin_pcell_fine_c PRIVATE aim_static)
target_include_directories(test_basin_pcell_fine_c PRIVATE src)
aim_apply_c_flags(test_basin_pcell_fine_c FALSE)
add_test(NAME c_basin_pcell_fine COMMAND test_basin_pcell_fine_c)

if(AIM_HDF5_FOUND)
  add_executable(test_scene_saved_cps_c tests/test_scene_saved_cps.c)
  target_link_libraries(test_scene_saved_cps_c PRIVATE aim_static)
  target_include_directories(test_scene_saved_cps_c PRIVATE src)
  target_compile_definitions(test_scene_saved_cps_c PRIVATE
    AIM_HAVE_HDF5=1 AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
  add_dependencies(test_scene_saved_cps_c aim_cli)
  aim_apply_c_flags(test_scene_saved_cps_c FALSE)
  add_test(NAME c_scene_saved_cps COMMAND test_scene_saved_cps_c)
  set_tests_properties(c_scene_saved_cps PROPERTIES RESOURCE_LOCK h5_scene_saved_cps_scratch)

  add_executable(test_h5_topology_count_c tests/test_h5_topology_count.c)
  target_link_libraries(test_h5_topology_count_c PRIVATE aim_static)
  target_include_directories(test_h5_topology_count_c PRIVATE src)
  target_compile_definitions(test_h5_topology_count_c PRIVATE AIM_HAVE_HDF5=1)
  aim_apply_c_flags(test_h5_topology_count_c FALSE)
  add_test(NAME c_h5_topology_count COMMAND test_h5_topology_count_c)
  set_tests_properties(c_h5_topology_count PROPERTIES RESOURCE_LOCK h5_topology_count_scratch)

  add_executable(test_h5_hermite_jet2_c tests/test_h5_hermite_jet2.c)
  target_link_libraries(test_h5_hermite_jet2_c PRIVATE aim_static)
  target_include_directories(test_h5_hermite_jet2_c PRIVATE src)
  target_compile_definitions(test_h5_hermite_jet2_c PRIVATE AIM_HAVE_HDF5=1
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  aim_apply_c_flags(test_h5_hermite_jet2_c FALSE)
  add_test(NAME c_h5_hermite_jet2 COMMAND test_h5_hermite_jet2_c)
endif()

add_executable(test_basin_guide_c tests/test_basin_guide.c)
target_link_libraries(test_basin_guide_c PRIVATE aim_static)
target_include_directories(test_basin_guide_c PRIVATE src)
target_compile_definitions(test_basin_guide_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_basin_guide_c FALSE)
add_test(NAME c_basin_guide COMMAND test_basin_guide_c)
add_executable(test_pool_c tests/test_pool.c)
target_link_libraries(test_pool_c PRIVATE aim_static)
target_include_directories(test_pool_c PRIVATE src)
aim_apply_c_flags(test_pool_c FALSE)
add_test(NAME c_pool COMMAND test_pool_c)

aim_add_c_test_pair(c_h5_graph_refine h5_graph_refine)
aim_add_c_test_pair(c_selector_fields selector_fields)
aim_add_c_test_pair(c_diagnostic_current diagnostic_current)
if(AIM_HDF5_FOUND)
  target_compile_definitions(test_diagnostic_current_c PRIVATE AIM_HAVE_HDF5=1)
  target_compile_definitions(test_diagnostic_current_hosted_c PRIVATE AIM_HAVE_HDF5=1)
endif()
aim_add_c_test_pair(c_gasscf_xyz_ints gasscf_xyz_ints)
add_executable(test_gasscf_kr_c tests/test_gasscf_kr.c)
target_link_libraries(test_gasscf_kr_c PRIVATE aim_static)
target_include_directories(test_gasscf_kr_c PRIVATE src)
aim_apply_c_flags(test_gasscf_kr_c FALSE)
add_test(NAME c_gasscf_kr COMMAND test_gasscf_kr_c)
# a CAS above the old cap of 4096 determinants (4900: the CI solvers on model Hamiltonians, and the joint solver on the complete valence
# space of methane, CAS(8,8)) and the refusal above the cap of 8192
add_executable(test_gasscf_many_dets_c tests/test_gasscf_many_dets.c)
target_link_libraries(test_gasscf_many_dets_c PRIVATE aim_static)
target_include_directories(test_gasscf_many_dets_c PRIVATE src)
aim_apply_c_flags(test_gasscf_many_dets_c FALSE)
add_test(NAME c_gasscf_many_dets_ci COMMAND test_gasscf_many_dets_c ci)
add_test(NAME c_gasscf_many_dets_methane COMMAND test_gasscf_many_dets_c methane)
set_tests_properties(c_gasscf_many_dets_methane PROPERTIES TIMEOUT 21600)
aim_add_c_test_pair(c_kr_gasscf_public kr_gasscf_public)
add_executable(test_kr_gasscf_pair_reference_c tests/test_kr_gasscf_pair_reference.c)
target_include_directories(test_kr_gasscf_pair_reference_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_kr_gasscf_pair_reference_c PRIVATE aim_static)
aim_apply_c_flags(test_kr_gasscf_pair_reference_c FALSE)
add_test(NAME c_kr_gasscf_pair_reference COMMAND test_kr_gasscf_pair_reference_c)
set_tests_properties(c_kr_gasscf_pair_reference PROPERTIES TIMEOUT 180)
aim_add_c_test_pair(c_response_si response_si)
aim_add_c_test_pair(c_fci_stark fci_stark LOCK fci_pair_archive_scratch)
add_test(NAME c_fci_pair_archive COMMAND test_fci_stark_c --pair-archive)
add_test(NAME c_fci_pair_archive_hosted COMMAND test_fci_stark_hosted_c --pair-archive)
set_tests_properties(c_fci_pair_archive c_fci_pair_archive_hosted PROPERTIES RESOURCE_LOCK fci_pair_archive_scratch)
add_executable(test_eto_mixed_jet_c tests/test_eto_mixed_jet.c)
target_link_libraries(test_eto_mixed_jet_c PRIVATE aim_static)
target_include_directories(test_eto_mixed_jet_c PRIVATE src)
aim_apply_c_flags(test_eto_mixed_jet_c FALSE)
add_test(NAME c_eto_mixed_jet COMMAND test_eto_mixed_jet_c)
set_tests_properties(c_eto_mixed_jet PROPERTIES TIMEOUT 60)
add_test(NAME c_fci_eto_jets COMMAND test_fci_stark_c --eto-jets)
add_test(NAME c_fci_eto_jets_hosted COMMAND test_fci_stark_hosted_c --eto-jets)
add_test(NAME c_fci_eto_jets_cli COMMAND aim_cli fci h2+ --eto-jets --rel)
set_tests_properties(c_fci_eto_jets_cli PROPERTIES PASS_REGULAR_EXPRESSION
  "ETO_ANALYTIC_JETS isotope=h2[+] model=clamped_one_electron.*d2alpha_par_dR2_au_bohr2=.*vibration_average=not_evaluated")
add_test(NAME c_fci_eto_jets_reject_cm COMMAND aim_cli fci hd+ --eto-jets --cm)
set_tests_properties(c_fci_eto_jets_reject_cm PROPERTIES WILL_FAIL TRUE)
add_executable(test_eto_kramers_jet_c tests/test_eto_kramers_jet.c)
target_link_libraries(test_eto_kramers_jet_c PRIVATE aim_static)
target_include_directories(test_eto_kramers_jet_c PRIVATE src)
aim_apply_c_flags(test_eto_kramers_jet_c FALSE)
add_test(NAME c_eto_kramers_jet COMMAND test_eto_kramers_jet_c)
set_tests_properties(c_eto_kramers_jet PROPERTIES TIMEOUT 60)
add_executable(test_eto_kramers_pencil_jet_c tests/test_eto_kramers_pencil_jet.c)
target_link_libraries(test_eto_kramers_pencil_jet_c PRIVATE aim_static)
target_include_directories(test_eto_kramers_pencil_jet_c PRIVATE src)
aim_apply_c_flags(test_eto_kramers_pencil_jet_c FALSE)
add_test(NAME c_eto_kramers_pencil_jet COMMAND test_eto_kramers_pencil_jet_c)
set_tests_properties(c_eto_kramers_pencil_jet PROPERTIES TIMEOUT 60)
add_executable(test_eto_biot_savart_jet_c tests/test_eto_biot_savart_jet.c)
target_link_libraries(test_eto_biot_savart_jet_c PRIVATE aim_static)
target_include_directories(test_eto_biot_savart_jet_c PRIVATE src)
aim_apply_c_flags(test_eto_biot_savart_jet_c FALSE)
add_test(NAME c_eto_biot_savart_jet COMMAND test_eto_biot_savart_jet_c)
set_tests_properties(c_eto_biot_savart_jet PROPERTIES TIMEOUT 60)
add_executable(test_eto_current_jet_c tests/test_eto_current_jet.c)
target_link_libraries(test_eto_current_jet_c PRIVATE aim_static)
target_include_directories(test_eto_current_jet_c PRIVATE src)
aim_apply_c_flags(test_eto_current_jet_c FALSE)
add_test(NAME c_eto_current_jet COMMAND test_eto_current_jet_c)
set_tests_properties(c_eto_current_jet PROPERTIES TIMEOUT 60)
add_executable(test_eto_magnetic_integrand_jet_c tests/test_eto_magnetic_integrand_jet.c)
target_link_libraries(test_eto_magnetic_integrand_jet_c PRIVATE aim_static)
target_include_directories(test_eto_magnetic_integrand_jet_c PRIVATE src)
aim_apply_c_flags(test_eto_magnetic_integrand_jet_c FALSE)
add_test(NAME c_eto_magnetic_integrand_jet COMMAND test_eto_magnetic_integrand_jet_c)
set_tests_properties(c_eto_magnetic_integrand_jet PROPERTIES TIMEOUT 60)
add_test(NAME c_fci_joint_shielding COMMAND test_fci_stark_c --require-joint-shielding)
add_test(NAME c_fci_joint_shielding_hosted COMMAND test_fci_stark_hosted_c --require-joint-shielding)

add_executable(test_gasscf_multiroot_c tests/test_gasscf_multiroot.c)
target_link_libraries(test_gasscf_multiroot_c PRIVATE aim_static)
target_include_directories(test_gasscf_multiroot_c PRIVATE src)
aim_apply_c_flags(test_gasscf_multiroot_c FALSE)
add_test(NAME c_gasscf_multiroot COMMAND test_gasscf_multiroot_c)

add_executable(test_gasscf_export_c tests/test_gasscf_export.c)
target_link_libraries(test_gasscf_export_c PRIVATE aim_static)
target_include_directories(test_gasscf_export_c PRIVATE src)
aim_apply_c_flags(test_gasscf_export_c FALSE)
add_test(NAME c_gasscf_export COMMAND test_gasscf_export_c)

add_executable(test_gasscf_electric_c tests/test_gasscf_electric.c)
target_link_libraries(test_gasscf_electric_c PRIVATE aim_static)
target_include_directories(test_gasscf_electric_c PRIVATE src)
aim_apply_c_flags(test_gasscf_electric_c FALSE)
add_test(NAME c_gasscf_electric COMMAND test_gasscf_electric_c)

add_executable(test_gasscf_magnetic_c tests/test_gasscf_magnetic.c)
target_link_libraries(test_gasscf_magnetic_c PRIVATE aim_static)
target_include_directories(test_gasscf_magnetic_c PRIVATE src)
aim_apply_c_flags(test_gasscf_magnetic_c FALSE)
add_test(NAME c_gasscf_magnetic COMMAND test_gasscf_magnetic_c)

# the generator of the offline reference input of the numpy harness of CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF (not a test): the harness lives outside the tree
add_executable(mag_family_dump EXCLUDE_FROM_ALL tests/mag_family_dump.c)
target_link_libraries(mag_family_dump PRIVATE aim_static)
target_include_directories(mag_family_dump PRIVATE src tests)
aim_apply_c_flags(mag_family_dump FALSE)

add_executable(test_gasscf_magnetic_ref_c tests/test_gasscf_magnetic_ref.c)
target_link_libraries(test_gasscf_magnetic_ref_c PRIVATE aim_static)
target_include_directories(test_gasscf_magnetic_ref_c PRIVATE src tests)
aim_apply_c_flags(test_gasscf_magnetic_ref_c FALSE)
add_test(NAME c_gasscf_magnetic_ref COMMAND test_gasscf_magnetic_ref_c)

add_executable(test_gasscf_magnetic_io_c tests/test_gasscf_magnetic_io.c)
target_link_libraries(test_gasscf_magnetic_io_c PRIVATE aim_static)
target_include_directories(test_gasscf_magnetic_io_c PRIVATE src tests)
target_compile_definitions(test_gasscf_magnetic_io_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_gasscf_magnetic_io_c aim_cli)
aim_apply_c_flags(test_gasscf_magnetic_io_c FALSE)
add_test(NAME c_gasscf_magnetic_io COMMAND test_gasscf_magnetic_io_c)

add_executable(test_gasscf_magnetic_origin_c tests/test_gasscf_magnetic_origin.c)
target_link_libraries(test_gasscf_magnetic_origin_c PRIVATE aim_static)
target_include_directories(test_gasscf_magnetic_origin_c PRIVATE src tests)
aim_apply_c_flags(test_gasscf_magnetic_origin_c FALSE)
add_test(NAME c_gasscf_magnetic_origin COMMAND test_gasscf_magnetic_origin_c)
set_tests_properties(c_gasscf_magnetic_origin PROPERTIES LABELS "quick")

add_executable(test_gasscf_ci_manifold_c tests/test_gasscf_ci_manifold.c)
target_link_libraries(test_gasscf_ci_manifold_c PRIVATE aim_static)
target_include_directories(test_gasscf_ci_manifold_c PRIVATE src)
aim_apply_c_flags(test_gasscf_ci_manifold_c FALSE)
add_test(NAME c_gasscf_ci_manifold COMMAND test_gasscf_ci_manifold_c)

# Some OpenMP-built OpenBLAS providers ignore the ordinary BLAS environment
# count. H2+, FCI, parameter, and 4c pair checks use AIM workers; response,
# V_xc, and symmetry-pair batches use outer OpenMP workers. Keep BLAS serial.
if(AIM_LINALG_PROVIDER MATCHES "OpenBLAS")
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_LIBRARIES "${AIM_LINALG_LIBS}")
  set(_aim_test_openblas_suffixes plain)
  if(_aim_blas_suffix AND NOT _aim_blas_suffix STREQUAL "_")
    list(APPEND _aim_test_openblas_suffixes "${_aim_blas_suffix}")
    string(REGEX REPLACE "^_" "" _aim_test_openblas_c_suffix "${_aim_blas_suffix}")
    if(NOT "${_aim_test_openblas_c_suffix}" STREQUAL "${_aim_blas_suffix}")
      list(APPEND _aim_test_openblas_suffixes "${_aim_test_openblas_c_suffix}")
    endif()
  endif()
  foreach(_suffix IN LISTS _aim_test_openblas_suffixes)
    if(_suffix STREQUAL "plain")
      set(_suffix "")
    endif()
    unset(AIM_TEST_OPENBLAS_THREAD_CONTROL CACHE)
    check_c_source_compiles("extern void openblas_set_num_threads${_suffix}(int);
      extern int openblas_get_num_threads${_suffix}(void);
      int main(void) { openblas_set_num_threads${_suffix}(1); return openblas_get_num_threads${_suffix}() != 1; }"
      AIM_TEST_OPENBLAS_THREAD_CONTROL)
    if(AIM_TEST_OPENBLAS_THREAD_CONTROL)
      set(_aim_test_openblas_set_threads "openblas_set_num_threads${_suffix}")
      set(_aim_test_openblas_get_threads "openblas_get_num_threads${_suffix}")
      foreach(tgt test_h2p_lchem_c test_h2p_lchem_hosted_c test_fci_stark_c test_fci_stark_hosted_c
                  test_params_c test_params_hosted_c test_response_si_c test_response_si_hosted_c
                  test_vxc_pair_c test_vxc_pair_hosted_c)
        target_link_libraries(${tgt} PRIVATE ${AIM_LINALG_LIBS})
        target_compile_definitions(${tgt} PRIVATE
          AIM_TEST_OPENBLAS_SET_THREADS=openblas_set_num_threads${_suffix}
          AIM_TEST_OPENBLAS_GET_THREADS=openblas_get_num_threads${_suffix})
      endforeach()
      break()
    endif()
  endforeach()
  cmake_pop_check_state()
endif()

add_executable(test_ion_nr_fundamental_c tests/test_ion_nr_fundamental.c)
target_include_directories(test_ion_nr_fundamental_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(test_ion_nr_fundamental_c PRIVATE aim_static)
aim_apply_c_flags(test_ion_nr_fundamental_c FALSE)
add_test(NAME c_ion_nr_fundamental COMMAND test_ion_nr_fundamental_c)
add_executable(test_maxwell_green_identity_c tests/test_maxwell_green_identity.c)
target_include_directories(test_maxwell_green_identity_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(test_maxwell_green_identity_c PRIVATE aim_static)
aim_apply_c_flags(test_maxwell_green_identity_c FALSE)
add_test(NAME c_maxwell_green_identity COMMAND test_maxwell_green_identity_c)
add_executable(test_hehp_tail_diagnostic_c tests/test_hehp_tail_diagnostic.c)
target_include_directories(test_hehp_tail_diagnostic_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(test_hehp_tail_diagnostic_c PRIVATE aim_static)
aim_apply_c_flags(test_hehp_tail_diagnostic_c FALSE)
add_test(NAME c_hehp_tail_diagnostic COMMAND test_hehp_tail_diagnostic_c)
add_executable(test_regional_green_h2p_c tests/test_regional_green_h2p.c)
target_include_directories(test_regional_green_h2p_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(test_regional_green_h2p_c PRIVATE aim_static)
aim_apply_c_flags(test_regional_green_h2p_c FALSE)
add_test(NAME c_regional_green_h2p COMMAND test_regional_green_h2p_c)
add_executable(test_scalar_tail_enclosure_c tests/test_scalar_tail_enclosure.c)
target_include_directories(test_scalar_tail_enclosure_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(test_scalar_tail_enclosure_c PRIVATE aim_static)
aim_apply_c_flags(test_scalar_tail_enclosure_c FALSE)
add_test(NAME c_scalar_tail_enclosure COMMAND test_scalar_tail_enclosure_c)
add_executable(test_flow_scalar_field_volume_c tests/test_flow_scalar_field_volume.c)
target_include_directories(test_flow_scalar_field_volume_c PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(test_flow_scalar_field_volume_c PRIVATE aim_static)
aim_apply_c_flags(test_flow_scalar_field_volume_c FALSE)
add_test(NAME c_flow_scalar_field_volume COMMAND test_flow_scalar_field_volume_c)
set_tests_properties(c_fci_joint_shielding c_fci_joint_shielding_hosted PROPERTIES LABELS release)
aim_add_c_test_pair(c_fci_dirac fci_dirac)
# Clamped one-electron Dirac FCI (no quantum nuclei): the J^0 corner of the theory with every operator term on.
aim_add_c_test_pair(c_fci_dirac_clamped fci_dirac_clamped)
# One-electron nonrelativistic FCI in a uniform magnetic field with London orbitals (CONVENTIONS.md 4.15).
aim_add_c_test_pair(c_fci_london fci_london)
# Tensor-product NEO-FCI of one electron and up to four distinguishable quantum protons (matrix-free Davidson).
aim_add_c_test_pair(c_fci_neo_nq fci_neo_nq)
aim_add_c_test_pair(c_fci_neo_4c_h4 fci_neo_4c_h4 CASES td field breit)
aim_add_c_test_pair(c_fci_dirac_shielding fci_dirac_shielding)
aim_add_c_test_pair(c_ion_precision ion_precision)
# The table of physical constants (CODATA 2022), its copy in CONVENTIONS.md, the scan for second copies, and the speed of
# light that a state declares
aim_add_c_test_pair(c_constants constants LOCK constants_scratch)
# the modular twin also runs the command-line notice for a relativistic file without a declared speed of light
target_compile_definitions(test_constants_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_constants_c aim_cli)

# MIT-friendly linter, clang-tidy, & Emacs etags / GNU GLOBAL integration
# C17 has no directory iterator. Both tools use the same source inventory as
# CMake and work on Windows as well as on the POSIX hosts.
set(_aim_tool_patterns "")
foreach(_dir include src tests examples manual tools)
  list(APPEND _aim_tool_patterns "${CMAKE_CURRENT_SOURCE_DIR}/${_dir}/*.c"
                                 "${CMAKE_CURRENT_SOURCE_DIR}/${_dir}/*.h")
endforeach()
file(GLOB_RECURSE _aim_tool_files CONFIGURE_DEPENDS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}" ${_aim_tool_patterns})
set(_aim_tool_header "static const char *const aim_tool_files[] = {\n")
foreach(_file IN LISTS _aim_tool_files)
  string(APPEND _aim_tool_header "    \"${_file}\",\n")
endforeach()
string(APPEND _aim_tool_header "};\n")
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/tool-includes/aim_tool_files.h" CONTENT "${_aim_tool_header}")
add_executable(aim_lint tools/aim_lint.c)
target_include_directories(aim_lint PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/tool-includes")
aim_apply_c_flags(aim_lint FALSE)
add_test(NAME c_lint COMMAND aim_lint "${CMAKE_CURRENT_SOURCE_DIR}")

add_executable(aim_etags tools/aim_etags.c)
target_include_directories(aim_etags PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/tool-includes")
aim_apply_c_flags(aim_etags FALSE)
add_test(NAME c_etags COMMAND "${CMAKE_COMMAND}"
  "-DGEN=$<TARGET_FILE:aim_etags>"
  "-DSRC=${CMAKE_CURRENT_SOURCE_DIR}"
  "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/test.TAGS"
  -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_etags_test.cmake")
add_custom_target(aim_tags
  COMMAND "$<TARGET_FILE:aim_etags>" "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/TAGS"
  DEPENDS aim_etags
  COMMENT "Generating Emacs TAGS index (MIT pure-C17 aim_etags)"
  VERBATIM)

# The data of the molecule menu of docs/playground.html (tools/build_molecule_menu.sh); built on request.
add_executable(aim_molecule_menu EXCLUDE_FROM_ALL tools/aim_molecule_menu.c)
target_link_libraries(aim_molecule_menu PRIVATE aim_static)
aim_apply_c_flags(aim_molecule_menu FALSE)

find_program(AIM_CLANG_TIDY clang-tidy)
if(AIM_CLANG_TIDY)
  add_custom_target(aim_clang_tidy
    COMMAND "${AIM_CLANG_TIDY}" -p "${CMAKE_CURRENT_BINARY_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/src/aim_response_si.c" "${CMAKE_CURRENT_SOURCE_DIR}/src/aim_selector_eval.c"
    COMMENT "Running clang-tidy static analysis on core AIM sources"
    VERBATIM)
endif()

option(AIM_ENABLE_GTAGS "Maintain GNU GLOBAL indexes with the Universal Ctags parser when available" ON)
if(AIM_ENABLE_GTAGS)
  find_program(AIM_GTAGS gtags)
  find_program(AIM_CTAGS NAMES u-ctags universal-ctags ctags)
  find_program(AIM_GTAGS_SH_EXECUTABLE sh)
  set(AIM_UNIVERSAL_CTAGS "")
  if(AIM_CTAGS)
    execute_process(COMMAND "${AIM_CTAGS}" --version
      RESULT_VARIABLE _aim_ctags_result
      OUTPUT_VARIABLE _aim_ctags_version
      ERROR_VARIABLE _aim_ctags_error)
    if(_aim_ctags_result EQUAL 0 AND "${_aim_ctags_version}${_aim_ctags_error}" MATCHES "Universal Ctags")
      set(AIM_UNIVERSAL_CTAGS "${AIM_CTAGS}")
    endif()
  endif()
  if(AIM_GTAGS AND AIM_UNIVERSAL_CTAGS AND AIM_GTAGS_SH_EXECUTABLE)
    add_custom_target(aim_gtags ALL
      COMMAND "${AIM_GTAGS_SH_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/refresh_gtags.sh"
        "${CMAKE_CURRENT_SOURCE_DIR}" "${AIM_GTAGS}" "${CMAKE_CURRENT_BINARY_DIR}/gtags.files"
      COMMENT "Updating GNU GLOBAL indexes with Universal Ctags (GTAGSLABEL=new-ctags)"
      VERBATIM)
  else()
    message(STATUS "AIM GTAGS: disabled (requires GNU GLOBAL, Universal Ctags, and a POSIX shell)")
  endif()
endif()

if(AIM_HDF5_FOUND)
  add_executable(test_bie_sector_c tests/test_bie_sector.c)
  target_link_libraries(test_bie_sector_c PRIVATE aim_static)
  target_include_directories(test_bie_sector_c PRIVATE src)
  target_compile_definitions(test_bie_sector_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  aim_apply_c_flags(test_bie_sector_c FALSE)
  add_test(NAME c_bie_sector COMMAND test_bie_sector_c)
endif()

# Compile the platform-sensitive source and test set with the Windows compatibility macro `near` enabled. This is a
# syntax guard on every host; Windows compilers additionally see the real SDK headers in their normal target builds.
set(_aim_windows_macro_guard_sources
  src/aim_basin_flow.c src/aim_sym.c src/aim_h5_symmetry.c
  tests/test_cps.c tests/test_density_jet.c tests/test_mc_state_source.c tests/test_multipole_approx_density.c)
if(AIM_HDF5_FOUND)
  list(APPEND _aim_windows_macro_guard_sources tests/test_bie_sector.c)
endif()
add_library(aim_windows_macro_guard OBJECT EXCLUDE_FROM_ALL ${_aim_windows_macro_guard_sources})
target_include_directories(aim_windows_macro_guard PRIVATE include src)
target_compile_definitions(aim_windows_macro_guard PRIVATE near=
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}" AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(aim_windows_macro_guard FALSE)
add_test(NAME c_windows_macro_collision_guard
         COMMAND "${CMAKE_COMMAND}" --build "${CMAKE_BINARY_DIR}" --target aim_windows_macro_guard --parallel 1)
set_tests_properties(c_windows_macro_collision_guard PROPERTIES LABELS quick)

add_executable(test_sym_cli_c tests/test_sym_cli.c)
target_link_libraries(test_sym_cli_c PRIVATE aim)
target_compile_definitions(test_sym_cli_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
aim_apply_c_flags(test_sym_cli_c FALSE)
add_test(NAME c_sym_cli COMMAND test_sym_cli_c)
add_dependencies(test_sym_cli_c aim_cli)

add_executable(test_flow_wedge_c tests/test_flow_wedge.c)
target_link_libraries(test_flow_wedge_c PRIVATE aim_static)
target_include_directories(test_flow_wedge_c PRIVATE src)
target_compile_definitions(test_flow_wedge_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_flow_wedge_c FALSE)
add_test(NAME c_flow_wedge COMMAND test_flow_wedge_c)
aim_add_c_test_pair(c_flow_determinism flow_determinism LOCK flow_determinism_scratch)

# the run with the symmetry of the molecule against the run without it (sym.mode off), one case for each module that reuses
# the work of equivalent atoms; the public interface only, so every case has a hosted twin
aim_add_c_test_pair(c_sym_parity sym_parity CASES df zero_ode scene atoms electric magnetic)

add_executable(test_scene_gradflow_c tests/test_scene_gradflow.c)
target_link_libraries(test_scene_gradflow_c PRIVATE aim_static)
target_include_directories(test_scene_gradflow_c PRIVATE src)
aim_apply_c_flags(test_scene_gradflow_c FALSE)
add_test(NAME c_scene_gradflow COMMAND test_scene_gradflow_c)

add_executable(test_scene_gradflow_hosted_c tests/test_scene_gradflow_hosted.c)
target_link_libraries(test_scene_gradflow_hosted_c PRIVATE aim_hosted)
aim_apply_c_flags(test_scene_gradflow_hosted_c FALSE)
add_test(NAME c_scene_gradflow_hosted COMMAND test_scene_gradflow_hosted_c)
set_tests_properties(c_scene_gradflow c_scene_gradflow_hosted PROPERTIES RESOURCE_LOCK scene_gradflow_scratch)

aim_add_c_test_pair(c_scene_lone_pairs scene_lone_pairs)

add_executable(test_cli_modes_c tests/test_cli_modes.c)
target_link_libraries(test_cli_modes_c PRIVATE aim)
target_compile_definitions(test_cli_modes_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
aim_apply_c_flags(test_cli_modes_c FALSE)
add_test(NAME c_cli_modes COMMAND test_cli_modes_c)
add_dependencies(test_cli_modes_c aim_cli)

if(AIM_HDF5_FOUND)
  add_executable(test_mcp_run_c tests/test_mcp_run.c src/aim_cli_mcp_host.c)
  target_link_libraries(test_mcp_run_c PRIVATE aim)
  target_include_directories(test_mcp_run_c PRIVATE src)
  target_compile_definitions(test_mcp_run_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  aim_apply_c_flags(test_mcp_run_c FALSE)
  add_test(NAME c_mcp_run COMMAND test_mcp_run_c)
  add_dependencies(test_mcp_run_c aim_cli)
endif()

add_executable(test_mcp_state_c tests/test_mcp_state.c)
target_link_libraries(test_mcp_state_c PRIVATE aim)
target_compile_definitions(test_mcp_state_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
aim_apply_c_flags(test_mcp_state_c FALSE)
add_test(NAME c_mcp_state COMMAND test_mcp_state_c)
add_dependencies(test_mcp_state_c aim_cli)

# Symmetry item F: the critical-point search on orbit representatives (the points of the C1 search at 1.3/|G| of its work)
add_executable(test_cps_orbit_c tests/test_cps_orbit.c)
target_link_libraries(test_cps_orbit_c PRIVATE aim_static)
target_include_directories(test_cps_orbit_c PRIVATE src)
target_compile_definitions(test_cps_orbit_c PRIVATE AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_cps_orbit_c FALSE)
# Keep an essential quick subset in the ordinary gate.  The complete nonbenzene
# aggregate and the native 132-AO benzene preparation run as slow cases; benzene
# retains its full-group AUTO CP-orbit assertions without any C1 comparison.
add_test(NAME c_cps_orbit COMMAND test_cps_orbit_c --quick)
add_test(NAME c_cps_orbit_nonbenzene COMMAND test_cps_orbit_c --without-benzene)
set_tests_properties(c_cps_orbit_nonbenzene PROPERTIES TIMEOUT 900)
add_test(NAME c_cps_orbit_benzene COMMAND test_cps_orbit_c --benzene-only)
set_tests_properties(c_cps_orbit_benzene PROPERTIES TIMEOUT 900)

if(AIM_HDF5_FOUND) # counts the run's certificates and runs the driver, which are built with the HDF5 code
  add_executable(test_sym_4c_partner_c tests/test_sym_4c_partner.c)
  target_link_libraries(test_sym_4c_partner_c PRIVATE aim_static)
  target_include_directories(test_sym_4c_partner_c PRIVATE src)
  target_compile_definitions(test_sym_4c_partner_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  aim_apply_c_flags(test_sym_4c_partner_c FALSE)
  add_test(NAME c_sym_4c_partner COMMAND test_sym_4c_partner_c)
endif()

# The Hermite tables of the spin-dipole and paramagnetic spin-orbit integrals are read as they were generated
aim_add_c_test_pair(c_hyperfine_layout hyperfine_layout)

# Every AOM-derived output is labelled approximate in 0.0.2: the library and the file in both builds, the command line in the modular one
if(AIM_HDF5_FOUND)
  aim_add_c_test_pair(c_aom_status aom_status LOCK aom_status_scratch)
  target_compile_definitions(test_aom_status_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
  add_dependencies(test_aom_status_c aim_cli)
endif()

# Symmetry items H and D: the orbital-space representation of the point group, its certificate, and the AOM and the response from it
add_executable(test_sym_orbital_c tests/test_sym_orbital.c)
target_link_libraries(test_sym_orbital_c PRIVATE aim_static)
target_include_directories(test_sym_orbital_c PRIVATE src)
target_compile_definitions(test_sym_orbital_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_sym_orbital_c FALSE)
add_test(NAME c_sym_orbital COMMAND test_sym_orbital_c)

# The finite-group operation on spin-resolved GASSCF determinants is applied as block-preserving Givens and diagonal factors.
add_executable(test_sym_det_action_c tests/test_sym_det_action.c)
target_link_libraries(test_sym_det_action_c PRIVATE aim_static)
target_include_directories(test_sym_det_action_c PRIVATE src)
aim_apply_c_flags(test_sym_det_action_c FALSE)
add_test(NAME c_sym_det_action COMMAND test_sym_det_action_c)

add_executable(test_sym_axial_c tests/test_sym_axial.c)
target_link_libraries(test_sym_axial_c PRIVATE aim_static)
target_include_directories(test_sym_axial_c PRIVATE src)
aim_apply_c_flags(test_sym_axial_c FALSE)
add_test(NAME c_sym_axial COMMAND test_sym_axial_c)

# Symmetry item H, spinors: the double group and the representation of the point group on the Kramers spinors
add_executable(test_sym_spinor_c tests/test_sym_spinor.c)
target_link_libraries(test_sym_spinor_c PRIVATE aim_static)
target_include_directories(test_sym_spinor_c PRIVATE src tests)
target_compile_definitions(test_sym_spinor_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
aim_apply_c_flags(test_sym_spinor_c FALSE)
add_test(NAME c_sym_spinor COMMAND test_sym_spinor_c)

add_executable(test_atomic_angular_c tests/test_atomic_angular.c)
target_include_directories(test_atomic_angular_c PRIVATE src)
target_link_libraries(test_atomic_angular_c PRIVATE aim_static)
aim_apply_c_flags(test_atomic_angular_c FALSE)
add_test(NAME c_atomic_angular_internal COMMAND test_atomic_angular_c)
aim_add_c_test_pair(c_atomic_ci atomic_ci)
add_test(NAME c_atomic_ci_cli COMMAND aim_cli fci atom --Z 2 --electrons 2 --basis cc-pvdz)
set_tests_properties(c_atomic_ci_cli PROPERTIES PASS_REGULAR_EXPRESSION
  "parent=45 retained=45 states=45 multiplets=[0-9]+ complete_roots=1")
add_test(NAME c_atomic_ci_cli_isotope COMMAND aim_cli fci atom --Z 1 --electrons 1 --basis sto-3g --isotope 2)
set_tests_properties(c_atomic_ci_cli_isotope PROPERTIES PASS_REGULAR_EXPRESSION
  "isotope_A=2 nuclear_mass_me=3670")
add_test(NAME c_atomic_ci_cli_explicit_mass COMMAND aim_cli fci atom --Z 1 --electrons 1 --basis sto-3g --nuclear-mass-me 1836.152673426)
set_tests_properties(c_atomic_ci_cli_explicit_mass PROPERTIES PASS_REGULAR_EXPRESSION
  "mass_source=\"explicit_input\"")
add_test(NAME c_atomic_ci_cli_gas COMMAND aim_cli fci atom --Z 6 --electrons 6 --basis sto-3g --gas 2:4:4,3:6:6)
set_tests_properties(c_atomic_ci_cli_gas PROPERTIES PASS_REGULAR_EXPRESSION
  "parent=210 retained=15 states=15 multiplets=3 complete_roots=1")
add_test(NAME c_atomic_ci_cli_split_shell COMMAND aim_cli fci atom --Z 2 --electrons 2 --basis cc-pvdz --gas 3:2:2,2:2:2)
set_tests_properties(c_atomic_ci_cli_split_shell PROPERTIES WILL_FAIL TRUE)
add_test(NAME c_atomic_spectrum_cli COMMAND aim_cli fci atom --Z 1 --electrons 1 --basis cc-pvdz
  --spectrum-state 0)
set_tests_properties(c_atomic_spectrum_cli PROPERTIES PASS_REGULAR_EXPRESSION
  "transition operator=electronic_dipole_length_electron_nucleus_relative initial_state_id=0 final_state_id=")
add_test(NAME c_atomic_response_cli COMMAND aim_cli fci atom --Z 1 --electrons 1 --basis cc-pvdz
  --spectrum-state 0 --response-frequency 0.2)
set_tests_properties(c_atomic_response_cli PROPERTIES PASS_REGULAR_EXPRESSION
  "response selected_state_id=0 initial_multiplet_id=[0-9]+ ensemble=multiplet_average operator=electronic_dipole_length_electron_nucleus_relative frequency_hartree=0.2 status=available")
add_test(NAME c_atomic_response_cli_helium COMMAND aim_cli fci atom --Z 2 --electrons 2 --basis cc-pvdz
  --spectrum-state 0 --response-frequency 0.2)
set_tests_properties(c_atomic_response_cli_helium PROPERTIES PASS_REGULAR_EXPRESSION
  "response selected_state_id=0 initial_multiplet_id=[0-9]+ ensemble=multiplet_average operator=electronic_dipole_length_electron_nucleus_relative frequency_hartree=0.2 status=available")

# Symmetry item I: pair terms (J(A, B), the four-component F(A, B)) from the pair orbits of the group
add_executable(test_sym_pairs_c tests/test_sym_pairs.c)
target_link_libraries(test_sym_pairs_c PRIVATE aim_static)
target_include_directories(test_sym_pairs_c PRIVATE src tests)
target_compile_definitions(test_sym_pairs_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_sym_pairs_c FALSE)
if(AIM_LINALG_PROVIDER MATCHES "OpenBLAS" AND AIM_TEST_OPENBLAS_THREAD_CONTROL)
  target_link_libraries(test_sym_pairs_c PRIVATE ${AIM_LINALG_LIBS})
  target_compile_definitions(test_sym_pairs_c PRIVATE
    AIM_TEST_OPENBLAS_SET_THREADS=${_aim_test_openblas_set_threads}
    AIM_TEST_OPENBLAS_GET_THREADS=${_aim_test_openblas_get_threads})
endif()
add_test(NAME c_sym_pairs COMMAND test_sym_pairs_c)

# A density with no isolated attractor is refused with a named reason, CONVENTIONS.md K3 (blocker B25).
if(AIM_HDF5_FOUND)
  aim_add_c_test_pair(c_basins_refusal basins_refusal)
  add_executable(test_basins_refusal_cli_c tests/test_basins_refusal_cli.c)
  target_link_libraries(test_basins_refusal_cli_c PRIVATE aim)
  target_compile_definitions(test_basins_refusal_cli_c PRIVATE
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
  aim_apply_c_flags(test_basins_refusal_cli_c FALSE)
  add_test(NAME c_basins_refusal_cli COMMAND test_basins_refusal_cli_c)
  add_dependencies(test_basins_refusal_cli_c aim_cli)
endif()

# A nucleus without an attractor of its own lies in a named multi-nuclear basin and no empty basin carries energy,
# CONVENTIONS.md K3 (blocker B26).
if(AIM_HDF5_FOUND)
  aim_add_c_test_pair(c_basins_k3 basins_k3)
  aim_add_c_test_pair(c_basins_k3_4c basins_k3_4c)
  # Run each independent fixture once per library form. The expensive H4
  # region has its own gate; the diagnostic C1 run remains a direct invocation.
  aim_add_c_test_pair(c_bie_partition bie_partition CASES hehyd held h4 water four asymmetric_nna)
  # Internal bounded profile; built only on request and intentionally not registered with CTest.
  add_executable(test_bie_shared_owner_cost_c EXCLUDE_FROM_ALL tests/diagnostic_bie_shared_owner_cost.c)
  target_link_libraries(test_bie_shared_owner_cost_c PRIVATE aim_static)
  target_include_directories(test_bie_shared_owner_cost_c PRIVATE src tests)
  target_compile_definitions(test_bie_shared_owner_cost_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  aim_apply_c_flags(test_bie_shared_owner_cost_c FALSE)
  # The exact-support seam is internal and is exercised directly at a far-tail point that underflows rho.
  add_executable(test_logdensity_active_support_c tests/test_logdensity_active_support.c)
  target_link_libraries(test_logdensity_active_support_c PRIVATE aim_static)
  target_include_directories(test_logdensity_active_support_c PRIVATE src tests)
  aim_apply_c_flags(test_logdensity_active_support_c FALSE)
  add_test(NAME c_logdensity_active_support COMMAND test_logdensity_active_support_c)
  add_executable(test_basins_k3_cli_c tests/test_basins_k3_cli.c)
  target_link_libraries(test_basins_k3_cli_c PRIVATE aim)
  target_compile_definitions(test_basins_k3_cli_c PRIVATE
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
  aim_apply_c_flags(test_basins_k3_cli_c FALSE)
  add_test(NAME c_basins_k3_cli COMMAND test_basins_k3_cli_c)
  add_dependencies(test_basins_k3_cli_c aim_cli)
  add_executable(test_bie_partition_cli_c tests/test_bie_partition_cli.c)
  target_link_libraries(test_bie_partition_cli_c PRIVATE aim)
  target_compile_definitions(test_bie_partition_cli_c PRIVATE
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
  aim_apply_c_flags(test_bie_partition_cli_c FALSE)
  add_test(NAME c_bie_partition_cli COMMAND test_bie_partition_cli_c)
  add_dependencies(test_bie_partition_cli_c aim_cli)
  add_executable(test_ks_partition_cli_c tests/test_ks_partition_cli.c)
  target_link_libraries(test_ks_partition_cli_c PRIVATE aim)
  target_compile_definitions(test_ks_partition_cli_c PRIVATE
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
  aim_apply_c_flags(test_ks_partition_cli_c FALSE)
  add_test(NAME c_ks_partition_cli COMMAND test_ks_partition_cli_c)
  add_dependencies(test_ks_partition_cli_c aim_cli)
  add_executable(test_cc_density_kinds_cli_c tests/test_cc_density_kinds_cli.c)
  target_link_libraries(test_cc_density_kinds_cli_c PRIVATE aim)
  target_compile_definitions(test_cc_density_kinds_cli_c PRIVATE
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
  aim_apply_c_flags(test_cc_density_kinds_cli_c FALSE)
  add_test(NAME c_cc_density_kinds_cli COMMAND test_cc_density_kinds_cli_c)
  add_dependencies(test_cc_density_kinds_cli_c aim_cli)
  # BIE closure and the audit of the pair density of coupled-cluster states (the fixtures are ChronusQ exports)
  add_executable(test_cc_pair_density_cli_c tests/test_cc_pair_density_cli.c)
  target_link_libraries(test_cc_pair_density_cli_c PRIVATE aim)
  target_compile_definitions(test_cc_pair_density_cli_c PRIVATE
    AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
  aim_apply_c_flags(test_cc_pair_density_cli_c FALSE)
  add_test(NAME c_cc_pair_density_cli COMMAND test_cc_pair_density_cli_c h2)
  add_test(NAME c_cc_pair_density_water_cli COMMAND test_cc_pair_density_cli_c water)
  add_dependencies(test_cc_pair_density_cli_c aim_cli)
endif()

# 9. Optional external integral providers (never linked into libaim; see cmake/aim_integral_providers.cmake)
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_integral_providers.cmake")
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_qc_programs.cmake")

include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_wasm.cmake")

option(AIM_ENABLE_MANUAL "Enable the AsciiDoc library manual targets" OFF)
if(AIM_HDF5_FOUND)
  include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_test_zoo_fixtures.cmake")
endif()

if(AIM_ENABLE_MANUAL)
  include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_manual.cmake")
endif()

# Reproducible scientific data for the README's interactive molecular views.
add_executable(aim_gallery_gen EXCLUDE_FROM_ALL manual/aim_gallery.c)
target_include_directories(aim_gallery_gen PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(aim_gallery_gen PRIVATE aim_static)
aim_apply_c_flags(aim_gallery_gen FALSE)
set(_aim_gallery "${CMAKE_CURRENT_BINARY_DIR}/gallery")
set(_aim_tetrahedrane "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/tetrahedrane_rhf_def2tzvp.wfx")
add_custom_command(
  OUTPUT "${_aim_gallery}/gallery.json" "${_aim_gallery}/water.svg" "${_aim_gallery}/tetrahedrane.svg"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_aim_gallery}"
  COMMAND "${CMAKE_COMMAND}" -E env
          "AIM_TEST_THREAD_COUNT=${AIM_TEST_THREAD_COUNT}"
          "OMP_NUM_THREADS=${AIM_TEST_THREAD_COUNT}"
          "MKL_NUM_THREADS=1" "OPENBLAS_NUM_THREADS=1" "BLIS_NUM_THREADS=1" "VECLIB_MAXIMUM_THREADS=1"
          "$<TARGET_FILE:aim_gallery_gen>" "${_aim_tetrahedrane}" "${_aim_gallery}/gallery.json"
          "${_aim_gallery}/water.svg" "${_aim_gallery}/tetrahedrane.svg"
  DEPENDS aim_gallery_gen "${_aim_tetrahedrane}"
  VERBATIM)
add_custom_target(aim_gallery_assets
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different
          "${CMAKE_CURRENT_SOURCE_DIR}/docs/gallery.html" "${_aim_gallery}/index.html"
  DEPENDS "${_aim_gallery}/gallery.json" "${_aim_gallery}/water.svg" "${_aim_gallery}/tetrahedrane.svg"
          "${CMAKE_CURRENT_SOURCE_DIR}/docs/gallery.html"
  VERBATIM)

if(TARGET aim_manual_assets AND TARGET aim_site)
  add_dependencies(aim_manual_assets aim_gallery_assets)
  add_custom_command(TARGET aim_manual_assets POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${_mirror}/gallery"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different
            "${_aim_gallery}/gallery.json" "${_aim_gallery}/water.svg"
            "${_aim_gallery}/tetrahedrane.svg" "${_mirror}/gallery/"
    COMMAND "${CMAKE_COMMAND}" "-DROOT=${_mirror}"
            "-DGEN=$<TARGET_FILE:aim_manual_gen>"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_manual_artifacts.cmake"
    COMMENT "Adding reproducible molecular-gallery assets to the release mirror"
    VERBATIM)
  add_dependencies(aim_site aim_gallery_assets)
  add_custom_command(TARGET aim_site POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${AIM_SITE_OUTPUT_DIR}/gallery"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different
            "${_aim_gallery}/gallery.json" "${_aim_gallery}/water.svg"
            "${_aim_gallery}/tetrahedrane.svg" "${AIM_SITE_OUTPUT_DIR}/gallery/"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different
            "${_aim_gallery}/index.html" "${AIM_SITE_OUTPUT_DIR}/gallery/index.html"
    COMMENT "Staging the interactive water and tetrahedrane gallery"
    VERBATIM)
endif()

# Slow-case registrations. c_params_subsystems is the ETO, FCI and ion-precision runs of tests/test_params.c at the
# tolerances its overrides ask for (quad.tol 1e-7 and 1e-8, ion.ias_tol 1e-8): 214 s at 3 threads on a loaded host
# (14 + 32 s for the two ETO runs, 168 s for the HD+ benchmark), so it is slow; c_params keeps the registry, the context
# and the HDF5 persistence checks.
add_test(NAME c_params_subsystems COMMAND test_params_c subsystems)
add_test(NAME c_params_subsystems_hosted COMMAND test_params_hosted_c subsystems)
set_tests_properties(c_params_subsystems c_params_subsystems_hosted PROPERTIES RESOURCE_LOCK params_scratch TIMEOUT 3600)

# c_loader_4c_li2 is the check of test_loader on a real DIRAC export of Li2 (selected state COSCI_GOSCIP_UNRELAXED, ordinal 1;
# direct-complex jets of its J0 field at three points to 2e-11). The export is not in tests/data: give its path as
# AIM_TEST_4C_LI2_WFX (cache variable or environment); without it the case is Skipped, with the reason, and listed as such
# by CTest. The case used to be a branch of c_loader that returned early and left c_loader Passed.
# TODO (a later release): the fixture is absent. The DIRAC export of Li2 (state COSCI_GOSCIP_UNRELAXED, ordinal 1, named by
# AIM_TEST_4C_LI2_WFX) is not in tests/data, so in 0.0.2 this case is Skipped wherever it runs and checks nothing. Either supply
# the file (committed, or mirrored in AIM_EXTERNAL_STORE_DIR with its SHA-256 bound as the other assets are) and let the case run,
# or delete the case and its function in tests/test_loader.c.
set(AIM_TEST_4C_LI2_WFX "$ENV{AIM_TEST_4C_LI2_WFX}" CACHE FILEPATH
    "DIRAC 4c Li2 export (state COSCI_GOSCIP_UNRELAXED, ordinal 1) for c_loader_4c_li2; the case is Skipped without it")
add_test(NAME c_loader_4c_li2 COMMAND test_loader_c 4c_li2_external)
set_tests_properties(c_loader_4c_li2 PROPERTIES ENVIRONMENT "AIM_TEST_4C_LI2_WFX=${AIM_TEST_4C_LI2_WFX}")

# c_quad: the quadrature, Lebedev and unit-speed ODE engines (src/aim_quad.c, src/aim_lebedev.c, src/aim_ode.c) tested
# directly, on integrals and flow lines known in closed form. It calls internal functions, so it links the static library and
# has no hosted twin.
add_executable(test_quad_c tests/test_quad.c)
target_link_libraries(test_quad_c PRIVATE aim_static)
target_include_directories(test_quad_c PRIVATE src)
aim_apply_c_flags(test_quad_c FALSE)
add_test(NAME c_quad COMMAND test_quad_c)

# Projected matrix-free Steihaug steps for exact analytic Hessian-vector callbacks (HF / GASSCF Newton tracks).
add_executable(test_newton_trust_c tests/test_newton_trust.c)
target_link_libraries(test_newton_trust_c PRIVATE aim_static)
target_include_directories(test_newton_trust_c PRIVATE src)
aim_apply_c_flags(test_newton_trust_c FALSE)
add_test(NAME c_newton_trust COMMAND test_newton_trust_c)
set_tests_properties(c_newton_trust PROPERTIES LABELS quick)

# Matrix-free CGLS root-target steps for symmetric-indefinite stationary equations (excited/state-specific roots).
add_executable(test_newton_root_c tests/test_newton_root.c)
target_link_libraries(test_newton_root_c PRIVATE aim_static)
target_include_directories(test_newton_root_c PRIVATE src)
aim_apply_c_flags(test_newton_root_c FALSE)
add_test(NAME c_newton_root COMMAND test_newton_root_c)
set_tests_properties(c_newton_root PROPERTIES LABELS quick)

# B8, the public functions of include/aim/*.h that no test called: one case each of validation and a result
# that is known independently of the function.
aim_add_c_test_pair(c_hyperfine_4c hyperfine_4c)
aim_add_c_test_pair(c_spin_1rdm spin_1rdm)
aim_add_c_test_pair(c_basin_entries basin_entries)
aim_add_c_test_pair(c_xyz_file xyz_file)
aim_add_c_test_pair(c_spacetime_4c spacetime_4c)
aim_add_c_test_pair(c_freq_response_4c freq_response_4c)
aim_add_c_test_pair(c_multipole_center multipole_center)
aim_add_c_test_pair(c_mc_state_source mc_state_source)
# Compact source-level H4^3+ research anchor plus a small native clamped one-electron control. The multi-megabyte
# Born-Huang scene is not copied into AIM and the test states that it does not reproduce that wavepacket.
aim_add_c_test_pair(c_h4_coulomb_explosion h4_coulomb_explosion LOCK h4_coulomb_explosion)
set_tests_properties(c_h4_coulomb_explosion c_h4_coulomb_explosion_hosted PROPERTIES TIMEOUT 180)
# The adaptive scaled-coordinate H4 Galerkin kernel is internal and remains an experimental modular control.
add_executable(test_h4_fedvr_c tests/test_h4_fedvr.c)
target_include_directories(test_h4_fedvr_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(test_h4_fedvr_c PRIVATE aim_static)
aim_apply_c_flags(test_h4_fedvr_c FALSE)
add_test(NAME c_h4_fedvr_internal COMMAND test_h4_fedvr_c)
set_tests_properties(c_h4_fedvr_internal PROPERTIES TIMEOUT 300)
# The adaptive nuclear packet check stays separate from the spatial quick control and has its own opt-in.
add_test(NAME c_h4_fedvr_packet_internal COMMAND test_h4_fedvr_c packet)
set_tests_properties(c_h4_fedvr_packet_internal PROPERTIES TIMEOUT 300)
# The nested spatial h/p convergence ladder is larger and requires a second explicit opt-in.
add_test(NAME c_h4_fedvr_ladder_internal COMMAND test_h4_fedvr_c ladder)
set_tests_properties(c_h4_fedvr_ladder_internal PROPERTIES TIMEOUT 1800)
# The compact Td physical-scale h/p/domain and Hellmann-Feynman controls are separately opt-in.
add_test(NAME c_h4_fedvr_physical_ladder_internal COMMAND test_h4_fedvr_c physical)
set_tests_properties(c_h4_fedvr_physical_ladder_internal PROPERTIES TIMEOUT 1800)
# Algebraic FE-DVR / scaled-coordinate nuclear operator primitives only.  The
# synthetic channel fixture verifies the kernel and is not an H4 electronic state.
aim_add_c_test_pair(c_h4_scale_fedvr h4_scale_fedvr LOCK h4_scale_fedvr)
target_include_directories(test_h4_scale_fedvr_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_include_directories(test_h4_scale_fedvr_hosted_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/include)
set_tests_properties(c_h4_scale_fedvr c_h4_scale_fedvr_hosted PROPERTIES TIMEOUT 180)

include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_bsd_vms.cmake")

add_executable(test_sparse_ao_c tests/test_sparse_ao.c)
target_link_libraries(test_sparse_ao_c PRIVATE aim_static)
target_include_directories(test_sparse_ao_c PRIVATE src)
aim_apply_c_flags(test_sparse_ao_c FALSE)
add_test(NAME c_sparse_ao COMMAND test_sparse_ao_c)

# 9b. Symmetry item J. The point group in the native SCF (src/aim_ints_sym.c): one shell quartet per orbit of the group
#     in the direct Fock build, verified at run time, against the same SCF in C1 (the test calls internal functions, so it
#     links the static library and has no hosted twin).
add_executable(test_scf_sym_c tests/test_scf_sym.c)
target_link_libraries(test_scf_sym_c PRIVATE aim_static)
target_include_directories(test_scf_sym_c PRIVATE src)
aim_apply_c_flags(test_scf_sym_c FALSE)
foreach(_aim_scf_sym_case water methane ethylene benzene linear openshell field noisy report alkane)
  add_test(NAME c_scf_sym_${_aim_scf_sym_case} COMMAND test_scf_sym_c ${_aim_scf_sym_case})
  list(APPEND AIM_SCF_SYM_TESTS c_scf_sym_${_aim_scf_sym_case})
endforeach()
unset(_aim_scf_sym_case)

# 9b'. The store of shell-quartet blocks of the direct J/K build and its screening statistics (src/aim_ints_md.c): the
#      engine evaluates each canonical quartet twice however many tau = 0 builds follow, every later build replays the
#      blocks in the bits of the direct build, a small budget leaves the handle direct, and the screened fractions stay
#      above their floors. The test counts work, not time (internal functions: static library, no hosted twin).
add_executable(test_ints_store_c tests/test_ints_store.c)
target_link_libraries(test_ints_store_c PRIVATE aim_static)
target_include_directories(test_ints_store_c PRIVATE src)
aim_apply_c_flags(test_ints_store_c FALSE)
add_test(NAME c_ints_store COMMAND test_ints_store_c)

# 9b. Symmetry-closed localized neighbor domains: cell-list graph parity, adaptive coefficient support, and
#     domain-family equivariance under a finite non-Abelian-capable operation interface (source-only internal test).
add_executable(test_local_sym_domain_c tests/test_local_sym_domain.c)
target_link_libraries(test_local_sym_domain_c PRIVATE aim_static)
target_include_directories(test_local_sym_domain_c PRIVATE src)
aim_apply_c_flags(test_local_sym_domain_c FALSE)
add_test(NAME c_local_sym_domain COMMAND test_local_sym_domain_c)

# 9c. Symmetry item J, periodic cells and isolated boxes (src/aim_grid_sym.c): one search from one seed per orbit of seeds and
#     one ascent per orbit of quadrature points, against the same run in C1 (internal functions: static library, no hosted twin).
add_executable(test_grid_sym_c tests/test_grid_sym.c)
target_link_libraries(test_grid_sym_c PRIVATE aim_static)
target_include_directories(test_grid_sym_c PRIVATE src)
target_compile_definitions(test_grid_sym_c PRIVATE AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
aim_apply_c_flags(test_grid_sym_c FALSE)
foreach(_aim_grid_sym_case tetragonal supercell perturbed uniform report)
  add_test(NAME c_grid_sym_${_aim_grid_sym_case} COMMAND test_grid_sym_c ${_aim_grid_sym_case})
  list(APPEND AIM_SCF_SYM_TESTS c_grid_sym_${_aim_grid_sym_case})
  set_tests_properties(c_grid_sym_${_aim_grid_sym_case} PROPERTIES RESOURCE_LOCK grid_sym_scratch)
endforeach()
unset(_aim_grid_sym_case)

# 9d. Density-grid routes (blockers B18, B19): the periodic cell and the isolated box are experimental in aim 0.0.2 and every run says so,
#     in /aim/route, next to the populations in /aim/basins, in the CLI summary, its notice and its JSON, in the container JSON, and in
#     an audit that never passes such a route. The pair runs the library part (modular and hosted); the CLI twin adds the command line.
aim_add_c_test_pair(c_grid_route grid_route LOCK grid_route_scratch)
add_executable(test_grid_route_cli_c tests/test_grid_route.c)
target_link_libraries(test_grid_route_cli_c PRIVATE aim)
target_compile_definitions(test_grid_route_cli_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
aim_apply_c_flags(test_grid_route_cli_c FALSE)
add_test(NAME c_grid_route_cli COMMAND test_grid_route_cli_c)
add_dependencies(test_grid_route_cli_c aim_cli)
set_tests_properties(c_grid_route_cli PROPERTIES RESOURCE_LOCK grid_route_scratch)

# 9d. Symmetry item K. The point group in aim's own GASSCF (src/aim_gasscf_sym.c): the core Fock operators and the seed built
#     from one shell quartet per orbit of the group, against the same GASSCF with --symmetry off (internal functions: static
#     library, no hosted twin).
add_executable(test_gasscf_sym_c tests/test_gasscf_sym.c)
target_link_libraries(test_gasscf_sym_c PRIVATE aim_static)
target_include_directories(test_gasscf_sym_c PRIVATE src)
aim_apply_c_flags(test_gasscf_sym_c FALSE)
foreach(_aim_gasscf_sym_case ethylene ethylene_noisy n2 n2_66 o2 ch2 oh_pi methane_ras ch3_default ch3_converged subgroup_catalog honest constraint_io ci_model projection_error action_tolerance noise_floor certificate_preflight)
  add_test(NAME c_gasscf_sym_${_aim_gasscf_sym_case} COMMAND test_gasscf_sym_c ${_aim_gasscf_sym_case})
  list(APPEND AIM_GASSCF_SYM_TESTS c_gasscf_sym_${_aim_gasscf_sym_case})
endforeach()
unset(_aim_gasscf_sym_case)
add_test(NAME c_gasscf_sym_water_full_valence_sto3g
  COMMAND test_gasscf_sym_c water_full_valence_sto3g)
list(APPEND AIM_GASSCF_SYM_TESTS c_gasscf_sym_water_full_valence_sto3g)

# 9d1. Full finite point-group representation algebra (src/aim_sym_rep.c): generate all real irreps from the certified
#      multiplication table and faithful spatial-vector action; exercise partner projectors, streamed CI action and RDM
#      covariance without an Abelian relabeling or a large C1 comparison.
add_executable(test_sym_rep_c tests/test_sym_rep.c)
target_link_libraries(test_sym_rep_c PRIVATE aim_static)
target_include_directories(test_sym_rep_c PRIVATE src)
aim_apply_c_flags(test_sym_rep_c FALSE)
add_test(NAME c_sym_rep COMMAND test_sym_rep_c)

# Bounded native Gaussian controls for actual polyhedral partner spaces and
# symmetry-reduced integrals, separate from all-electron SCF/GASSCF timings.
aim_add_c_test_pair(c_gasscf_symmetry_catalog gasscf_symmetry_catalog)
add_executable(test_sym_polyhedral_c tests/test_sym_polyhedral.c)
target_link_libraries(test_sym_polyhedral_c PRIVATE aim_static)
target_include_directories(test_sym_polyhedral_c PRIVATE src)
aim_apply_c_flags(test_sym_polyhedral_c FALSE)
add_test(NAME c_sym_c20_ih COMMAND test_sym_polyhedral_c C20)
add_test(NAME c_sym_methane_td COMMAND test_sym_polyhedral_c CH4)

# Neutral C20 (Ih) in STO-3G, the all-electron open g_u shell: its average-of-configuration reference and the GASSCF state of the
# whole group (internal API: static library, no hosted twin). The full-group target refuses the closed-shell determinant by name
# (c_geometry_basis_c20-sto3g).
add_executable(test_open_shell_c20_c tests/test_open_shell_c20.c)
target_link_libraries(test_open_shell_c20_c PRIVATE aim_static)
target_include_directories(test_open_shell_c20_c PRIVATE src)
aim_apply_c_flags(test_open_shell_c20_c FALSE)
add_test(NAME c_open_shell_c20_reference COMMAND test_open_shell_c20_c reference)
add_test(NAME c_open_shell_c20_dication COMMAND test_open_shell_c20_c dication)
add_test(NAME c_open_shell_c20_singlet_h COMMAND test_open_shell_c20_c singlet_h)
# the joint GASSCF of the Ih frame reports its Newton iterations and its Hessian-vector products on stderr when asked
set_tests_properties(c_open_shell_c20_singlet_h PROPERTIES ENVIRONMENT "AIM_TEST_GASSCF_JOINT_TRACE=1")

# Exact total-spin projectors for scalar fixed-Nalpha/Nbeta GAS-CI sectors.
add_executable(test_gasscf_spin_projector_c tests/test_gasscf_spin_projector.c)
target_link_libraries(test_gasscf_spin_projector_c PRIVATE aim_static)
target_include_directories(test_gasscf_spin_projector_c PRIVATE src)
aim_apply_c_flags(test_gasscf_spin_projector_c FALSE)
add_test(NAME c_gasscf_spin_projector COMMAND test_gasscf_spin_projector_c)

# 9e. The state that the native SCF converged to (src/aim_wfx_write.c): aufbau, and the shells that the density splits between
#     occupied and virtual orbitals (internal report: static library, no hosted twin).
add_executable(test_scf_state_c tests/test_scf_state.c)
target_link_libraries(test_scf_state_c PRIVATE aim_static)
target_include_directories(test_scf_state_c PRIVATE src)
aim_apply_c_flags(test_scf_state_c FALSE)
add_test(NAME c_scf_state COMMAND test_scf_state_c small)
add_test(NAME c_scf_state_rohf COMMAND test_scf_state_c rohf)
add_test(NAME c_scf_state_benzene COMMAND test_scf_state_c benzene)
add_test(NAME c_scf_state_broken COMMAND test_scf_state_c broken)
add_test(NAME c_scf_state_annulene COMMAND test_scf_state_c annulene)
add_test(NAME c_scf_state_symmetric COMMAND test_scf_state_c symmetric)
add_test(NAME c_scf_state_layout COMMAND test_scf_state_c layout)
# The density that the SCF returns for a linear molecule (C2H2, N2, CO2, CO in cc-pVDZ) is cylindrical to rounding: public entry points only,
# so that the hosted copy of the library runs it too.
aim_add_c_test_pair(c_scf_linear_symmetry scf_linear_symmetry)

add_executable(test_threads_env_c tests/test_threads_env.c)
target_link_libraries(test_threads_env_c PRIVATE aim)
aim_apply_c_flags(test_threads_env_c FALSE)
add_test(NAME c_test_threads COMMAND test_threads_env_c aim)
add_test(NAME c_test_threads_blas COMMAND test_threads_env_c blas)
add_test(NAME c_test_threads_aim_leading_zero COMMAND ${CMAKE_COMMAND} -E env
  AIM_TEST_THREAD_COUNT=0003 $<TARGET_FILE:test_threads_env_c> parse-aim 3)
add_test(NAME c_test_threads_blas_leading_zero COMMAND ${CMAKE_COMMAND} -E env
  AIM_TEST_BLAS_THREAD_COUNT=0003 $<TARGET_FILE:test_threads_env_c> parse-blas 3)
set(_aim_invalid_thread_values zero negative overflow non_digit leading_space plus embedded_space)
set(_aim_invalid_thread_envs
  "0" "-1" "2147483648" "bad" " 8" "+8" "8 2")
list(LENGTH _aim_invalid_thread_values _aim_invalid_thread_count)
math(EXPR _aim_invalid_thread_last "${_aim_invalid_thread_count} - 1")
foreach(_aim_invalid_index RANGE 0 ${_aim_invalid_thread_last})
  list(GET _aim_invalid_thread_values ${_aim_invalid_index} _aim_invalid_case)
  list(GET _aim_invalid_thread_envs ${_aim_invalid_index} _aim_invalid_value)
  foreach(_aim_invalid_pool AIM_TEST_THREAD_COUNT AIM_TEST_BLAS_THREAD_COUNT)
    if(_aim_invalid_pool STREQUAL "AIM_TEST_THREAD_COUNT")
      set(_aim_invalid_pool_slug aim)
    else()
      set(_aim_invalid_pool_slug blas)
    endif()
    add_test(NAME c_test_threads_invalid_${_aim_invalid_pool_slug}_${_aim_invalid_case}
      COMMAND ${CMAKE_COMMAND} -E env "${_aim_invalid_pool}=${_aim_invalid_value}"
        $<TARGET_FILE:test_threads_env_c> "parse-${_aim_invalid_pool_slug}")
    set_tests_properties(c_test_threads_invalid_${_aim_invalid_pool_slug}_${_aim_invalid_case}
      PROPERTIES WILL_FAIL TRUE)
  endforeach()
endforeach()
unset(_aim_invalid_thread_values)
unset(_aim_invalid_thread_envs)
unset(_aim_invalid_thread_count)
unset(_aim_invalid_thread_last)
unset(_aim_invalid_index)
unset(_aim_invalid_case)
unset(_aim_invalid_value)
unset(_aim_invalid_pool)
unset(_aim_invalid_pool_slug)

# Tests of the fixes found in the host surveys. B28: the library compiles warning-free under clang without HDF5 (the macOS hosted bundle's
# configuration), wherever a clang is installed; the lint test rejects the identifiers <mach/error.h> defines as macros.
find_program(AIM_CLANG_EXE NAMES clang)
if(AIM_CLANG_EXE)
  add_test(NAME c_clang_no_hdf5
           COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/tools/check_clang_no_hdf5.sh" "${AIM_CLANG_EXE}" "${CMAKE_CURRENT_SOURCE_DIR}")
endif()

# B16: aim verify of a WFX or JSON keeps its scratch container in the run's own scratch directory, never beside the input.
add_executable(test_verify_scratch_c tests/test_verify_scratch.c)
target_link_libraries(test_verify_scratch_c PRIVATE aim)
target_compile_definitions(test_verify_scratch_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_verify_scratch_c aim_cli)
aim_apply_c_flags(test_verify_scratch_c FALSE)
add_test(NAME c_verify_scratch COMMAND test_verify_scratch_c)
set_tests_properties(c_verify_scratch PROPERTIES RESOURCE_LOCK verify_scratch_case)

# B23: a two-component spinor file is classed the same way by aim_wfx_to_h5 and by the loaders.
aim_add_c_test_pair(c_wfx_layout wfx_layout LOCK wfx_layout_scratch)

# B33: the unit of an .xyz file is stated by a whole token in a header line, not by the letters inside a word.
aim_add_c_test_pair(c_xyz_units xyz_units)

# B34 to B37: an input file is read as the object it describes, or refused with the field named (host operator records,
# hexadecimal floats, duplicated blocks, EDF arrays without their count).
aim_add_c_test_pair(c_input_refusals input_refusals LOCK input_refusals_scratch)

# B24: the pair channel of a one-electron state is exact only for Hartree-Fock with an all-electron potential.
aim_add_c_test_pair(c_one_electron_pair one_electron_pair LOCK one_electron_pair_scratch)
target_compile_definitions(test_one_electron_pair_c PRIVATE AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_one_electron_pair_c aim_cli)

# B32: the library compiles warning-free at every optimisation level, not only at the one of the build type (GCC 16 found
# -Werror=format-truncation at -O0 where -O2 had proved the range; -O1 and -O3 found further ones). The check compiles the
# library sources at -O0, -O1, -Os and -O3 with the flags and definitions of the library target; nothing is linked.
if(NOT MSVC)
  foreach(_lvl O0 O1 Os O3)
    add_library(aim_check_${_lvl} OBJECT EXCLUDE_FROM_ALL ${AIM_MODULE_RELPATHS})
    target_include_directories(aim_check_${_lvl}
      PUBLIC  ${CMAKE_CURRENT_SOURCE_DIR}/include
      PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
    target_compile_definitions(aim_check_${_lvl} PRIVATE AIM_BUILD_SHARED=1)
    set_target_properties(aim_check_${_lvl} PROPERTIES POSITION_INDEPENDENT_CODE ON)
    aim_apply_public_abi(aim_check_${_lvl} FALSE)
    aim_apply_c_flags(aim_check_${_lvl} TRUE)
    target_compile_options(aim_check_${_lvl} PRIVATE -${_lvl})
  endforeach()
  # Four library compiles from scratch (about 3.5 minutes on 3 jobs under load): a slow test with its own label, outside
  # the quick gate; ctest -L warnings runs it alone.
  add_test(NAME c_warning_levels
           COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/tools/check_warning_levels.sh" "${CMAKE_COMMAND}"
                   "${CMAKE_CURRENT_BINARY_DIR}" "${AIM_TEST_THREAD_COUNT}")
  set_tests_properties(c_warning_levels PROPERTIES LABELS warnings RESOURCE_LOCK warning_levels_build)
endif()

# Input-path refusals: a malformed or ambiguous input is refused with a status, never loaded as something else.
# `aim bundle` is a command-line behaviour; the command line is not part of the hosted bundle, so it has no hosted twin.
add_executable(test_cli_bundle_args_c tests/test_cli_bundle_args.c)
target_compile_definitions(test_cli_bundle_args_c PRIVATE
  AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>" AIM_CLI_NAME="${AIM_CLI_NAME}")
if(AIM_HDF5_FOUND)
  target_compile_definitions(test_cli_bundle_args_c PRIVATE AIM_BUNDLE_HDF5_ENABLED=1)
endif()
aim_apply_c_flags(test_cli_bundle_args_c FALSE)
add_test(NAME c_cli_bundle_args COMMAND test_cli_bundle_args_c)
add_dependencies(test_cli_bundle_args_c aim_cli)

# /geometry/atomic_numbers must be an integer from -118 to 118 wherever the container is read as WFX text.
aim_add_c_test_pair(c_h5_atomic_numbers h5_atomic_numbers LOCK h5_atomic_numbers_scratch)

# Lines and extents that disagree with the counts of their own input: a .wfn with a repeated or missing line or an atom line
# without its charge, an RDM tensor or basis map whose declared extents the block cannot hold.
aim_add_c_test_pair(c_input_layout input_layout LOCK input_layout_scratch CASES wfn_lines rdm_axis basis_map wfn_charge)

# What aim_wfn_write_wfx3 writes reads back as the same handle: the DIRAC HeH+ export (spinor blocks and a state catalog),
# a scalar file, and the refusals that must stay.
aim_add_c_test_pair(c_wfx_roundtrip wfx_roundtrip LOCK wfx_roundtrip_scratch)

# A flow line that settles at a cage critical point (tetrahedrane) is a complete line, and a basin that the flow leaves
# unconverged never reports less error than the closure residual of its run: the flow of the fixture in the symmetry of
# the run and in C1, and the project run of water with no radial budget.
aim_add_c_test_pair(c_basin_cage basin_cage LOCK basin_cage_scratch CASES flow flow_c1 error_floor)
# The same molecule at the default tolerance, through the command line: `aim run --bie off`, its JSON summary and
# `aim verify --audit`.
add_executable(test_basin_cage_cli_c tests/test_basin_cage_cli.c)
target_link_libraries(test_basin_cage_cli_c PRIVATE aim)
target_compile_definitions(test_basin_cage_cli_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_basin_cage_cli_c aim_cli)
aim_apply_c_flags(test_basin_cage_cli_c FALSE)
add_test(NAME c_basin_cage_cli COMMAND test_basin_cage_cli_c)
set_tests_properties(c_basin_cage_cli PROPERTIES RESOURCE_LOCK basin_cage_cli_scratch)
# The clamped one-electron Dirac state through the command line (aim fci --rel --out, then aim run).
add_executable(test_fci_dirac_clamped_cli_c tests/test_fci_dirac_clamped_cli.c)
target_link_libraries(test_fci_dirac_clamped_cli_c PRIVATE aim)
target_compile_definitions(test_fci_dirac_clamped_cli_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_fci_dirac_clamped_cli_c aim_cli)
aim_apply_c_flags(test_fci_dirac_clamped_cli_c FALSE)
add_test(NAME c_fci_dirac_clamped_cli COMMAND test_fci_dirac_clamped_cli_c)
set_tests_properties(c_fci_dirac_clamped_cli PROPERTIES RESOURCE_LOCK fci_dirac_clamped_cli_scratch)

# 9f. The Molden import (src/aim_molden.c; CONVENTIONS.md, "Molden Import and Its Convention Guard"). One CTest case per argument of
# tests/test_molden.c, each also against the hosted copy. exporter_* cases read files that a real program wrote (PySCF, OpenMolcas, Dalton, NWChem, BAGEL, CP2K, Psi4);
# constructed_dialects reads hand-made variants, which verify the guard by construction and no exporter's behaviour.
aim_add_c_test_pair(c_molden molden LOCK molden_scratch
  CASES exporter_pyscf uhf_s2 exporter_openmolcas exporter_dalton exporter_nwchem exporter_bagel exporter_cp2k exporter_psi4 sp_shell constructed_dialects refusals declaration containers layout sniff)

# The command line on Molden input (tests/test_molden_cli.c; no hosted copy, it runs the CLI). `water` runs aim run twice on water and is slow.
add_executable(test_molden_cli_c tests/test_molden_cli.c)
target_link_libraries(test_molden_cli_c PRIVATE aim)
target_compile_definitions(test_molden_cli_c PRIVATE
  AIM_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" AIM_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  AIM_CLI_BIN_PATH="$<TARGET_FILE:aim_cli>")
add_dependencies(test_molden_cli_c aim_cli)
aim_apply_c_flags(test_molden_cli_c FALSE)
foreach(_molden_cli_case water declaration refusals inputs)
  add_test(NAME c_molden_cli_${_molden_cli_case} COMMAND test_molden_cli_c ${_molden_cli_case})
endforeach()
set_tests_properties(c_molden_cli_water c_molden_cli_declaration c_molden_cli_refusals c_molden_cli_inputs PROPERTIES RESOURCE_LOCK molden_cli_scratch)

# 10. CTest labels (keep last): every test gets exactly one of quick, slow, long or experimental; a hosted copy follows its
# pair and also gets the label hosted, a piece of c_example_keith_bader_revisited (section 6) the label kb_split, and a piece of
# c_keith_bader_oviedo_corpus (section 5, next to the test) the label corpus_split.
#   quick         every test that is not listed below: the gate (ctest -L quick).
#   slow          the C tests that take more than 10 s at the configured worker count (AIM_SLOW_TESTS); they get 3 hours
#                 unless they set a timeout. Outside the quick gate; ctest -L slow runs them.
#   long          the cases that take more than about 15 minutes at the configured worker count (AIM_LONG_TESTS): in
#                 neither the quick nor the slow gate, and not skipped; ctest -L long runs them, on a quiet machine.
#   experimental  the routes that 0.0.2 ships as experimental (AIM_EXPERIMENTAL_TESTS, and bench_scaling_ladder above):
#                 built, in no gate, and Skipped (exit 77, tests/aim_test_skip.h) with their reason unless
#                 AIM_RUN_EXPERIMENTAL=1 is set; AIM_RUN_EXPERIMENTAL=1 ctest -L experimental runs them.
# (CONVENTIONS.md, Section 9, item 15 records the same.)
set(AIM_SLOW_TESTS c_warning_levels c_sym_state c_sym_cli c_bie_sector manual_provenance_prepare manual_series_verify manual_provenance_verify c_manual_provenance
    c_gasscf_magnetic_ref c_gasscf_magnetic_io
    c_integrals_provider_libcint
    c_fci_stark c_fci_eto_jets c_fci_eto_jets_cli c_fci_joint_shielding c_ion_precision c_mc_aim c_mc_rel
    c_basin_guide c_basins_h2o c_shared_setup c_basins_lih c_basins_li2 c_zero_ode
    c_zero_ode_h2co_critic2 c_density_basins_li2 c_density_basins_h2o
    c_density_basins_pitchfork_0.0003 c_density_basins_pitchfork_0.002 c_density_basins_pitchfork_near
    c_density_basins_tail_lif_631gd c_density_basins_flow_ring_lif c_density_basins_flow_two_poles_c2h2
    c_density_basins_tail_lih_631gs c_density_basins_tail_lih_def2tzvp
    c_basin_exact_planar_pitchfork_0.001 c_basin_exact_pitchfork_3e-5
    c_basin_exact_pitchfork_3e-6_x10)
set(_aim_worker_tests c_warning_levels c_angular_bounds c_auto_scf c_geometry_basis_hydrogen c_geometry_basis_h2
    c_geometry_basis_methane c_geometry_basis_c20-sto3g c_geometry_basis_large-tangent c_nuclear_model c_external_charges c_basin_flow_reflections c_basin_flow_signed_permutations
    c_basin_flow_source c_basin_flow_symmetry c_basins_h2o c_shared_setup c_basins_h2p c_basins_he c_basins_li2 c_basins_lih
    c_basis c_batch_alloc c_conventions c_cps_regions_scale c_critical_points c_crystals
    c_ga44 c_gaussian_df c_h5_workflows c_hyperfine_layout c_integrals c_integrals_h2p c_integrals_provider_libcint
    c_lchem_comprehensive c_loader c_mc_aim c_mc_rel c_observables_aromaticity c_pool c_signed_occupation_support c_vxc_pair
    c_symmetry_off c_sym_inversion c_sym_state c_bie_sector c_wfn_formats c_zero_ode c_zero_ode_h2co_critic2 c_crystal_ias_grid
    c_basins_k3)
list(APPEND _aim_worker_tests c_ks_partition_b3lyp_water c_ks_partition_lsda_water c_ks_partition_pbe0_water
     c_ks_partition_ublyp_atom c_ks_partition_ublyp_oh c_ks_partition_ub3lyp_oh
     c_cps_orbit c_cps_orbit_nonbenzene c_cps_orbit_benzene c_bie_partition_hehyd c_bie_partition_held
     c_bie_partition_h4 c_bie_partition_water c_bie_partition_asymmetric_nna)
set(_aim_configurable_worker_tests c_fci_stark c_fci_eto_jets c_fci_eto_jets_cli c_fci_pair_archive c_fci_joint_shielding c_gasscf_xyz_ints c_h5_graph_refine c_legacy_wall c_response_si
    c_selector_fields c_spin_coupling_abx c_keith_bader_oviedo_corpus c_example_annulene_aromaticity c_example_atomless_basins_vs_mulliken manual_provenance_prepare manual_provenance_verify)
list(APPEND AIM_SLOW_TESTS c_flow_wedge c_flow_determinism c_annulene_gasscf_h2_correlated)
# the field energy of LiF and acetylene on the natural flow, its exterior included: 7 to 15 minutes at four workers
list(APPEND AIM_SLOW_TESTS c_field_flow_bie_lif c_field_flow_bie_c2h2 c_field_flow_bie_starved)
list(APPEND _aim_worker_tests c_field_flow_bie_lif c_field_flow_bie_c2h2 c_field_flow_bie_starved)
# the H4^3+ corner with a four-component electron slot: the flux of the small-component density integrates four basins of a 163840-dimensional state
set(_aim_fci_neo_4c_h4_cases c_fci_neo_4c_h4_td c_fci_neo_4c_h4_field)
list(APPEND AIM_SLOW_TESTS ${_aim_fci_neo_4c_h4_cases})
list(APPEND _aim_worker_tests ${_aim_fci_neo_4c_h4_cases} c_fci_neo_4c_h4_breit)
# The multicomponent basin interaction energies integrate every term as a channel of one adaptive ray cubature: minutes per case on one core.
set(_aim_mc_bie_cases c_mc_bie_product_ll c_mc_bie_single_component c_mc_bie_identical c_mc_bie_positron_file c_mc_bie_neo_fci c_mc_bie_clamped c_mc_bie_synthetic c_mc_bie_four_component
    c_mc_bie_four_component_speed c_mc_bie_references_dcb)
list(APPEND AIM_SLOW_TESTS ${_aim_mc_bie_cases})
# the electron of a relativistic NEO-FCI state is a four-component density: its flux through the basins integrates the small-component density
set(_aim_fci_neo_4c_cases c_fci_neo_4c_flux_h2p c_fci_neo_4c_flux_hdp c_fci_neo_4c_flux_hdp_dz c_fci_neo_4c_flux_scaling c_fci_neo_4c_bie_h2p
    c_fci_neo_4c_bie_hdp)
list(APPEND AIM_SLOW_TESTS ${_aim_fci_neo_4c_cases})
list(APPEND _aim_worker_tests ${_aim_fci_neo_4c_cases} c_fci_neo_4c_density c_fci_neo_4c_nr_limit c_fci_neo_4c_refusals c_fci_neo_4c_bie_refs)
list(APPEND _aim_worker_tests ${_aim_mc_bie_cases} c_mc_bie_refusals)
list(APPEND AIM_SLOW_TESTS c_4c_adaptive_two_internal c_4c_adaptive_three_internal c_4c_adaptive_held_internal
     c_4c_adaptive_regional_d3h_internal c_4c_adaptive_project c_4c_h2o_dcb_bie_auto c_4c_axial_meridian_internal)
list(APPEND _aim_worker_tests c_flow_wedge c_flow_determinism c_annulene_gasscf_h2_correlated ${AIM_ANNULENE_GASSCF_TESTS})
# the four-component partner test runs the BIE of a four-centre state six times
list(APPEND AIM_SLOW_TESTS c_sym_4c_partner)
list(APPEND _aim_worker_tests c_sym_4c_partner)
# symmetry item J: these tests own the configured AIM pool; the larger ones are slow
list(APPEND _aim_worker_tests ${AIM_SCF_SYM_TESTS})
list(APPEND _aim_worker_tests c_ints_store)
list(APPEND _aim_worker_tests c_sym_c20_ih c_sym_methane_td)
# C20 in STO-3G (CONVENTIONS.md, Section 9, the open-shell C20 item): the reference takes 3 s; the dication (a closed-shell full-group target
# of 2419 rotations) 8 minutes at two workers; the GASSCF of the whole group 11 minutes at one effective core (the joint solver is
# serial in its setup); the closed-shell ethane target above 512 rotations 85 s
list(APPEND _aim_worker_tests c_open_shell_c20_reference c_open_shell_c20_dication c_open_shell_c20_singlet_h)
list(APPEND AIM_SLOW_TESTS c_geometry_basis_large-tangent c_open_shell_c20_dication)
list(APPEND _aim_worker_tests c_gasscf_many_dets_ci c_gasscf_many_dets_methane)
list(APPEND _aim_worker_tests c_grid_route c_grid_route_cli)
list(APPEND AIM_SLOW_TESTS c_cps_orbit_nonbenzene c_cps_orbit_benzene c_scf_sym_benzene c_scf_sym_linear c_scf_sym_openshell c_scf_sym_alkane c_grid_sym_tetragonal
     c_grid_sym_supercell c_grid_sym_perturbed c_grid_sym_uniform)
# measured at 6 workers with the BLAS at one thread, on a machine at load 40 to 100 (seconds): c_sym_inversion 33-62,
# c_symmetry_off 111-261, c_flow_wedge 760-1500, c_flow_determinism 1110 and its hosted copy 1520
list(APPEND AIM_SLOW_TESTS c_sym_inversion c_symmetry_off)

# symmetry item K: these tests own the configured AIM pool; the ethylene one takes about ten seconds
list(APPEND _aim_worker_tests ${AIM_GASSCF_SYM_TESTS} c_scf_state c_scf_state_rohf c_scf_state_benzene c_scf_state_broken c_scf_state_annulene c_scf_state_symmetric c_scf_state_layout)
list(APPEND _aim_worker_tests c_scf_linear_symmetry c_scf_linear_symmetry_hosted)
# c_scf_state_annulene: the compact-basis SCF of C4H4 (88 AOs) is about five CPU-minutes
list(APPEND AIM_SLOW_TESTS c_scf_state_benzene c_scf_state_broken c_scf_state_annulene c_scf_state_symmetric)
list(APPEND AIM_SLOW_TESTS c_gasscf_sym_ethylene c_gasscf_sym_ethylene_noisy c_gasscf_sym_ch3_converged)
# c_sym_parity: atoms 9 s, electric 17 s, magnetic 23 s (6 workers, BLAS at one thread, light load); the others take under 2 s
list(APPEND AIM_SLOW_TESTS c_sym_parity_electric c_sym_parity_magnetic)
list(APPEND _aim_worker_tests c_sym_parity_df c_sym_parity_zero_ode c_sym_parity_scene c_sym_parity_atoms
     c_sym_parity_electric c_sym_parity_magnetic)
if(TEST manual_series_verify AND TEST manual_provenance_verify)
  set_tests_properties(manual_series_verify manual_provenance_verify PROPERTIES RESOURCE_LOCK manual_replay)
endif()
# Cases added to the lists above, appended here and not edited into them. c_params_subsystems and the two runaways are slow (their measured run times are in the
# commits that name them); c_h2p_lchem compares OpenMP with serial and c_loader_4c_li2 runs one fixture, so both own
# the worker pool.
# A case that takes more than 300 s at the configured pool of 3 workers (measured one by one on a loaded 32-CPU host) is slow: the
# quick gate has to be quick. Measured: c_symmetry_off 1022 s; c_response_si 503 s, hosted 514 s (342 s and 339 s in a later
# run). c_params_subsystems is slow as well (its times are in the commit that names it).
list(APPEND AIM_SLOW_TESTS c_scf_broken_lowest c_scf_broken_lowest_hosted)
list(APPEND AIM_SLOW_TESTS c_conventions c_cli_modes c_multipole_approx_density_superbasin_pair_op
     c_params_subsystems c_symmetry_off c_response_si)
list(APPEND AIM_SLOW_TESTS c_basin_flow_bounded_source) # Provisional slow label until the first modular/hosted timing.
# Gitea medium run 22, RelWithDebInfo with an eight-worker active pool and automatic symmetry where applicable:
# the following quick cases exceeded ten seconds (test time 926.22 s overall, no failures). Keep each hosted pair
# in the same gate as its modular case.
list(APPEND AIM_SLOW_TESTS c_vxc_pair c_spin_coupling_abx c_basin_flow_source
     c_hyperfine_layout c_aom_status c_sym_orbital c_sym_pairs
     c_bie_partition_cli c_basin_entries c_wasm_node c_molecule_menu_node c_verify_scratch)
# Representative eight-worker measurements after splitting the BIE partition fixtures:
# hehyd 7.48 s in both forms, water 25.84/26.10 s, and the serial four-component
# reference 0.18/0.17 s. The automatic H4 shared-owner diagnostic completed in
# under five minutes. The held fixtures and naturally asymmetric NNA require
# dedicated slow runs; refresh the latter's measured cost after qualification.
list(APPEND AIM_SLOW_TESTS c_cc_density_kinds_cli c_cc_pair_density_cli c_cc_pair_density_water_cli c_ks_partition_cli c_ks_partition_b3lyp_water c_ks_partition_lsda_water c_ks_partition_pbe0_water
     c_ks_partition_ublyp_atom c_ks_partition_ublyp_oh c_ks_partition_ub3lyp_oh
     c_bie_partition_held c_bie_partition_water c_bie_partition_h4
     c_bie_partition_asymmetric_nna)
# This test selects its outer worker count at runtime; reserve the configured cap.
list(APPEND _aim_worker_tests c_sym_pairs)
# Shahbazian's MC-IQA comparator: the cases own the configured AIM pool; the three that run the flow, the six-dimensional sums and the
# analytic references of a state are slow (the refusals run no flow)
list(APPEND _aim_worker_tests c_legacy_mc_iqa_refusals c_legacy_mc_iqa_neo_fci c_legacy_mc_iqa_neo_hf c_legacy_mc_iqa_neo_hf_ll c_legacy_mc_iqa_kinetic_forms c_legacy_mc_iqa_single_component)
list(APPEND AIM_SLOW_TESTS c_legacy_mc_iqa_neo_fci c_legacy_mc_iqa_neo_hf c_legacy_mc_iqa_neo_hf_ll c_legacy_mc_iqa_kinetic_forms c_legacy_mc_iqa_single_component)
# The cage cases own the configured AIM pool. At eight workers on a machine at load 8 to 13 the tetrahedrane flow takes
# 1.5 s in the symmetry of the run and 9 s in C1 (loose tolerances: the failed lines fail on the first mesh), water with
# no radial budget 5 s; the command-line case, which runs the default tolerance and audits the result, takes 80 to 110 s
# and is slow.
list(APPEND _aim_worker_tests c_basin_cage_flow c_basin_cage_flow_c1 c_basin_cage_error_floor c_basin_cage_cli)
list(APPEND AIM_SLOW_TESTS c_basin_cage_cli)
# The command-line comparison of water (Molden against WFX, two runs of aim run at two workers) is slow; the other Molden CLI cases take seconds.
list(APPEND AIM_SLOW_TESTS c_molden_cli_water)
# With their AIM pools enabled, repeated eight-worker Gaussian DF and K3
# measurements in both library forms are below ten seconds per case.
# Long (more than about 15 minutes): c_example_keith_bader_revisited 3969 s; c_basin_exact_no_maximum 1007 s (modular and hosted)
# before B45 (the stiff leg takes its steps with Rodas5P from the first), 2069 s after it. The corpus of Keith-Bader/Oviedo
# comparisons and the aromaticity cases are long as well (their timeouts, set below, are 24 hours for the corpus (from 1.1.1) and 12 hours
# for c_observables_aromaticity).
set(AIM_LONG_TESTS c_keith_bader_oviedo_corpus c_observables_aromaticity c_example_annulene_aromaticity
    c_example_keith_bader_revisited c_basin_exact_no_maximum
    ${AIM_ANNULENE_GASSCF_TESTS})
# The pieces of c_example_keith_bader_revisited (section 6; they carry the label kb_split as well) are slow, not long: the heaviest, Part I
# H2O, takes 1718 CPU seconds, about 7 minutes at its four workers when each has a core to itself. CPU seconds (user and system) of each
# piece alone at two workers (H2+ and HD+ use one), RelWithDebInfo, legacy literature OFF, 723ac6d, on a loaded host: Part I H2 5, LiH 29,
# H2O 1718; Part II H2 16, LiH 143, H2O 252; Part III Li2 224, NH4+ 625, H3O+ 643; Part IV H2+ 352, HD+ 360. HF and CO of Parts I and II
# are the symmetric GASSCF states of CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF (1.2.0); the same measure, at 2 workers, on the development
# host: Part I HF 20, CO 360; Part II HF 210, CO 550 (783 s of wall time on a loaded host: the optimization of CAS(10,8) twice, the
# response with the matrix-free CI resolvent twice). CN- of Part III, 146 s of wall time, passes its checks and is skipped for the legacy
# literature comparison only, as the other ions of that part are.
get_property(AIM_KB_SPLIT_TESTS GLOBAL PROPERTY AIM_KB_SPLIT_TESTS)
list(APPEND AIM_SLOW_TESTS ${AIM_KB_SPLIT_TESTS})
set(AIM_KB_PIECE_WORKERS 2)
# The pieces of c_keith_bader_oviedo_corpus (carrying corpus_split as well as slow, or long where a piece takes more than about 15 minutes at
# its pool) are registered next to the test; the sequential test stays in AIM_LONG_TESTS above. A piece has the pool of its registration
# (WORKERS, four unless it says otherwise), so that several pieces share the processors that CTest has, and a TIMEOUT of about twice its time
# at that pool; the measured times, and the estimates for what was not measured, are in CONVENTIONS.md, Section 9, item 18 (j).
get_property(AIM_CORPUS_SPLIT_TESTS GLOBAL PROPERTY AIM_CORPUS_SPLIT_TESTS)
list(APPEND AIM_SLOW_TESTS ${AIM_CORPUS_SPLIT_TESTS})
get_property(AIM_CORPUS_LONG_TESTS GLOBAL PROPERTY AIM_CORPUS_LONG_TESTS)
list(APPEND AIM_LONG_TESTS ${AIM_CORPUS_LONG_TESTS})
set(AIM_CORPUS_PIECE_WORKERS 4)
# the joint GASSCF solver on the 4900 determinants of CAS(8,8) of methane: its preconditioner and certificate take an exact Hessian-vector
# product per reduced coordinate (1766): 95 CPU minutes at one worker (117 min of wall), RelWithDebInfo, 4 Newton iterations
list(APPEND AIM_LONG_TESTS c_gasscf_many_dets_methane c_open_shell_c20_singlet_h)
# Experimental in 0.0.2: the periodic crystal route (B27, B18/B19). c_crystals ran more than 380 s (it was stopped at 6 min 22 s,
# and did not finish in 12 min in an earlier run) and c_crystal_ias_grid more than 347 s
# (not finished when it was stopped). The programs say why they are Skipped (aim_test_experimental_skipped).
# The explicit axial ROHF full-group target remains a 0.0.5 preview; keep its exact assertion in opt-in c_scf_state_rohf.
set(AIM_EXPERIMENTAL_TESTS c_crystals c_crystal_ias_grid c_hehp_tail_diagnostic c_h4_coulomb_explosion
    c_h4_fedvr_internal c_h4_fedvr_packet_internal c_h4_fedvr_ladder_internal
    c_h4_fedvr_physical_ladder_internal c_h4_scale_fedvr c_scf_state_rohf c_atomic_gasscf_canary)
list(APPEND _aim_worker_tests c_hehp_tail_diagnostic c_h2p_lchem c_loader_4c_li2 c_basin_entries c_test_threads
     c_h4_coulomb_explosion c_h4_fedvr_internal c_h4_fedvr_packet_internal c_h4_fedvr_ladder_internal
     c_h4_fedvr_physical_ladder_internal
     c_atomic_gasscf_canary
     c_4c_adaptive_two_internal c_4c_adaptive_three_internal c_4c_adaptive_held_internal c_4c_adaptive_regional_d3h_internal
     c_4c_adaptive_project c_4c_h2o_dcb_bie_auto c_4c_cumulant_field c_4c_cumulant_regional_internal c_4c_axial_meridian_internal
     c_basin_axial c_mirror_guard
     c_basin_flow_cancellation c_basin_population_tolerance c_params_subsystems c_verify_scratch
     c_sym_cli c_sym_orbital c_sym_pairs c_sym_spinor)
set(_aim_cli_two_processor_tests c_basins_k3_cli c_basins_refusal_cli c_bie_partition_cli c_ks_partition_cli c_cc_density_kinds_cli c_cc_pair_density_cli c_cc_pair_density_water_cli c_cli_contract c_cli_defaults
    c_native_terms_audit c_one_electron_pair c_x2c_operator_audit c_theory_cell c_theory_census)
list(APPEND _aim_cli_two_processor_tests c_molden_cli_water)
set_tests_properties(c_observables_aromaticity c_observables_aromaticity_hosted PROPERTIES TIMEOUT 43200)
# the example runs four GASSCF states of the pi space (the AOM of each is its cost) and the RHF of pyridine
set_tests_properties(c_example_annulene_aromaticity PROPERTIES TIMEOUT 43200)
# The sequential test is the sum of the pieces below it (the COST of their registrations, 81 000 s at eight workers, CONVENTIONS.md, Section 9,
# item 18 (j)): a timeout of 6 hours could not be met by any run, so it is 24 hours from 1.1.1.
set_tests_properties(c_keith_bader_oviedo_corpus c_keith_bader_oviedo_corpus_hosted PROPERTIES TIMEOUT 86400)

# Match each threaded verification executable to the configured default; runtime
# AIM_TEST_THREAD_COUNT / AIM_TEST_BLAS_THREAD_COUNT override at test time.
get_property(AIM_ALL_TARGETS DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
foreach(tgt IN LISTS AIM_ALL_TARGETS)
  if(tgt MATCHES "^test_")
    target_compile_definitions(${tgt} PRIVATE
      AIM_TEST_DEFAULT_THREAD_COUNT=${AIM_TEST_THREAD_COUNT}
      AIM_TEST_DEFAULT_BLAS_THREAD_COUNT=${AIM_TEST_BLAS_THREAD_COUNT}
      AIM_TEST_THREAD_RESERVATION=${AIM_TEST_THREAD_RESERVATION}
      AIM_TEST_BLAS_THREAD_RESERVATION=${AIM_TEST_BLAS_THREAD_COUNT})
  endif()
endforeach()

get_property(AIM_ALL_TESTS DIRECTORY PROPERTY TESTS)
# the ISO-only tree compiles the library and the hosted copy a second time, on the workers of the build
list(APPEND AIM_SLOW_TESTS c_iso_only_build c_iso_only_smoke)
list(APPEND _aim_worker_tests c_iso_only_build)
# Read AIM_TEST_THREAD_COUNT and AIM_TEST_BLAS_THREAD_COUNT from the environment at CTest run time,
# falling back to the configured min(8, CPUs) defaults when unset.
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/CTestCustom.cmake"
"# Generated by CMakeLists.txt (Copyright (C) 2026 Eric C. Brown)\n"
"if(\"\$ENV{AIM_TEST_THREAD_COUNT}\" STREQUAL \"\")\n"
"  set(_aim_rt_threads \"${AIM_TEST_THREAD_COUNT}\")\n"
"else()\n"
"  set(_aim_rt_threads \"\$ENV{AIM_TEST_THREAD_COUNT}\")\n"
"endif()\n"
"if(NOT _aim_rt_threads MATCHES \"^[0-9]+$\")\n"
"  message(FATAL_ERROR \"AIM_TEST_THREAD_COUNT must be a positive integer <= INT32_MAX (got '\${_aim_rt_threads}')\")\n"
"endif()\n"
"string(REGEX REPLACE \"^0+\" \"\" _aim_rt_threads \"\${_aim_rt_threads}\")\n"
"string(LENGTH \"\${_aim_rt_threads}\" _aim_rt_threads_digits)\n"
"if(_aim_rt_threads STREQUAL \"\")\n"
"  message(FATAL_ERROR \"AIM_TEST_THREAD_COUNT must be a positive integer <= INT32_MAX\")\n"
"elseif(_aim_rt_threads_digits GREATER 10)\n"
"  message(FATAL_ERROR \"AIM_TEST_THREAD_COUNT must be a positive integer <= INT32_MAX\")\n"
"elseif(_aim_rt_threads GREATER 2147483647)\n"
"  message(FATAL_ERROR \"AIM_TEST_THREAD_COUNT must be a positive integer <= INT32_MAX\")\n"
"endif()\n"
"if(\"\$ENV{AIM_TEST_BLAS_THREAD_COUNT}\" STREQUAL \"\")\n"
"  set(_aim_rt_blas_threads \"${AIM_TEST_BLAS_THREAD_COUNT}\")\n"
"else()\n"
"  set(_aim_rt_blas_threads \"\$ENV{AIM_TEST_BLAS_THREAD_COUNT}\")\n"
"endif()\n"
"if(NOT _aim_rt_blas_threads MATCHES \"^[0-9]+$\")\n"
"  message(FATAL_ERROR \"AIM_TEST_BLAS_THREAD_COUNT must be a positive integer <= INT32_MAX (got '\${_aim_rt_blas_threads}')\")\n"
"endif()\n"
"string(REGEX REPLACE \"^0+\" \"\" _aim_rt_blas_threads \"\${_aim_rt_blas_threads}\")\n"
"string(LENGTH \"\${_aim_rt_blas_threads}\" _aim_rt_blas_threads_digits)\n"
"if(_aim_rt_blas_threads STREQUAL \"\")\n"
"  message(FATAL_ERROR \"AIM_TEST_BLAS_THREAD_COUNT must be a positive integer <= INT32_MAX\")\n"
"elseif(_aim_rt_blas_threads_digits GREATER 10)\n"
"  message(FATAL_ERROR \"AIM_TEST_BLAS_THREAD_COUNT must be a positive integer <= INT32_MAX\")\n"
"elseif(_aim_rt_blas_threads GREATER 2147483647)\n"
"  message(FATAL_ERROR \"AIM_TEST_BLAS_THREAD_COUNT must be a positive integer <= INT32_MAX\")\n"
"endif()\n"
"set(ENV{AIM_TEST_THREAD_COUNT} \"\${_aim_rt_threads}\")\n"
"set(ENV{AIM_TEST_BLAS_THREAD_COUNT} \"\${_aim_rt_blas_threads}\")\n"
"set(ENV{OMP_NUM_THREADS} \"\${_aim_rt_threads}\")\n"
"set(ENV{OPENBLAS_NUM_THREADS} \"\${_aim_rt_blas_threads}\")\n"
"set(ENV{MKL_NUM_THREADS} \"\${_aim_rt_blas_threads}\")\n"
"set(ENV{BLIS_NUM_THREADS} \"\${_aim_rt_blas_threads}\")\n"
"set(ENV{VECLIB_MAXIMUM_THREADS} \"\${_aim_rt_blas_threads}\")\n"
)

foreach(t IN LISTS AIM_ALL_TESTS)
  # A case that leaves a check out (no HDF5, a fixture that is not there, one worker where two are compared) says so on
  # stderr and exits 77 (tests/aim_test_skip.h): CTest lists it as Skipped, not Passed, and the release record counts them.
  set_tests_properties(${t} PROPERTIES SKIP_RETURN_CODE 77)
  if(t MATCHES "^(vm_|bench_)") # VM targets and benchmarks keep their own labels and pools
    continue()
  endif()
  string(REGEX REPLACE "_hosted$" "" t_pair "${t}")
  set(_workers 1)
  set(_aim_serial TRUE)
  set(_omp_serial TRUE)
  set(_aim_pool "")
  set(_blas_pool "")
  if(t_pair IN_LIST _aim_worker_tests OR t_pair MATCHES "^c_(basin_exact|density_basins|multipole_approx_density)_")
    set(_workers "${AIM_TEST_THREAD_RESERVATION}")
    set(_aim_serial FALSE)
    set(_omp_serial FALSE)
  elseif(t_pair STREQUAL "c_basins_ethane")
    # The test caps its two independent ray jobs at two OpenMP workers. Without
    # OpenMP it uses the serial fallback and retains the one-worker reservation.
    if(AIM_ENABLE_OPENMP AND OpenMP_C_FOUND)
      set(_workers 2)
      set(_aim_serial FALSE)
      set(_omp_serial FALSE)
    endif()
  elseif(t_pair IN_LIST _aim_configurable_worker_tests)
    set(_workers "${AIM_TEST_THREAD_RESERVATION}")
    set(_aim_serial FALSE)
    set(_omp_serial FALSE)
  elseif(t_pair MATCHES "^(c_example_h2_bie|c_h5|c_basin_guide)$")
    set(_workers "${AIM_TEST_THREAD_RESERVATION}")
    set(_aim_serial FALSE)
    set(_omp_serial FALSE)
  elseif(t_pair STREQUAL "c_example_keith_bader_revisited")
    set(_workers "${AIM_TEST_THREAD_RESERVATION}")
    set(_aim_serial FALSE)
    set(_omp_serial TRUE)
  elseif(t_pair IN_LIST AIM_KB_SPLIT_TESTS)
    # A piece has a pool of its own, small enough for several pieces to share the processors that CTest has (the full run owns
    # the whole configured pool): its WORKERS (section 6), at most the configured AIM_TEST_THREAD_COUNT, and AIM_TEST_THREAD_COUNT
    # is set to that for the piece below. Nested OpenMP and BLAS stay serial, as for the full run.
    get_property(_aim_pool GLOBAL PROPERTY AIM_KB_WORKERS_${t_pair})
    if(NOT _aim_pool)
      set(_aim_pool "${AIM_KB_PIECE_WORKERS}")
    endif()
    if(_aim_pool GREATER AIM_TEST_THREAD_COUNT)
      set(_aim_pool "${AIM_TEST_THREAD_COUNT}")
    endif()
    set(_workers "${_aim_pool}")
    set(_aim_serial FALSE)
    set(_omp_serial TRUE)
  elseif(t_pair IN_LIST AIM_CORPUS_SPLIT_TESTS)
    # The pool of a piece of the corpus test, as for a piece of the example above: its WORKERS (section 5), at most the configured
    # AIM_TEST_THREAD_COUNT, which is set to that for the piece below. Nested OpenMP and BLAS stay serial.
    get_property(_aim_pool GLOBAL PROPERTY AIM_CORPUS_WORKERS_${t_pair})
    if(NOT _aim_pool)
      set(_aim_pool "${AIM_CORPUS_PIECE_WORKERS}")
    endif()
    if(_aim_pool GREATER AIM_TEST_THREAD_COUNT)
      set(_aim_pool "${AIM_TEST_THREAD_COUNT}")
    endif()
    set(_workers "${_aim_pool}")
    set(_aim_serial FALSE)
    set(_omp_serial TRUE)
  elseif(t_pair MATCHES "^(manual_series_verify|c_manual_provenance|c_cli_modes)$")
    set(_workers 2)
    set(_omp_serial FALSE)
  endif()
  # Eigenproblems in the modular solver use BLAS as their parallel kernel.
  # When AIM instead owns the outer worker pool, nested BLAS stays serial.
  set(_blas_serial TRUE)
  if(t MATCHES "^(c_manual_provenance|manual_series_verify|manual_provenance_verify)$")
    set(_workers "${AIM_TEST_THREAD_RESERVATION}")
    set(_aim_serial FALSE)
    set(_omp_serial FALSE)
  elseif(t_pair MATCHES "^(c_linalg|c_lp64_ilp64|c_eigensolvers|c_fci_dirac|c_fci_dirac_clamped|c_fci_london|c_fci_neo_nq|c_fci_dirac_shielding|c_ion_nr_fundamental|c_ion_precision|c_test_threads_blas)$"
         AND NOT t STREQUAL "c_linalg_hosted_internal")
    set(_workers "${AIM_TEST_BLAS_THREAD_COUNT}")
    set(_blas_serial FALSE)
    set(_omp_serial TRUE)
    set(_aim_serial TRUE)
  elseif(t_pair MATCHES "^c_example_kb_p4_(H2p|HDp)$")
    # Part IV (aim_eval_h2p_hd_series) parallelizes through BLAS/LAPACK rather than aim_parallel_for.
    set(_blas_pool 4)
    if(_blas_pool GREATER AIM_TEST_BLAS_THREAD_COUNT)
      set(_blas_pool "${AIM_TEST_BLAS_THREAD_COUNT}")
    endif()
    set(_workers "${_blas_pool}")
    set(_blas_serial FALSE)
    set(_omp_serial TRUE)
    set(_aim_serial TRUE)
    set(_aim_pool "")
  endif()
  if(t_pair STREQUAL "c_example_keith_bader_revisited")
    # The example owns the configured AIM pool; nested OpenMP and BLAS stay
    # serial so 32/256-worker runs do not multiply into oversized thread teams.
    set(_omp_serial TRUE)
  endif()
  if(AIM_LINALG_PROVIDER MATCHES "OpenBLAS" AND
     t_pair MATCHES "^(c_fci_stark|c_fci_eto_jets|c_fci_pair_archive|c_fci_joint_shielding|c_h2p_lchem|c_params_subsystems)$")
    # These tests select their AIM/OpenMP workers explicitly. Initialize the
    # default OpenMP team to one for providers that use it as the BLAS count.
    set(_omp_serial TRUE)
  endif()
  # These modular CLI tests start a child with --cpus 2; reserve the same two
  # processors even when the enclosing CTest invocation is scheduled in parallel.
  if(t IN_LIST _aim_cli_two_processor_tests)
    set(_workers 2)
  endif()
  if(t_pair STREQUAL "c_params_subsystems" AND _workers GREATER 4)
    set(_workers 4)
  endif()
  if(t_pair MATCHES "^(c_response_si|c_vxc_pair|c_sym_pairs)$")
    # Each test owns its configured AIM or outer worker pool; nested OpenMP and BLAS stay serial.
    set(_omp_serial TRUE)
  endif()
  set_tests_properties(${t} PROPERTIES PROCESSORS "${_workers}")
  if(_blas_serial)
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "OPENBLAS_NUM_THREADS=1"
                 "MKL_NUM_THREADS=1" "BLIS_NUM_THREADS=1" "VECLIB_MAXIMUM_THREADS=1")
  endif()
  if(_aim_serial)
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "AIM_TEST_THREAD_COUNT=1")
  endif()
  if(_aim_pool)
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "AIM_TEST_THREAD_COUNT=${_aim_pool}")
  endif()
  if(_blas_pool)
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "OPENBLAS_NUM_THREADS=${_blas_pool}"
                 "MKL_NUM_THREADS=${_blas_pool}" "BLIS_NUM_THREADS=${_blas_pool}" "VECLIB_MAXIMUM_THREADS=${_blas_pool}")
  endif()
  if(_omp_serial)
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=1")
  elseif(t_pair STREQUAL "c_cli_modes")
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=2")
  endif()
  # exactly one of the four (the order decides a name that is in two lists)
  set(_aim_label quick)
  if(t_pair IN_LIST AIM_EXPERIMENTAL_TESTS)
    set(_aim_label experimental)
  elseif(t_pair IN_LIST AIM_LONG_TESTS)
    set(_aim_label long)
  elseif(t_pair IN_LIST AIM_SLOW_TESTS)
    set(_aim_label slow)
  endif()
  set_property(TEST ${t} APPEND PROPERTY LABELS ${_aim_label})
  if(NOT _aim_label STREQUAL "quick")
    get_test_property(${t} TIMEOUT t_timeout)
    if(NOT t_timeout)
      set_tests_properties(${t} PROPERTIES TIMEOUT 10800)
    endif()
  endif()
  if(t MATCHES "_hosted$")
    set_property(TEST ${t} APPEND PROPERTY LABELS hosted)
  endif()
  if(AIM_ENABLE_COVERAGE)
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "LLVM_PROFILE_FILE=${CMAKE_CURRENT_BINARY_DIR}/coverage/${t}.%p.profraw")
  endif()
endforeach()
