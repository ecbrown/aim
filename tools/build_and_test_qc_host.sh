#!/usr/bin/env sh
# tools/build_and_test_qc_host.sh — Configure, Build (RelWithDebInfo), & Test External QC Host
# Usage: sh tools/build_and_test_qc_host.sh --slug SLUG --src-dir DIR --build-dir DIR --aim-build DIR [options]
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

set -eu

PATH="/opt/local/bin:/usr/local/bin:/usr/pkg/bin:${PATH}"
export PATH
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
. "${SCRIPT_DIR}/qc_report.sh"

SLUG=""
SRC_DIR=""
BUILD_DIR=""
AIM_BUILD_DIR=""
BUILD_TYPE="RelWithDebInfo"
JOBS=1
TEST_JOBS="${AIM_CTEST_JOBS:-1}"
CC_PREF="${CC:-}"
CXX_PREF="${CXX:-}"
FC_PREF="${FC:-}"
ACTION="all"
STAGE_ONLY=0
TEST_SCOPE=bridge

while [ "$#" -gt 0 ]; do
    case "$1" in
        --slug)       SLUG="$2"; shift 2 ;;
        --src-dir)    SRC_DIR="$2"; shift 2 ;;
        --build-dir)  BUILD_DIR="$2"; shift 2 ;;
        --aim-build)  AIM_BUILD_DIR="$2"; shift 2 ;;
        --build-type) BUILD_TYPE="$2"; shift 2 ;;
        --jobs|-j)    JOBS="$2"; shift 2 ;;
        --cc)         CC_PREF="$2"; shift 2 ;;
        --cxx)        CXX_PREF="$2"; shift 2 ;;
        --fc)         FC_PREF="$2"; shift 2 ;;
        --action)     ACTION="$2"; shift 2 ;;
        --test-scope) TEST_SCOPE="$2"; shift 2 ;;
        --stage-only) STAGE_ONLY=1; shift 1 ;;
        *) echo "Unknown flag: $1" >&2; exit 2 ;;
    esac
done

if [ -z "${SLUG}" ] || [ -z "${SRC_DIR}" ] || [ -z "${BUILD_DIR}" ]; then
    echo "ERROR: --slug, --src-dir, and --build-dir are required" >&2
    exit 2
fi
qc_check_jobs "${JOBS}"
qc_check_jobs "${TEST_JOBS}"
case "${TEST_SCOPE}" in bridge|native) ;; *) echo 'Expected bridge or native for --test-scope' >&2; exit 2 ;; esac
SRC_DIR=$(CDPATH= cd -- "${SRC_DIR}" && pwd)

if [ -z "${CC_PREF}" ]; then
    if command -v clang >/dev/null 2>&1; then CC_PREF="clang"; elif command -v gcc >/dev/null 2>&1; then CC_PREF="gcc"; else CC_PREF="cc"; fi
fi
if [ -z "${CXX_PREF}" ]; then
    case "${CC_PREF##*/}" in
        *clang*) CXX_PREF="$(printf '%s\n' "${CC_PREF}" | sed 's/clang\([^/]*\)$/clang++\1/')" ;;
        *gcc*) CXX_PREF="$(printf '%s\n' "${CC_PREF}" | sed 's/gcc\([^/]*\)$/g++\1/')" ;;
        *) CXX_PREF="c++" ;;
    esac
fi
if [ -z "${FC_PREF}" ]; then
    if command -v gfortran >/dev/null 2>&1; then
        FC_PREF="gfortran"
    elif command -v gfortran-mp-14 >/dev/null 2>&1; then
        FC_PREF="gfortran-mp-14"
    elif command -v flang >/dev/null 2>&1; then
        FC_PREF="flang"
    fi
fi

mkdir -p "${BUILD_DIR}"
BUILD_DIR=$(CDPATH= cd -- "${BUILD_DIR}" && pwd)
REPORT_JSON="${BUILD_DIR}/qc_host_report.json"
SOURCE_REVISION=$(git -C "${SRC_DIR}" rev-parse --verify HEAD 2>/dev/null || true)
AIM_BUNDLE_DIR=""
AIM_BUNDLE_SOURCE_SHA=""
AIM_BUNDLE_HEADER_SHA=""
PYBERTHA_RUNTIME_DIR="${AIM_PYBERTHA_RUNTIME_DIR:-${SRC_DIR}/lib}"
PYBERTHA_PYTHON="${AIM_PYBERTHA_PYTHON:-python3}"
PYBERTHA_BRIDGE_SRC="${BUILD_DIR}/pybertha-bridge-src"
PYBERTHA_BRIDGE_BUILD="${BUILD_DIR}/pybertha-bridge"
PYBERTHA_RUNTIME_MANIFEST="${BUILD_DIR}/pybertha-runtime.sha256"
PYSCF_PYTHON="${AIM_PYSCF_PYTHON:-python3}"

case "${SLUG}" in
    dirac|chronusq|openlowdin|bagel|pybertha|pyscf|madness)
        if [ -n "${AIM_BUILD_DIR}" ] && [ "${STAGE_ONLY}" -eq 0 ]; then
            AIM_BUNDLE_DIR=$(CDPATH= cd -- "${AIM_BUILD_DIR}/hosted" && pwd) || exit 1
            if [ ! -f "${AIM_BUNDLE_DIR}/aim.c" ] || [ ! -f "${AIM_BUNDLE_DIR}/aim.h" ]; then
                echo "ERROR: Hosted AIM source and header are required in ${AIM_BUNDLE_DIR}" >&2
                exit 1
            fi
            # the same gate as the vendoring script: a bundle that is stale against its sources is not built into a host
            sh "${SCRIPT_DIR}/vendor_hosted_aim.sh" --check --build-dir "${AIM_BUILD_DIR}" || exit 1
            AIM_BUNDLE_SOURCE_SHA=$(cmake -E sha256sum "${AIM_BUNDLE_DIR}/aim.c")
            AIM_BUNDLE_SOURCE_SHA=${AIM_BUNDLE_SOURCE_SHA%% *}
            AIM_BUNDLE_HEADER_SHA=$(cmake -E sha256sum "${AIM_BUNDLE_DIR}/aim.h")
            AIM_BUNDLE_HEADER_SHA=${AIM_BUNDLE_HEADER_SHA%% *}
        fi
        ;;
esac

write_report() {
    st="$1"
    bsys="$2"
    ttot="$3"
    tpas="$4"
    tfai="$5"
    note="$6"
    printf '{\n  "slug": %s,\n  "status": "%s",\n  "build_system": "%s",\n  "source_revision": %s,\n  "aim_hosted_c_sha256": %s,\n  "aim_hosted_h_sha256": %s,\n  "build_type": %s,\n  "cc": %s,\n  "cxx": %s,\n  "fc": %s,\n  "jobs": %s,\n  "tests_total": %s,\n  "tests_passed": %s,\n  "tests_failed": %s,\n  "notes": %s\n}\n' \
        "$(qc_json_string "${SLUG}")" "${st}" "${bsys}" "$(qc_json_string "${SOURCE_REVISION}")" \
        "$(qc_json_string "${AIM_BUNDLE_SOURCE_SHA}")" "$(qc_json_string "${AIM_BUNDLE_HEADER_SHA}")" \
        "$(qc_json_string "${BUILD_TYPE}")" \
        "$(qc_json_string "${CC_PREF}")" "$(qc_json_string "${CXX_PREF}")" "$(qc_json_string "${FC_PREF:-none}")" \
        "${JOBS}" "${ttot}" "${tpas}" "${tfai}" "$(qc_json_string "${note}")" > "${REPORT_JSON}.tmp.$$" &&
        mv -f "${REPORT_JSON}.tmp.$$" "${REPORT_JSON}"
}

if [ "${STAGE_ONLY}" -eq 1 ]; then
    write_report "staged_only" "git" 0 0 0 "AIM_QC_STAGE_ONLY=ON"
    exit 0
fi

BSYS="unknown"
if [ "${SLUG}" = "openlowdin" ] && [ -x "${SRC_DIR}/configure" ]; then
    BSYS="openlowdin"
elif [ "${SLUG}" = "bagel" ] && [ -f "${SRC_DIR}/configure.ac" ]; then
    BSYS="bagel"
elif [ "${SLUG}" = "pybertha" ] && [ -f "${SRC_DIR}/pybertha/pybertha.py" ]; then
    BSYS="pybertha"
elif [ "${SLUG}" = "pyscf" ] && [ -f "${SRC_DIR}/pyscf/lib/CMakeLists.txt" ]; then
    BSYS="pyscf"
elif [ "${SLUG}" = "elk" ] && [ -f "${SRC_DIR}/make.inc" ]; then
    BSYS="elk"
elif [ -f "${SRC_DIR}/CMakeLists.txt" ]; then
    BSYS="cmake"
elif [ -f "${SRC_DIR}/meson.build" ]; then
    BSYS="meson"
elif [ -f "${SRC_DIR}/Project.toml" ]; then
    BSYS="julia"
elif [ -f "${SRC_DIR}/pyproject.toml" ] || [ -f "${SRC_DIR}/setup.py" ]; then
    BSYS="python"
elif [ -f "${SRC_DIR}/configure.ac" ] || [ -f "${SRC_DIR}/configure" ] || [ -f "${SRC_DIR}/Makefile" ]; then
    BSYS="make"
fi

AIM_INC_DIR="$(CDPATH= cd -- "${SCRIPT_DIR}/../include" && pwd)"
MAKE_PREF=make
if command -v gmake >/dev/null 2>&1; then MAKE_PREF=gmake; fi
BAGEL_SRC="${BUILD_DIR}/bagel-src"
BAGEL_BUILD="${BAGEL_SRC}/build"

has_mkl_lp64() {
    [ -f "$1/lib/libmkl_intel_lp64.so" ] ||
    [ -f "$1/lib/intel64/libmkl_intel_lp64.so" ] ||
    [ -f "$1/lib/libmkl_intel_lp64.dylib" ]
}

do_configure() {
    case "${BSYS}" in
        elk)
            # Elk builds next to its source files. Keep this work tree under the build directory.
            work="${BUILD_DIR}/host-src"
            if [ ! -d "${work}/.git" ]; then
                git clone --no-checkout "${SRC_DIR}" "${work}" || return 1
            else
                git -C "${work}" fetch origin || return 1
            fi
            git -C "${work}" checkout --detach "${SOURCE_REVISION}"
            ;;
        pyscf)
            if [ -z "${AIM_BUNDLE_DIR}" ]; then
                echo "ERROR: The PySCF bridge requires the hosted AIM source (--aim-build)" >&2
                return 1
            fi
            if ! command -v "${PYSCF_PYTHON}" >/dev/null 2>&1; then
                echo "ERROR: PySCF Python interpreter not found: ${PYSCF_PYTHON}" >&2
                return 1
            fi
            pyscf_mkl=${MKLROOT:-/opt/intel/oneapi/mkl/latest}
            set -- -DBLA_SIZEOF_INTEGER=4
            if has_mkl_lp64 "${pyscf_mkl}"; then
                set -- "$@" -DBLA_VENDOR=Intel10_64lp_seq
            fi
            MKLROOT="${pyscf_mkl}" cmake -S "${SRC_DIR}/pyscf/lib" -B "${BUILD_DIR}" \
                "-DCMAKE_BUILD_TYPE=${BUILD_TYPE}" "-DCMAKE_C_COMPILER=${CC_PREF}" \
                "-DCMAKE_CXX_COMPILER=${CXX_PREF}" "-DAIM_AMALGAMATION_DIR=${AIM_BUNDLE_DIR}" \
                -DENABLE_AIM=ON -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON "$@" || return 1
            if ! grep -Fxq "AIM_AMALGAMATION_DIR:PATH=${AIM_BUNDLE_DIR}" "${BUILD_DIR}/CMakeCache.txt"; then
                echo "ERROR: The PySCF source did not configure the requested hosted AIM bundle" >&2
                return 1
            fi
            ;;
        pybertha)
            if [ ! -f "${PYBERTHA_RUNTIME_DIR}/bertha_wrapper.so" ]; then
                echo "ERROR: Set AIM_PYBERTHA_RUNTIME_DIR to a compatible BERTHA runtime with bertha_wrapper.so" >&2
                return 1
            fi
            if [ -z "${AIM_BUNDLE_DIR}" ]; then
                echo "ERROR: The PyBERTHA bridge requires the hosted AIM source (--aim-build)" >&2
                return 1
            fi
            if ! command -v "${PYBERTHA_PYTHON}" >/dev/null 2>&1; then
                echo "ERROR: PyBERTHA Python interpreter not found: ${PYBERTHA_PYTHON}" >&2
                return 1
            fi
            mkdir -p "${PYBERTHA_BRIDGE_SRC}/aim" "${BUILD_DIR}/scratch" || return 1
            cp "${SRC_DIR}/src/aim_direct_bridge.c" "${PYBERTHA_BRIDGE_SRC}/" || return 1
            sh "${SCRIPT_DIR}/vendor_hosted_aim.sh" --build-dir "${AIM_BUILD_DIR}" "${PYBERTHA_BRIDGE_SRC}/aim" || return 1
            (cd "${PYBERTHA_RUNTIME_DIR}" && cmake -E sha256sum ./*.so) > "${PYBERTHA_RUNTIME_MANIFEST}" || return 1
            cat > "${PYBERTHA_BRIDGE_SRC}/CMakeLists.txt" <<'PYBERTHA_CMAKE'
cmake_minimum_required(VERSION 3.20)
project(aim_pybertha_bridge LANGUAGES C)
find_package(HDF5 REQUIRED COMPONENTS C)
find_package(Threads REQUIRED)
find_package(LAPACK REQUIRED)
add_library(pybertha_aim SHARED aim_direct_bridge.c aim/aim.c)
add_executable(aim_pybertha_probe probe.c)
target_include_directories(aim_pybertha_probe PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/aim")
set_target_properties(pybertha_aim PROPERTIES C_STANDARD 17 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
set_target_properties(aim_pybertha_probe PROPERTIES C_STANDARD 17 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
target_compile_definitions(pybertha_aim PRIVATE AIM_DIRECT AIM_HAVE_HDF5
  AIM_HAVE_SYSTEM_BLAS_LAPACK=1 AIM_BLAS_LP64=1)
if("${BLAS_LIBRARIES}" MATCHES "libmkl_(intel|gf)_lp64")
  find_path(AIM_PYBERTHA_MKL_CBLAS_INCLUDE_DIR mkl_cblas.h
    HINTS "$ENV{MKLROOT}" PATH_SUFFIXES include)
  if(AIM_PYBERTHA_MKL_CBLAS_INCLUDE_DIR)
    include(CheckCSourceCompiles)
    include(CMakePushCheckState)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_INCLUDES "${AIM_PYBERTHA_MKL_CBLAS_INCLUDE_DIR}")
    set(CMAKE_REQUIRED_LIBRARIES LAPACK::LAPACK)
    unset(AIM_PYBERTHA_HAS_MKL_BATCH CACHE)
    check_c_source_compiles("#include <mkl_cblas.h>
      _Static_assert(sizeof(MKL_INT) == 4, \"LP64 MKL required\");
      int main(void) {
        cblas_dgemm_batch(CblasRowMajor, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
        return 0;
      }" AIM_PYBERTHA_HAS_MKL_BATCH)
    cmake_pop_check_state()
    if(AIM_PYBERTHA_HAS_MKL_BATCH)
      target_include_directories(pybertha_aim SYSTEM PRIVATE "${AIM_PYBERTHA_MKL_CBLAS_INCLUDE_DIR}")
      target_compile_definitions(pybertha_aim PRIVATE AIM_HAVE_MKL=1 AIM_HAVE_CBLAS_DGEMM_BATCH=1)
    endif()
  endif()
endif()
foreach(target pybertha_aim aim_pybertha_probe)
  target_compile_options(${target} PRIVATE
    "$<$<C_COMPILER_ID:GNU,Clang,AppleClang,IntelLLVM>:-Wall;-Wextra;-Wpedantic;-Werror;-Werror=vla;-ffp-contract=off>")
endforeach()
target_link_libraries(pybertha_aim PRIVATE HDF5::HDF5 Threads::Threads LAPACK::LAPACK)
target_link_libraries(aim_pybertha_probe PRIVATE pybertha_aim)
if(UNIX)
  target_link_libraries(pybertha_aim PRIVATE m)
  target_link_libraries(aim_pybertha_probe PRIVATE m)
endif()
PYBERTHA_CMAKE
            cp "${SCRIPT_DIR}/qc_pybertha_probe.c" "${PYBERTHA_BRIDGE_SRC}/probe.c" || return 1
            pybertha_mkl=${MKLROOT:-/opt/intel/oneapi/mkl/latest}
            set -- -DBLA_SIZEOF_INTEGER=4
            if has_mkl_lp64 "${pybertha_mkl}"; then
                set -- "$@" -DBLA_VENDOR=Intel10_64lp_seq
            fi
            MKLROOT="${pybertha_mkl}" cmake -S "${PYBERTHA_BRIDGE_SRC}" -B "${PYBERTHA_BRIDGE_BUILD}" \
                "-DCMAKE_BUILD_TYPE=${BUILD_TYPE}" "-DCMAKE_C_COMPILER=${CC_PREF}" "$@"
            ;;
        bagel)
            # Autoreconf writes generated files to the source directory.
            # Use a disposable checkout so the caller's branch stays intact.
            [ -n "${SOURCE_REVISION}" ] || return 1
            if [ ! -d "${BAGEL_SRC}/.git" ]; then
                git clone --no-checkout "${SRC_DIR}" "${BAGEL_SRC}" || return 1
            else
                git -C "${BAGEL_SRC}" fetch origin || return 1
            fi
            git -C "${BAGEL_SRC}" checkout --detach "${SOURCE_REVISION}" || return 1
            case "${BUILD_TYPE}" in
                RelWithDebInfo) host_opt="-O2 -g" ;;
                Release) host_opt="-O3" ;;
                Debug) host_opt="-O0 -g" ;;
                *) echo "Unsupported BAGEL build type: ${BUILD_TYPE}" >&2; return 1 ;;
            esac
            bagel_mpi=${AIM_BAGEL_MPI:-openmpi}
            bagel_cc=$(command -v mpicc) || return 1
            bagel_cxx=$(command -v mpicxx) || return 1
            bagel_mkl=${MKLROOT:-/opt/intel/oneapi/mkl/latest}
            bagel_mkl_lib="${bagel_mkl}/lib"
            bagel_iomp_lib="${ONEAPI_COMPILER_ROOT:-/opt/intel/oneapi/compiler/latest}/lib"
            bagel_cppflags=${CPPFLAGS:-}
            bagel_ldflags=${LDFLAGS:-}
            set -- "--with-mpi=${bagel_mpi}" --with-aim-h5=yes --prefix="${BUILD_DIR}/install"
            if [ -f "${bagel_mkl}/include/mkl.h" ] && [ -f "${bagel_mkl_lib}/libmkl_core.so" ] &&
               [ -f "${bagel_iomp_lib}/libiomp5.so" ]; then
                set -- "$@" --enable-mkl
                bagel_cppflags="${bagel_cppflags} -I${bagel_mkl}/include"
                bagel_ldflags="${bagel_ldflags} -L${bagel_mkl_lib} -L${bagel_iomp_lib} -Wl,-rpath,${bagel_mkl_lib} -Wl,-rpath,${bagel_iomp_lib}"
            elif [ -n "${FC_PREF}" ] && [ "$("${FC_PREF}" -print-file-name=libscalapack.so)" = libscalapack.so ]; then
                set -- "$@" --disable-scalapack
            fi
            if [ -n "${AIM_BUNDLE_DIR}" ]; then
                sh "${SCRIPT_DIR}/vendor_hosted_aim.sh" --build-dir "${AIM_BUILD_DIR}" "${BAGEL_SRC}/src/prop/aim_direct" || return 1
                set -- "$@" --enable-aim-direct
            fi
            (cd "${BAGEL_SRC}" && autoreconf -fi) || return 1
            mkdir -p "${BAGEL_BUILD}" || return 1
            (cd "${BAGEL_BUILD}" && CC="${bagel_cc}" CXX="${bagel_cxx}" FC="${FC_PREF}" \
                OMPI_CC="${CC_PREF}" OMPI_CXX="${CXX_PREF}" \
                CPPFLAGS="${bagel_cppflags}" LDFLAGS="${bagel_ldflags}" \
                CFLAGS="${CFLAGS:-${host_opt}}" CXXFLAGS="${CXXFLAGS:-${host_opt} -std=c++17}" \
                LIBS="${LIBS:--llapack -lblas}" "${BAGEL_SRC}/configure" "$@")
            ;;
        openlowdin)
            # This host's configure script rewrites subdirectory makefiles
            # and removes build/. Run it in a disposable build-tree clone.
            work="${BUILD_DIR}/host-src"
            if [ ! -d "${work}/.git" ]; then
                git clone --no-checkout "${SRC_DIR}" "${work}" || return 1
            else
                git -C "${work}" fetch origin || return 1
            fi
            revision=$(git -C "${SRC_DIR}" rev-parse HEAD) || return 1
            git -C "${work}" checkout --detach "${revision}" || return 1
            mkdir -p "${BUILD_DIR}/install" "${BUILD_DIR}/scratch" || return 1
            case "${BUILD_TYPE}" in
                RelWithDebInfo) opt=3 ;;
                Debug) opt=4 ;;
                Release) opt=1 ;;
                *) echo "Unsupported openLOWDIN build type: ${BUILD_TYPE}" >&2; return 1 ;;
            esac
            set -- -d -p "${BUILD_DIR}/install" -s "${BUILD_DIR}/scratch" \
                -o "${opt}" -f "${FC_PREF:-gfortran}" --enable-aim-wfx --enable-aim-h5
            openlowdin_mkl=${MKLROOT:-/opt/intel/oneapi/mkl/latest}
            if [ "$(uname -s)" = Linux ] && [ -f "${openlowdin_mkl}/include/mkl.h" ] &&
               has_mkl_lp64 "${openlowdin_mkl}" && grep -Fq -- '--lapack-type=' "${work}/configure"; then
                set -- "$@" --lapack-type=2
            else
                set -- "$@" -l "-llapack -lblas"
            fi
            if [ -n "${AIM_BUNDLE_DIR}" ]; then
                set -- "$@" --enable-aim-direct "--aim-amalgamation-dir=${AIM_BUNDLE_DIR}"
            fi
            (cd "${work}" && MKLROOT="${openlowdin_mkl}" ./configure "$@")
            ;;
        cmake)
            set -- -S "${SRC_DIR}" -B "${BUILD_DIR}" "-DCMAKE_BUILD_TYPE=${BUILD_TYPE}" \
                "-DCMAKE_C_COMPILER=${CC_PREF}" "-DCMAKE_CXX_COMPILER=${CXX_PREF}"
            if command -v ninja >/dev/null 2>&1; then set -- "$@" -G Ninja; fi
            if [ -n "${FC_PREF}" ]; then set -- "$@" "-DCMAKE_Fortran_COMPILER=${FC_PREF}"; fi
            if [ -n "${AIM_BUILD_DIR}" ]; then
                set -- "$@" "-DCMAKE_PREFIX_PATH=${AIM_BUILD_DIR}" "-DAIM_INCLUDE_DIR=${AIM_INC_DIR}" "-DAIM_LIB_DIR=${AIM_BUILD_DIR}"
            fi
            case "${SLUG}" in
                dirac)
                    set -- "$@" -DMKL_FLAG=off -DENABLE_BLAS=auto -DENABLE_LAPACK=auto \
                        -DBLAS_LANG=Fortran -DLAPACK_LANG=Fortran \
                        '-DMATH_LIB_SEARCH_ORDER=MKL;OPENBLAS;SYSTEM_NATIVE' \
                        -DENABLE_AIM_WFX=ON -DENABLE_AIM_H5=ON -DENABLE_HDF5=ON
                    if [ -z "${MKLROOT:-}" ] && [ -d /opt/intel/oneapi/mkl/latest/include ]; then
                        export MKLROOT=/opt/intel/oneapi/mkl/latest
                    fi
                    ;;
                chronusq) set -- "$@" -DCQ_ENABLE_MPI=OFF -DCQ_ENABLE_AIM_WFX=ON -DCQ_ENABLE_AIM_H5=ON ;;
                madness) set -- "$@" -DMADNESS_ENABLE_AIM_H5=ON -DBUILD_TESTING=ON ;;
                qcmaquis) set -- "$@" -DQCMAQUIS_TESTS=ON -DLAPACK_64_BIT=OFF ;;
                q_e) set -- "$@" -DQE_ENABLE_TEST=ON -DQE_ENABLE_AIM_H5=ON -DQE_ENABLE_AIM_WFX=ON ;;
                cp2k) set -- "$@" -DCP2K_USE_MPI=OFF -DCP2K_USE_HDF5=ON -DCP2K_ENABLE_AIM_H5=ON -DCP2K_ENABLE_AIM_WFX=ON ;;
                lsdalton)
                    if [ "${TEST_SCOPE}" = native ]; then set -- "$@" -DENABLE_LARGE_TEST=ON; fi
                    ;;
                *) set -- "$@" -DENABLE_AIM=ON -DUSE_AIM=ON ;;
            esac
            if [ -n "${AIM_BUNDLE_DIR}" ]; then
                set -- "$@" "-DAIM_AMALGAMATION_DIR=${AIM_BUNDLE_DIR}"
                case "${SLUG}" in
                    dirac) set -- "$@" -DENABLE_AIM_DIRECT=ON ;;
                    chronusq) set -- "$@" -DCQ_ENABLE_AIM_DIRECT=ON ;;
                    madness) set -- "$@" -DMADNESS_ENABLE_AIM_DIRECT=ON ;;
                esac
            fi
            CC="${CC_PREF}" CXX="${CXX_PREF}" FC="${FC_PREF}" cmake "$@"
            ;;
        meson)
            if command -v meson >/dev/null 2>&1; then
                CC="${CC_PREF}" CXX="${CXX_PREF}" meson setup "${BUILD_DIR}" "${SRC_DIR}" --buildtype=debugoptimized --wipe || \
                CC="${CC_PREF}" CXX="${CXX_PREF}" meson setup "${BUILD_DIR}" "${SRC_DIR}" --buildtype=debugoptimized
            else
                echo "meson not found on host $(uname -s)" >&2
                return 1
            fi
            ;;
        python)
            echo "Python/C-extension QC host configured in ${SRC_DIR}"
            return 0
            ;;
        julia)
            if command -v julia >/dev/null 2>&1; then
                julia --project="${SRC_DIR}" -e 'using Pkg; Pkg.instantiate()' || return 1
            else
                echo "julia not found on host $(uname -s)" >&2
                return 1
            fi
            ;;
        make)
            if [ ! -f "${SRC_DIR}/Makefile" ] && [ -x "${SRC_DIR}/configure" ]; then
                (cd "${BUILD_DIR}" && CC="${CC_PREF}" CXX="${CXX_PREF}" FC="${FC_PREF}" CFLAGS="-O2 -g" CXXFLAGS="-O2 -g" FFLAGS="-O2 -g" "${SRC_DIR}/configure")
            fi
            ;;
        *)
            echo "Unsupported build layout in ${SRC_DIR}" >&2
            return 1
            ;;
    esac
}

do_build() {
    case "${BSYS}" in
        elk)
            # Elk's hand-ordered Fortran sources require serial compilation.
            "${MAKE_PREF}" -C "${BUILD_DIR}/host-src" -j 1 "CC=${CC_PREF}" \
                'F90_OPTS=-O2 -g -fopenmp -ffpe-summary=none -Wno-lto-type-mismatch'
            ;;
        pybertha)
            cmake --build "${PYBERTHA_BRIDGE_BUILD}" --config "${BUILD_TYPE}" -j "${JOBS}"
            ;;
        bagel)
            OMPI_CC="${CC_PREF}" OMPI_CXX="${CXX_PREF}" "${MAKE_PREF}" -C "${BAGEL_BUILD}" -j "${JOBS}" && \
            OMPI_CC="${CC_PREF}" OMPI_CXX="${CXX_PREF}" "${MAKE_PREF}" -C "${BAGEL_BUILD}" install
            ;;
        openlowdin)
            make -C "${BUILD_DIR}/host-src" -j "${JOBS}" && make -C "${BUILD_DIR}/host-src" install
            ;;
        cmake|pyscf)
            cmake --build "${BUILD_DIR}" --config "${BUILD_TYPE}" -j "${JOBS}"
            ;;
        meson)
            meson compile -C "${BUILD_DIR}" -j "${JOBS}"
            ;;
        python)
            if command -v python3 >/dev/null 2>&1 && [ -f "${SRC_DIR}/setup.py" ]; then
                (cd "${SRC_DIR}" && CC="${CC_PREF}" CXX="${CXX_PREF}" CFLAGS="-O2 -g" python3 setup.py build_ext --inplace -j "${JOBS}")
            else
                echo "Pure python or editable build mode"
                return 0
            fi
            ;;
        julia)
            return 0
            ;;
        make)
            if [ -f "${BUILD_DIR}/Makefile" ]; then
                make -C "${BUILD_DIR}" -j "${JOBS}"
            elif [ -f "${SRC_DIR}/Makefile" ]; then
                make -C "${SRC_DIR}" -j "${JOBS}" CC="${CC_PREF}" CFLAGS="-O2 -g"
            else
                return 1
            fi
            ;;
        *) return 1 ;;
    esac
}

do_test() {
    t_log="${BUILD_DIR}/qc_test_output.log"
    rc=0
    case "${BSYS}" in
        elk)
            (cd "${BUILD_DIR}/host-src" || exit 1
             failures=0
             for checker in tests/test_*/elk.in; do
                 [ -f "${checker}" ] || exit 1
                 case_dir=${checker%/elk.in}
                 printf '\nRunning Elk %s\n' "${case_dir}"
                 if ! (cd "${case_dir}" && OMP_STACKSIZE=128M ../../src/elk > test.log 2>&1) ||
                     grep -q 'Error' "${case_dir}/test.log"; then
                     cat "${case_dir}/test.log"
                     failures=$((failures + 1))
                 fi
             done
             printf '\n%d Elk native cases failed\n' "${failures}"
             [ "${failures}" -eq 0 ]) > "${t_log}" 2>&1 || rc=$?
            ;;
        pyscf)
            mkdir -p "${BUILD_DIR}/scratch" || return 1
            run=$(mktemp -d "${BUILD_DIR}/scratch/pyscf.XXXXXXXX") || return 1
            (
                cd "${run}" || exit 1
                export TMPDIR="${run}" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="${SRC_DIR}"
                export PYSCF_TMPDIR="${run}" PYSCF_CONFIG_FILE=/dev/null
                export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${JOBS}}" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
                if [ "${TEST_SCOPE}" = native ]; then
                    exec "${PYSCF_PYTHON}" -m pytest -c "${SRC_DIR}/pytest.ini" "${SRC_DIR}/pyscf"
                fi
                "${PYSCF_PYTHON}" -c 'from pyscf.aim import get_version; print("PySCF direct AIM", get_version())' || exit 1
                "${PYSCF_PYTHON}" -m unittest -v \
                    pyscf.aim.test.test_aim_bridge.TestPySCFAIMBridge.test_libaim_abi_and_keith_1_to_84_wfx3 \
                    pyscf.tools.test.test_aimh5_format.KnownValues.test_4c_dhf_and_krcasscf_active_2rdm_roundtrip \
                    pyscf.tools.test.test_aimh5_format.KnownValues.test_4c_h2_zero_weight_root_survives_selected_state_roundtrip
            ) > "${t_log}" 2>&1 || rc=$?
            ;;
        pybertha)
            run=$(mktemp -d "${BUILD_DIR}/scratch/pybertha-water.XXXXXXXX") || return 1
            (
                cd "${PYBERTHA_RUNTIME_DIR}" || exit 1
                runtime_dir=$(pwd)
                cmake -E sha256sum ./*.so > "${run}/runtime.sha256" || exit 1
                cmp "${PYBERTHA_RUNTIME_MANIFEST}" "${run}/runtime.sha256" || exit 1
                cd "${run}" || exit 1
                cp "${SRC_DIR}/pybertha/input.inp" "${SRC_DIR}/pybertha/fitt2.inp" . || exit 1
                if [ "${TEST_SCOPE}" = native ]; then
                    export LD_LIBRARY_PATH="${runtime_dir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
                    export DYLD_LIBRARY_PATH="${runtime_dir}${DYLD_LIBRARY_PATH:+:${DYLD_LIBRARY_PATH}}"
                    export TMPDIR="${run}" PYTHONDONTWRITEBYTECODE=1
                    "${PYBERTHA_PYTHON}" -m unittest discover -s "${SRC_DIR}/testsrc" -p 'test_*.py' || exit 1
                    "${PYBERTHA_PYTHON}" "${SRC_DIR}/testsrc/pyberthareinittest.py" \
                        --wrapperso "${runtime_dir}/bertha_wrapper.so" --berthamodpath "${SRC_DIR}/src" || exit 1
                    printf 'Native water and export artifacts: %s\n' "${run}"
                    PYBERTHA_AIM_EXPORT_DIR="${run}" PYBERTHA_AIM_EXPORT_PREFIX=water \
                        "${PYBERTHA_PYTHON}" "${SRC_DIR}/pybertha/pybertha.py" \
                            --wrapperso "${runtime_dir}/bertha_wrapper.so" --modpaths "${SRC_DIR}/src" || exit 1
                    [ -s water.in.wfx ] || [ -s water.wfx ] || [ -s water.in.aimh5 ]
                    exit $?
                fi
                cat > native-density-points.csv <<'PYBERTHA_POINTS' || exit 1
# AIM_NATIVE_DENSITY_PROBES,1
point_id,x_bohr,y_bohr,z_bohr
p1,11,7,0.5
p2,10.5,7.5,0
p3,10,6.5,0
p4,11.5,8,0
PYBERTHA_POINTS
                cmake -E sha256sum input.inp fitt2.inp native-density-points.csv > input.sha256 || exit 1
                TMPDIR="${run}" PYTHONDONTWRITEBYTECODE=1 "${PYBERTHA_PYTHON}" -m unittest discover \
                    -s "${SRC_DIR}/testsrc" -p 'test_aim_*_export.py' || exit 1
                TMPDIR="${run}" PYTHONDONTWRITEBYTECODE=1 "${PYBERTHA_PYTHON}" -m unittest discover \
                    -s "${SRC_DIR}/testsrc" -p 'test_aim_native_probe.py' || exit 1
                LD_LIBRARY_PATH="${runtime_dir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}" \
                DYLD_LIBRARY_PATH="${runtime_dir}${DYLD_LIBRARY_PATH:+:${DYLD_LIBRARY_PATH}}" \
                OMP_NUM_THREADS="${JOBS}" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
                PYTHONDONTWRITEBYTECODE=1 PYBERTHA_AIM_EXPORT_DIR="${run}" PYBERTHA_AIM_EXPORT_PREFIX=water \
                    "${PYBERTHA_PYTHON}" "${SRC_DIR}/pybertha/pybertha.py" --inputfile input.inp --fittfile fitt2.inp \
                    --wrapperso "${runtime_dir}/bertha_wrapper.so" --modpaths "${SRC_DIR}/src" \
                    --aim-native-density-probe-input native-density-points.csv \
                    --aim-native-density-probe-output native-density-results.csv \
                    --aim-native-orbital-density-probe-output native-orbital-density-results.csv || exit 1
                [ -s water.in.wfx ] && [ -s water.in.aimh5 ] && [ -s native-density-results.csv ] && \
                    [ -s native-orbital-density-results.csv ] || exit 1
                cmake -E sha256sum water.in.wfx water.in.aimh5 native-density-results.csv \
                    native-orbital-density-results.csv > export.sha256 || exit 1
                printf 'Native/export smoke artifacts %s\n' "${run}"
                "${PYBERTHA_BRIDGE_BUILD}/aim_pybertha_probe" water.in.wfx water.in.aimh5 \
                    native-density-points.csv native-density-results.csv native-orbital-density-results.csv
            ) > "${t_log}" 2>&1 || rc=$?
            ;;
        bagel)
            (OMPI_CC="${CC_PREF}" OMPI_CXX="${CXX_PREF}" \
             "${MAKE_PREF}" -C "${BAGEL_BUILD}/src" -j "${JOBS}" TestSuite && \
             cd "${BAGEL_BUILD}/src" && ./TestSuite --log_level=test_suite) > "${t_log}" 2>&1 || rc=$?
            ;;
        openlowdin)
            # Run each upstream reference test and retain its own exit code.
            # The upstream summary can miss an early Python exception.
            (cd "${BUILD_DIR}/host-src/test" || exit 1
             cp fchk/*.fchk . || exit 1
             failures=0
             for checker in ./*.py; do
                 [ "${checker}" != "./lowdinTestFunctions.py" ] || continue
                 [ -f "${checker}" ] || exit 1
                 printf '\nRunning %s\n' "${checker}"
                 if ! python3 "${checker}" "${BUILD_DIR}/install/openlowdin"; then
                     [ "${TEST_SCOPE}" = native ] || exit 1
                     failures=$((failures + 1))
                 fi
             done
             printf '\n%d openLOWDIN test scripts failed\n' "${failures}"
             [ "${failures}" -eq 0 ]) > "${t_log}" 2>&1 || rc=$?
            ;;
        cmake)
            set --
            if ctest --help | grep -Fq -- --output-junit; then
                set -- --output-junit "${BUILD_DIR}/qc_native_tests.xml"
            fi
            if [ "${SLUG}" = cp2k ]; then
                python3 "${SRC_DIR}/tests/do_regtest.py" "${BUILD_DIR}/bin" ssmp \
                    --mpiranks 1 --ompthreads "${OMP_NUM_THREADS:-1}" --maxtasks "${TEST_JOBS}" \
                    --workbasedir "${BUILD_DIR}/regtesting" --cp2kdatadir "${SRC_DIR}/data" \
                    > "${t_log}" 2>&1 || rc=$?
            else
                ctest --test-dir "${BUILD_DIR}" -C "${BUILD_TYPE}" -j "${TEST_JOBS}" \
                    --output-on-failure --no-tests=error "$@" > "${t_log}" 2>&1 || rc=$?
            fi
            ;;
        meson)
            meson test -C "${BUILD_DIR}" --num-processes "${TEST_JOBS}" > "${t_log}" 2>&1 || rc=$?
            ;;
        python)
            if command -v pytest >/dev/null 2>&1; then
                (cd "${SRC_DIR}" && PYTHONPATH="${SRC_DIR}:${PYTHONPATH:-}" pytest -q -k aim) > "${t_log}" 2>&1 || rc=$?
            else
                (cd "${SRC_DIR}" && PYTHONPATH="${SRC_DIR}:${PYTHONPATH:-}" python3 -m unittest discover -s tests) > "${t_log}" 2>&1 || rc=$?
            fi
            ;;
        julia)
            julia --project="${SRC_DIR}" -e 'using Pkg; Pkg.test()' > "${t_log}" 2>&1 || rc=$?
            ;;
        make)
            test_dir="${BUILD_DIR}"
            [ -f "${test_dir}/Makefile" ] || test_dir="${SRC_DIR}"
            test_target=test
            if grep -Eq '^check[[:space:]]*:' "${test_dir}/Makefile"; then test_target=check; fi
            make -C "${test_dir}" "${test_target}" > "${t_log}" 2>&1 || rc=$?
            ;;
        *) echo "No tests defined for ${BSYS}" > "${t_log}"; rc=1 ;;
    esac
    cat "${t_log}" 2>/dev/null || true

    ttot=null; tpas=null; tfai=null
    if grep -qE "tests passed.*out of" "${t_log}" 2>/dev/null; then
        ttot="$(grep -E "tests passed.*out of" "${t_log}" | tail -n 1 | sed -E 's/.*out of ([0-9]+).*/\1/')"
        tfai="$(grep -E "tests passed.*out of" "${t_log}" | tail -n 1 | sed -E 's/.* ([0-9]+) tests failed.*/\1/')"
        [ -z "${tfai}" ] && tfai=0
        tpas=$((ttot - tfai))
    elif [ "${BSYS}" = cmake ] && grep -Fq 'No tests were found' "${t_log}"; then
        ttot=0; tpas=0; tfai=0
    fi
    if [ "${rc}" -eq 0 ]; then
        write_report "passed" "${BSYS}" "${ttot}" "${tpas}" "${tfai}" "Build and test suite passed (${BUILD_TYPE})"
    else
        write_report "test_failed" "${BSYS}" "${ttot}" "${tpas}" "${tfai}" "Build succeeded (${BUILD_TYPE}); test suite returned ${rc}"
    fi
    return "${rc}"
}

case "${ACTION}" in
    configure)
        if do_configure; then
            write_report "configured" "${BSYS}" 0 0 0 "Configured (${BUILD_TYPE})"
        else
            write_report "configure_failed" "${BSYS}" 0 0 0 "Configure failed on $(uname -s)/$(uname -m)"
            exit 1
        fi
        ;;
    build)
        if do_build; then
            write_report "built" "${BSYS}" 0 0 0 "Built (${BUILD_TYPE})"
        else
            write_report "build_failed" "${BSYS}" 0 0 0 "Build failed on $(uname -s)/$(uname -m)"
            exit 1
        fi
        ;;
    test)
        do_test
        ;;
    all)
        if ! do_configure; then
            write_report "configure_failed" "${BSYS}" 0 0 0 "Configure failed"
            exit 1
        fi
        if ! do_build; then
            write_report "build_failed" "${BSYS}" 0 0 0 "Build failed"
            exit 1
        fi
        do_test
        ;;
    *)
        echo "Unknown action: ${ACTION}" >&2
        exit 2
        ;;
esac
