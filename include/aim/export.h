/*
 * aim/export.h — Visibility macros, versions, enums & status codes
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_EXPORT_H
#define AIM_EXPORT_H

/* Floating-point model. aim needs IEEE 754 arithmetic evaluated as the source states it: its isfinite() guards, the NaN
 * that marks a value that was not computed, its error bounds and the identity of bits between derivative orders do not
 * survive a fast-math model, which may assume that no NaN or infinity occurs, reorder sums and flush subnormals
 * (CONVENTIONS.md Section 1.5). A translation unit that includes this header, as the hosted aim.h and aim.c do, is
 * refused under -ffast-math, -Ofast and -ffinite-math-only (GCC, clang, clang-cl, icx: __FAST_MATH__, and
 * __FINITE_MATH_ONLY__ when it is 1) and under /fp:fast (MSVC, clang-cl and icx: _M_FP_FAST).
 * icx is refused in its default model, which is fast: it defines __NO_MATH_ERRNO__ (Linux and Windows) and, on Windows,
 * _M_FP_FAST, which none of its models -fp-model=precise, strict and consistent (/fp:precise, /fp:strict) defines. Build
 * with /fp:precise on Windows or -fp-model=precise on Linux; the CMake build passes it to every target. Options that
 * define no macro (-funsafe-math-optimizations, -fassociative-math, -ffp-model=fast) are rejected by the CMake build and
 * are not allowed in a host's build of aim.c either; so is contraction across statements: compile with -ffp-contract=off
 * (the sources also ask for it with #pragma STDC FP_CONTRACT OFF, #pragma GCC optimize and #pragma fp_contract(off),
 * which an explicit -ffp-contract=fast overrides). The macros of each compiler and mode are in
 * tests/data/fp_model_table.txt. */
#if defined(__INTEL_LLVM_COMPILER) && (defined(__NO_MATH_ERRNO__) || defined(_M_FP_FAST))
#  error "aim requires IEEE floating point: icx's default floating-point model is fast. Build with /fp:precise on Windows or -fp-model=precise on Linux (CONVENTIONS.md Section 1.5)"
#elif (defined(__FAST_MATH__) && (__FAST_MATH__ + 0)) || (defined(__FINITE_MATH_ONLY__) && (__FINITE_MATH_ONLY__ + 0)) || \
    defined(_M_FP_FAST)
#  error "aim requires IEEE floating point: do not compile with -ffast-math, -Ofast, -ffinite-math-only, -fp-model=fast or /fp:fast (CONVENTIONS.md Section 1.5)"
#endif

#include <stddef.h>
#include <stdint.h>

#include "aim/constants.h" /* physical constants (CONVENTIONS.md Section 3.1) */

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(AIM_BUILD_SHARED)
#  define AIM_API __declspec(dllexport)
#elif defined(_WIN32) && defined(AIM_USE_SHARED)
#  define AIM_API __declspec(dllimport)
#elif defined(__GNUC__) || defined(__clang__)
#  define AIM_API __attribute__((visibility("default")))
#else
#  define AIM_API
#endif

/* Version (mirrors CONVENTIONS.md aim.conventions.v1). The macros are plain integer and string literals, so a host
 * bridge can test them at compile time in the preprocessor (#if) and in static_assert / _Static_assert, in the modular
 * headers (include/aim.h) and in the hosted bundle (hosted/aim.h) alike:
 *   AIM_VERSION_MAJOR, _MINOR, _PATCH   the release; 0.0.2 is the core release
 *   AIM_VERSION_TWEAK                   0 for a release, n for a patch release 0.0.2.n
 *   AIM_VERSION_NUMBER                  1000000 * MAJOR + 10000 * MINOR + 100 * PATCH + TWEAK, each part below 100:
 *                                       0.0.2 is 200, 0.0.2.1 is 201, 0.1.0 is 10000, 1.0.0 is 1000000
 *   AIM_VERSION_ENCODE(ma, mi, pa, tw)  the same encoding of four parts
 *   AIM_VERSION_AT_LEAST(ma, mi, pa)    1 when this header is of release ma.mi.pa or later, else 0
 *   AIM_VERSION_STRING                  "0.0.2", or "0.0.2.1" when TWEAK is not 0: the one formatter of the version, which
 *                                       aim_version_string() returns and every place that prints the version prints
 * At run time aim_version() returns the AIM_VERSION_NUMBER the library was built with (aim_version_string(), and
 * aim_version_major/minor/patch/tweak(), the parts): a bridge linked to a shared library compares it with the
 * AIM_VERSION_NUMBER of the header it was compiled against. */
#define AIM_VERSION_MAJOR 1
#define AIM_VERSION_MINOR 2
#define AIM_VERSION_PATCH 0
#define AIM_VERSION_TWEAK 0
#define AIM_VERSION_ENCODE(major, minor, patch, tweak) \
    ((major) * 1000000 + (minor) * 10000 + (patch) * 100 + (tweak))
#define AIM_VERSION_NUMBER \
    AIM_VERSION_ENCODE(AIM_VERSION_MAJOR, AIM_VERSION_MINOR, AIM_VERSION_PATCH, AIM_VERSION_TWEAK)
#define AIM_VERSION_AT_LEAST(major, minor, patch) \
    (AIM_VERSION_NUMBER >= AIM_VERSION_ENCODE(major, minor, patch, 0))
#define AIM_VERSION_STRING_PART_(x) #x
#define AIM_VERSION_STRING_PART(x) AIM_VERSION_STRING_PART_(x)
#if AIM_VERSION_TWEAK > 0
#  define AIM_VERSION_STRING                                                                   \
      AIM_VERSION_STRING_PART(AIM_VERSION_MAJOR) "." AIM_VERSION_STRING_PART(AIM_VERSION_MINOR) \
      "." AIM_VERSION_STRING_PART(AIM_VERSION_PATCH) "." AIM_VERSION_STRING_PART(AIM_VERSION_TWEAK)
#else
#  define AIM_VERSION_STRING                                                                   \
      AIM_VERSION_STRING_PART(AIM_VERSION_MAJOR) "." AIM_VERSION_STRING_PART(AIM_VERSION_MINOR) \
      "." AIM_VERSION_STRING_PART(AIM_VERSION_PATCH)
#endif

/* Default integer width model: ILP64 (64-bit) by default, with explicit LP64 hosted compatibility. */
#if defined(AIM_HOSTED_LP64) && !defined(AIM_INT_MODEL_ILP64)
#  define AIM_DEFAULT_INT_BITS 32
typedef int32_t aim_host_int;
#else
#  define AIM_DEFAULT_INT_BITS 64
typedef int64_t aim_host_int;
#endif

/* Automatic symmetry-preserving Gamma-centered k-point selector sentinel */
#define AIM_KGRID_AUTO 0

/* Numerical factors (the physical constants, AIM_C_AU among them, are in aim/constants.h) */
#define AIM_POISSON_RHS_FACTOR    12.56637061435917295385 /* 4 * pi */
#define AIM_MAXWELL_ENERGY_DIV    25.13274122871834590770 /* 8 * pi */
#define AIM_KATO_SLOPE_PER_Z      (-2.0)
#define AIM_MAX_ANGULAR_MOMENTUM  16                      /* s..q (up to l = 16 dynamically) */
#define AIM_KEITH_MAX_WFX_TYPE    84

/* Jets of the basis functions (aim_eval_ao_jet, Section 5): the highest derivative order, the number of components
 * of a jet to order d, and the component of d^lx/dx^lx d^ly/dy^ly d^lz/dz^lz. Arguments are evaluated more than
 * once. */
#define AIM_AO_JET_STACK_ORDER    6
#define AIM_AO_JET_MAX_ORDER      64
#define AIM_AO_JET_NCOMP(d)       (((d) + 1) * ((d) + 2) * ((d) + 3) / 6)
#define AIM_AO_JET_INDEX(lx, ly, lz)                                                                   \
    (((lx) + (ly) + (lz)) * ((lx) + (ly) + (lz) + 1) * ((lx) + (ly) + (lz) + 2) / 6 +                   \
     ((ly) + (lz)) * ((ly) + (lz) + 1) / 2 + (lz))

/* The precision judgment of aim_eval_density_jet (CONVENTIONS.md Section 4.6): the length an order that vanishes as a
 * whole is judged over, and the bound below which no derivative is imprecise */
#define AIM_DENSITY_JET_LENGTH    1e-3                    /* bohr */
#define AIM_DENSITY_JET_FLOOR     1e-250

/* Execution backends (CONVENTIONS.md Section 1) */
enum aim_exec_backend {
    AIM_EXEC_SERIAL   = 0,
    AIM_EXEC_OPENMP   = 1,
    AIM_EXEC_OSTHREAD = 2,
    AIM_EXEC_CUSTOM   = 3,
    AIM_EXEC_GCD      = 4 /* Apple Grand Central Dispatch; falls back to OS threads elsewhere */
};

/* Symmetry modes (CONVENTIONS.md Principle 1: Do not compute what you can project). The legacy atom-grid
 * aim_integrate_basins_sym path projects orbit representatives of the atoms. aim_integrate_density_basins_flow_sym
 * takes its group from the symmetry state of the run (one certificate of the density, with the residual of every
 * operation and a tolerance derived from the convergence the state declares; sym.mode / --symmetry auto|report|off,
 * --c1 being off) and uses the largest subgroup under which its attractors form complete orbits; a representative
 * integrates the wedge of its stabilizer (a fundamental domain of its rotations, mirror planes, inversion and
 * rotoreflections, in any orientation of the molecule). Crystals keep the octant rule
 * only where the cubic group passes the tests of aim_crystal_integrate_cell_flat. */
enum aim_sym_mode {
    AIM_SYM_C1      = 0, /* Explicit "dumb way" C1 reference evaluation */
    AIM_SYM_MAXIMAL = 1  /* Exact supported projection for the selected calculation path */
};

/* Three-tier linear algebra active backend (CONVENTIONS.md Section 1.5) */
enum aim_linalg_backend {
    AIM_LINALG_INTERNAL = 0, /* Built-in pure-C17 mathlib */
    AIM_LINALG_FETCH    = 1, /* CMake FetchContent Reference-LAPACK */
    AIM_LINALG_SYSTEM   = 2  /* System BLAS / LAPACK */
};

/* Wavefunction file formats (CONVENTIONS.md Section 4) */
enum aim_wfn_format {
    AIM_FMT_UNKNOWN     = 0,
    AIM_FMT_WFN_CLASSIC = 1,
    AIM_FMT_WIDE_WFN    = 2,
    AIM_FMT_WFX_1_0     = 3,
    AIM_FMT_PGA_WFX_2_0 = 4,
    AIM_FMT_WFX_3_0 = 5,
    AIM_FMT_H5       = 6,
    AIM_FMT_JSON     = 7,
    AIM_FMT_MOLDEN   = 8  /* a Molden file (CONVENTIONS.md, "Molden Import and Its Convention Guard") */
};

/* Status codes */
enum aim_status {
    AIM_OK            =  0,
    AIM_ERR_ARG       = -1,
    AIM_ERR_NOMEM     = -2,
    AIM_ERR_RANGE     = -3,
    AIM_ERR_IO        = -4,
    AIM_ERR_PARSE     = -5,
    AIM_ERR_CONVERGE  = -6,
    AIM_ERR_UNSUPPORTED = -8, /* the data cannot be represented, or do not determine the requested quantity */
    AIM_ERR_PRECISION = -9,   /* a derivative may have lost more than half its digits, by its rounding bound
                                   (aim_eval_density_jet); every output is written */
    AIM_ERR_LEGACY_WALLED = -10 /* walled-off legacy literature mode was not explicitly enabled or compiled */
};

/* Critical-point signatures (3, s) */
enum aim_cp_type {
    AIM_CP_DEGENERATE = 0,
    AIM_CP_ATTRACTOR  = 1, /* (3, -3) */
    AIM_CP_BOND       = 2, /* (3, -1) */
    AIM_CP_RING       = 3, /* (3, +1) */
    AIM_CP_CAGE       = 4  /* (3, +3) */
};

/* The detail of the last failure of a parser or converter on this thread: a sentence naming what was refused (the
 * section, the line and the reason), "" when the call that set it succeeded. Read it right after a call that returned a
 * failure; it is replaced by the next call that sets it. A refused or flagged call that is not a parser says it too: the orbital
 * gradient that a GASSCF stopped at, the shell that a native SCF left split between occupied and virtual orbitals. The string
 * belongs to the library and is valid until the next call on the thread. */
AIM_API const char *aim_last_error_detail(void);

#ifdef __cplusplus
}
#endif

#endif /* AIM_EXPORT_H */
