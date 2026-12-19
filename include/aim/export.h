/*
 * aim/export.h — Visibility macros, versions, physical constants, enums & status codes
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_EXPORT_H
#define AIM_EXPORT_H

#include <stddef.h>
#include <stdint.h>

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

/* Semantic version (mirrors CONVENTIONS.md aim.conventions.v1) */
#define AIM_VERSION_MAJOR 0
#define AIM_VERSION_MINOR 0
#define AIM_VERSION_PATCH 2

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

/* Fundamental constants in Gaussian atomic units (CONVENTIONS.md Section 3) */
#define AIM_C_AU                  137.035999084
#define AIM_LAMBDA_COMPTON_AU     (1.0 / 137.035999084)   /* alpha * a_0 = 1 / c */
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
    AIM_FMT_JSON     = 7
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
 * failure; it is replaced by the next call that sets it. */
AIM_API const char *aim_last_error_detail(void);

#ifdef __cplusplus
}
#endif

#endif /* AIM_EXPORT_H */
