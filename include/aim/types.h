/*
 * aim/types.h — Fundamental integer, handle, callback, CP & basin result types
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TYPES_H
#define AIM_TYPES_H

#include "aim/export.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef int64_t aim_int;

/* Optional caller-provided parallel executor hook for host QC packages. The library calls a custom executor
 * (aim_ctx_set_custom_executor) from the thread that called it, as exec_fn(n_items, n_threads, body, arg, user_pool),
 * with n_items >= 2 and 2 <= n_threads <= n_items. The executor calls body(begin, end, tid, arg) for ranges that are
 * disjoint, lie within [0, n_items) and together cover every item once, on as many threads as it likes, and returns
 * after every call of body has returned. The kernels write the result of an item only in the call whose range holds it
 * and do not use tid; the library does not check the ranges. */
typedef void (*aim_range_fn)(aim_int begin, aim_int end, int32_t tid, void *arg);
typedef void (*aim_executor_fn)(aim_int n_items, int32_t n_threads, aim_range_fn body, void *arg, void *user_pool);

/* Opaque reentrant handles */
typedef struct aim_ctx     aim_ctx;
typedef struct aim_wfn     aim_wfn;
typedef struct aim_crystal aim_crystal;
typedef struct aim_wfx_4c_density aim_wfx_4c_density;
typedef struct aim_native_mra_density aim_native_mra_density;
typedef struct aim_multipole_approx_density aim_multipole_approx_density;
typedef struct aim_gaussian_df aim_gaussian_df;

/* Critical-point record. local_test_passed is a contraction test sampled at 27 points of a small box: it is not an
 * interval enclosure and not a proof of existence, uniqueness or completeness. */
typedef struct aim_cp {
    double  xyz[3];
    double  rho;
    double  grad_norm;
    double  hess_eig[3];      /* ascending: eig[0] <= eig[1] <= eig[2] */
    double  laplacian;
    double  krawczyk_radius;  /* estimated image radius when the sampled test passed, else -1; not its box halfwidth */
    int32_t rank;
    int32_t signature;        /* n_pos - n_neg in {-3, -1, +1, +3} */
    int32_t type;             /* enum aim_cp_type */
    int32_t local_test_passed; /* 1 if the iteration converged and the sampled test passed; not a proof */
} aim_cp;

/* Per-atom basin & 3D punctured-Maxwell BIE result (honest unforced values) */
typedef struct aim_atom_result {
    int32_t atom_index;
    double  nuclear_charge;
    double  center[3];
    double  N;                /* basin electron population int_{Omega_A} rho dV */
    double  q;                /* net atomic charge Z_A - N(Omega_A) */
    double  dipole[3];        /* atomic polarization moment -int_{Omega_A} (r - R_A) rho dV */
    double  volume;           /* rho >= 0.001 a.u. isodensity basin volume */
    double  G;                /* positive-definite kinetic integral >= 0 */
    double  K;                /* Schrodinger Laplacian kinetic integral */
    double  L;                /* raw unforced Bader Lagrangian K(Omega_A) - G(Omega_A) */
    double  reserved_energy;  /* reserved for binary compatibility */
    double  V_BIE;            /* local 3D punctured-Maxwell potential energy; NaN unless BIE was requested */
    double  E_BIE;            /* G(Omega_A) + V_BIE(Omega_A); NaN unless BIE was requested */
    double  dV_surf;          /* interatomic Maxwell surface flux across partial Omega_A */
    double  lambda_loc;       /* AOM/2-RDM localization index lambda(A); NaN when unavailable; AIM_AOM_STATUS (observables.h) */
    /* CONVENTIONS.md K3: a basin contains exactly one attractor, and a nucleus belongs to the basin that contains
     * it. A nucleus whose density has no maximum of its own lies inside the basin of another attractor, which is then a
     * multi-nuclear basin. Its row keeps the nucleus (atom_index) but is not a basin: it has no population, kinetic
     * integrals or energy, and no charge, its nuclear terms and its charge being those of the basin that holds it.
     *   0       this row is a basin (or a non-nuclear attractor);
     *   h > 0   this row is a nucleus inside the basin of row h - 1 (0-based), and nothing else;
     *   h < 0   this row is a nucleus that no basin could be shown to contain, as one on a zero-flux surface: it is
     *           reported, not assigned, and keeps its own nuclear terms so that the energy still closes. */
    int32_t host_basin;
} aim_atom_result;

#ifdef __cplusplus
}
#endif

#endif /* AIM_TYPES_H */
