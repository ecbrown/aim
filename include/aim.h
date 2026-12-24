/*
 * aim.h — Umbrella Public ISO C17 / C++17 Header for the AIM Library
 *
 * Authoritative conventions: see CONVENTIONS.md (schema: aim.conventions.v1 / AIM-WFX-3.0)
 *   - Units: Gaussian Hartree atomic units (hbar = m_e = |e| = 4*pi*eps_0 = 1)
 *   - Principles: (1) Maximal symmetry projection + explicit C1 mode + full-orbit unfolding;
 *                 (2) Analytic derivatives & McMurchie-Davidson integrals over FD/quadrature;
 *                 (3) Pure side-effect-free functions; (4) Bit-deterministic parallelism;
 *                 (5) Unforced physical honesty; (6) Scale-relative conditioning;
 *                 (7) Exact telescopic L_chem -> L_BO limit recovery.
 *   - Harmonics: Spherical Harmonics (is_cartesian = 0: 1s, 3p, 5d, 7f, 9g, 11h, 13i) by default;
 *                Cartesian GTOs (is_cartesian = 1: Keith types 1..84, s..i) for completeness & WFX.
 *   - Linear Algebra: 3-tier fallback (System BLAS/LAPACK -> optional FetchContent LAPACK ->
 *                     built-in pure-C17 mathlib under AIM_FORCE_INTERNAL_MATHLIB).
 *   - Portability: C17 (-std=c17 -Werror=vla) and C++17; zero VLAs, zero _Complex,
 *                  zero <threads.h>, zero mutable global state.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */


#ifndef AIM_H
#define AIM_H

#include "aim/constants.h"
#include "aim/export.h"
#include "aim/types.h"
#include "aim/ctx.h"
#include "aim/params.h"
#include "aim/ks_dft.h"
#include "aim/wfn.h"
#include "aim/ints.h"
#include "aim/jet.h"
#include "aim/topology.h"
#include "aim/basin.h"
#include "aim/diagnostics.h"
#include "aim/h5.h"
#include "aim/observables.h"
#include "aim/gasscf_ensemble.h"
#include "aim/gasscf_magnetic.h"
#include "aim/scene.h"
#include "aim/crystal.h"
#include "aim/ga_lchem.h"
#include "aim/fci.h"
#include "aim/rdm.h"
#include "aim/kr_gasscf.h"
#include "aim/atomic.h"
#include "aim/atomic_spectrum.h"

#ifdef AIM_ENABLE_LEGACY_LITERATURE
#  include "aim/legacy.h"
#endif

#endif /* AIM_H */
