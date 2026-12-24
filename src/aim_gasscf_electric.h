/*
 * aim_gasscf_electric.h — Borrowed native stationary point for electric response
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_ELECTRIC_H
#define AIM_GASSCF_ELECTRIC_H

#include "aim_gasscf_multiroot.h"

#define AIM_GAS_CP_DENSE_MAX 4096   /* determinants of one spin block and nonredundant orbital pairs; the dense route of the CI resolvent */

typedef struct aim_gas_cp_root {
    int64_t state_id;
    double weight;                     /* normalized, possibly exactly zero */
    double energy;                     /* active, physical, no penalty */
    int32_t two_S;                     /* fixes the common determinant order */
    int32_t n_det;
    const double *ci;                  /* [n_det], accepted eigenstate */
    const double *gamma;               /* active spin sum in the shared MO frame */
    void *sector;
    aim_gas_ci_batch_op_fn spin;       /* exact S, all spatial irreps in this GAS */
    aim_gas_ci_batch_op_fn hamiltonian;
    int32_t (*one_body)(void *sector, const double *op_active, const double *ci, double *out);
} aim_gas_cp_root;

typedef struct aim_gas_cp_view {
    const aim_wfn *proto;
    int32_t n_mo, n_inactive, n_active;
    const double *C;                   /* [n_mo][nao], same AO basis as proto */
    const int32_t *space;              /* [n_mo], inactive, GAS spaces, virtual */
    size_t n_states;
    const aim_gas_cp_root *roots;      /* all requests in spec order */
    const double *F_gen;               /* [n_mo][n_mo], stationary weighted Fock */
    const double *F_core;              /* [nao][nao], required for inactive orbitals */
    void *work;
    /* Evaluate the existing exact orbital directional derivative once
     * without ground-irrep projection or masks. K is antisymmetric, dC=KC.
     * Fill dF_gen[n_mo][n_mo] and concatenate dH_CI(K)c_i in request order. */
    int32_t (*orbital)(void *work, const double *K, double *dF_gen, double *dH_ci);
    /* Independent mixed derivatives from transition RDMs for the native
     * runner. A private analytic model may lack an RDM implementation. */
    int32_t (*mixed)(void *work, size_t root, const double *dc, size_t n_pair, double *gradient);
} aim_gas_cp_view;

AIM_INTERNAL int32_t aim_gas_cp_electric(
    const aim_gas_cp_view *view, aim_gasscf_electric_state *states, aim_gasscf_electric_report *report);

#endif /* AIM_GASSCF_ELECTRIC_H */
