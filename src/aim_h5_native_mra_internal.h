/*
 * aim_h5_native_mra_internal.h — Private native-MRA face diagnostic
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_H5_NATIVE_MRA_INTERNAL_H
#define AIM_H5_NATIVE_MRA_INTERNAL_H

#include "aim_internal.h"

enum { AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES = 8 };

typedef struct aim_native_mra_incident_leaf_jet {
    int64_t key[4]; /* level, tx, ty, tz */
    int8_t side[3]; /* +1: point on lower face; -1: point on upper face; 0: interior */
    double rho;
    double grad[3];
    double hess[9];
} aim_native_mra_incident_leaf_jet;

/* Modular test-only diagnostic: contract every coefficient-bearing leaf whose closed dyadic cell contains
 * xyz_bohr. The returned rows are in tree-key order. This enumerates one-sided jets; it does not average or
 * certify a neighborhood. A complete octree has at most eight incident leaves; if capacity is smaller, the
 * function returns AIM_ERR_RANGE and reports the required count in n_jets_out. */
#ifndef AIM_HOSTED_TU
AIM_INTERNAL int32_t aim_native_mra_density_incident_leaf_jets(
    const aim_native_mra_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    int32_t capacity,
    aim_native_mra_incident_leaf_jet *jets_out,
    int32_t *n_jets_out);
#endif

#endif /* AIM_H5_NATIVE_MRA_INTERNAL_H */
