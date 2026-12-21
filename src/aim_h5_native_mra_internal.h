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
enum { AIM_NATIVE_MRA_C2_COMPONENTS = 10 };
enum {
    AIM_NATIVE_MRA_C2_FAILURE_NONE = 0,
    AIM_NATIVE_MRA_C2_FAILURE_INTERFACE = 1,
    AIM_NATIVE_MRA_C2_FAILURE_ARITHMETIC = 2,
    AIM_NATIVE_MRA_C2_FAILURE_TREE = 3,
    AIM_NATIVE_MRA_C2_FAILURE_RANGE = 4,
    AIM_NATIVE_MRA_C2_FAILURE_WORK_LIMIT = 5
};
enum { AIM_NATIVE_MRA_C2_MAX_CUBIC_FACE_WORK = 1000000 };

typedef struct aim_native_mra_incident_leaf_jet {
    int64_t key[4]; /* level, tx, ty, tz */
    int8_t side[3]; /* +1: point on lower face; -1: point on upper face; 0: interior */
    double rho;
    double grad[3];
    double hess[9];
} aim_native_mra_incident_leaf_jet;

/* Private opt-in report for the native-MRA common-face C2 preflight. This is numerical polynomial compatibility
 * over every internal face patch, not a CP completeness or basin-closure certificate. The component order is rho,
 * gx, gy, gz, hxx, hxy, hxz, hyy, hyz, hzz. For each component the stored bounds belong to the face patch with
 * the largest (residual_bound + roundoff_bound) / tolerance ratio. */
typedef struct aim_native_mra_face_c2_report {
    int32_t certified;
    int32_t failure_code;
    int32_t basis_order;
    int32_t max_level;
    int64_t n_nodes;
    int64_t n_coefficient_leaves;
    int64_t n_face_patches;
    double density_reference_rms_lower;
    double density_reference_rms_upper;
    double relative_tolerance;
    double worst_trace_scale_lower[AIM_NATIVE_MRA_C2_COMPONENTS];
    double worst_absolute_tolerance[AIM_NATIVE_MRA_C2_COMPONENTS];
    double worst_relative_tolerance[AIM_NATIVE_MRA_C2_COMPONENTS];
    double worst_residual_bound[AIM_NATIVE_MRA_C2_COMPONENTS];
    double worst_roundoff_bound[AIM_NATIVE_MRA_C2_COMPONENTS];
    double worst_total_tolerance[AIM_NATIVE_MRA_C2_COMPONENTS];
    double worst_ratio[AIM_NATIVE_MRA_C2_COMPONENTS];
    int32_t worst_axis[AIM_NATIVE_MRA_C2_COMPONENTS];
    int64_t left_key[AIM_NATIVE_MRA_C2_COMPONENTS][4];
    int64_t right_key[AIM_NATIVE_MRA_C2_COMPONENTS][4];
} aim_native_mra_face_c2_report;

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

/* Internal numerical C2 preflight. Every +axis dyadic subface is compared in a common tangential Legendre basis.
 * The result is source-specific and does not alter point evaluation, source adaptation, or topology behavior. */
AIM_INTERNAL int32_t aim_native_mra_density_certify_c2(
    const aim_native_mra_density *density,
    aim_native_mra_face_c2_report *report_out);
#endif

#endif /* AIM_H5_NATIVE_MRA_INTERNAL_H */
