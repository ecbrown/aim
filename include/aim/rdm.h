/*
 * aim/rdm.h — Species-labelled dense reduced-density-matrix archive
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_RDM_H
#define AIM_RDM_H

#include "aim/export.h"
#include "aim/types.h"

#ifdef __cplusplus
extern "C" {
#endif

#define AIM_RDM_INDEX_CANONICAL_V1 "aim.rdm.normal_ordered.v1"
#define AIM_RDM_METRIC_ORTHONORMAL_DELTA "orthonormal_delta"

typedef struct aim_rdm_archive aim_rdm_archive;

/* Input records and borrowed info views use const pointers. The copy functions
 * return independently allocated structs with deep-copied data; release those
 * structs only with the matching *_copy_destroy function. */
typedef struct aim_rdm_state {
    int64_t state_id;                 /* stable, file-local zero-based identifier */
    const char *producer;             /* optional */
    const char *method;               /* optional */
    int32_t has_native_root;          /* 0 or 1 */
    int64_t native_root;              /* valid when has_native_root is 1 */
    int32_t root_index_base;          /* 0 or 1 */
    int32_t root_resolved;            /* 0 or 1; a present root must be >= its index base */
    int32_t has_ensemble_id;          /* 0 or 1; groups ensemble components */
    int64_t ensemble_id;
    const char *ensemble_label;       /* optional source text, distinct from stable ensemble_id */
    int32_t has_ensemble_member;      /* 0 or 1; distinguishes unknown membership from a false value */
    int32_t ensemble_member;          /* 0 or 1; true means the state belongs to the ensemble */
    const char *symmetry;             /* optional */
    const char *spin_sector;          /* optional */
    int32_t has_multiplicity;         /* 0 or 1 */
    int32_t multiplicity;             /* valid when has_multiplicity is 1 */
    int32_t has_spin_projection;      /* 0 or 1 */
    double spin_projection;           /* finite when present */
    const char *label;                /* optional */
    int32_t has_energy;               /* 0 or 1 */
    double energy;                    /* finite when present, hartree */
    int32_t has_ensemble_weight;      /* 0 or 1 */
    double ensemble_weight;           /* finite and nonnegative when present */
    int32_t solved;                   /* 0 or 1 */
    int32_t converged;                /* 0 or 1; implies solved */
    int32_t selected;                 /* 0 or 1; only explicitly selected states are marked */
    const char *data_status;          /* optional unresolved/status reason */
} aim_rdm_state;

/* A link references an RDM tensor or the primary WFX orbital payload; it never
 * owns or copies tensor values. WFX ordinals are one-based and rank-local.
 * record_id == -1 is reserved for metadata-only/legacy links and selected
 * primary-orbital payloads. RDM_BLOCK links must resolve to an archive tensor. */
typedef struct aim_rdm_wfx_link {
    int64_t state_id;
    int64_t record_id;                /* -1 only for metadata-only or primary payload */
    uint64_t rank;
    int32_t wfx_ordinal;              /* one-based ordinal within this rank/storage block */
    const char *density_kind;         /* required token; PRIMARY_ORBITALS for primary payload */
    const char *storage;              /* RDM_BLOCK, PRIMARY_ORBITALS, or METADATA_ONLY */
} aim_rdm_wfx_link;

/* Orbital maps compose a child function basis from a named parent basis. A
 * shared map uses state_id == -1 (values below -1 are invalid); a state-specific map names its owning state.
 * Coefficients are row-major [n_parent_functions,n_functions]. When present,
 * active_to_parent has n_functions entries and maps each child column to its
 * column in the full parent orbital ordering. */
typedef struct aim_rdm_basis_map {
    const char *basis_id;             /* unique stable ID referenced by RDM basis_by_axis */
    const char *parent_basis_id;      /* stable parent map ID or canonical /basis ID */
    int64_t state_id;                 /* -1 shared; otherwise a file-local state ID */
    uint64_t n_parent_functions;
    uint64_t n_functions;
    const double *coefficients_real;  /* n_parent_functions * n_functions */
    const double *coefficients_imag;  /* optional, same shape */
    const uint64_t *active_to_parent; /* optional, n_functions entries */
} aim_rdm_basis_map;

/* A canonical basis is an explicit graph root, with an opaque stable ID and
 * function count. State ID -1 is the reserved shared-map sentinel. */
typedef struct aim_rdm_basis_root {
    const char *basis_id;
    uint64_t n_functions;
} aim_rdm_basis_root;

#define AIM_RDM_COVERAGE_AVAILABLE "AVAILABLE"
#define AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY "ACTIVE_SPACE_ONLY"
#define AIM_RDM_COVERAGE_APPROXIMATE "APPROXIMATE"
#define AIM_RDM_COVERAGE_UNAVAILABLE "UNAVAILABLE"
#define AIM_RDM_COVERAGE_NOT_EXPORTED "NOT_EXPORTED"
#define AIM_RDM_COVERAGE_NOT_APPLICABLE "NOT_APPLICABLE"

/* Explicit availability for one state's ordered species sector, rank, and
 * density kind. A present tensor record is required for the first three
 * statuses; absence of a tensor alone never supplies a coverage conclusion. */
typedef struct aim_rdm_coverage {
    int64_t state_id;
    uint64_t rank;
    size_t species_count;             /* must equal rank */
    const char *const *species_by_leg;/* ordered particle legs, species_count entries */
    const char *density_kind;
    const char *status;               /* one AIM_RDM_COVERAGE_* token */
    const char *reason;               /* optional */
} aim_rdm_coverage;

/* Dense row-major tensor with 2*rank axes. Canonical axis order is the
 * normal-ordered creation axes followed by annihilation axes in particle-leg
 * order: (p_1,...,p_k,q_1,...,q_k). Axis i is contracted with axis rank+i.
 * Per-axis tags and dimensions use that same order.
 *
 * source_axis_permutation, when supplied, maps each canonical axis to its
 * source axis. For legacy chemist P2[p,q,r,s], the canonical data order is
 * [p,r,q,s], so this map is [0,2,1,3]. */
typedef struct aim_rdm_record {
    int64_t record_id;                /* stable, file-local identifier */
    int64_t bra_state_id;
    int64_t ket_state_id;
    uint64_t rank;                    /* k; zero denotes a scalar record */
    size_t n_axes;                    /* must equal checked 2*rank */
    const char *const *species_by_axis;        /* n_axes entries, nonempty */
    const char *const *basis_by_axis;          /* n_axes entries, nonempty */
    const char *const *spin_component_by_axis; /* n_axes entries; NULL entry means unspecified */
    const uint64_t *dimensions;       /* n_axes positive extents */
    size_t value_count;               /* must equal checked product(dimensions), or 1 for rank zero */
    const double *real_values;        /* value_count finite entries */
    const double *imag_values;        /* optional; NULL means identically real */
    const char *density_kind;         /* required, nonempty token */
    const char *normalization;         /* required, nonempty token */
    const char *basis_scope;           /* required, nonempty token */
    const char *representation;        /* required, nonempty token */
    const char *index_convention;      /* required; AIM_RDM_INDEX_CANONICAL_V1 */
    const char *source_index_convention; /* optional source-order token */
    const uint64_t *source_axis_permutation; /* optional n_axes permutation */
    const char *metric_convention;     /* required, nonempty token */
    const char *label;                 /* optional */
    int32_t has_trace;                /* 0 or 1; declared complex trace */
    double trace_real;
    double trace_imag;
    int32_t has_expected_trace;       /* 0 or 1 */
    double expected_trace_real;
    double expected_trace_imag;
    double trace_tolerance;           /* finite, nonnegative relative tolerance */
    int32_t trace_verified;           /* 0 or 1; required for externally verified traces */
} aim_rdm_record;

AIM_API int32_t aim_rdm_archive_create(aim_rdm_archive **out);
AIM_API void aim_rdm_archive_destroy(aim_rdm_archive *archive);
/* Read the archived identities and tensors from WFX or AIM-H5 without
 * choosing a state or constructing a scalar wavefunction. */
AIM_API int32_t aim_rdm_archive_load(const char *path, aim_rdm_archive **out);
AIM_API int32_t aim_rdm_archive_add_state(aim_rdm_archive *archive, const aim_rdm_state *state);
AIM_API int32_t aim_rdm_archive_add_record(aim_rdm_archive *archive, const aim_rdm_record *record);
AIM_API int32_t aim_rdm_archive_add_wfx_link(aim_rdm_archive *archive, const aim_rdm_wfx_link *link);
AIM_API int32_t aim_rdm_archive_select_state(aim_rdm_archive *archive, int64_t state_id);
AIM_API int32_t aim_rdm_archive_add_basis_root(aim_rdm_archive *archive, const aim_rdm_basis_root *root);
AIM_API int32_t aim_rdm_archive_add_basis_map(aim_rdm_archive *archive, const aim_rdm_basis_map *map);
AIM_API int32_t aim_rdm_archive_set_wfx_orbital_basis_id(aim_rdm_archive *archive, const char *basis_id);
AIM_API int32_t aim_rdm_archive_get_wfx_orbital_basis_id(const aim_rdm_archive *archive,
                                                         const char **basis_id_out);
AIM_API int32_t aim_rdm_archive_add_coverage(aim_rdm_archive *archive, const aim_rdm_coverage *coverage);
AIM_API int32_t aim_rdm_archive_clone(const aim_rdm_archive *archive, aim_rdm_archive **out);
AIM_API size_t aim_rdm_archive_state_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_record_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_wfx_link_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_basis_root_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_basis_map_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_coverage_count(const aim_rdm_archive *archive);
/* Info views borrow strings, arrays, and tensor data until archive destruction. */
AIM_API int32_t aim_rdm_archive_state_info(const aim_rdm_archive *archive, size_t index, aim_rdm_state *out);
AIM_API int32_t aim_rdm_archive_record_info(const aim_rdm_archive *archive, size_t index, aim_rdm_record *out);
AIM_API int32_t aim_rdm_archive_wfx_link_info(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link *out);
AIM_API int32_t aim_rdm_archive_basis_root_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_root *out);
AIM_API int32_t aim_rdm_archive_basis_map_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map *out);
AIM_API int32_t aim_rdm_archive_coverage_info(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage *out);
/* Copy accessors allocate a struct and deep-copy all owned content. */
AIM_API int32_t aim_rdm_archive_state_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_state **out);
AIM_API int32_t aim_rdm_archive_record_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_record **out);
AIM_API int32_t aim_rdm_archive_wfx_link_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link **out);
AIM_API int32_t aim_rdm_archive_basis_map_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map **out);
AIM_API int32_t aim_rdm_archive_coverage_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage **out);
AIM_API void aim_rdm_state_copy_destroy(aim_rdm_state *copy);
AIM_API void aim_rdm_record_copy_destroy(aim_rdm_record *copy);
AIM_API void aim_rdm_wfx_link_copy_destroy(aim_rdm_wfx_link *copy);
AIM_API void aim_rdm_basis_map_copy_destroy(aim_rdm_basis_map *copy);
AIM_API void aim_rdm_coverage_copy_destroy(aim_rdm_coverage *copy);

/* Return an independent deep copy of the complete state/RDM archive attached to wfn. */
AIM_API int32_t aim_wfn_rdm_archive_copy(const aim_wfn *wfn, aim_rdm_archive **out);

/* The pair density of the selected coupled-cluster state in an RDM archive (CONVENTIONS.md 4.9): the stored block, which is
 * the Hermitian part (P+P^+)/2 of the host's raw pair density, and the raw density in the record of kind <KIND>_RAW, which
 * aim never uses for a result. The norms are measured here, on the raw record, and not taken from the host:
 * antihermitian_* is (P-P^+)/2 over every element of the canonical tensor, hermitian_residual the largest difference of
 * the stored block from (P+P^+)/2 of the raw one. A raw record that is absent leaves the norms at -1. When the state has a
 * coupled-cluster 1-RDM but no stored pair, the host's rank-two coverage entry is reported: its status and the code that
 * opens its reason (cc_pair_density_too_large, eom_cc_pair_density_unsupported, ...). */
typedef struct aim_cc_pair_report {
    int32_t density_kind;          /* AIM_WFX_CC_LAMBDA_UNRELAXED or AIM_WFX_EOM_CC_UNRELAXED, -1 when the state is of no such kind */
    int32_t has_stored_record;     /* the Hermitian-part record is in the archive */
    int32_t has_raw_record;        /* the raw record is in the archive */
    int32_t spin_summed;           /* 1: spatial orbitals, spin summed; 0: spin orbitals (spinors) */
    uint64_t n_orbitals;           /* extent of each axis of the pair records, 0 when there is none */
    double antihermitian_max;      /* max |P - P^+|/2 of the raw record, -1 when absent */
    double antihermitian_fro;      /* Frobenius norm of the same, -1 when absent */
    double hermitian_residual;     /* max |stored - (P+P^+)/2|, -1 when either record is absent */
    double raw_trace_real;         /* trace of the raw record (N(N-1)), NaN when absent */
    char coverage_status[24];      /* status of the rank-two coverage entry of the state ("" when it has none) */
    char coverage_code[64];        /* the code that opens its reason, "" when the reason has none */
} aim_cc_pair_report;

/* AIM_OK with the report filled when the selected state of the archive has a coupled-cluster 1-RDM (kind in
 * report->density_kind); AIM_ERR_UNSUPPORTED for a state of any other kind (the report is then zeroed with kind -1). */
AIM_API int32_t aim_rdm_archive_cc_pair_report(const aim_rdm_archive *archive, aim_cc_pair_report *report);
/* The same for the archive of a WFX or AIM-H5 file, on any of its routes (scalar or spinor). */
AIM_API int32_t aim_cc_pair_report_load(const char *path, aim_cc_pair_report *report);
/* The same for a loaded scalar handle (the archive it was read with). */
AIM_API int32_t aim_wfn_cc_pair_report(const aim_wfn *wfn, aim_cc_pair_report *report);

#ifdef __cplusplus
}
#endif

#endif /* AIM_RDM_H */
