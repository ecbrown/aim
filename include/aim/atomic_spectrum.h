/*
 * aim/atomic_spectrum.h — State-resolved atomic lines and sum-over-states response
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ATOMIC_SPECTRUM_H
#define AIM_ATOMIC_SPECTRUM_H

#include "aim/atomic.h"
#include "aim/gasscf_ensemble.h"
#include "aim/rdm.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct aim_atomic_spectrum aim_atomic_spectrum;

/* Output line records are retained to support repeated response queries; the
 * builder refuses a result whose allocated transition table would exceed this
 * bound. Pair RDMs are streamed independently of this storage. */
#define AIM_ATOMIC_SPECTRUM_MAX_TRANSITION_STORAGE_BYTES (256u * 1024u * 1024u)

/* Optional on-demand source for a single exact ordered transition 1-RDM.
 * `record_out` and its arrays are borrowed until the callback's next call;
 * the spectrum builder contracts the tensor immediately and retains only the
 * resulting operator matrix elements. */
typedef int32_t (*aim_atomic_transition_rdm_provider)(
    void *user_data,
    int64_t bra_state_id,
    int64_t ket_state_id,
    const char *density_kind,
    const char *basis_id,
    aim_rdm_record *record_out);

enum aim_atomic_state_space_kind {
    AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS = 0,
    AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI = 1,
    AIM_ATOMIC_STATE_SPACE_COMPLETE_ACTIVE = 2
};

typedef struct aim_atomic_spectrum_spec {
    const aim_atomic_spectrum_state *states;
    size_t n_states;
    const aim_rdm_archive *rdm_archive; /* supply exactly one of archive or provider */
    aim_atomic_transition_rdm_provider transition_rdm_provider;
    void *transition_rdm_user_data;
    const aim_gasscf_ensemble_result *ensemble_result; /* optional exact identity cross-check */
    const char *transition_density_kind; /* exact token; native atomic solver uses "transition" */
    const aim_atomic_operator_component *operator_components;
    size_t n_operator_components;
    /* Exact atomic-driver convention: r2[0] is r^2 (rank 0, q=0), and
     * r2[1..5] are [r tensor r]^(2)_q (Condon–Shortley, q=-2..2). */
    const aim_atomic_operator_component *position_moment_components;
    size_t n_position_moment_components;
    int32_t position_moments_exact; /* 1 only for exact one-body r_i r_j matrices */
    const int64_t *initial_multiplet_ids; /* optional source filter; NULL/zero builds all initial multiplets */
    size_t n_initial_multiplets;
    int32_t state_space_kind;         /* enum aim_atomic_state_space_kind */
    uint64_t solver_state_space_dimension;
    int32_t field_free;               /* must be 1 for atomic LS/Jπ selection rules */
    int32_t transition_rdms_exact;    /* 1 only for exact state-pair CI/GAS 1-RDMs */
    int32_t operator_matrices_exact;  /* 1 only for exact declared one-body matrix elements */
    double energy_tolerance_hartree;  /* multiplet degeneracy and state-energy agreement */
    double operator_tolerance;        /* tensor Hermiticity and transition reciprocity */
    const char *solver_id;
    const char *method_id;
    const char *hamiltonian_id;
    const char *basis_id;
} aim_atomic_spectrum_spec;

/* A state-pair record preserves complex spherical components. Component index
 * zero is q=-rank. `line_strength` sums |<final|T_q|initial>|^2 over q for this
 * ordered state pair. E1 oscillator strengths are signed with the energy
 * difference when the electric operator uses e_bohr; a multiplet line is the
 * arithmetic mean over initial members and sum over final members. */
typedef struct aim_atomic_transition_info {
    int64_t initial_state_id;
    int64_t final_state_id;
    int64_t initial_multiplet_id;
    int64_t final_multiplet_id;
    size_t operator_index;
    int32_t rank;
    size_t n_components;
    double delta_energy_hartree;
    double matrix_element_real[5];
    double matrix_element_imag[5];
    double line_strength;
    int32_t has_oscillator_strength;
    double oscillator_strength;
} aim_atomic_transition_info;

typedef struct aim_atomic_multiplet_line_info {
    int64_t initial_multiplet_id;
    int64_t final_multiplet_id;
    size_t operator_index;
    size_t n_state_pairs;
    double delta_energy_hartree;
    double line_strength;             /* sum over final, average over initial members */
    int32_t has_oscillator_strength;
    double oscillator_strength;       /* same multiplet averaging convention */
} aim_atomic_multiplet_line_info;

typedef struct aim_atomic_operator_info {
    const char *operator_id;          /* borrowed until spectrum destruction */
    const char *units;                /* borrowed until spectrum destruction */
    const char *basis_id;             /* borrowed until spectrum destruction */
    int32_t kind;
    int32_t rank;
    int32_t parity;
    uint64_t n_basis;
} aim_atomic_operator_info;

typedef struct aim_atomic_spectrum_report {
    int32_t state_space_kind;
    int32_t state_space_complete;      /* complete only within the declared finite FCI/GAS space */
    size_t n_states;
    size_t n_multiplets;
    size_t n_operators;
    size_t n_transitions;
    size_t n_initial_multiplets;
    const int64_t *initial_multiplet_ids; /* borrowed; NULL/zero means all initial multiplets */
    uint64_t solver_state_space_dimension;
    uint64_t pair_rdm_workspace_bytes; /* two split real/imag arrays for the largest operator basis */
    uint64_t transition_storage_bytes; /* allocated capacity for retained state-resolved line records */
    const char *solver_id;            /* borrowed until spectrum destruction */
    const char *method_id;            /* borrowed until spectrum destruction */
    const char *hamiltonian_id;       /* borrowed until spectrum destruction */
    const char *basis_id;             /* borrowed until spectrum destruction */
    const char *rdm_basis_scope;      /* borrowed; `full` or `active_space` */
    int32_t has_native_atomic_provenance;
    int32_t atomic_number;
    int32_t n_electrons;
    int32_t mass_number;
    double nuclear_mass_me;
    double nuclear_mass_uncertainty_me;
    double nuclear_mass_systematic_rms_me;
    uint32_t nuclear_mass_flags;
    const char *nuclear_mass_source;  /* borrowed; NULL for caller-supplied spectrum */
    int32_t n_spin_orbitals;
    int32_t n_determinants;
    int32_t gas_restricted;
    int32_t n_gas;
    const int32_t *gas_norb;           /* borrowed; [n_gas] */
    const int32_t *gas_cum_min;        /* borrowed; [n_gas] */
    const int32_t *gas_cum_max;        /* borrowed; [n_gas] */
    uint64_t parent_fci_dimension;
    double overlap_min_ratio;
    double overlap_defect;
    double scalar_defect;
    double reconstruction_defect;
    double identity_defect;
    int32_t has_basis_descriptor;
    aim_wfn_basis_shells basis;        /* owned by spectrum, array views borrowed */
} aim_atomic_spectrum_report;

typedef struct aim_atomic_response_report {
    int64_t initial_multiplet_id;
    size_t operator_index;
    double frequency_hartree;
    double response;                  /* isotropic trace(response tensor)/3 */
    double paramagnetic_response;     /* SOS contribution in reported response units */
    double paramagnetic_response_imag;
    double diamagnetic_response;      /* M1 A^2 contribution; zero for E1 */
    double response_imag;
    /* Row-major Cartesian x,y,z tensor; imaginary part is retained for
     * undamped non-time-reversal-symmetric response. */
    double paramagnetic_tensor_real[9];
    double paramagnetic_tensor_imag[9];
    double diamagnetic_tensor[9];
    double response_tensor_real[9];
    double response_tensor_imag[9];
    const char *response_units;       /* borrowed static token */
    const char *hamiltonian_id;       /* borrowed until spectrum destruction */
    const char *nuclear_mass_scope;   /* borrowed static token identifying the native nuclear-motion model */
    int32_t has_diamagnetic_term;
    int32_t has_electron_g_factor;
    double electron_g_factor;
    int32_t finite_mass_magnetic_corrections_available;
    size_t n_terms;
    int32_t state_space_kind;
    int32_t complete_within_declared_space;
} aim_atomic_response_report;

/* Build state-resolved transition moments from exact ordered transition 1-RDMs
 * in `rdm_archive` or from the on-demand provider. The selected source must
 * return a rank-1 record for every
 * angular-allowed ordered state pair and operator basis, keyed by
 * (bra=final, ket=initial, transition_density_kind). Missing allowed data are
 * refused; angularly forbidden pairs do not require an RDM. The complete-state
 * scope is trusted only when its declared solver-space dimension equals the
 * number of explicitly supplied, solved state components. */
AIM_API int32_t aim_atomic_spectrum_build(
    const aim_atomic_spectrum_spec *spec,
    aim_atomic_spectrum **spectrum_out);
/* Convenience path for the native field-free atomic CI solver. It streams one
 * exact ordered transition 1-RDM at a time from the solver, then consumes its
 * state catalog and exact operator tensors. Only one pair's split real and
 * imaginary RDM matrices are resident; the spectrum retains state-resolved
 * operator matrix elements. */
AIM_API int32_t aim_atomic_spectrum_build_ci(
    const aim_atomic_ci_result *ci_result,
    double energy_tolerance_hartree,
    double operator_tolerance,
    aim_atomic_spectrum **spectrum_out);
AIM_API void aim_atomic_spectrum_destroy(aim_atomic_spectrum *spectrum);
AIM_API int32_t aim_atomic_spectrum_get_report(
    const aim_atomic_spectrum *spectrum,
    aim_atomic_spectrum_report *report_out);
AIM_API int32_t aim_atomic_spectrum_operator_info(
    const aim_atomic_spectrum *spectrum,
    size_t operator_index,
    aim_atomic_operator_info *info_out);
AIM_API int32_t aim_atomic_spectrum_state_info(
    const aim_atomic_spectrum *spectrum,
    size_t state_index,
    aim_atomic_spectrum_state *state_out);
AIM_API int32_t aim_atomic_spectrum_transition_info(
    const aim_atomic_spectrum *spectrum,
    size_t transition_index,
    aim_atomic_transition_info *info_out);
AIM_API int32_t aim_atomic_spectrum_multiplet_line_info(
    const aim_atomic_spectrum *spectrum,
    int64_t initial_multiplet_id,
    int64_t final_multiplet_id,
    size_t operator_index,
    aim_atomic_multiplet_line_info *info_out);

/* Undamped retarded rank-1 response tensor for perturbations proportional to
 * exp(-i omega t), averaged over every member of the initial atomic multiplet.
 * For M_a=<f|O_a|i> and P_ab=conj(M_a) M_b, each nonresonant transition
 * contributes [2*Delta*Re(P_ab) + i*2*omega*Im(P_ab)] /
 * [N_i*(Delta^2-omega^2)] to the tensor, where N_i is the initial multiplet
 * size. It refuses incomplete roots and resonant transitions.
 * Static M1 response also refuses a nonzero transition inside a degenerate
 * manifold because no temperature or field-selected state was specified.
 * M1 components use the standard Condon–Shortley spherical vector convention
 * and the electronic moment is `-mu_B (L + g_e S)`. E1 is length-form electric
 * polarizability. For the exact nonrelativistic
 * electronic M1 operator, the result includes the minimal-coupling A^2
 * diamagnetic tensor reconstructed from exact r^2 and rank-2 position moments.
 * M1 requires those exact position matrices; finite-mass and relativistic
 * magnetic corrections are outside this API. */
AIM_API int32_t aim_atomic_spectrum_response(
    const aim_atomic_spectrum *spectrum,
    int64_t initial_multiplet_id,
    size_t operator_index,
    double frequency_hartree,
    double resonance_tolerance,
    aim_atomic_response_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_ATOMIC_SPECTRUM_H */
