/*
 * aim/atomic.h — Field-free atomic CI in complete spherical shells
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_ATOMIC_H
#define AIM_ATOMIC_H

#include "aim/export.h"
#include "aim/types.h"
#include "aim/wfn.h"
#include "aim/rdm.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Dense finite-basis control. Above either limit the solve refuses the
 * entire request. No shells, determinants or multiplet members are cut. */
#define AIM_ATOMIC_CI_MAX_SPATIAL 32
#define AIM_ATOMIC_CI_MAX_DETERMINANTS 512

typedef struct aim_atomic_ci_config {
    int32_t atomic_number, n_electrons;
    /* Nuclear motion is clamped by default (mass_number = 0 and nuclear_mass_me = 0).
     * A positive isotope mass number resolves a bare nuclear mass from AIM's isotope table.
     * A positive explicit mass in electron masses takes precedence and is recorded as explicit input. */
    int32_t mass_number;
    double nuclear_mass_me;
    /* Choose one input. A nonempty embedded FCI basis name, or explicit
     * complete spherical shells on the atom at the origin. For explicit
     * shells supply one contraction per shell on normalized primitives,
     * concatenated in shell order. Exponents in inverse square bohr. */
    const char *basis_name;
    int32_t n_shells, n_primitives;
    const int32_t *shell_l, *shell_nprim;
    const double *prim_exponents, *prim_coeffs;
    /* Zero selects full CI. Otherwise partition ALL spatial orbitals, in
     * input shell order after symmetric radial orthonormalization by l.
     * Each group ends at a shell boundary. Inclusive electron counts are
     * cumulative through that group. The last includes n_electrons. */
    int32_t n_gas;
    const int32_t *gas_norb, *cum_min, *cum_max;
} aim_atomic_ci_config;

enum aim_atomic_operator_kind {
    AIM_ATOMIC_OPERATOR_ELECTRIC = 1,
    AIM_ATOMIC_OPERATOR_MAGNETIC = 2,
    AIM_ATOMIC_OPERATOR_POSITION = 3
};

/* One state in the native solver's exact field-free result. `two_j == -1`
 * selects LS labels (`l >= 0`, `two_s >= 0`); Jπ labels use `l == two_s == -1`
 * and `two_j >= 0`. `member_index` follows the canonical order used by the
 * atomic angular projector: LS has increasing M_L with M_S fastest; Jπ has
 * increasing M_J. State and multiplet IDs are stable, nonnegative solver IDs. */
typedef struct aim_atomic_spectrum_state {
    int64_t state_id;
    int64_t multiplet_id;
    int32_t member_index;
    int32_t l;
    int32_t two_s;
    int32_t two_j;
    int32_t parity;
    int32_t solved;
    int32_t converged;
    double energy_hartree;
    double recoil_kinetic_hartree;          /* <sum_i p_i^2/(2 M)>; zero for clamped nuclei */
    double recoil_mass_polarization_hartree;/* <sum_{i<j} p_i dot p_j/M>; zero for clamped nuclei */
} aim_atomic_spectrum_state;

/* A one-body spherical tensor component in the same orthonormal basis as the
 * transition 1-RDM. Matrices are row-major and use
 * <p|T^rank_q|r> in `real_matrix + i*imag_matrix`. All components sharing an
 * operator_id must have identical kind, rank, parity, units, normalization,
 * coordinate_frame, basis_id and n_basis, and must provide each q=-rank..rank
 * exactly once. Electric rank 1
 * and odd parity is length-form E1; magnetic rank 1 and even parity is M1.
 * `normalization` and `coordinate_frame` identify the spherical and origin
 * conventions. Position kind is used for scalar r^2 and rank-2 position moments.
 * Other supported ranks are retained as lines but do not receive
 * E1 oscillator strengths or rank-1 SOS response values. */
typedef struct aim_atomic_operator_component {
    const char *operator_id;
    int32_t kind;                     /* enum aim_atomic_operator_kind */
    int32_t rank;                     /* 0, 1 or 2 */
    int32_t q;                        /* -rank through +rank */
    int32_t parity;                   /* +1 or -1 */
    const char *units;                /* nonempty operator-unit token */
    const char *normalization;        /* nonempty tensor-convention token */
    const char *coordinate_frame;     /* nonempty operator-origin/frame token */
    const char *basis_id;             /* exact RDM basis ID */
    uint64_t n_basis;
    const double *real_matrix;        /* n_basis * n_basis */
    const double *imag_matrix;        /* optional; NULL means zero */
} aim_atomic_operator_component;

typedef struct aim_atomic_ci_data aim_atomic_ci_data;
typedef struct aim_atomic_ci_result {
    int32_t atomic_number, n_electrons, n_spin_orbitals, n_det;
    int32_t n_states, n_multiplets, gas_restricted, complete_roots;
    int32_t mass_number;              /* requested isotope; 0 for clamped or mass-only input */
    double nuclear_mass_me;           /* 0 for the clamped point-nucleus model */
    double nuclear_mass_uncertainty_me;
    double nuclear_mass_systematic_rms_me; /* binding-model RMS diagnostic; may be NAN outside fit range */
    double atomic_mass_u;                  /* AME2020 source record; NAN for explicit/clamped input */
    double atomic_mass_uncertainty_u;
    double electron_binding_ha;
    double electron_binding_model_rms_ha;
    const char *nuclear_mass_source;  /* clamped_point_nucleus, explicit_input, or isotope-table source */
    uint32_t nuclear_mass_flags;      /* isotope-table qualification flags; zero for explicit/clamped */
    uint64_t full_dimension; /* parent unrestricted finite-space dimension */
    const char *hamiltonian;
    aim_wfn_basis_shells basis;
    int32_t n_gas;
    const int32_t *gas_norb, *cum_min, *cum_max;
    double overlap_min_ratio, overlap_defect;
    double scalar_defect, reconstruction_defect, identity_defect;
    const char *basis_id; /* archive-local orthonormal complex LS spin orbitals */
    const aim_atomic_spectrum_state *state; /* [n_states] increasing E, multiplets intact */
    aim_atomic_operator_component e1[3]; /* electronic length -r, q=-1,0,+1 in that order */
    aim_atomic_operator_component m1[3]; /* electronic -mu_B(L + g_e S), q=-1,0,+1; unavailable for finite mass */
    aim_atomic_operator_component r2[6]; /* position_r2_scalar, then position_r2_quadrupole q=-2..+2 */
    const char *m1_status; /* clamped_electronic_relative or finite_mass_magnetic_operator_unsupported */
    aim_atomic_ci_data *data;   /* private ownership, do not copy the result */
} aim_atomic_ci_result;

/* Field-free nonrelativistic point-nucleus Hamiltonian. The default (zero mass inputs) is the
 * existing clamped-nucleus Coulomb operator. A finite nuclear_mass_me uses the exact separated
 * center-of-mass recoil terms, including the analytic momentum-pair operator, in electron-mass units.
 * An isotope mass number is resolved through aim_nuclear_mass_lookup. This is a spin-free isotope
 * model; it does not add hyperfine, nuclear-size, relativistic or QED operators. E1 is the electronic
 * -r operator relative to the point nucleus. M1 is available only for the clamped electronic model;
 * finite-mass magnetic center-of-mass and gauge terms are not supplied. The r^2 tensors are electronic
 * position moments relative to the nucleus for either Hamiltonian.
 * All M_L and M_S sectors. GAS-CI solves the chosen fixed-orbital space.
 * Zero-initialize out. Borrowed views live until aim_atomic_ci_result_free. */
AIM_API int32_t aim_run_atomic_ci(
    aim_ctx *ctx, const aim_atomic_ci_config *config, aim_atomic_ci_result *out);
AIM_API void aim_atomic_ci_result_free(aim_atomic_ci_result *result);

/* Fill one ordered transition 1-RDM without constructing an archive. The
 * matrices are row-major with values <bra|a^dagger_p a_q|ket> at p*n+q;
 * imag_values stores the signed imaginary part in that convention. Each
 * caller buffer must hold `value_capacity` doubles, and capacity must be at
 * least n_spin_orbitals squared; the buffers must not overlap. On success,
 * out has `transition`, `particle_number`, `full`, and `complex_spin_orbital`
 * metadata and borrows these buffers plus result-owned/static metadata. The
 * view remains valid until the result is freed or either buffer is reused. An
 * unknown state ID returns AIM_ERR_ARG and insufficient capacity returns
 * AIM_ERR_RANGE; these refusals leave buffers and out untouched. */
AIM_API int32_t aim_atomic_ci_transition_rdm(
    const aim_atomic_ci_result *result, int64_t bra_state_id, int64_t ket_state_id,
    size_t value_capacity, double *real_values, double *imag_values, aim_rdm_record *out);

/* Export all ordered pairs of the indicated state IDs, or all states for
 * n_ids=0 and ids=NULL. Every record is <bra|a^dagger_p a_q|ket>. The
 * archive owns a copy of the spin-AO to complex LS orbital map. A subset
 * retains the complete state catalog. Destroy with aim_rdm_archive_destroy.
 * Storage grows quadratically in n_ids and in n_spin_orbitals. */
AIM_API int32_t aim_atomic_ci_archive(
    const aim_atomic_ci_result *result, int32_t n_ids, const int64_t *ids, aim_rdm_archive **out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_ATOMIC_H */
