/*
 * aim_internal.h — Shared Private Structures & Cross-Module Declarations
 *
 * Included by all modular src/ C17 files (with hidden symbol visibility) and
 * once at the top of the single-file hosted aim.c (with static linkage).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_INTERNAL_H
#define AIM_INTERNAL_H

/* MSVC's /sdl treats the standard CRT's portable fopen/getenv interfaces as errors unless this is set before their
 * declarations are included. The library deliberately uses standard C functions so it remains portable to other C17
 * implementations. */
#if defined(_MSC_VER) && !defined(_CRT_SECURE_NO_WARNINGS)
#  define _CRT_SECURE_NO_WARNINGS 1
#endif

/* icx compiles at -fp-model=fast by default, which reassociates and contracts across statements: values then depend,
 * for one, on the derivative order asked for (CONVENTIONS.md Section 4.6). include/aim/export.h refuses that model, and a
 * build says /fp:precise (Windows) or -fp-model=precise (Linux); this keeps the library's own code precise under icx in
 * the modules and in the single-file copy alike, a second line behind that flag. */
#if defined(__INTEL_LLVM_COMPILER)
#  pragma float_control(precise, on)
#endif

/* No fused multiply-add contraction: values then depend on the derivative order asked for and break exact symmetry
 * cancellations (CONVENTIONS.md Sections 1.5 and 4.6). The library is compiled with -ffp-contract=off; this sets the
 * same in the sources, in the modules and in the single-file copy, for a host that compiles aim.c with gnu17 and
 * -march=native. clang and icx take the ISO C pragma; GCC does not implement it and takes its own. */
#if defined(__clang__)
#  pragma STDC FP_CONTRACT OFF
#elif defined(_MSC_VER)
#  pragma fp_contract(off) /* cl contracts only with /arch:AVX2 and /fp:contract; the library does not, whatever the flags */
#elif defined(__GNUC__) && !defined(__INTEL_COMPILER)
#  pragma GCC optimize ("fp-contract=off")
#endif

/* The system layer (CONVENTIONS.md Section 1.6). The library is ISO C17 plus an optional layer of system facilities, each
 * with a switch: AIM_DISABLE_PTHREADS (OS threads and the OpenMP backend), AIM_DISABLE_DLOPEN (loading a provider or a plugin
 * from a shared object) and AIM_DISABLE_POSIX (the rest of the POSIX layer: <unistd.h>, <sys/stat.h>, _POSIX_C_SOURCE; it
 * implies the other two). Defining AIM_DISABLE_POSIX leaves strict ISO C17. */
#if defined(AIM_DISABLE_POSIX)
#  if !defined(AIM_DISABLE_PTHREADS)
#    define AIM_DISABLE_PTHREADS 1
#  endif
#  if !defined(AIM_DISABLE_DLOPEN)
#    define AIM_DISABLE_DLOPEN 1
#  endif
#endif
#if defined(AIM_DISABLE_PTHREADS) && defined(AIM_HAVE_GCD)
#  undef AIM_HAVE_GCD /* Grand Central Dispatch is a thread backend as well */
#endif

#if !defined(_WIN32) && !defined(AIM_DISABLE_POSIX) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif
/* macOS hides sysconf(_SC_NPROCESSORS_ONLN) under _POSIX_C_SOURCE alone */
#if defined(__APPLE__) && !defined(AIM_DISABLE_POSIX) && !defined(_DARWIN_C_SOURCE)
#  define _DARWIN_C_SOURCE 1
#endif

#include "aim.h"

#include <ctype.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__SSE2__) && (defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86))
#  include <emmintrin.h>
#  include <xmmintrin.h>
#  define AIM_HAVE_X86_SSE2 1
#endif

#ifdef _OPENMP
#  include <omp.h>
#endif

#if defined(_WIN32)
#  define WIN32_LEAN_AND_MEAN
#  include <windows.h>
#  include <process.h>
#else
#  if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
#    include <pthread.h>
#  endif
#  if !defined(__wasm__) && !defined(AIM_DISABLE_POSIX)
#    include <unistd.h>
#  endif
#  if !defined(AIM_DISABLE_DLOPEN)
#    include <dlfcn.h>
#  endif
#endif

#ifdef AIM_HOSTED_TU
#  define AIM_INTERNAL static
#elif (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__) /* PE has no visibility */
#  define AIM_INTERNAL __attribute__((visibility("hidden")))
#else
#  define AIM_INTERNAL
#endif

#ifndef AIM_THREAD_LOCAL
#  if defined(_MSC_VER)
#    define AIM_THREAD_LOCAL __declspec(thread)
#  else
#    define AIM_THREAD_LOCAL _Thread_local
#  endif
#endif

/* A helper that only some configurations call (the HDF5 project runner, the WebAssembly module, the HDF5 reader) is not an
 * unused function in the hosted bundle of the others, where AIM_INTERNAL is static: clang -Werror would refuse it. */
#if defined(__GNUC__) || defined(__clang__)
#  define AIM_MAYBE_UNUSED __attribute__((unused))
#else
#  define AIM_MAYBE_UNUSED
#endif

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_linalg_parallel_worker_enter(void);
AIM_INTERNAL AIM_MAYBE_UNUSED void    aim_linalg_parallel_worker_leave(int32_t saved);

#define AIM_PI        3.14159265358979323846264338327950288
#define AIM_TWO_PI    6.28318530717958647692528676655900577
#define AIM_SQRT_PI   1.77245385090551602729816748334114518
#define AIM_MAX_LPAIR 33
#define AIM_NTUV_MAX  7770

struct aim_pool;

struct aim_ctx {
    int32_t           backend;
    int32_t           n_threads;
    aim_executor_fn custom_exec;
    void             *custom_pool;
    struct aim_pool *pool;               /* the workers of the OS-thread backend, started with the context; or NULL */
    void           *(*scratch_alloc)(size_t); /* NULL: malloc. The workers of the batch evaluators allocate their scratch
                                               * with it; only the tests of a failed allocation set it. */
    aim_density_source guide;            /* aim_ctx_set_basin_guide (1.12.0): an approximate density that proposes the
                                            * brackets of the ray integrator; valid when has_guide */
    int32_t           has_guide;
    aim_kinetic_eval_fn kinetic_eval;
    void             *kinetic_user;
    aim_int         kinetic_n_scratch;
    int32_t                 df_mode;
    int32_t                 df_mode_explicit;
    aim_gaussian_df_options df_options;
    int32_t                 has_df_options;
    struct aim_param_val   *params;
    int32_t                 n_params;
    aim_progress_fn   progress_fn;
    void             *progress_user;
    int32_t           progress_phase_idx;
    int32_t           progress_phase_cnt;
    struct aim_sym_state *sym_state;     /* the symmetry state of the run in progress (aim_sym_state.c), owned; or NULL */
    int32_t           sym_mode_override; /* 1 + AIM_SYM_MODE_* of the run in progress, or 0 for none */
    struct aim_sym_counters *sym_count;  /* certificate evaluations made through this context, owned (a pointer so that
                                          * the detectors, which take a const context, can count) */
    int32_t           gasscf_certificate_max_rank; /* test-only: a smaller rank bound of the dense minimum certificate (0: the supported range) */
    int32_t           gasscf_hvp_reference_verify_enabled; /* test-only exact fused/reference Hessian-vector comparison */
    int64_t           gasscf_hvp_reference_verify_t0_ns; /* test-only: when the comparison began (the progress lines of a long run) */
    int32_t           gasscf_hvp_reference_verify_stride; /* test-only: after the first 25 products, compare every stride-th (1: every product) */
    int64_t           gasscf_hvp_reference_verify_seen;   /* test-only: the products seen, compared or not */
    int64_t           gasscf_hvp_reference_verify_calls;
    double            gasscf_hvp_reference_verify_max_scaled_defect;
    int32_t           gasscf_hvp_reference_verify_saw_orbital;
    int32_t           gasscf_hvp_reference_verify_saw_ci;
    int64_t           gasscf_hvp_symmetry_verify_calls; /* test-only projected-HVP bilinear symmetry check */
    double            gasscf_hvp_symmetry_verify_max_scaled_defect;
    int64_t           gasscf_hvp_explicit_oracle_calls; /* test-only subgroup/full-contraction derivative comparison */
    double            gasscf_hvp_explicit_oracle_max_scaled_defect;
    double            gasscf_hvp_explicit_oracle_max_masked_effect;
    int32_t           gasscf_hvp_explicit_oracle_saw_subgroup;
    int32_t           gasscf_hvp_explicit_oracle_saw_parent_mixing;
    int64_t           gasscf_parent_frame_projector_verify_calls;
    double            gasscf_parent_frame_projector_verify_max_scaled_defect;
    double            gasscf_parent_frame_projector_verify_min_subgroup_norm;
    double            gasscf_parent_frame_projector_verify_max_leakage_ratio;
    const char       *scene_saved_topology_spec; /* borrowed exact H5 molecule spec used to load the CLI scene WFN */
    const aim_scene  *scene_reuse_base;          /* borrowed built scene reused when exporting another flow_rings mode */
    int64_t           bie_deadline_ns;   /* the BIE stage of the run in progress ends at this aim_sym_now_ns() time (0: no budget);
                                          * set and cleared by the project run, read when a basin field is made */
    volatile int32_t  bie_budget_cut;    /* 1 once a trace of the stage was answered unresolved because the deadline had passed */
};

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL void aim_ctx_set_progress_phase(aim_ctx *ctx, int32_t phase_index, int32_t phase_count);
#endif
AIM_INTERNAL void aim_report_progress(
    const aim_ctx *ctx,
    const char *phase,
    double fraction,
    int32_t step_done,
    int32_t step_total,
    const char *detail);

/* Replaces malloc for the scratch of the workers of aim_eval_density_batch and aim_eval_maxwell_fields_batch (NULL
 * restores it). What alloc returns is freed with free, so it must be NULL or a block from malloc or calloc. For tests:
 * it reaches the workers' allocation, which no wavefunction can make fail. Not part of the public interface. */
AIM_INTERNAL void aim_ctx_set_scratch_allocator(aim_ctx *ctx, void *(*alloc)(size_t));

typedef struct aim_prim_term {
    double  center[3];
    double  alpha;
    double  weight;
    int32_t exp_xyz[3];
} aim_prim_term;

typedef struct aim_logdensity_term {
    double  coefficient;
    int32_t ao_index;
} aim_logdensity_term;

typedef struct aim_edf_term {
    double  center[3];
    double  alpha;
    double  coeff;
    int32_t exp_xyz[3];
} aim_edf_term;

typedef struct aim_hermite_ctr {
    double    P[3];
    double    p;
    int32_t   L_max;
    int32_t   n_tuv;
    aim_int coeff_off;
} aim_hermite_ctr;

/* A centered signed coordinate permutation maps source axis i to target_axis[i] with sign[i]. */
typedef struct aim_bk_signed_permutation {
    uint8_t target_axis[3];
    int8_t sign[3];
} aim_bk_signed_permutation;

#define AIM_BK_MAX_SIGNED_PERMUTATIONS 48

#define AIM_NELEC_TOL      1e-3 /* electrons: two statements of one electron count */
#define AIM_INACTIVE_TOL   1e-5 /* occupation of an orbital outside the active space against 0 or 2 */
#define AIM_RDM2_TRACE_TOL 1e-6 /* relative; exported 2-RDMs meet N (N - 1) to 1e-10 or better */
#define AIM_SPIN_ANY    0 /* no spin label: both spins when doubly occupied */
#define AIM_SPIN_ALPHA  1
#define AIM_SPIN_BETA   2
#define AIM_OCC_TOL     1e-6 /* occupations this close to 0, 1 or 2 are integers (.wfn prints 7 decimals; DIRAC
                                  * natural orbitals carry 3e-7 of projection noise) */

/* What the point group did in the GASSCF of a wavefunction (src/aim_gasscf_sym.c): the group of the integrals, the Fock
 * passes that used it and the integral work against the work of the same passes in C1 (shell quartets, no screening).
 * All zero for a state that did not come out of aim's own GASSCF; mode says which run it was. */
typedef struct aim_gasscf_sym_report {
    int32_t  mode;              /* AIM_SYM_MODE_*: the mode of the run (auto, report, off) */
    int32_t  n_found;           /* operations of the nuclear frame and the declared fields, E included */
    int32_t  n_basis;           /* of those, the operations that map the basis set onto itself */
    int32_t  n_verified;        /* of those, the operations under which S and the core Hamiltonian are invariant */
    char     label[16];         /* the group of the integrals ("C1": none) */
    char     note[192];         /* what the group lost, in words (empty: nothing) */
    double   integral_residual; /* worst relative residual of S and H under a kept operation */
    int32_t  block_check;       /* -1 not run, 0 failed (the group was dropped), 1 passed */
    int32_t  n_checked;         /* groups whose first reduced pass was checked on sampled blocks of explicit integrals */
    uint32_t checked_sig[8];    /* their signatures */
    double   block_error;       /* worst difference of a sampled block between the reduced and the explicit pass */
    int32_t  n_used;            /* operations of the last reduced Fock pass */
    double   density_defect;    /* worst invariance defect of a density that a reduced pass used */
    int32_t  fock_builds, fock_reduced;   /* two-density J and K passes (core Fock, seed) and those that used the group */
    int64_t  fock_computed, fock_equivalent;
    int32_t  pair_builds, pair_reduced;   /* J passes of the pair densities of the active space, ... */
    int64_t  pair_computed, pair_equivalent;
    /* the labels (aim_gas_sym_adapt) */
    int32_t  n_closed;          /* operations of the group under which every orbital space of the seed is closed */
    char     abelian[16];       /* the Abelian subgroup (of D2h) that labels the orbitals ("D2h", "C2v", ...); empty: none */
    int32_t  order_abelian;
    int32_t  n_irrep;
    char     irrep_name[8][8];
    int32_t  blocks;            /* 1: the orbitals are adapted and labelled, and the active integrals use the labels */
    int32_t  n_adapted;         /* orbitals replaced by their projections on irreps (degenerate pairs, the noise of the seed) */
    double   adapt_change;      /* the largest change of an orbital coefficient by the adaptation */
    double   u_residual;        /* after the adaptation: the largest of |U_pq| off the diagonal and |U_pp - chi| of the elements of A */
    double   u_residual_final;  /* the same for the orbitals at the end of the run */
    double   orth_residual, orth_residual_final; /* max |C S C^t - 1| after the adaptation and at the end */
    int32_t  active_irrep[AIM_GASSCF_MAX_ACT_ORBITALS];
    char     active_label[AIM_GASSCF_MAX_ACT_ORBITALS][8];
    int64_t  eri_total, eri_allowed;      /* the active integrals (tu|vw), and the ones the product of the irreps allows */
    double   eri_forbidden_max;           /* the largest forbidden integral that the evaluations dropped */
    double   h_forbidden_max;             /* the largest h_tu between orbitals of different irreps that they dropped */
    double   eri_forbidden_explicit;      /* the largest forbidden integral of the explicit evaluation of the sampled pair densities */
    double   pair_check_error;            /* the sampled reduced Coulomb matrices against the explicit ones, relative */
    int32_t  pair_sampled;                /* the first reduced pair pass was compared with explicit integrals */
    int32_t  pair_rejected;               /* pair passes built in C1 because a pair density was not of its irrep */
    double   pair_defect, pair_defect_rejected; /* worst defect of a pair density in a reduced pass, and in a rejected one */
    /* the CI by irrep (aim_gas_blk, aim_gasscf.c) */
    int32_t  ci_blocked;        /* 1: only the determinants of the irrep of the state were in the CI space, to the end of the run */
    int32_t  n_det_full;        /* the determinants of the GAS space */
    int32_t  n_det_ci;          /* the determinants of the sector of the final state (n_det_full when the CI was not blocked) */
    int32_t  n_sector;          /* irreps with determinants */
    int32_t  sector_dim[8];     /* their numbers of determinants, by irrep */
    double   sector_energy[8];  /* the lowest root of each sector (penalised as the solver does) at the last scan, 0 where not solved */
    int32_t  ci_irrep;          /* the irrep of the final state (-1: not blocked) */
    char     ci_irrep_name[8];
    int32_t  ci_dense;          /* 1: every sector is solved at every CI solve (the space is small enough for the dense solver) and
                                 * the lowest root is the state, as in C1; 0: the irrep of the lowest-diagonal determinant is followed */
    int32_t  ci_solves, ci_changes, ci_ties; /* CI solves, changes of the sector of the state between them, solves with a tie */
    double   ci_tie_gap;        /* the smallest gap between the two lowest sectors that a tie was declared at (0: none) */
    int32_t  ci_lowest_irrep;   /* irrep of the lowest root over all sectors at the end (-1: not scanned) */
    char     declared[24];      /* the symmetry that the seed declares ("": none) */
    int32_t  declared_is_irrep, declared_is_state; /* it is the name of an irrep of A / of the irrep of the final state */
    /* the rotations of the macro-iteration (aim_gasscf.c) */
    int32_t  rot_restricted;    /* macro-iterations whose orbital rotations were restricted to orbitals of the same irrep */
    int64_t  rot_pairs;         /* pairs of orbitals of different spaces and irreps that the last of them left out */
    double   rot_forbidden_max; /* the largest orbital gradient of such a pair that they left out: zero by symmetry */
    int32_t  rot_dropped;       /* 1: it was not zero, and the C1 step was taken from then on */
    /* the projection of the rotations on the point group of the spaces (the group is larger than the Abelian subgroup of the labels) */
    int32_t  rot_full_ops;      /* operations of the group of the spaces that the projection averages over, the identity included (0: none) */
    int32_t  rot_full_iters;    /* macro-iterations whose gradient and step were projected */
    int32_t  rot_full_skipped;  /* macro-iterations in which the invariants did not hold and the step was not projected */
    double   rot_full_defect;   /* the largest of the leak of U(g) out of the spaces, the commutator of U(g) with the active density, and
                                 * the part of the gradient that the projection removed: all zero when the state has the symmetry */
    /* what the point group did to the optimization (aim_gas_sym_constraint_text) */
    int32_t  constrained;       /* 1: the orbitals and the state were constrained to a point group, 0: a C1 optimization */
    char     constraint[256];   /* the same in words: "constrained to D3h (full group projection ...)" or "unconstrained: ..." */
} aim_gasscf_sym_report;

typedef struct aim_gasscf_state {
    int32_t nao;
    int32_t n_mo;
    int32_t n_inact;
    int32_t n_act;
    int32_t n_gas;
    int32_t n_det;
    int32_t two_spin_S;
    int32_t gas_norb[6];
    int32_t cum_min[6];
    int32_t cum_max[6];
    double  s2_val;
    double  e_inact_plus_vnn;
    double  e_act_0;
    double *C_mo;            /* [n_mo * nao] row-major converged GASSCF MOs */
    double *F_inact_ao;      /* [nao * nao] inactive Fock operator */
    double *F_act_ao;        /* [nao * nao] active-density Fock operator */
    double *F_gen_mo;        /* [n_mo * n_mo] generalized Fock matrix */
    double *h_eff_act;       /* [n_act * n_act] C_act^T F_inact C_act */
    double *eri_act;         /* [n_act^4] chemist (tu|vw) */
    uint32_t *det_a;         /* [n_det] alpha orbital occupation bitmasks */
    uint32_t *det_b;         /* [n_det] beta orbital occupation bitmasks */
    double *ci_c0;           /* [n_det] ground eigenstate CI coefficients */
    double *gamma1_act;      /* [n_act * n_act] spin-summed active 1-RDM */
    double *gamma_spin_act;  /* [n_act * n_act] active spin 1-RDM */
    double *gamma2_act;      /* [n_act^4] spin-summed active 2-RDM, chemist order (trace n (n - 1)) */
    aim_gasscf_sym_report sym; /* what the point group did in the run that made this state */
} aim_gasscf_state;

/* The native RHF/ROHF stops when the largest orbital-gradient element is below AIM_NATIVE_SCF_GRADIENT_TOL, the energy changes
 * by less than 1e-10, and the density it would still change is below AIM_NATIVE_SCF_DENSITY_TOL: the first-order rotation
 * of the occupied orbitals into the virtual ones that the next step would make, F_ia / (e_a - e_i), measured by its largest
 * singular value, which is the sine of the largest principal angle between the occupied space of the iterate and that of
 * the solution. That is what the wavefunction it returns declares as its SCF convergence (aim_wfn.scf_conv), and what the
 * symmetry certificate of the orbitals compares the leakage of the occupied space with. A gradient alone says less: the
 * density error is the gradient over the gap. */
#define AIM_NATIVE_SCF_GRADIENT_TOL 1e-7
#define AIM_NATIVE_SCF_DENSITY_TOL  1e-7

/* What the point group did in the Fock builds of the native SCF that made a wavefunction (src/aim_ints_sym.c): the
 * operations found, the ones that survived each test, and the integral work done against the work of the same builds
 * in C1. Counted in shell quartets that passed the Cauchy-Schwarz screen. All zero for a wavefunction that did not
 * come out of the native SCF; mode and the counts of an SCF run in C1 say that it ran without the group. */
typedef struct aim_scf_sym_report {
    int32_t mode;               /* AIM_SYM_MODE_*: the mode of the run (auto, report, off) */
    int32_t n_found;            /* operations of the nuclear frame and the field, E included */
    int32_t n_basis;            /* of those, the operations that map the basis set onto itself */
    int32_t n_verified;         /* of those, the operations under which S and the core Hamiltonian are invariant */
    int32_t n_used;             /* of those, the operations the converged attempt kept in its last reduced Fock build */
    int32_t n_builds;           /* Fock builds, all attempts */
    int32_t n_builds_reduced;   /* ... of them with the group (the others are the plain C1 build) */
    int32_t n_builds_full;      /* ... of those, the builds whose density was invariant under every verified operation */
    int32_t block_check;        /* -1 not run, 0 failed (the group was dropped), 1 passed (every group a build used) */
    int32_t n_checked;          /* groups whose first reduced build was checked on sampled blocks */
    uint32_t checked_sig[8];    /* their signatures (hash of the set of operations) */
    char    label[16];          /* the group the integrals have */
    char    note[192];          /* what the group lost, in words (empty: nothing) */
    double  integral_residual;  /* worst relative residual of S and H under a kept operation */
    double  rejected_residual;  /* smallest relative residual of S or H among the operations that failed that test (0: none) */
    double  density_defect;     /* worst invariance defect of a density that a reduced build used */
    double  block_error;        /* worst difference of the sampled Fock blocks between the reduced and the explicit build */
    int64_t quartets_computed;  /* shell quartets evaluated */
    int64_t quartets_equivalent;/* shell quartets the same builds evaluate in C1 (computed plus the images they stand for) */
    /* the integral handle of the run (aim_ints_store_info): J/K builds with tau = 0 or a response, shell quartets that the
     * engine evaluated, and shell quartets that it digested from the store; the evaluated ones are bounded by about two
     * passes over the canonical quartets whatever the number of builds (tests/test_ints_store.c) */
    int64_t ints_builds;
    int64_t ints_evaluated;
    int64_t ints_replayed;
    int32_t ints_store_state;   /* AIM_INTS_STORE_* at the end of the run */
    /* the state that the iteration converged to (aim_wfx_write.c) */
    int32_t aufbau_checked;     /* 1: the occupations were compared with the energies of the converged effective Fock operator */
    int32_t aufbau_ok;          /* 1: no occupied orbital lies above a virtual one by more than AIM_SCF_AUFBAU_TOL */
    double  aufbau_gap;         /* the largest (energy of an occupied orbital - the lowest energy above its class), Ha */
    int32_t n_split;            /* degenerate levels of the core Hamiltonian whose members the density does not occupy alike (closed shells) */
    double  split_spread;       /* the largest spread of the occupation of the members of such a level: 0 whole, 1 one full and one empty */
    double  split_energy;       /* the core-Hamiltonian energy of that level, Ha */
    int32_t split_members;      /* its members, */
    int32_t split_occupied;     /* and how many of them are occupied */
    int32_t symmetric_tried;    /* 1: the SCF was also run with whole degenerate levels occupied, the symmetric configuration */
    double  e_symmetric;        /* its total energy, Ha (0: it did not converge, or was not tried) */
    double  e_broken;           /* the total energy of the state with the split level, which the first attempts found */
    int32_t symmetric_used;     /* 1: the symmetric configuration was the lower one, and is the state of the wavefunction */
    int32_t symmetric_filled;   /* the lower symmetric configuration has the split shell completed (1) or emptied (0) */
    double  e_sym_filled, e_sym_emptied; /* the total energies of the two symmetric configurations, the shell filled and emptied (0: did not converge) */
    int32_t symmetric_unrestricted_stability; /* unrestricted Hessian status of the lowest converged symmetric comparator */
    int32_t symmetric_constrained_stability;  /* full-group tangent Hessian status of that comparator */
    int32_t symmetric_aufbau_found; /* 1 when a symmetric comparator with an aufbau effective Fock was found */
    double  e_symmetric_aufbau;     /* lowest such symmetric comparator, total Ha; NaN when absent */
    /* Full-group ROHF/HF comparison. `reference` is the ordinary candidate before the irrep-multiplet start; its
     * symmetry is checked separately for alpha and beta. A target status of 1 means no nested integer occupation of
     * complete finite/axial core-H irrep multiplets matched these counts; it does not establish that no full-group
     * determinant exists. Status 2 means a target start was available but no full-group candidate was certified;
     * status 3 means one was. */
    int32_t rohf_symmetry_group_kind; /* 0 none, 1 certified finite group, 2 continuous axial group */
    int32_t rohf_reference_symmetry;  /* -1 unverified, 0 broken, 1 full group */
    double  rohf_reference_energy;    /* ordinary candidate before full-group starts, Ha; NaN if it did not converge */
    double  rohf_reference_alpha_defect, rohf_reference_beta_defect;
    int32_t rohf_target_status;       /* 0 not tried, 1 no complete-irrep occupation, 2 no candidate, 3 certified, 4 no verified group,
                                       * 5 open degenerate shell (the aufbau cutoff of a closed shell ends inside a shell of the group), 6 the
                                       * symmetry-preserving orbital tangent is above the scratch limit */
    int32_t rohf_target_aufbau_ok;    /* 1 if the certified candidate is aufbau */
    int32_t rohf_target_unrestricted_stability; /* full unrestricted orbital-Hessian classification */
    double  rohf_target_unrestricted_hessian_min; /* smallest checked unrestricted eigenvalue, Ha */
    int32_t rohf_target_unrestricted_negative_modes; /* certified negative modes of the unrestricted Hessian (a closed-shell state:
                                                       * the exact count up to 400 rotations) */
    int32_t rohf_target_constrained_stability; /* symmetry-preserving tangent classification; unclassified if not built */
    double  rohf_target_constrained_hessian_min; /* smallest checked invariant-tangent eigenvalue, Ha */
    double  rohf_target_energy;       /* certified full-group candidate, Ha (0 if none) */
    double  rohf_target_alpha_defect, rohf_target_beta_defect;
    int32_t rohf_target_used;         /* the certified target is the returned state */
    /* Full-group target diagnostics: distinguish multiplet packing, metric reorthogonalization, and Cayley drift. */
    int32_t rohf_target_irrep_start_status; /* status from constructing the complete-irrep start */
    int32_t rohf_target_seed_certificate_status; /* covariance certificate on the raw complete-irrep start */
    int32_t rohf_target_solver_calls;
    int32_t rohf_target_solver_start_checks;
    int32_t rohf_target_solver_start_failures;
    int32_t rohf_target_cayley_accepted_steps; /* cumulative energy-decreasing full-group steps passing covariance */
    int32_t rohf_target_covariance_failure_step; /* cumulative candidate index, zero when none */
    int32_t rohf_target_covariance_failure_status;
    int32_t rohf_target_last_solver_status;
    int32_t rohf_target_group_detection_status;
    int32_t rohf_target_symmetry_build_status;
    double  rohf_target_seed_alpha_defect, rohf_target_seed_beta_defect;
    double  rohf_target_solver_start_alpha_defect, rohf_target_solver_start_beta_defect;
    double  rohf_target_cayley_alpha_defect, rohf_target_cayley_beta_defect;
    double  rohf_target_covariance_failure_alpha_defect, rohf_target_covariance_failure_beta_defect;
    char    rohf_target_last_solver_detail[192];
    char    rohf_target_start_detail[192];
    char    rohf_target_unit_map[128]; /* e.g. C1,C2,O2,V1: complete closed, open-only and virtual axial units */
    int32_t rohf_target_reoccupation_candidates;
    char    rohf_target_reoccupation_trace[1024]; /* effective-Fock multiplet starts and their certified SCF outcomes */
    char    rohf_target_core_rank0_attempts[256]; /* core-H rank-0 trust solves */
    char    rohf_target_rank0_attempts[512]; /* effective-Fock rank-0 trust solves, retained for root-selection diagnostics */
    /* The open degenerate shell of a closed-shell full-group target (rohf_target_status 5) and the size refusal of the tangent
     * (status 6), aim_wfx_write.c. The average-of-configuration density of the group (the electrons of the degenerate set that the
     * aufbau cutoff splits shared equally by its members, whole shells elsewhere) puts the Fermi level inside a shell of
     * rohf_target_open_dim orbitals that holds rohf_target_open_pairs electron pairs, whatever the irreducible units of the shell. */
    int32_t rohf_target_open_checked;    /* 1: the average-of-configuration iteration ran for this target */
    int32_t rohf_target_open_converged;  /* 1: it converged (otherwise the target takes the search of the full-group candidates) */
    int32_t rohf_target_open_iterations;
    int32_t rohf_target_open_dim;        /* orbitals of the shell that the cutoff ends in (0: the cutoff is a boundary of shells) */
    int32_t rohf_target_open_pairs;      /* electron pairs of the count that lie in that shell */
    double  rohf_target_open_energy;     /* its orbital energy, Ha */
    double  rohf_target_open_gap_below, rohf_target_open_gap_above; /* to the next shell below and above, Ha */
    double  rohf_target_open_total_energy; /* total energy of the average-of-configuration density, Ha */
    int32_t rohf_target_tangent_rotations; /* occupied-virtual rotations of the tangent that was refused for its size (status 6) */
    double  rohf_target_tangent_bytes;     /* the dense scratch that it needs, bytes */
    /* The ordinary LOWEST route tries independent core-H and density-derived effective-Fock Newton starts.
     * Eligible stationary Aufbau candidates are ranked by energy; energy ties use a deterministic start label.
     * Legacy multistart may add an initializer, but only a separately certified Newton state can be returned. */
    int32_t normal_newton_route; /* 0 unavailable/failed, 1 direct Newton candidates, 2 legacy initializer matched, 3 legacy-start Newton candidate */
    int32_t normal_newton_selected_start; /* 0 none, 1 core-H, 2 density-derived effective-Fock, 3 legacy initializer */
    int32_t normal_newton_core_attempts;
    int32_t normal_newton_core_iterations;
    int32_t normal_newton_whole_set_start; /* 1: the orbitals that the core-H Newton start began from are those of the legacy iteration that
                                            * shares the electrons of the set that the cutoff splits (a closed shell, a group of the integrals) */
    int32_t normal_newton_fock_attempts;
    int32_t normal_newton_fock_iterations;
    int32_t normal_newton_root_search_reason; /* AIM_SCF_NORMAL_ROOT_SEARCH_* diagnostic bitmask; it does not itself force legacy search */
    int32_t normal_newton_legacy_attempts;
    int32_t normal_newton_refinement_iterations;
    int32_t normal_newton_stability; /* AIM_SCF_STABILITY_*; unclassified remains explicit */
    int32_t normal_newton_status;
    int32_t normal_newton_core_status, normal_newton_fock_status;
    int32_t normal_newton_core_stationary, normal_newton_fock_stationary;
    int32_t normal_newton_core_aufbau, normal_newton_fock_aufbau;
    int32_t normal_newton_core_stability, normal_newton_fock_stability;
    int32_t normal_newton_core_split, normal_newton_fock_split;
    double  normal_newton_hessian_min;
    double  normal_newton_gradient_max;
    double  normal_newton_core_energy, normal_newton_fock_energy; /* total energies, Ha */
    double  normal_newton_core_gradient, normal_newton_fock_gradient;
    double  normal_newton_core_hessian_min, normal_newton_fock_hessian_min;
    double  normal_newton_core_aufbau_gap, normal_newton_fock_aufbau_gap;
    double  normal_newton_core_overlap_defect, normal_newton_fock_overlap_defect;
    double  normal_newton_core_hvp_error, normal_newton_fock_hvp_error;
    double  normal_newton_overlap_defect, normal_newton_hvp_error;
    double  normal_newton_root_energy_delta;
    double  normal_newton_root_density_defect;
    int32_t normal_newton_core_symmetry_ops, normal_newton_fock_symmetry_ops;
    int32_t normal_newton_symmetry_ops;
    char    normal_newton_symmetry_group[16];
    char    normal_newton_core_symmetry_group[16];
    char    normal_newton_fock_symmetry_group[16];
    char    normal_newton_detail[200];
    char    normal_newton_core_detail[200];
    char    normal_newton_fock_detail[200];
    /* A linear molecule whose state breaks the continuous axial group (HF, CO, HCO+ and N2 in the compact basis) is one of a
     * continuous orbit of states of equal energy, the rotations about the axis, which is a null mode of the orbital Hessian. It is
     * returned polished to a hundred-thousandth of the declared convergence and in a canonical orientation: the rotation about the axis
     * for which the occupied space overlaps most with a fixed reference vector of the AO basis. */
    /* The shell that the symmetric comparison of a split state was made for (the legacy state's own, or that of a Newton state):
     * the flag names it, whatever state is returned (the symmetric configuration that replaces a broken state has no split shell). */
    int32_t compared_shell_members, compared_shell_occupied;
    double  compared_shell_energy, compared_shell_spread;
    int32_t axial_orbit;      /* 1 when the density breaks the axial group (one of a continuous orbit of equal states) */
    int32_t axial_oriented;   /* 1 when its orientation about the axis was fixed (a verified rotation was applied) */
    int32_t axial_polished;   /* 1 when the polish converged and replaced the state */
    double  axial_variation;  /* range of the orientation functional over a full turn, relative; 0 for an invariant state */
    double  axial_angle;      /* the rotation about the axis that was applied, radians in [0, 2 pi) */
    /* The density of a closed shell against the group of the integrals (aim_scf_density_group): it is invariant under density_group_ops
     * of the density_group_total operations, to the relative defect density_group_tol, and breaks the group (density_group_broken) when
     * that is fewer and an operation is lost by a margin of 1e3 over the tolerance. density_group_defect is the largest defect of the
     * operations that it keeps and density_group_lost the largest of all the operations, the one it loses when it is broken. */
    int32_t density_group_checked, density_group_ops, density_group_total, density_group_broken;
    double  density_group_defect, density_group_lost, density_group_tol;
    char    density_group_label[24]; /* the group of the integrals that the density was compared with */
    char    flag[512];          /* "" or the words of the flag; aim_last_error_detail() returns them after the call that made them */
} aim_scf_sym_report;

enum {
    AIM_SCF_NORMAL_ROOT_SEARCH_OPEN_SHELL = 1,
    AIM_SCF_NORMAL_ROOT_SEARCH_START_FAILED = 2,
    AIM_SCF_NORMAL_ROOT_SEARCH_COMPETING_ROOT = 4,
    AIM_SCF_NORMAL_ROOT_SEARCH_NONAUFBAU = 8,
    AIM_SCF_NORMAL_ROOT_SEARCH_UNSTABLE = 16,
    AIM_SCF_NORMAL_ROOT_SEARCH_SPLIT_SHELL = 32,
    AIM_SCF_NORMAL_ROOT_SEARCH_SMALL_GAP = 64,
    AIM_SCF_NORMAL_ROOT_SEARCH_UNCLASSIFIED = 128
};

/* Internal test seam for the matrix-free native RHF/ROHF exponential-chart Hessian. */
AIM_INTERNAL int32_t aim_scf_hessian_apply(
    aim_ctx *ctx, const aim_ints *ints,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *C, const double *Fa_mo, const double *Fb_mo,
    const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    const double *x, double *hx);

/* Exact unrestricted-HF Hessian action in two independent occupied/virtual orbital charts.
 * pair_spin selects alpha (0) or beta (1) for each coordinate. */
AIM_INTERNAL int32_t aim_scf_uhf_hessian_apply(
    aim_ctx *ctx, const aim_ints *ints,
    int32_t nao, int32_t m, int32_t n_alpha, int32_t n_beta,
    const double *C_alpha, const double *C_beta,
    const double *F_alpha_mo, const double *F_beta_mo,
    const int32_t *pair_spin, const int32_t *pair_p, const int32_t *pair_q, int32_t nrot,
    const double *x, double *hx);

/* The estimate of the error of the density that stops the native RHF/ROHF iteration: the rotation of the occupied space that the
 * next Roothaan step would make, the largest singular value of K_ia = F_ia / (e_a - e_i) for the occupied orbitals i (closed, then
 * open) and the orbitals a of a higher class (open, virtual), the denominator not below 0.05 Ha. Feff is the m x m effective Fock
 * matrix in the orbitals of the iterate, which need not be canonical: the e are the eigenvalues of its closed, open and virtual
 * diagonal blocks and the F_ia its elements between the eigenvectors, so that the result does not depend on how the orbitals of
 * a class are mixed among themselves. */
AIM_INTERNAL int32_t aim_scf_rotation(int32_t m, int32_t n_closed, int32_t n_occ, const double *Feff, double *kappa_out);

/* Complete the n_have orthonormal columns of U (m x m, row-major) to an orthonormal basis with projected unit vectors, to
 * rounding however close to the span of the columns before it a unit vector lies. work holds m values. AIM_ERR_PRECISION when the
 * columns cannot be completed. */
AIM_INTERNAL int32_t aim_scf_complete_orthonormal(int32_t m, int32_t n_have, double *U, double *work);

/* Exact HF energy change for the Cayley-chart delta rotation and base-frame Fock matrices.
 * The returned value is E(trial)-E(base), evaluated as a quadratic density increment. */
AIM_INTERNAL int32_t aim_scf_hf_energy_change(
    int32_t m, int32_t n_closed, int32_t n_open, const double *delta_rotation,
    const double *Fa_base_mo, const double *Fb_base_mo,
    const double *Fa_trial_mo, const double *Fb_trial_mo, double *delta_energy_out);

/* Independent AO-space HF energy increment. delta_pa/delta_pb are exact chart
 * density increments; J/K are recomputed through the supplied integral handle. */
AIM_INTERNAL int32_t aim_scf_hf_energy_change_ao(
    aim_ctx *ctx, const aim_ints *ints, int32_t nao, int32_t n_closed, int32_t n_open,
    const double *delta_pa, const double *delta_pb,
    const double *Fa_base_ao, const double *Fb_base_ao, double *delta_energy_out);

/* Decide whether the signed analytic chart increment is trustworthy when the independently
 * recomputed total-energy subtraction is rounded near zero. direct_comparable is true only
 * when both total energies used the same active integral-symmetry subgroup. */
AIM_INTERNAL int32_t aim_scf_hf_trial_delta_accept(
    size_t nn, double base_energy, double trial_energy,
    double base_abs_terms, double trial_abs_terms,
    double stable_energy_change, double predicted_reduction, int direct_comparable,
    int32_t *accepted_out, double *direct_roundoff_out, double *ratio_out);

struct aim_mag_response;

struct aim_wfn {
    int32_t  wfx_state;
    int32_t  wfx_density_kind;
    int32_t  wfx_is_spinor; /* source was tagged 2c spinor; scalar stress operators do not cover it */
    int32_t  wfx_spin_free_image; /* source is a 2c spinor file whose host declared the exact spin-free image of its state
                                   * (<AIM Spin-Free Image>); the handle is the image, and its one-electron operator is T + V_ne */
    char     hamiltonian[48]; /* first word of <Relativistic Hamiltonian>, upper case; empty when none is declared */
    char     model[64];       /* <Model>, trimmed; empty when none is declared */
    aim_wfx_state_identity wfx_identity;
    aim_rdm_archive *rdm_archive;
    int32_t  n_atoms;
    double  *atomic_Z;
    double  *nuclear_zeta; /* nullable [n_atoms]: Gaussian nuclear exponent in bohr^-2 (0 = point nucleus); NULL = all point */
    uint8_t *center_role;  /* nullable [n_atoms]: AIM_CENTER_* of each centre, set once the basis and EDF primitives are known */
    double  *atom_xyz;     /* [n_atoms * 3] */
    int32_t  cart;
    int32_t  nao;
    int32_t *ao_term_off;  /* [nao + 1] */
    aim_prim_term *terms;
    /* Optional lossless archive of the producer's contracted/uncontracted shell scheme.
     * The density representation above remains the canonical unrolled primitive basis. */
    int32_t  n_basis_shells;
    int32_t  n_basis_shell_primitives;
    int32_t  wfx_basis_archive_missing;
    int32_t *basis_shell_center;
    int32_t *basis_shell_l;
    int32_t *basis_shell_cart;
    int32_t *basis_shell_group;
    int32_t *basis_shell_coeffs_normalized;
    int32_t *basis_shell_prim_off;
    double  *basis_shell_exponents;
    double  *basis_shell_coefficients;
    /* Optional point-evaluation schedule. Terms map to exact center/exponent
     * groups so AO jets can cache Gaussian derivatives while retaining their
     * original per-AO summation order. */
    int32_t  jet_group_count;
    int32_t *jet_group_rep;  /* [jet_group_count], representative term for each Gaussian */
    int32_t *jet_term_group; /* [number of primitive terms], exact Gaussian group per term */
    int32_t  n_no;
    double  *no_occ;
    double  *no_C;         /* [n_no * nao] */
    double  *dm1_ao;       /* [nao * nao] */
    struct aim_mag_response *mag_response; /* owned: the static magnetic response of a correlated (GASSCF) state, or NULL */
    int32_t  mag_multiplet_size;           /* > 1 when this state WFN is one member of a degenerate multiplet (no individual response) */
    double   nelec;
    /* The integral of the density from the represented orbitals' AO overlap, computed by a loader or native SCF when it
     * checked the state (nelec at that time in norm_nelec): the value the basin populations must add up to. norm_known is 0
     * when no such overlap integral was computed, including raw primitive and density-fitted cartoon wavefunctions. */
    int32_t  norm_known;
    double   norm_n;
    double   norm_nelec;

    /* Optional AIMAll / ECP <EDF> core electron density primitives */
    int32_t         n_edf;
    aim_edf_term *edf_terms;

    /* External fields & metadata from AIM-WFX-3.0 */
    double   ext_efield[3];
    double   ext_bfield[3];
    double   c_light;
    int32_t  xc_tier;
    double   xc_trunc_residual;
    double   horizon_lambda_c;
    double   scf_conv;         /* the producer-declared density-convergence criterion or threshold, in its atomic-unit
                                * convention; it is not necessarily an observed residual or a posteriori error bound.
                                * 0: none declared. The symmetry certificate tolerance is derived from it (aim_sym_state.c). */
    int32_t  pair_unavailable; /* 1: the data do not determine the pair density (AIM_XC_UNAVAILABLE) */
    char     pair_unavailable_reason[48]; /* why, when the loader knows: kohn_sham_functional, pseudopotential, ... */
    int32_t  ks_defined;       /* 1: a Kohn-Sham model (xc_tier AIM_XC_KS_DFT): the determinant exchange of the orbitals scaled by
                                * the exact-exchange coefficient of ks_def, and the semilocal energy density of its components
                                * (CONVENTIONS.md 4.11.14); the pair density is a model, never an exact 2-RDM */
    aim_ks_xc_definition ks_def;
    int32_t  ks_xc_only;       /* 1 (a view that aim_ks_basin_xc_energies makes of a Kohn-Sham model): the energy density of the BIE
                                * channel is the semilocal exchange-correlation energy density alone */
    uint8_t *no_spin;          /* nullable [n_no]: AIM_SPIN_ANY, _ALPHA or _BETA */
    int32_t  no_exchange;      /* 1: the occupations do not describe a determinant here, whatever they are */
    double  *mo_C_im;          /* nullable [n_no * nao]: imaginary part of complex RT-TDDFT MOs */
    double  *nuclear_vel;      /* nullable [3 * n_atoms]: nuclear velocities in bohr / a.u. time */
    int32_t  has_ext_field_frame;
    double   em_gauge_origin[3];
    int32_t  em_has_gauge_origin;
    double   em_vec_potential[3];
    int32_t  em_has_vec_potential;
    int32_t  em_london_giao;
    double   em_time_au;
    int32_t  em_time_step_index;
    int32_t  em_frame_index;
    int32_t  em_n_pulse_modes;
    aim_em_pulse_mode *em_pulse_modes;
    int32_t  n_freq1;
    void    *freq1_blocks;
    int32_t  n_freq2;
    void    *freq2_blocks;

    /* Cumulant modes & precompressed Hermite-Maxwell buffers (mode 0 = dm1_ao, 1..n_xc = cumulant) */
    int32_t  n_xc_modes;
    double  *xc_lambdas;
    double  *xc_ao_mats;
    int32_t  xc_is_det_exchange;
    int32_t *xc_det_mode_a;
    int32_t *xc_det_mode_b;
    int32_t  n_xc_r1_vecs;
    double  *xc_r1_vecs;   /* [n_xc_r1_vecs * nao] */
    int32_t *xc_r1_mode_a; /* [n_xc_modes], -1 for dense active-active mode */
    int32_t *xc_r1_mode_b; /* [n_xc_modes], -1 for dense active-active mode */
    uint64_t xc_herm_bytes_refused; /* nonzero: pair density withheld because its Hermite tables exceed the budget */
    int32_t  herm_dirty;
    int32_t  n_hcenters;
    aim_hermite_ctr *hcenters;
    double  *herm_coeffs;

    /* Interatomic mirror planes (r - mirror_cbar) . n_m = 0; none are recorded in 1.7.1 (n_mirror_planes = 0) */
    int32_t  n_mirror_planes;
    double   mirror_cbar[3];
    double   mirror_normals[16][3];

    /* BK-only exact scalar-field symmetry. These do not populate legacy ray/IAS mirror state. */
    int32_t  n_bk_mirror_planes;
    double   bk_mirror_cbar[3];
    double   bk_mirror_normals[16][3];
    int32_t  n_bk_signed_permutations;
    double   bk_signed_permutation_center[3];
    aim_bk_signed_permutation bk_signed_permutations[AIM_BK_MAX_SIGNED_PERMUTATIONS];

    /* Optional correlated spin-density 1-RDM and converged GASSCF CI/orbital state */
    int32_t           has_spin_1rdm;
    int32_t           spin_two_S;
    double            spin_s2;
    double           *dm_spin_ao;    /* nullable [nao * nao]: D_alpha - D_beta */
    aim_gasscf_state *gasscf_state;  /* nullable owned GASSCF response state */
    aim_scf_sym_report scf_sym;      /* the point group of the native SCF that made this wavefunction (all zero otherwise) */
    char     gasscf_constraint[256]; /* what the point group did to the GASSCF that made this wavefunction ("": it is not one); the words of
                                      * aim_gasscf_sym_report.constraint, kept in the WFX (<AIM GASSCF Constraint>), the AIM-H5 file
                                      * (/system/gasscf_constraint) and the JSON container */
    aim_import_record import;        /* what a foreign-format import did (present == 0: nothing): the Molden reader, aim_molden.c; kept in the
                                      * WFX (<AIM Import Record>) and the AIM-H5 file (/system/import_record) */
};

/* The magnetic (time-odd) coupled-perturbed SA-GASSCF glue lives in aim_gasscf_magnetic_glue.inc, which aim_gasscf.c
 * includes when this macro is defined (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF). */
#define AIM_GASSCF_MAGNETIC_GLUE 1

/* The speed of light, in atomic units, that a state is evaluated with: the value that the state declares (the second
 * field of <Relativistic Hamiltonian>, <Speed of Light au>, or /system/c_au), AIM_C_AU for a state that declares none.
 * Every quantity of a loaded state that contains c uses this and never AIM_C_AU directly (CONVENTIONS.md Section 3.2). */
static inline double aim_wfn_c_au(const aim_wfn *w) { return (w && w->c_light > 0.0) ? w->c_light : AIM_C_AU; }

/* London (GIAO) orbitals in a uniform magnetic field (aim_london.c, CONVENTIONS.md Section 4.12). The orbitals of a
 * state that declares the London flag and a nonzero field carry the phase exp(i k_mu . r) of the centre R_mu of each
 * basis function, k_mu = -(1/2) B x (R_mu - O), and the kinetic energy of the electron (charge -1) is that of the
 * mechanical momentum -i grad + A(r), A(r) = (1/2) B x (r - O). O is the <Field Gauge Origin> that the state declares, the
 * origin of the frame otherwise. */
static inline int aim_wfn_london_active(const aim_wfn *w)
{
    return w && w->em_london_giao && (w->ext_bfield[0] != 0.0 || w->ext_bfield[1] != 0.0 || w->ext_bfield[2] != 0.0);
}
/* The reason that such a state gives for the basin interaction energies and the pair density that it does not have
 * (at most 47 characters: pair_unavailable_reason). */
#define AIM_LONDON_BIE_CODE "magnetic_field_energy_unsupported"

/* Angular momentum bounds of a primitive, lx + ly + lz. The density code (Hermite expansion of aim_md_1d_gen,
 * the R^0_{tuv} tables and the fields built on them) holds pairs up to total 12, so a primitive that carries density
 * is limited to AIM_MAX_ANGULAR_MOMENTUM in total, not merely in each of lx, ly, lz. The integral engine goes to
 * AIM_MAX_PRIM_L; raw primitives above the first bound may exist for it as long as no orbital or matrix of the
 * density touches them. */
#define AIM_MAX_PRIM_L 16

/* Gaussian exponents that the constructors accept: finite, positive and within a range that keeps pair sums, products
 * and the prefactors built from them finite. A NaN or negative exponent led out of bounds in the integral tables. */
#define AIM_MAX_SQUARE 46340 /* largest count whose square is a 32-bit integer */

#define AIM_ALPHA_MIN 1e-30
#define AIM_ALPHA_MAX 1e30

static inline int aim_alpha_ok(double alpha) { return alpha >= AIM_ALPHA_MIN && alpha <= AIM_ALPHA_MAX; }

static inline int aim_alphas_ok(const double *alpha, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!aim_alpha_ok(alpha[k])) return 0;
    }
    return 1;
}

/* nuclear coordinates: finite and within this many bohr of the origin; the searches and rays do not return far beyond */
#define AIM_COORD_MAX 1e6

static inline int aim_coords_ok(const double *x, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!(fabs(x[k]) <= AIM_COORD_MAX)) return 0;
    }
    return 1;
}

static inline int aim_all_finite(const double *v, size_t n)
{
#if defined(AIM_HAVE_X86_SSE2)
    const __m128i exp_mask = _mm_set1_epi32(0x7ff00000);
    __m128i bad = _mm_setzero_si128();
    size_t k = 0;
    for (; k + 4u <= n; k += 4u) {
        const __m128 p0 = _mm_castpd_ps(_mm_loadu_pd(v + k));
        const __m128 p1 = _mm_castpd_ps(_mm_loadu_pd(v + k + 2u));
        const __m128i hi = _mm_castps_si128(_mm_shuffle_ps(p0, p1, _MM_SHUFFLE(3, 1, 3, 1)));
        const __m128i hi_exp = _mm_and_si128(hi, exp_mask);
        bad = _mm_or_si128(bad, _mm_cmpeq_epi32(hi_exp, exp_mask));
    }
    if (_mm_movemask_epi8(bad) != 0) return 0;
    for (; k < n; ++k) {
        if (!isfinite(v[k])) return 0;
    }
    return 1;
#else
    for (size_t k = 0; k < n; ++k) {
        if (!isfinite(v[k])) return 0;
    }
    return 1;
#endif
}

static inline double aim_hypot3(double x, double y, double z)
{
    const double s = x * x + y * y + z * z;
    if (s > 1e-290 && s < 1e290) return sqrt(s);
    return hypot(hypot(x, y), z);
}

/* Error-free sum of two finite binary64 values (Knuth TwoSum). */
static inline void aim_two_sum(double a, double b, double *sum_out, double *error_out)
{
    const double sum = a + b;
    const double b_virtual = sum - a;
    const double a_virtual = sum - b_virtual;
    const double b_roundoff = b - b_virtual;
    const double a_roundoff = a - a_virtual;
    *sum_out = sum;
    *error_out = a_roundoff + b_roundoff;
}

static inline int aim_exact_pair_sum_equal(double a, double b, double c, double d)
{
    double sum_ab, error_ab, sum_cd, error_cd;
    aim_two_sum(a, b, &sum_ab, &error_ab);
    aim_two_sum(c, d, &sum_cd, &error_cd);
    return sum_ab == sum_cd && error_ab == error_cd;
}

/* Exact real-coordinate check for y = c_target + sign * (x - c_source), without trusting a rounded affine result. */
static inline int aim_exact_centered_coordinate_match(double x, double c_source, int sign,
                                                         double c_target, double y)
{
    if (sign == 1) return aim_exact_pair_sum_equal(c_target, x, y, c_source);
    if (sign == -1) return aim_exact_pair_sum_equal(c_target, c_source, y, x);
    return 0;
}

static inline int aim_ao_above_density_l(const aim_wfn *wfn, int32_t mu)
{
    for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
        const int32_t *l = wfn->terms[it].exp_xyz;
        if (l[0] + l[1] + l[2] > AIM_MAX_ANGULAR_MOMENTUM) return 1;
    }
    return 0;
}

/* an AO coefficient vector with weight on such a function */
static inline int aim_vector_above_density_l(const aim_wfn *wfn, const double *c)
{
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        if (c[mu] != 0.0 && aim_ao_above_density_l(wfn, mu)) return 1;
    }
    return 0;
}

/* an AO matrix [nao * nao] with an element in the row or column of such a function */
static inline int aim_matrix_above_density_l(const aim_wfn *wfn, const double *m)
{
    size_t n = (size_t)wfn->nao;
    for (size_t mu = 0; mu < n; ++mu) {
        if (!aim_ao_above_density_l(wfn, (int32_t)mu)) continue;
        for (size_t nu = 0; nu < n; ++nu) {
            if (m[mu * n + nu] != 0.0 || m[nu * n + mu] != 0.0) return 1;
        }
    }
    return 0;
}

/* Inline combinatorics & Boys function shared across modules */
static inline double aim_dfact_odd(int n)
{
    double p = 1.0;
    for (int k = 1; k <= n; k += 2) {
        p *= (double)k;
    }
    return p;
}

static inline int aim_tuv_idx(int t, int u, int v)
{
    int s = t + u + v;
    int rem = u + v;
    return (s * (s + 1) * (s + 2)) / 6 + (rem * (rem + 1)) / 2 + v;
}

static inline void aim_boys_vec(int m_max, double T, double *F)
{
    static const double aim_boys_inv_odd[256] = {
        1.0 / 1.0, 1.0 / 3.0, 1.0 / 5.0, 1.0 / 7.0, 1.0 / 9.0, 1.0 / 11.0, 1.0 / 13.0, 1.0 / 15.0,
        1.0 / 17.0, 1.0 / 19.0, 1.0 / 21.0, 1.0 / 23.0, 1.0 / 25.0, 1.0 / 27.0, 1.0 / 29.0, 1.0 / 31.0,
        1.0 / 33.0, 1.0 / 35.0, 1.0 / 37.0, 1.0 / 39.0, 1.0 / 41.0, 1.0 / 43.0, 1.0 / 45.0, 1.0 / 47.0,
        1.0 / 49.0, 1.0 / 51.0, 1.0 / 53.0, 1.0 / 55.0, 1.0 / 57.0, 1.0 / 59.0, 1.0 / 61.0, 1.0 / 63.0,
        1.0 / 65.0, 1.0 / 67.0, 1.0 / 69.0, 1.0 / 71.0, 1.0 / 73.0, 1.0 / 75.0, 1.0 / 77.0, 1.0 / 79.0,
        1.0 / 81.0, 1.0 / 83.0, 1.0 / 85.0, 1.0 / 87.0, 1.0 / 89.0, 1.0 / 91.0, 1.0 / 93.0, 1.0 / 95.0,
        1.0 / 97.0, 1.0 / 99.0, 1.0 / 101.0, 1.0 / 103.0, 1.0 / 105.0, 1.0 / 107.0, 1.0 / 109.0, 1.0 / 111.0,
        1.0 / 113.0, 1.0 / 115.0, 1.0 / 117.0, 1.0 / 119.0, 1.0 / 121.0, 1.0 / 123.0, 1.0 / 125.0, 1.0 / 127.0,
        1.0 / 129.0, 1.0 / 131.0, 1.0 / 133.0, 1.0 / 135.0, 1.0 / 137.0, 1.0 / 139.0, 1.0 / 141.0, 1.0 / 143.0,
        1.0 / 145.0, 1.0 / 147.0, 1.0 / 149.0, 1.0 / 151.0, 1.0 / 153.0, 1.0 / 155.0, 1.0 / 157.0, 1.0 / 159.0,
        1.0 / 161.0, 1.0 / 163.0, 1.0 / 165.0, 1.0 / 167.0, 1.0 / 169.0, 1.0 / 171.0, 1.0 / 173.0, 1.0 / 175.0,
        1.0 / 177.0, 1.0 / 179.0, 1.0 / 181.0, 1.0 / 183.0, 1.0 / 185.0, 1.0 / 187.0, 1.0 / 189.0, 1.0 / 191.0,
        1.0 / 193.0, 1.0 / 195.0, 1.0 / 197.0, 1.0 / 199.0, 1.0 / 201.0, 1.0 / 203.0, 1.0 / 205.0, 1.0 / 207.0,
        1.0 / 209.0, 1.0 / 211.0, 1.0 / 213.0, 1.0 / 215.0, 1.0 / 217.0, 1.0 / 219.0, 1.0 / 221.0, 1.0 / 223.0,
        1.0 / 225.0, 1.0 / 227.0, 1.0 / 229.0, 1.0 / 231.0, 1.0 / 233.0, 1.0 / 235.0, 1.0 / 237.0, 1.0 / 239.0,
        1.0 / 241.0, 1.0 / 243.0, 1.0 / 245.0, 1.0 / 247.0, 1.0 / 249.0, 1.0 / 251.0, 1.0 / 253.0, 1.0 / 255.0,
        1.0 / 257.0, 1.0 / 259.0, 1.0 / 261.0, 1.0 / 263.0, 1.0 / 265.0, 1.0 / 267.0, 1.0 / 269.0, 1.0 / 271.0,
        1.0 / 273.0, 1.0 / 275.0, 1.0 / 277.0, 1.0 / 279.0, 1.0 / 281.0, 1.0 / 283.0, 1.0 / 285.0, 1.0 / 287.0,
        1.0 / 289.0, 1.0 / 291.0, 1.0 / 293.0, 1.0 / 295.0, 1.0 / 297.0, 1.0 / 299.0, 1.0 / 301.0, 1.0 / 303.0,
        1.0 / 305.0, 1.0 / 307.0, 1.0 / 309.0, 1.0 / 311.0, 1.0 / 313.0, 1.0 / 315.0, 1.0 / 317.0, 1.0 / 319.0,
        1.0 / 321.0, 1.0 / 323.0, 1.0 / 325.0, 1.0 / 327.0, 1.0 / 329.0, 1.0 / 331.0, 1.0 / 333.0, 1.0 / 335.0,
        1.0 / 337.0, 1.0 / 339.0, 1.0 / 341.0, 1.0 / 343.0, 1.0 / 345.0, 1.0 / 347.0, 1.0 / 349.0, 1.0 / 351.0,
        1.0 / 353.0, 1.0 / 355.0, 1.0 / 357.0, 1.0 / 359.0, 1.0 / 361.0, 1.0 / 363.0, 1.0 / 365.0, 1.0 / 367.0,
        1.0 / 369.0, 1.0 / 371.0, 1.0 / 373.0, 1.0 / 375.0, 1.0 / 377.0, 1.0 / 379.0, 1.0 / 381.0, 1.0 / 383.0,
        1.0 / 385.0, 1.0 / 387.0, 1.0 / 389.0, 1.0 / 391.0, 1.0 / 393.0, 1.0 / 395.0, 1.0 / 397.0, 1.0 / 399.0,
        1.0 / 401.0, 1.0 / 403.0, 1.0 / 405.0, 1.0 / 407.0, 1.0 / 409.0, 1.0 / 411.0, 1.0 / 413.0, 1.0 / 415.0,
        1.0 / 417.0, 1.0 / 419.0, 1.0 / 421.0, 1.0 / 423.0, 1.0 / 425.0, 1.0 / 427.0, 1.0 / 429.0, 1.0 / 431.0,
        1.0 / 433.0, 1.0 / 435.0, 1.0 / 437.0, 1.0 / 439.0, 1.0 / 441.0, 1.0 / 443.0, 1.0 / 445.0, 1.0 / 447.0,
        1.0 / 449.0, 1.0 / 451.0, 1.0 / 453.0, 1.0 / 455.0, 1.0 / 457.0, 1.0 / 459.0, 1.0 / 461.0, 1.0 / 463.0,
        1.0 / 465.0, 1.0 / 467.0, 1.0 / 469.0, 1.0 / 471.0, 1.0 / 473.0, 1.0 / 475.0, 1.0 / 477.0, 1.0 / 479.0,
        1.0 / 481.0, 1.0 / 483.0, 1.0 / 485.0, 1.0 / 487.0, 1.0 / 489.0, 1.0 / 491.0, 1.0 / 493.0, 1.0 / 495.0,
        1.0 / 497.0, 1.0 / 499.0, 1.0 / 501.0, 1.0 / 503.0, 1.0 / 505.0, 1.0 / 507.0, 1.0 / 509.0, 1.0 / 511.0
    };
    if (T <= 1e-15) {
        for (int m = 0; m <= m_max; ++m) {
            const double inv0 = (m < 256) ? aim_boys_inv_odd[m] : (1.0 / (double)(2 * m + 1));
            const double inv1 = (m + 1 < 256) ? aim_boys_inv_odd[m + 1] : (1.0 / (double)(2 * m + 3));
            F[m] = inv0 - T * inv1;
        }
        return;
    }
    /* Asymptotic form drops exp(-T) terms; scale threshold with m_max up to L = 66 */
    double T_asymp = (m_max > 13) ? (62.0 + 2.5 * (double)(m_max - 13)) : 62.0;
    if (T >= T_asymp) {
        double inv_2T = 0.5 / T;
        F[0] = 0.5 * AIM_SQRT_PI / sqrt(T);
        for (int m = 1; m <= m_max; ++m) {
            F[m] = (double)(2 * m - 1) * inv_2T * F[m - 1];
        }
        return;
    }
    double exp_mT = exp(-T);
    double T_down = (double)m_max + 18.0;
    if (T < T_down) {
        double two_T = 2.0 * T;
        double term = (m_max < 256) ? aim_boys_inv_odd[m_max] : (1.0 / (double)(2 * m_max + 1));
        double sum = term;
        for (int k = 1; k < 260; ++k) {
            const int idx = m_max + k;
            const double inv = (idx < 256) ? aim_boys_inv_odd[idx] : (1.0 / (double)(2 * idx + 1));
            term *= two_T * inv;
            sum += term;
            if (term <= 1e-16 * sum && (double)(2 * idx + 1) > two_T) {
                break;
            }
        }
        double fm = exp_mT * sum;
        F[m_max] = fm;
        for (int m = m_max - 1; m >= 0; --m) {
            const double inv = (m < 256) ? aim_boys_inv_odd[m] : (1.0 / (double)(2 * m + 1));
            fm = (two_T * fm + exp_mT) * inv;
            F[m] = fm;
        }
    } else {
        double sT = sqrt(T);
        double inv_2T = 0.5 / T;
        F[0] = (0.5 * AIM_SQRT_PI / sT) * erf(sT);
        for (int m = 0; m < m_max; ++m) {
            F[m + 1] = ((double)(2 * m + 1) * F[m] - exp_mT) * inv_2T;
        }
    }
}

/* Nuclear charge model. A nucleus of charge Z and Gaussian exponent zeta > 0 carries the charge density
 * (zeta/pi)^(3/2) exp(-zeta r^2) (Visscher-Dyall, the model of the host's Gaussian nuclei); zeta = 0 is a point
 * nucleus. With x = sqrt(zeta) r its potential is Z erf(x)/r, and the charge inside radius r is Z m(x) with
 * m(x) = erf(x) - (2/sqrt(pi)) x exp(-x^2). The point branch stays with the caller, whose guard at r = 0 differs. */
static inline double aim_nuclear_gaussian_potential(double Z, double zeta, double r)
{
    const double s = sqrt(zeta), x = s * r;
    if (x < 1e-5) {
        const double x2 = x * x;
        return Z * (2.0 / AIM_SQRT_PI) * s *
               (1.0 - x2 * (1.0 / 3.0) + x2 * x2 * (1.0 / 10.0) - x2 * x2 * x2 * (1.0 / 42.0));
    }
    return Z * erf(x) / r;
}

/* Z m(x) / r^3, so that the nuclear electric field at displacement d from the centre is d times this factor.
 * Below x = 1 the series m(x)/x^3 = (2/sqrt(pi)) sum_k (-1)^k 2 x^(2k) / ((2k + 3) k!) avoids the cancellation of
 * the closed form; the factor is finite at the centre, where the field vanishes with d. */
static inline double aim_nuclear_gaussian_field_factor(double Z, double zeta, double r)
{
    const double s = sqrt(zeta), x = s * r;
    if (x < 1.0) {
        const double x2 = x * x;
        double term = 1.0, sum = 0.0;
        for (int k = 0; k < 40; ++k) {
            const double t = term * 2.0 / (double)(2 * k + 3);
            sum += (k & 1) ? -t : t;
            if (t <= 1e-17 * fabs(sum)) break;
            term *= x2 / (double)(k + 1);
        }
        return Z * (2.0 / AIM_SQRT_PI) * s * s * s * sum;
    }
    return Z * (erf(x) - (2.0 / AIM_SQRT_PI) * x * exp(-x * x)) / (r * r * r);
}

static inline double aim_wfn_nuclear_zeta(const aim_wfn *wfn, int32_t a)
{
    return (wfn && wfn->nuclear_zeta && a >= 0 && a < wfn->n_atoms) ? wfn->nuclear_zeta[a] : 0.0;
}

/* Electrostatic potential of the nuclear charge of centre a at distance r, in the declared charge model (the point
 * branch gives zero at r = 0), and the factor f with which the nuclear electric field at displacement d is d f
 * (r2 = |d|^2, r = |d|). */
static inline double aim_wfn_nuclear_phi(const aim_wfn *wfn, int32_t a, double r)
{
    const double Z = wfn->atomic_Z[a], zeta = aim_wfn_nuclear_zeta(wfn, a);
    if (zeta > 0.0 && Z != 0.0) return aim_nuclear_gaussian_potential(Z, zeta, r);
    return (r > 1e-15) ? Z / r : 0.0;
}

static inline double aim_wfn_nuclear_field_factor(const aim_wfn *wfn, int32_t a, double r2, double r)
{
    const double Z = wfn->atomic_Z[a], zeta = aim_wfn_nuclear_zeta(wfn, a);
    if (zeta > 0.0 && Z != 0.0) return aim_nuclear_gaussian_field_factor(Z, zeta, r);
    return (r > 1e-15) ? (Z / (r2 * r)) : 0.0;
}

/* Roles of the centres in the energy accounting (CONVENTIONS.md 4.2): a ghost has no charge; an external point charge
 * has charge and no function (basis or EDF primitive) centred on it, as DIRAC's NOORBT centres; every other charged
 * centre is a nucleus. The roles are assigned once the functions of the handle are known; without them every centre is
 * read as a nucleus, so no repulsion is dropped. */
AIM_INTERNAL int32_t aim_center_roles_from_terms(
    int32_t n_atoms, const double *Z, const double *xyz,
    size_t n_terms, const aim_prim_term *terms, int32_t n_edf, const aim_edf_term *edf, uint8_t *roles_out);
AIM_INTERNAL int32_t aim_wfn_assign_center_roles(aim_wfn *wfn);
/* Choose the shared constructor convention without altering a source shell archive.
 * For s and p the Cartesian and spherical expansions coincide. */
AIM_INTERNAL int32_t aim_wfn_basis_constructor_convention(const aim_wfn_basis_shells *shells,
    int32_t *cartesian_out, int32_t *normalized_out, int32_t *nao_out);
/* Stable algebraic puncture for the pointwise punctured-Maxwell evaluator: nearest point nucleus or external point
 * charge, excluding finite Gaussian nuclei and ghost centres. */
AIM_INTERNAL int32_t aim_wfn_nearest_point_charge(const aim_wfn *wfn, const double xyz[3]);
static inline int aim_wfn_is_external_charge(const aim_wfn *wfn, int32_t a)
{
    return wfn && wfn->center_role && a >= 0 && a < wfn->n_atoms && wfn->center_role[a] == AIM_CENTER_EXTERNAL_CHARGE;
}

/* Classical repulsion of the charged centres, sum over pairs of Z_a Z_b / R_ab. The repulsion among external point
 * charges is not part of the energy of the Hamiltonian the host solved (DIRAC, PySCF QM/MM and Gaussian omit it):
 * *e_kept is the sum over every other pair, *e_external_self the omitted sum, signed. role may be NULL (no centre is
 * an external charge). Two charged centres at one point return AIM_ERR_RANGE. */
AIM_INTERNAL int32_t aim_center_repulsion(
    int32_t n_atoms, const double *Z, const double *xyz, const uint8_t *role,
    double *e_kept, double *e_external_self, int32_t *n_external);

/* Cross-module internal functions */
AIM_INTERNAL void    aim_wfn_mark_pair_unavailable(aim_wfn *wfn);
AIM_INTERNAL void    aim_wfn_mark_pair_unavailable_reason(aim_wfn *wfn, const char *reason); /* the first reason is kept */
/* Kohn-Sham model (aim_ks_wfn.c, CONVENTIONS.md 4.11.14). aim_ks_definition_parse reads the text between the tags of
 * `<AIM Exchange-Correlation Functional Definition>` (AIM_ERR_PARSE with aim_last_error_detail naming the line; an unknown
 * key is kept in unknown_keys, another VERSION returns the version alone); aim_ks_definition_format returns the same text,
 * malloc'd, one record per line, reals as %.17e. aim_ks_spin_density_point gives the spin densities and the gradient
 * invariants of the occupied orbitals; aim_ks_energy_density_point the semilocal energy density of the definition. */
AIM_INTERNAL int32_t aim_ks_definition_parse(const char *begin, const char *end, aim_ks_xc_definition *out);
AIM_INTERNAL char   *aim_ks_definition_format(const aim_ks_xc_definition *def);
AIM_INTERNAL int32_t aim_ks_spin_density_point(const aim_wfn *wfn, const double xyz[3], double rho[2], double sigma[3]);
AIM_INTERNAL int32_t aim_ks_energy_density_point(const aim_wfn *wfn, const double xyz[3], double *e_out);
/* aim_last_error_detail: set (printf form) by the parser that refuses an input, cleared by the entries that load or convert */
AIM_INTERNAL void    aim_error_detail_set(const char *fmt, ...);
AIM_INTERNAL void    aim_error_detail_clear(void);
AIM_INTERNAL void    aim_parallel_for(const aim_ctx *ctx, aim_int n_items, aim_range_fn fn, void *arg);

/* (3,-3) attractors near the nuclei and their capture radii: att_xyz[3 nat], att_cap[nat]; symmetrised only over the
 * mirror planes of the wavefunction, of which 1.7.1 records none */
AIM_INTERNAL void    aim_find_basin_attractors(const aim_wfn *wfn, double *att_xyz, double *att_cap);
/* as aim_find_basin_attractors for the atoms flagged in only[n_atoms] (NULL: all); the others keep their nuclear position.
 * The calls of the density that the ascents made are added to *n_calls (may be NULL). */
AIM_INTERNAL void    aim_find_basin_attractors_sel(const aim_wfn *wfn, const uint8_t *only, double *att_xyz, double *att_cap,
                                                   int64_t *n_calls);
/* ---- the pi space of a planar molecule as an explicit GASSCF partition (src/aim_pi_space.c; internal in 1.1.1) ----
 * aim_wfn_place_pi_space rotates the closed rows of an RHF or ROHF seed (the determinant, its density and its energy do not change)
 * into the rows that are even under the mirror of the plane of the nuclei, the sigma rows, and then the rows that are odd, the pi
 * rows, each block in the basis of the Fock operator of the determinant in ascending energy, the singly occupied rows last, and
 * rebuilds the exchange modes of the seed from them. axis is the Cartesian axis (0, 1, 2) perpendicular to the plane. The
 * complete pi space is then the explicit partition n_inactive = n_inactive, one GAS space of n_pi_closed + n_pi_open +
 * (virtual pi orbitals) orbitals with the n_pi_electrons electrons: the solver completes the frame with the virtual orbitals of the
 * Fock operator in ascending energy, and n_pi_virtual_lead says how many of the leading ones are odd (the caller refuses a
 * space that needs more). A seed whose closed space is not invariant under the mirror is refused by name. */
typedef struct aim_pi_space_report {
    int32_t n_inactive;         /* the closed rows that are even under the mirror: aim_gasscf_spec.n_inactive */
    int32_t n_pi_closed;        /* the closed rows that are odd, next */
    int32_t n_pi_open;          /* the singly occupied rows, last (all of them odd) */
    int32_t n_pi_electrons;     /* 2 n_pi_closed + n_pi_open */
    int32_t n_pi_virtual_lead;  /* leading virtual orbitals of the Fock operator of the determinant that are odd */
    int32_t n_pi_ao;            /* basis functions that are odd under the mirror */
    int32_t n_lead;             /* entries of lead_energy_ha and lead_odd that were evaluated (at most 8) */
    double  plane_coordinate;   /* bohr: the plane, along the axis */
    double  plane_spread;       /* bohr: the largest distance of a nucleus from it */
    double  mirror_leak;        /* largest amplitude of a closed row in the parity that is not its own (before the rotation) */
    double  lumo_energy_ha;     /* the lowest virtual orbital energy of the Fock operator of the determinant */
    double  lead_energy_ha[8];  /* the energies of the leading virtual orbitals */
    int32_t lead_odd[8];        /* 1 odd (pi), 0 even, -1 mixed */
    char    detail[200];
} aim_pi_space_report;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfn_place_pi_space(aim_ctx *ctx, aim_wfn *seed, int32_t axis, aim_pi_space_report *report_out);
/* the closed rows of a seed in the basis of its Fock operator in ascending energy, the determinant unchanged: a frontier window of rows
 * is then a window of orbitals by energy (for a molecule with no mirror that separates sigma from pi) */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfn_order_closed_rows(aim_ctx *ctx, aim_wfn *seed, int32_t *n_closed_out);
/* aim_compute_aromaticity with the per-basin localization record, delta(A,B) and V_xc(A,B) of the atoms from the same AOM integration
 * (atoms_out [n_atoms], delta_out and vxc_out [n_atoms * n_atoms], each nullable): the sum rule of a state costs no second integration */
AIM_INTERNAL int32_t aim_compute_aromaticity_atoms(
    aim_ctx *ctx, const aim_wfn *wfn, int32_t max_rings, aim_ring_aromaticity *rings_out, int32_t *n_rings_out,
    aim_aom_atom_result *atoms_out, double *delta_out, double *vxc_out);
/* ---- integration over one atomic basin (src/aim_basin.c) ----
 * The density enters only through the callbacks, so any real density with a gradient can use it. The callbacks run
 * concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic. The attractors are
 * a list of its own, of any length: the maxima of the density, nuclear or not. An ascent that reaches none of them
 * is assigned to the nearest. */
struct aim_basin_channel_field;
struct aim_basin_surfaces;

typedef struct aim_basin_field {
    const void    *user;
    aim_int      n_scratch;
    /* ln(rho) and grad(rho)/rho */
    void         (*log_density)(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3]);
    /* Optional row-major Hessian of ln(rho); NULL uses a numerical derivative of log_density. */
    int32_t      (*log_hessian)(const void *user, const double x[3], double *scratch, double H[9]);
    double       (*density)(const void *user, const double x[3], double *scratch);
    /* out4 = {rho, G, K, V_BIE (0 without compute_bie)} */
    void         (*sample)(const void *user, const double x[3], double *scratch, double out4[4]);
    int32_t        n_attr;
    int32_t        target;        /* the attractor whose basin is integrated */
    const double  *attr_xyz;      /* [3 * n_attr] */
    const double  *attr_cap;      /* [n_attr]: capture radius, bohr */
    const double  *attr_weight;   /* [n_attr] or NULL: preference in the choice of the polar axis */
    double         origin[3];     /* the rays start here, inside the target basin: its nucleus or attractor */
    double         origin_Z;      /* nuclear charge there, for the radial break points; 0 where there is none */
    double         origin_zeta;   /* finite Gaussian nuclear exponent there (bohr^-2); 0 for a point nucleus */
    int32_t        compute_bie;
    int32_t        n_center;      /* further centres of the density (nuclei, basis centres); may be 0 */
    const double  *center_xyz;    /* [3 * n_center] */
    int32_t        n_mirror;      /* symmetry planes (r - mirror_point) . n = 0 that no ascent crosses */
    const double  *mirror_normals; /* [3 * n_mirror] */
    const double  *mirror_point;   /* [3] */
    double         unit;           /* the unit of length of all of the above, in bohr; 0 is 1. aim_basin_view_create
                                    * sets it below 1 where centers come closer than ordinary bond lengths */
    /* 1.12.0, optional (NULL: nothing changes): the same field with a cheap approximate density, in the same unit of
     * length and with the same attractors. The ray integrator uses it only to propose brackets of an interatomic
     * surface; every proposal is checked with this field's own density before it is used. */
    const struct aim_basin_field *guide;
    /* 1.3.0, optional (NULL: nothing changes): the surfaces of the bond critical points of this field, in bohr
     * (aim_basin_surfaces_create). The ray integrator uses them only to propose where a ray crosses a surface; every
     * proposal is confirmed by the ascents of this field on both sides before it is used. */
    const struct aim_basin_surfaces *surfaces;
    int32_t        ray_nprobe;       /* 0 uses default 512 */
    int32_t        ray_max_segments; /* 0 uses default 16 */
    int32_t        ray_max_depth;    /* 0 uses default 14 */
    int32_t        line_npanel;      /* 0 uses default 64 */
    double         ray_far_min;      /* channel rays: scanned for ownership at least out to this radius (in the unit of length of
                                      * the field); 0 keeps the default max(32, 4 reach). Beyond it a ray is taken to stay inside
                                      * its basin and the algebraic r^-2 tails of the volume channels are integrated to infinity
                                      * with the ownership of the nodes, so the error of that tail is about eps A / r_far for a
                                      * tail amplitude A: a caller whose budget is tighter than that sets this (the 4c regional
                                      * field does, aim_4c_regional_far_radius) */
    int32_t        ascent_max_steps; /* 0 uses default 6000 (Tsit5 explicit step budget) */
    int32_t        stiff_max_steps;  /* 0 uses default 3000 (Rodas5P stiff-step budget) */
    int64_t        deadline_ns;      /* 0: none. Else the aim_sym_now_ns() time after which every owner trace answers
                                      * "unresolved" at once, so that the ray integration ends with a named, non-converged
                                      * outcome (basin.max_seconds, CONVENTIONS.md 4.15) */
    volatile int32_t *deadline_cut;  /* NULL, or a flag of the context that every trace answered after the deadline sets to 1
                                      * (the same value from every worker): the stage then knows that it was cut */
    int32_t        phi_fold;         /* 0 or 1: full sphere; >1: certified axial sectors when channels == NULL */
    int32_t        symmetry_certified;
    double         ray_frame[9];
    double         dipole_projector[9];
    const struct aim_basin_channel_field *channels; /* optional strict vector-valued regional field sampling */
} aim_basin_field;

#define AIM_BASIN_MAX_CHANNELS 64 /* per cubature call; regional callers may batch output rows */

typedef struct aim_basin_channel_work {
    int64_t n_point_samples;       /* successful callback entry points, including boundary samples */
    int64_t n_density_evaluations; /* analytic point-density evaluations made by the callback */
    int64_t n_bie_evaluations;     /* analytic punctured-Maxwell point evaluations made by the callback */
} aim_basin_channel_work;

/* Optional vector-valued field integral layered on the ray basin cubature. `shared` must remain valid for the duration
 * of the cubature call; callbacks may read it concurrently. Each ray worker creates one private workspace and reuses it
 * for point evaluations assigned to that worker. Mutable callback state belongs in that workspace or in disjoint,
 * worker-indexed slots. The sample callback returns pointwise channels and electron density separately; it must return
 * finite values in the units used by `aim_basin_field`. Ownership always uses the independent exact log_density callback.
 * A caller may request finite axial azimuth folding only with a certified stabilizer, an orthonormal adapted ray frame,
 * and channels already averaged over that stabilizer. */
typedef struct aim_basin_channel_field {
    const void *shared;
    int32_t n_channels;
    int32_t (*workspace_create)(const void *shared, void **workspace_out);
    void (*workspace_destroy)(const void *shared, void *workspace);
    void (*workspace_worker_id)(const void *shared, void *workspace, int32_t worker_id);
    int32_t (*sample)(const void *shared, void *workspace, const double x[3],
                      double channel_values[AIM_BASIN_MAX_CHANNELS], double *rho_out);
    /* Optional all-owner mode: owner is the exact basin attractor for x, or -1 at a stationary boundary. A callback
     * may scatter a certified symmetry orbit into several owner-row channels and return their density sum in rho_out. */
    int32_t (*sample_owner)(const void *shared, void *workspace, int32_t owner,
                            const double x[3], double channel_values[AIM_BASIN_MAX_CHANNELS], double *rho_out);
    void (*workspace_work)(const void *shared, const void *workspace, aim_basin_channel_work *work_out);
    /* Optional private diagnostic hook after a radial panel is evaluated. It may run on several workers and must not
     * affect the panel decision. `disposition` is 0 for split, 1 for accepted, and 2 for terminal but unconverged. */
    void (*panel_progress)(const void *shared, void *workspace, int32_t target, int32_t panel_depth,
                           int32_t disposition, double density_error, double density_budget,
                           const double *channel_errors, const double *channel_budgets);
    int32_t phi_fold; /* 0 or 1: full sphere; >1: certified finite axial sectors */
    int32_t symmetry_certified; /* field, ray origin, owners, and output-row permutation share this stabilizer */
    int32_t channels_invariant; /* ordinary sample returns each channel already averaged over the stabilizer */
    int32_t diagnostic_group_width; /* test-only grouping for per-owner progress output; zero outside diagnostics */
    double ray_frame[9]; /* orthonormal rows: e1, e2, e3; e3 is the certified axis, phi=0 is e1 */
    double dipole_projector[9]; /* group-average projector applied to the density-derived dipole */
    /* Nonzero: the caller has certified that every channel, the ownership and the ray origin are invariant under EVERY rotation about the
     * axis e3 of ray_frame (a continuous axial group), not only under the finite phi_fold group. aim_basin_cubature then integrates ONE
     * meridian and weights it by 2 pi (the route "axial-meridian", aim_cubature_route), after a sentinel check of a few rays at other
     * azimuths that withdraws the route when they disagree. It requires `sample` (not sample_owner), phi_fold > 1 with
     * symmetry_certified (they carry the frame and the projector), and the dipole channels already projected on the axis. */
    int32_t axial_meridian;
} aim_basin_channel_field;

enum {
    AIM_RAY_PROBE_COARSE = 0,
    AIM_RAY_PROBE_SEARCH,
    AIM_RAY_PROBE_SETTLE,
    AIM_RAY_PROBE_COMPLEMENT,
    AIM_RAY_PROBE_STAGE_COUNT
};

typedef struct aim_ray_work {
    int64_t n_integrated_ray_calls;
    int64_t n_signature_ray_calls;
    int64_t n_owner_probe_calls[AIM_RAY_PROBE_STAGE_COUNT];
    int64_t n_owner_probe_failures[AIM_RAY_PROBE_STAGE_COUNT];
    int64_t n_integrated_owner_probe_calls[AIM_RAY_PROBE_STAGE_COUNT];
    int64_t n_integrated_owner_probe_failures[AIM_RAY_PROBE_STAGE_COUNT];
    int64_t n_signature_owner_probe_calls[AIM_RAY_PROBE_STAGE_COUNT];
    int64_t n_signature_owner_probe_failures[AIM_RAY_PROBE_STAGE_COUNT];
    int64_t n_radial_owner_calls;
    int64_t n_radial_owner_failures;
    int64_t n_channel_point_samples;
    int64_t n_density_evaluations;
    int64_t n_bie_evaluations;
    int64_t n_far_scan_rays;     /* channel rays scanned for ownership out beyond the default far radius max(32, 4 reach) (a larger ray_far_min) */
    int64_t n_far_crossing_rays; /* of them, the rays whose ownership changes (the last crossing lies) beyond that radius */
} aim_ray_work;

typedef struct aim_ray_tol {
    double N; /* electrons per basin */
    double L; /* hartree, for int (K - G) */
    double E; /* hartree, for G + V_BIE */
    int32_t n_channels;
    double channel_abs[AIM_BASIN_MAX_CHANNELS]; /* independent absolute tolerances */
} aim_ray_tol;

enum {
    AIM_RAY_CAUSE_ORIGIN_OWNER = 0,
    AIM_RAY_CAUSE_CAPTURE_UNRESOLVED,
    AIM_RAY_CAUSE_UNLISTED_MAXIMUM,
    AIM_RAY_CAUSE_SCAN_LIMIT,
    AIM_RAY_CAUSE_COORDINATE_LIMIT,
    AIM_RAY_CAUSE_PROBE_LIST_OVERFLOW,
    AIM_RAY_CAUSE_CROSSING_LIMIT,
    AIM_RAY_CAUSE_SEGMENT_LIMIT,
    AIM_RAY_CAUSE_COMPLEMENT_LIMIT,
    AIM_RAY_CAUSE_ASCENT_UNFINISHED, /* an ascent used its whole budget of steps (the stiff leg near a saddle) and neither reached a listed attractor nor stopped */
    AIM_RAY_CAUSE_COUNT
};

/* The bits of the flag that aim_basin_owner and the ascents of the surface search return as `unlisted`: a non-zero flag leaves the ascent
 * not vouched for, and the bits say why (the callers that only test it for zero are unchanged). AIM_ASCENT_UNLISTED is the flag that
 * the caller explains itself (the maximum that missing_topology names, the ownership of the strict route); the other bits name the
 * ascent's own conditions. */
#define AIM_ASCENT_UNLISTED           1
#define AIM_ASCENT_UNFINISHED         2 /* the budget of the steps ran out before the ascent reached a listed attractor or a stationary point */
#define AIM_ASCENT_STATIONARY_MAXIMUM 4 /* the ascent stopped at a maximum of the density, near a listed attractor, that did not capture it */

typedef struct aim_ray_accum {
    double N;
    double dip[3]; /* - int (r - origin) rho */
    double vol;    /* where rho >= 0.001 */
    double G;
    double K;
    double V_BIE;
    double err_N;      /* radial error estimates: sum of |Kronrod - Gauss| over accepted panels */
    double err_L;
    double err_V;
    double angular_error_N; /* angular absolute embedded-rule estimate, separate from err_N */
    double theta_error_N;
    double phi_error_N;
    int64_t n_points;
    int32_t n_unconverged;
    int32_t n_channels;
    double channel[AIM_BASIN_MAX_CHANNELS];
    double err_channel[AIM_BASIN_MAX_CHANNELS]; /* radial absolute embedded-rule estimates */
    double angular_error_channel[AIM_BASIN_MAX_CHANNELS]; /* angular absolute estimates, separate from err_channel */
    double theta_error_channel[AIM_BASIN_MAX_CHANNELS];
    double phi_error_channel[AIM_BASIN_MAX_CHANNELS];
    int64_t n_unresolved_nodes;
    int64_t n_unresolved_rays; /* current line mesh ray/meridian ownership failures */
    int64_t n_unresolved_signature_rays; /* non-integrating rays that failed to certify an angular signature */
    int64_t n_unresolved_probe_evaluations; /* unresolved ray probes, including replaced placement probes */
    int64_t n_coordinate_limit_nodes;
    int64_t n_unlisted_max_nodes; /* verified missing maxima, persistent hard topology failures */
    int64_t n_coordinate_limit_events; /* coordinate-domain failures, including compactified tail splits */
    int64_t n_surface_break_limits; /* meridian surface-signature changes beyond its configured panel budget */
    int64_t n_complement_probe_checks; /* staggered strict probes inside equal-owner radial intervals */
    int64_t n_complement_pockets; /* additional owner changes discovered by those probes */
    int64_t n_meridian_signature_checks; /* staggered probes inside equal-signature theta intervals */
    int64_t n_meridian_hidden_changes; /* additional surface changes found by those probes */
    int64_t n_stationary_boundary_nodes; /* resolved measure-zero stationary nodes omitted from the basin */
    double stationary_boundary_weight; /* diagnostic density quadrature weight at omitted stationary nodes */
    int64_t n_ray_cause[AIM_RAY_CAUSE_COUNT]; /* distinct ray status causes; a ray can carry more than one cause */
    aim_ray_work work; /* cumulative work over the cubature call, including replaced adaptive panels */
} aim_ray_accum; /* sums over rays */

typedef struct aim_crossing {
    double  r;
    int32_t neighbor; /* the other basin for the target-only path */
    int32_t owner_before;
    int32_t owner_after;
} aim_crossing;

#define AIM_RAY_NSEG 16

/* attractor reached by adaptive steepest ascent from pt. gmin_out (may be NULL) receives the smallest
 * |grad ln rho| met on the way, which vanishes on an interatomic surface. An ascent that ends on a maximum of
 * density 1e-8 or more further than 0.5 bohr from every listed attractor gives pt to the listed attractor nearest to
 * pt, whether or not unlisted_out is given; unlisted_out (may be NULL) is then set to 1, and left alone otherwise.
 * captured_out (may be NULL) distinguishes terminal capture from the fallback owner at an early stop. An ascent
 * in stiff regions near a nearly degenerate pair of critical points switches automatically from Tsit5(4) to
 * stiffly-accurate Rodas5P using the exact unit-gradient Jacobian; unlisted_out is then also set where it ends on a
 * maximum no listed attractor holds, or runs out of steps. */
/* Counters of the ray integrator, for tests and for measuring the guide (1.12.0). Plain integers: meant for a serial
 * context. Off by default; aim_basin_stats_enable(1) also makes the integrator count its calls of the density. */
enum {
    AIM_STAT_EXACT_LOGRHO = 0, /* calls of the field's log_density */
    AIM_STAT_EXACT_DENSITY,    /* calls of the field's density */
    AIM_STAT_GUIDE_CALLS,      /* calls of the guide's log_density */
    AIM_STAT_PROBES,           /* exact ascents started by the ray scan (aim_ray_probe) */
    AIM_STAT_GUIDE_TRIALS,     /* guide proposals that reached exact verification */
    AIM_STAT_GUIDE_HITS,       /* of those, the proposals that held */
    AIM_STAT_SURFACE_TRIALS,   /* changes of owner given to the surfaces of the bond critical points */
    AIM_STAT_SURFACE_HITS,     /* of those, the crossings that the exact ascents confirmed */
    AIM_STAT_COUNT
};
AIM_INTERNAL void aim_basin_stats_enable(int on);
AIM_INTERNAL int  aim_basin_stats_on(void);
AIM_INTERNAL void aim_basin_stats_reset(void);
AIM_INTERNAL void aim_basin_stats_add(int which, int64_t n);
AIM_INTERNAL int64_t aim_basin_stats_get(int which);
/* Test-only bounded profiles for the exact shared-owner regional field: modes 1/2 stop after one ray/meridian; mode 3 runs
 * the full regional route and prints angular parent/child progress. These symbols are private to test diagnostics. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfn_regional_cost_profile_set(int32_t enable);
AIM_INTERNAL int32_t aim_wfn_regional_cost_profile_get(void);
AIM_INTERNAL double aim_basin_effective_population_tolerance(const aim_ctx *ctx, double requested_tolerance);
AIM_INTERNAL int aim_basin_flow_ray_populations_disagree(const aim_ctx *ctx, double requested_tolerance,
                                                         double flow_population, double ray_population);

AIM_INTERNAL int32_t aim_basin_owner(const aim_basin_field *fd, const double pt[3], double lat_tol,
                                         double *scratch, double *gmin_out, int *unlisted_out, int *captured_out);
/* An ascent that comes within its capture radius of an attractor is taken to be in that basin. This checks the balls:
 * from sample points on each sphere (26 fixed directions, the principal axes of the Hessian of ln rho at the maximum,
 * and towards and away from the attractors within 6 bohr) the ascent, run with that ball shrunk eightfold, must still
 * end on the attractor. A ball that fails is reduced until it passes and then by four more; cap is updated in place
 * (fd->attr_cap must be cap). Balls that pass keep their radius, so results change only where a ball held part of
 * another basin. A listed attractor must also be a maximum (Newton iteration from it reaches a point of negative
 * definite Hessian of ln rho within half the radius) and no two may reach the same one; a failure is counted like a
 * ball that cannot be verified. A sampled test, not a proof. Returns the number of balls and entries that still fail at
 * 1e-5 bohr, or a negative status. */
AIM_INTERNAL int32_t aim_basin_fit_capture(const aim_basin_field *fd, double *cap);
/* ---- interatomic surfaces from their bond critical points (1.3.0) ----
 * An interatomic surface is the set of ascents that end at a bond critical point. An ascent that starts beside it comes close to that
 * point, and its signed height over the surface, read where it enters a small sphere about the point, is a smooth function of where it
 * started: a crossing of a ray is a root of that function. The height of the surface on each sphere is a Fourier series in the azimuth,
 * made once by ascents. fd is the field after its capture radii were fitted, in bohr; cp_xyz [3 * n_cp] are its (3,-1) points. A point
 * whose surface cannot be tabulated is left out (n_refused), and its crossings are then bisected as without surfaces. *out is NULL where
 * no point is usable. Free with aim_basin_surfaces_destroy, after the last use of the field. */
typedef struct aim_basin_surfaces aim_basin_surfaces;
AIM_INTERNAL int32_t aim_basin_surfaces_create(const aim_ctx *ctx, const aim_basin_field *fd, int32_t n_cp, const double *cp_xyz,
                                               aim_basin_surfaces **out);
AIM_INTERNAL void aim_basin_surfaces_destroy(aim_basin_surfaces *surfaces);
AIM_INTERNAL int32_t aim_basin_surfaces_count(const aim_basin_surfaces *surfaces, int32_t *n_refused_out);
/* ---- the energy density of a molecule as one table (src/aim_energy_table.c, 1.3.0) ----
 * The energy density of aim_eval_maxwell_point does not depend on the nucleus given to it: that nucleus only decides how its own
 * infinite term is subtracted. One table therefore serves every basin. Space is covered by balls about the nuclei (cubed sphere and
 * ln r), an octree between them and an outer region (cubed sphere and 1/r); each box holds a tensor Chebyshev interpolant of eight
 * terms a side and is halved until the size of its last coefficients, times the volume it weighs, is at most tol_box
 * (hartree). AIM_ERR_RANGE: more than max_samples evaluations would be needed; nothing is returned. */
typedef struct aim_energy_table aim_energy_table;
typedef struct aim_energy_table_report {
    int64_t n_boxes;
    int64_t n_samples;       /* evaluations of the energy density */
    double  error_estimate;  /* hartree: the sum over all boxes of the estimates above; an estimate, not a bound */
} aim_energy_table_report;
AIM_INTERNAL int32_t aim_energy_table_create(const aim_ctx *ctx, const aim_wfn *wfn, double tol_box, int64_t max_samples,
                                             aim_energy_table **out, aim_energy_table_report *report_out);
AIM_INTERNAL void aim_energy_table_destroy(aim_energy_table *table);
/* 1 and the energy density at x (bohr); 0 where the table does not reach (within 1e-5 bohr of a nucleus, beyond 1e6 radii) */
AIM_INTERNAL int aim_energy_table_eval(const aim_energy_table *table, const double x[3], double *u_out);
/* The same field measured in another unit of length (bohr): points map back to bohr before callback evaluation, and
 * density plus vector point channels scale by unit^3 so their integrals keep physical values. Scalar N, int G, int K
 * and BIE energy keep their values; dipoles and volumes come back as unit and unit^3 times those in the view. The
 * coordinate guard remains 1e6 bohr. Vector workspace lifecycle callbacks delegate to the source field.
 * Returns NULL when out of memory; free with aim_basin_view_destroy. */
typedef struct aim_basin_view aim_basin_view;
AIM_INTERNAL aim_basin_view *aim_basin_view_create(const aim_basin_field *fd, double unit);
AIM_INTERNAL void    aim_basin_view_destroy(aim_basin_view *v);
AIM_INTERNAL const aim_basin_field *aim_basin_view_field(const aim_basin_view *v);
/* one direction (unit vector) from the origin, over all of its in-basin segments, per steradian */
AIM_INTERNAL int32_t aim_basin_ray(const aim_basin_field *fd, const aim_ray_tol *tol, const double dir[3],
                                       aim_ray_accum *out);
/* the whole basin: adaptive meridian scan & azimuthal sector cubature */
AIM_INTERNAL int32_t aim_basin_cubature(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *tol,
                                            int64_t max_rays, aim_ray_accum *total, aim_basin_report *report /* may be NULL */);
AIM_INTERNAL int32_t aim_basin_cubature_profile_meridian(
    const aim_basin_field *fd, const aim_ray_tol *tol, double phi,
    aim_ray_accum *total_out, aim_basin_report *report_out /* required */);
/* How a cubature was done: the full azimuthal cubature or, for a channel field that carries axial_meridian, the single meridian. */
typedef struct aim_cubature_route {
    int32_t kind;             /* out: 0 the full azimuthal cubature, 1 the axial meridian (one meridian, weight 2 pi) */
    int32_t withdrawn;        /* out: 1 when the axial meridian was requested and withdrawn: the sentinel disagreed, or the meridian did not meet
                               * its budgets, or its rays could not be allocated (aim_basin_cubature_ex then ran the full cubature) */
    int64_t n_lines;          /* out: meridian lines integrated by the axial route (1), 0 for the full cubature */
    int64_t n_sentinel_rays;  /* out: rays of the sentinel */
    double  sentinel_worst;   /* out: the largest mismatch of the sentinel in units of its threshold (below 1: agrees) */
    double  sentinel_delta;   /* out: the largest absolute difference that the sentinel measured between azimuths (a ray, per steradian); 4 pi
                               * times it is added to the angular errors of the meridian */
    int64_t discarded_points; /* out: the points of the meridian that was withdrawn (work that the full cubature did not reuse) */
    double  phi;              /* out: the azimuth of the meridian of the axial route */
    char    note[200];        /* out: why the route was withdrawn, empty otherwise */
} aim_cubature_route;
AIM_INTERNAL int32_t aim_basin_cubature_ex(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *tol,
                                            int64_t max_rays, aim_ray_accum *total, aim_basin_report *report /* may be NULL */,
                                            aim_cubature_route *route /* may be NULL */);
/* The axial meridian of fd alone (no dispatch, no fallback), for tests: status AIM_OK with a converged result, or AIM_ERR_PRECISION
 * when the sentinel disagrees or the meridian cannot meet its budgets (route->withdrawn is then 1 and route->note says why; total holds
 * nothing after a sentinel withdrawal and the unconverged meridian after a budget withdrawal, and must not be used either way);
 * AIM_ERR_NOMEM when its rays cannot be allocated; AIM_ERR_ARG for a field that does not carry the preconditions of the route. */
AIM_INTERNAL int32_t aim_basin_cubature_axial(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *tol,
                                               aim_ray_accum *total, aim_basin_report *report, aim_cubature_route *route);

AIM_INTERNAL int32_t aim_dgetrf(int32_t n, double *A_lu, int32_t *pivots, int32_t *bad_pivot_out);
AIM_INTERNAL int32_t aim_dgetrs(int32_t n, int32_t nrhs, const double *A_lu, const int32_t *pivots,
                                const double *B_rhs, double *X_out);
AIM_INTERNAL int32_t aim_dpotrf(int32_t n, double *A_lower, int32_t *bad_pivot_out);
AIM_INTERNAL int32_t aim_dpotrs(int32_t n, int32_t nrhs, const double *A_lower, const double *B_rhs,
                                double *X_out);
AIM_INTERNAL void    aim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs);
/* Matrix-free trust-region Newton step in caller-packed Euclidean tangent coordinates. The HVP callback must apply the
 * exact symmetric Hessian-vector product, including any chart-curvature terms. The optional projection is a fixed,
 * linear, idempotent, self-adjoint tangent projector; callers with another metric whiten their coordinates first. A
 * zero projected gradient returns a zero step and stationary_candidate=1 without probing the Hessian. That reports
 * stationarity only: callers decide whether their root/sector is a minimum, saddle, or acceptable stationary target.
 * AIM_ERR_CONVERGE with iteration_limited=1 means the HVP budget ended with the best finite in-ball iterate having
 * validated positive model decrease; callers may use it only as a trust candidate and must still check the actual
 * trial. The HVP budget includes periodic product/residual refreshes. */
typedef int32_t (*aim_newton_hvp_fn)(void *user, int32_t n, const double *v, double *Hv);
typedef int32_t (*aim_newton_project_fn)(void *user, int32_t n, double *v);
typedef struct aim_newton_trust_options {
    double  radius;          /* positive Euclidean trust radius in the caller's scaled coordinates */
    double  gradient_tol;    /* nonnegative absolute norm for the stationary early exit and CG residual */
    double  curvature_tol;   /* nonnegative Rayleigh-quotient threshold for near-null curvature */
    int32_t max_iterations;  /* positive budget for all Hessian-vector products */
} aim_newton_trust_options;
typedef struct aim_newton_trust_report {
    int32_t status;                 /* same status returned by aim_newton_trust_step */
    const char *failure_stage;      /* static diagnostic label for a failed internal operation; NULL on success */
    int32_t iterations;             /* HVP applications made */
    int32_t stationary_candidate;   /* projected gradient was within tolerance; no Hessian was probed */
    int32_t linear_converged;       /* projected Newton equation residual reached gradient_tol */
    int32_t iteration_limited;      /* a validated bounded trust step remains after the Krylov iteration cap */
    int32_t boundary_hit;           /* step lies on the trust boundary */
    int32_t negative_curvature;     /* an encountered search direction had negative curvature */
    int32_t near_null_curvature;    /* an encountered direction was within curvature_tol of zero */
    double  gradient_norm;          /* norm after tangent projection */
    double  residual_norm;          /* final residual norm for H step = -gradient */
    double  step_norm;
    double  predicted_reduction;    /* -gradient^T step - 0.5 step^T H step; zero on stationarity */
} aim_newton_trust_report;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_newton_trust_step(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const aim_newton_trust_options *options, double *step, aim_newton_trust_report *report_out /* required */);
/* Same exact Euclidean trust model with PCG search directions. The positive diagonal contains entries of an
 * algorithmic SPD metric M (not M^-1); residuals are preconditioned by M^-1 and projected back into the caller's
 * fixed tangent. The Euclidean trust boundary, exact HVP model, negative-curvature handling, and candidate checks
 * are unchanged. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_newton_trust_step_preconditioned(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const double *positive_diagonal, const aim_newton_trust_options *options,
    double *step, aim_newton_trust_report *report_out /* required */);
/* Convert a finite symmetric-Hessian diagonal into a scale-free positive
 * Jacobi metric max(|H_ii|/max_j |H_jj|, sqrt(DBL_EPSILON)); the all-zero
 * diagonal maps to the identity metric. A common positive scale does not
 * change exact PCG iterates. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_newton_abs_diagonal_metric(
    int32_t n, const double *hessian_diagonal, double *positive_diagonal_out);
/* Root-targeted stationarity solve for symmetric indefinite Hessians. CGLS minimizes the linearized residual
 * ||gradient + H step|| in the caller's projected Euclidean tangent space, with an explicit step-norm bound. It is
 * intended for excited/state-specific and saddle stationary targets, not energy minimization. The exact HVP and
 * projector contracts above apply. The caller must preserve root identity and accept/reject a trial using the actual
 * projected stationarity residual. A bounded step may be returned with AIM_OK while linear_converged is false;
 * AIM_ERR_CONVERGE means Krylov budget exhaustion or a least-squares stationary but inconsistent root equation, and
 * candidate_available says whether the diagnostic Krylov step remains valid. CGLS squares the Hessian condition number;
 * near-singular/breakdown cases are reported rather than resolved by an unguarded small pivot. */
typedef struct aim_newton_root_options {
    double  radius;             /* positive Euclidean trust radius in caller-scaled coordinates */
    double  stationarity_tol;   /* nonnegative absolute tolerance for ||gradient + H step|| */
    int32_t max_iterations;     /* positive CGLS iteration bound */
} aim_newton_root_options;
typedef struct aim_newton_root_report {
    int32_t status;                    /* same status returned by aim_newton_root_step */
    int32_t iterations;                /* CGLS Krylov iterations */
    int32_t hvp_applications;          /* exact Hessian-vector callbacks, including initialization */
    int32_t candidate_available;       /* step is a valid diagnostic/bounded Krylov candidate */
    int32_t stationary_candidate;      /* initial projected gradient met tolerance; no HVP was probed */
    int32_t linear_converged;          /* ||gradient + H step|| met stationarity_tol */
    int32_t least_squares_stationary;  /* normal residual H(gradient + H step) reached roundoff scale */
    int32_t radius_limited;            /* the unconstrained CGLS line minimizer lay outside the trust ball */
    int32_t rank_deficient;            /* least-squares stationarity with a nonzero root residual */
    double  initial_residual_norm;     /* norm of projected gradient */
    double  linearized_residual_norm;  /* norm of projected gradient + H step */
    double  predicted_residual_reduction; /* initial_residual_norm - linearized_residual_norm */
    double  step_norm;
} aim_newton_root_report;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_newton_root_step(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    const aim_newton_root_options *options, double *step, aim_newton_root_report *report_out /* required */);
/* Trust-region root step by the Lanczos process, for a symmetric Hessian: the exact minimizer of ||g + H s|| over the Krylov space
 * of H and the projected gradient at the radius of the call, found by a small dense trust-region solve in an orthonormal basis that
 * is kept, so that the next radius at the same point (after a rejected trial) costs no product. One product per Lanczos step; the
 * space grows until the full-space optimality residual of the step is below 1e-3 ||H g|| at two consecutive sizes, the space is
 * invariant, an interior step meets the tolerance, or `max_iterations` (capped at n) vectors are reached. The projector and HVP
 * contracts are those of aim_newton_root_step, and the report has the same fields: AIM_OK for a step that is converged (to
 * stationarity_tol or to the trust ball), AIM_ERR_CONVERGE with candidate_available for a budget exhausted at the cap or for an
 * invariant space with a residual above the tolerance (a root equation without a root: least_squares_stationary and
 * rank_deficient). hvp_applications is that of the call; iterations is the size of the space. The model is created at a point
 * from its gradient and destroyed with it (destroy accepts NULL). */
typedef struct aim_newton_root_lanczos aim_newton_root_lanczos;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_newton_root_lanczos_create(
    int32_t n, const double *gradient, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    int32_t max_iterations, aim_newton_root_lanczos **model_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_newton_root_lanczos_step(
    aim_newton_root_lanczos *model, const aim_newton_root_options *options, double *step,
    aim_newton_root_report *report_out /* required */);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_newton_root_lanczos_destroy(aim_newton_root_lanczos *model);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_newton_root_lanczos_correct(
    aim_newton_root_lanczos *model, const double *residual, double limit, double *correction_out);
AIM_INTERNAL int     aim_inv3x3(const double M[9], double inv[9]);
/* Newton step -H^{-1} g in the eigenbasis of H, with no absolute threshold on H: returns 0 if H vanishes */
AIM_INTERNAL int     aim_newton_step3(const double H[9], const double g[3], double step[3]);
AIM_INTERNAL int     aim_solve_linear4x4(const double A_in[16], const double b_in[4], double x_out[4]);
AIM_INTERNAL int32_t aim_spline1d_fit(int32_t n, const double *x, const double *y, double *c);
AIM_INTERNAL void    aim_spline1d_eval(
    int32_t n, const double *x, const double *c, double t, double *val_out, double *d1_out, double *d2_out);
static inline double aim_md_1d_val(const double *E, int lb, int nt, int i, int j, int t)
{
    return E[((size_t)i * (size_t)(lb + 1) + (size_t)j) * (size_t)nt + (size_t)t];
}

AIM_INTERNAL void    aim_md_1d_gen_dyn(int la, int lb, double p, double PA, double PB, double kab, double *E);
AIM_INTERNAL int     aim_ints_matches_wfn(const aim_ints *ints, const aim_wfn *wfn);
/* Direct exchange on a fixed sparse real AO-pair support. Pair indices are
 * canonical lower triangle (mu >= nu), sorted lexicographically by (mu,nu).
 * The action is exact on the projected pair-product mask; it does not certify
 * the omitted-support tail, which belongs to the support builder. D/K are one
 * raw, unweighted value per pair, so both directed off-diagonal D terms are
 * included by the precomputed action. */
typedef struct aim_ints_sparse_exchange_plan aim_ints_sparse_exchange_plan;
typedef struct aim_ints_sparse_exchange_report {
    int64_t n_support_pair, n_terms, n_shell_quartets;
    int32_t max_neighbors;
    int32_t projected_support_only;
    int32_t full_support_bound_available;
    double  projected_action_abs_bound; /* 0 within the projected pair-product mask, excludes roundoff */
    double  full_support_abs_bound;     /* NAN until supplied by a certified support owner */
} aim_ints_sparse_exchange_report;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_sparse_exchange_plan_create(
    int32_t nao, int32_t n_atoms, const int32_t *ao_term_off, const aim_prim_term *terms,
    const double *Z, const double *xyz, const double *zeta, int64_t n_pair,
    const int32_t *mu, const int32_t *nu, aim_ints_sparse_exchange_plan **out,
    aim_ints_sparse_exchange_report *report);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_ints_sparse_exchange_plan_destroy(aim_ints_sparse_exchange_plan *plan);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_sparse_exchange_apply(
    aim_ctx *ctx, const aim_ints_sparse_exchange_plan *plan, const double *D_pair, double *K_pair,
    aim_ints_sparse_exchange_report *report);
AIM_INTERNAL void    aim_hermite_seeded_R(
    int L_top, double X_PC, double Y_PC, double Z_PC, const double *seed_n, double *R0_out);
AIM_INTERNAL void    aim_hermite_seeded_quartet_R(
    int L_top, double X_PC, double Y_PC, double Z_PC, const double *seed_n, double *R0_out);

/* Sparse scalar Coulomb plan. The borrowed inputs use the unrolled
 * primitive convention of aim_wfn, without constructing a dense density
 * or all shell pairs. Z are signed nuclear charges. A positive zeta
 * changes Vne only. Vnn uses point cross terms, no external-only sites.
 * mu>=nu pairs in strictly increasing (mu,nu) order. D is one symmetric
 * matrix entry per pair. The plan supplies the off-diagonal factor 2.
 * All geometry and primitive data needed by apply are owned by the plan. */
typedef struct aim_sparse_coulomb_basis {
    int32_t nao, n_atoms;
    const int32_t *ao_term_off;
    const aim_prim_term *terms;
    const double *Z, *xyz, *zeta;
} aim_sparse_coulomb_basis;
typedef struct aim_sparse_coulomb_plan aim_sparse_coulomb_plan;
typedef struct aim_sparse_coulomb_report {
    uint64_t n_sources, n_nodes, n_visits, n_near, n_far;
    double ee, en, nn, en_reciprocal;
    double near_ee, near_en, near_nn, far_ee, far_en, far_nn;
    double ee_error, en_error, nn_error, max_j_error, max_vne_error;
    double max_penetration, max_taylor, max_primitive_loss;
} aim_sparse_coulomb_report;
/* Total Cartesian order 0..16. kernel_tol is a dimensionless absolute
 * kernel budget relative to the positive 1/d majorant (bohr units).
 * Zero requests all near interactions. The estimates cover the supplied
 * pair mask only and exclude floating point roundoff. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_coulomb_build(
    const aim_sparse_coulomb_basis *basis, int64_t n_pair, const int32_t *mu, const int32_t *nu,
    int32_t order, double kernel_tol, aim_sparse_coulomb_plan **out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_sparse_coulomb_destroy(aim_sparse_coulomb_plan *plan);
/* Call again with delta D for the analytic electronic action at fixed
 * geometry. J is linear, Vne and Vnn remain the fixed nuclear terms.
 * Optional error arrays bound each J and Vne entry in Hartree. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_coulomb_apply(
    const aim_sparse_coulomb_plan *plan, const double *D, double *J, double *Vne_opt,
    double *J_error_opt, double *Vne_error_opt, aim_sparse_coulomb_report *report);
typedef struct aim_sparse_coulomb_variation {
    double d_ee, d_en, d2_ee, d2_en;
    double d_error, d2_error;
} aim_sparse_coulomb_variation;
/* Full chain rule for analytic density variations at fixed AO basis and
 * nuclei. Supply D_x, D_y and D_xy on the same mask, including orbital
 * response and curvature. J_y is the electronic Hessian action. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_coulomb_response(
    const aim_sparse_coulomb_plan *plan, const double *D, const double *Dx, const double *Dy,
    const double *Dxy, double *Jy_opt, aim_sparse_coulomb_variation *out);
AIM_INTERNAL void    aim_hermite_coulomb_R0(int L_top, double p, double X_PC, double Y_PC, double Z_PC, double *R0_out);
AIM_INTERNAL int32_t aim_wfn_rebuild_hermite(aim_wfn *wfn);
/* Cumulant mode m in factorized (rank-1 pair) form: g_m = fac * v_a v_b with fac = 1 (a == b) or sqrt(2).
 * Returns 1 and the two coefficient vectors when the mode is stored that way, 0 otherwise. */
AIM_INTERNAL int     aim_wfn_xc_mode_r1(const aim_wfn *wfn, int32_t m, const double **va, const double **vb,
                                        double *fac);
/* Dense symmetric AO matrix of cumulant mode m: the stored matrix, or the factorized pair expanded into
 * scratch [nao * nao] as 0.5 * fac * (v_a v_b^T + v_b v_a^T). NULL when the mode has neither form. */
AIM_INTERNAL const double *aim_wfn_xc_mode_dense(const aim_wfn *wfn, int32_t m, double *scratch);
/* Bytes the Hermite tables of the density and the cumulant modes would occupy are refused above this budget;
 * the pair density is then reported unavailable (reason recorded) instead of exhausting memory. */
#define AIM_XC_HERM_MODE_BUDGET_BYTES ((uint64_t)8u << 30)
/* Hermite product centres are keyed by the exact bits of the exponent sum p and the centre P quantised to 1e-11 bohr (aim_wfn_core.c);
 * aim_mc_bie.c builds tables of its own with the same keys. aim_hctr_map is zero-initialized, grows by aim_hctr_insert and is freed
 * by the caller (free(map.slots)). */
typedef struct aim_hctr_slot {
    uint64_t kp;
    int64_t  q[3];
    int32_t  idx;
} aim_hctr_slot;

typedef struct aim_hctr_map {
    aim_hctr_slot *slots;
    size_t cap;  /* power of two */
    size_t n;
} aim_hctr_map;

AIM_INTERNAL int     aim_hctr_key(double p, double Px, double Py, double Pz, uint64_t *kp, int64_t q[3]);
AIM_INTERNAL int32_t aim_hctr_find(const aim_hctr_map *m, uint64_t kp, const int64_t q[3]);
AIM_INTERNAL int32_t aim_hctr_insert(aim_hctr_map *m, uint64_t kp, const int64_t q[3], int32_t idx);

/* The potentials and fields of the n_tot modes of a Hermite table at a point (src/aim_jet_maxwell.c): the table of a wavefunction is
 * 1 + n_xc_modes wide; aim_mc_bie.c builds tables of its own. See the definition for the layout of mode_scratch. */
AIM_INTERNAL int32_t aim_hermite_table_potentials(int32_t n_hcenters, const aim_hermite_ctr *hcenters, const double *herm_coeffs,
                                                  int32_t n_tot, const double *pt, int derivative_order, int need_potential,
                                                  double *mode_scratch);
AIM_INTERNAL int32_t aim_wfn_build_jet_plan(aim_wfn *wfn);
AIM_INTERNAL void    aim_wfn_detect_mirror_planes(aim_wfn *wfn);
AIM_INTERNAL void    aim_wfn_detect_bk_reflections(aim_wfn *wfn);

/* ---- Centralized Universal Symmetry Projection Engine (src/aim_sym.c) ---- */
enum { AIM_SYM_MAX_OPS = 256 };

typedef struct aim_sym_op {
    double   R[9];        /* Orthogonal 3x3 rotation/improper matrix around com[3], row-major */
    double   t[3];        /* Translation shift in bohr (0 for point-group operations) */
    double   det;         /* +1 (proper) or -1 (improper) */
    int32_t  inv_op;      /* index of inverse op in group->ops */
    int32_t  is_identity; /* 1 for identity op 0 */
    int32_t  is_mirror;   /* 1 if R^2 = I and det = -1 (eigenvalues +1,+1,-1) */
    double   mirror_n[3]; /* unit normal when is_mirror == 1 */
    int32_t *atom_perm;   /* [n_atoms], mapped atom index in group->atom_perm_buf */
} aim_sym_op;

typedef struct aim_sym_group {
    int32_t     n_ops;
    int32_t     n_atoms;
    int32_t     is_linear;      /* 1 if nuclei & state are collinear along linear_dir[3] */
    int32_t     is_axial_exact; /* 1 if continuous C_inf_v or D_inf_h invariance holds */
    int32_t     is_centrosym;   /* 1 if spatial inversion around com[3] is certified */
    double      com[3];         /* symmetry pivot center in bohr */
    double      linear_dir[3];  /* unit molecular axis when is_linear == 1 */
    double      geom_tol;
    double      state_tol;
    double      site_tol;       /* bohr: a derived site (attractor, bond point, ...) matches an image within this; 0: 10 x geom_tol */
    double      op_tol;         /* two operation matrices closer than this (max element) are one operation: 1e-5, or 4 geom_tol over the extent; 0: 1e-5 */
    char        schoenflies[16];
    aim_sym_op *ops;
    int32_t    *atom_perm_buf;
} aim_sym_group;

/* A sparse geometry/domain builder for localized spatial orbitals. The coefficient arrays have the same orientation and
 * index convention as aim_loc_csr: rows are AO functions, columns are localized orbitals, and every CSR row has sorted,
 * unique, zero-based columns. The builder returns spatial domains keyed by (localization site, occupied/virtual/GAS
 * space), with Kramers pairs kept in the same domain. Symmetry-related domains remain separate and are related by the
 * exact domain_image permutation. A Kramers index map closes support; spinor phases/cocycles remain certified by the
 * exact operation-action provider. This finite-operation builder refuses exact continuous axial groups. */
typedef struct aim_local_sym_domain_input {
    const aim_sym_group *group;
    const int32_t *group_mul;             /* [n_ops * n_ops], index of op_i op_j */
    int32_t n_sites;
    int32_t n_ao;
    int32_t n_orbitals;
    const double *site_xyz;               /* [3 * n_sites] */
    const int32_t *orbital_site;          /* [n_orbitals], localization site */
    const int32_t *ao_site;               /* [n_ao] */
    const int32_t *orbital_space;         /* [n_orbitals], exact occupied/virtual/GAS tag; group invariant */
    const int64_t *kramers_partner;       /* [n_orbitals], -1 or an involutive partner index; nullable */
    int64_t coefficient_nnz;
    const int64_t *coefficient_row_ptr;   /* [n_ao + 1], AO rows */
    const int64_t *coefficient_col;       /* [coefficient_nnz], localized-orbital columns */
    const double *coefficient_real;       /* [coefficient_nnz] */
    const double *coefficient_imag;       /* nullable, [coefficient_nnz] */
    const int32_t *site_image;            /* [n_ops * n_sites], exact source -> image site map */
    const int32_t *basin_label;           /* nullable, [n_sites], AIM basin provenance */
    int32_t n_basins;
    const int32_t *basin_image;           /* required with basin_label: [n_ops * n_basins] */
} aim_local_sym_domain_input;

typedef struct aim_local_sym_domain_options {
    double neighbor_radius;               /* ordinary spatial edge radius, bohr */
    double basin_neighbor_radius;         /* same-basin guided edge radius, 0 disables guidance */
    double initial_support_radius;        /* initial AO support radius, bohr */
    double maximum_support_radius;        /* hard cap for adaptive extension, bohr */
    double support_extension_step;        /* positive adaptive increment, bohr */
    double coefficient_tail_tolerance;    /* omitted coefficient L2 norm; not an energy/gradient bound */
    double operation_tolerance;           /* center-image geometry tolerance, bohr */
    size_t maximum_support_extensions;    /* adaptive extension rounds; each round extends every offending domain orbit */
    size_t maximum_site_neighbor_pairs;
    size_t maximum_edges;
    size_t maximum_site_degree;
    size_t maximum_domain_degree;
    size_t maximum_domain_orbitals;
    size_t maximum_domain_sites;
    size_t maximum_domain_aos;
} aim_local_sym_domain_options;

typedef struct aim_local_sym_domain_report {
    size_t n_domains;
    size_t n_domain_orbits;
    size_t n_edges;
    size_t n_site_neighbor_pairs;         /* cell-list pairs within max(edge, basin, support) radius */
    size_t n_kramers_domain_merges;
    size_t n_support_extensions;           /* domain-orbit radius increments */
    size_t maximum_site_degree;
    size_t maximum_domain_degree;
    size_t maximum_domain_orbitals;
    size_t maximum_domain_sites;
    size_t maximum_domain_aos;
    size_t n_basin_guided_edge_candidates; /* raw same-basin candidates before symmetry/deduplication */
    double maximum_initial_coefficient_tail;
    double maximum_final_coefficient_tail;
    double maximum_operation_residual;
    double unresolved_support_radius;
    double unresolved_coefficient_tail;
    int32_t first_unresolved_domain;      /* -1 when complete */
    int32_t exact_finite_group;
    int32_t exact_domain_permutations;
    int32_t graph_closed_under_group;
    int32_t basin_guidance_used;
    int32_t tail_cap_reached;
} aim_local_sym_domain_report;

typedef struct aim_local_sym_domain_plan aim_local_sym_domain_plan;
typedef struct aim_local_sym_domain_view {
    size_t n_domains;
    size_t n_edges;
    size_t n_operations;
    const int32_t *orbital_domain;         /* [n_orbitals] */
    const int32_t *domain_image;           /* [n_operations * n_domains] */
    const int32_t *domain_orbit;           /* [n_domains], representative ids */
    const size_t *domain_order;            /* [n_domains], permutation */
    const size_t *edge_domain_a;           /* [n_edges] */
    const size_t *edge_domain_b;           /* [n_edges] */
    const double *domain_support_radius;   /* [n_domains], bohr */
    const double *domain_coefficient_tail; /* [n_domains], coefficient L2 norm */
    const int64_t *domain_site_ptr;        /* [n_domains + 1] */
    const int64_t *domain_site;            /* spatial support sites */
    const int64_t *domain_ao_ptr;          /* [n_domains + 1] */
    const int64_t *domain_ao;              /* spatial AO support indices */
    const int32_t *orbital_basin_hint;     /* [n_orbitals], -1 if absent */
} aim_local_sym_domain_view;

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_local_sym_domain_plan_create(
    const aim_local_sym_domain_input *input,
    const aim_local_sym_domain_options *options,
    aim_local_sym_domain_plan **plan_out,
    aim_local_sym_domain_report *report_out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_local_sym_domain_plan_destroy(aim_local_sym_domain_plan *plan);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_local_sym_domain_plan_view(
    const aim_local_sym_domain_plan *plan, aim_local_sym_domain_view *view_out);

typedef struct aim_sym_orbits {
    int32_t  n_sites;
    int32_t  n_orbits;
    int32_t *site_rep;      /* [n_sites] representative site index */
    int32_t *site_rep_op;   /* [n_sites] op index g mapping rep -> site */
    int32_t *rep_sites;     /* [n_orbits] list of representative indices */
    int32_t *orbit_mult;    /* [n_orbits] orbit size >= 1 */
    int32_t *site_orbit_id; /* [n_sites] orbit id in [0..n_orbits) */
} aim_sym_orbits;

typedef struct aim_sym_pair_orbits {
    int32_t  n_atoms;
    int32_t  n_unique;
    int32_t *pair_rep_a;   /* [n_atoms * n_atoms] canonical a <= b representative */
    int32_t *pair_rep_b;   /* [n_atoms * n_atoms] */
    int32_t *pair_rep_op;  /* [n_atoms * n_atoms] op index mapping (rep_a, rep_b) -> (a, b) */
    int32_t *pair_swapped; /* [n_atoms * n_atoms] 1 if g maps rep_a->b and rep_b->a */
    int32_t *unique_a;     /* [n_unique] */
    int32_t *unique_b;     /* [n_unique] */
    int32_t *unique_mult;  /* [n_unique] number of unordered pairs i<j in this orbit */
} aim_sym_pair_orbits;

typedef struct aim_sym_site_wedge {
    int32_t  site_index;
    int32_t  n_stab_ops;
    int32_t *stab_op_indices;
    double  *stab_loc_mats;    /* [9 * n_stab_ops]: frame * R_k * frame^T in local adapted frame */
    int32_t  is_axial_1d;      /* 1 if site lies on continuous C_inf_v/D_inf_h axis */
    int32_t  axial_half_z;     /* 1 if D_inf_h and site == com -> z in [0, 1] */
    double   weight_mult;      /* |G_A| for discrete wedge; 2*pi or 4*pi for axial 1D */
    double   frame[9];         /* local orthonormal rows [e1; e2; e3] adapted to G_A */
    int32_t  has_wedge_sector; /* 1 if uniaxial wedge z in [z_min,z_max], phi in [phi_min,phi_max] */
    double   phi_min;
    double   phi_max;
    double   z_min;
    double   z_max;
    int32_t  n_fold_phi;
    int32_t  mirror_phi;
    int32_t  mirror_z;
    int32_t  n_clip_planes;
    double   clip_normals[24][3];
    int32_t  use_oh_lebedev;   /* 1 if all G_A ops in frame are signed permutations */
} aim_sym_site_wedge;

/* The density the sampling certificate tests, per observable (aim_sym_op_report.worst_obs). */
enum { AIM_SYM_OBS_FRAME = 0, AIM_SYM_OBS_RHO, AIM_SYM_OBS_GRAD, AIM_SYM_OBS_HESS, AIM_SYM_OBS_G, AIM_SYM_OBS_K,
       AIM_SYM_OBS_CURRENT, AIM_SYM_OBS_SPIN, AIM_SYM_OBS_RHO1, AIM_SYM_OBS_PAIR, AIM_SYM_OBS_SENTINEL,
       AIM_SYM_OBS_UNITARY, AIM_SYM_OBS_OCCUPATION, AIM_SYM_N_OBS }; /* the last two: the orbital certificate */

/* What the certificate of one operation measured on the state. */
typedef struct aim_sym_op_report {
    int32_t found_index;   /* index in the group of the nuclear frame and the declared fields (state->found) */
    int32_t kept;          /* the operation is in the certified group */
    int32_t near_miss;     /* rejected, with a residual within 1e3 x its tolerance */
    int32_t lower_bound;   /* the evaluation stopped at a gross failure: the residuals are lower bounds */
    int32_t worst_obs;     /* AIM_SYM_OBS_* that has the largest residual over its tolerance */
    double  res_rho;       /* worst |rho(g x) - rho(x)| / (1 + |rho(x)|) over the probes */
    double  res_grad;      /* worst |grad rho(g x) - R grad rho(x)| / (1 + |grad rho(x)|) */
    double  ratio;         /* worst residual over the tolerance it is held to: the operation is certified iff <= 1 */
    char    name[24];      /* "E", "C3", "S4", "i", "sigma" ... */
    double  res_leak;      /* orbital certificate: the leakage of the image of the occupied space out of itself (first order) */
    double  res_unitary;   /* orbital certificate: max |U^T U - 1| of the matrix of the operation on the occupied space */
    double  res_occupation;/* orbital certificate: max |U_ij (n_j - n_i)|, the commutator with the occupations */
    double  res_closure;   /* orbital certificate: how far the image shells are from spanning the rotated ones */
} aim_sym_op_report;

AIM_INTERNAL int32_t aim_sym_detect_atoms(
    const double *atomic_Z_opt,
    const double *masses_opt,
    const double *efield_opt,
    const double *bfield_opt,
    int32_t n_atoms,
    const double *atom_xyz,
    double geom_tol,
    double state_tol,
    aim_sym_group *out);
AIM_INTERNAL int32_t aim_sym_detect_wfn(
    const aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_sym_group *out);
/* The sampling certificate of a wavefunction with the residual of every operation of the nuclear frame. found_out
 * receives the operations of the frame (fields included) before the state test; reports (nullable, one entry per
 * found operation, at most AIM_SYM_MAX_OPS) says which of them the state certifies and by how much. density_tol is
 * the tolerance of the density tests (the state tolerance of the run); field_tol, that of the declared fields.
 * The certified subgroup is aim_sym_group_subset of the kept entries. */
AIM_INTERNAL int32_t aim_sym_certify_wfn(
    const aim_wfn *wfn,
    double geom_tol,
    double field_tol,
    double density_tol,
    aim_sym_group *found_out,
    aim_sym_op_report *reports);
AIM_INTERNAL int32_t aim_sym_detect_source(
    const aim_ctx *ctx,
    const aim_density_source *src,
    aim_sym_group *out);
AIM_INTERNAL int32_t aim_sym_detect_4c(
    const aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    aim_sym_group *out);
AIM_INTERNAL void    aim_sym_group_free(aim_sym_group *grp);
AIM_INTERNAL void    aim_sym_assign_label(aim_sym_group *grp);
AIM_INTERNAL int32_t aim_sym_group_copy(const aim_sym_group *src, aim_sym_group *dst);
/* the subgroup of the operations flagged in keep[n_ops] (operation 0 always); the flagged set must be closed */
AIM_INTERNAL int32_t aim_sym_group_subset(const aim_sym_group *grp, const uint8_t *keep, aim_sym_group *out);
/* clear flags of keep[n_ops] until the flagged operations are a group; the member of a violating pair with the larger
 * badness goes (badness NULL: the later one). Returns the number removed. */
AIM_INTERNAL int32_t aim_sym_keep_closure(const aim_sym_group *grp, uint8_t *keep, const double *badness);
AIM_INTERNAL int32_t aim_sym_group_trivial(
    int32_t n_atoms, const double *atom_xyz, double geom_tol, double state_tol, double site_tol, aim_sym_group *out);
AIM_INTERNAL int32_t aim_sym_build_orbits(
    const aim_sym_group *grp,
    int32_t n_sites,
    const double *site_xyz,
    double tol,
    aim_sym_orbits *out);
AIM_INTERNAL void    aim_sym_orbits_free(aim_sym_orbits *orb);
AIM_INTERNAL int32_t aim_sym_build_pair_orbits(
    const aim_sym_group *grp,
    int32_t n_atoms,
    aim_sym_pair_orbits *out);
AIM_INTERNAL void    aim_sym_pair_orbits_free(aim_sym_pair_orbits *porb);
AIM_INTERNAL int32_t aim_sym_pair_is_mirror_equivalent(
    const aim_sym_group *grp,
    const double *atom_xyz,
    int32_t atom_a,
    int32_t atom_b,
    double n_out[3],
    double mid_out[3]);
AIM_INTERNAL int32_t aim_sym_build_site_wedge(
    const aim_sym_group *grp,
    int32_t site_idx,
    const double site_xyz[3],
    aim_sym_site_wedge *out);
AIM_INTERNAL void    aim_sym_site_wedge_free(aim_sym_site_wedge *w);
AIM_INTERNAL int32_t aim_sym_reduce_sphere_rule(
    const aim_sym_site_wedge *wedge,
    int32_t n_pts,
    const double *pts_d3,
    const double *wts,
    int32_t *n_red_out,
    double **red_pts_d3_out,
    double **red_wts_out);
AIM_INTERNAL void    aim_sym_apply_point(
    const aim_sym_op *op, const double com[3], const double x[3], double out[3]);
AIM_INTERNAL void    aim_sym_apply_vec(const aim_sym_op *op, const double v[3], double out[3]);
AIM_INTERNAL void    aim_sym_apply_axial_vec(const aim_sym_op *op, const double v[3], double out[3]);
AIM_INTERNAL void    aim_sym_apply_tensor2(
    const aim_sym_op *op, int32_t is_pseudotensor, const double T[9], double out[9]);
AIM_INTERNAL void    aim_sym_project_point_to_group(
    const aim_sym_group *grp, const double x[3], double out[3]);
AIM_INTERNAL int32_t aim_sym_crystal_space_group(
    const double lattice_bohr[9],
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_frac,
    double geom_tol,
    aim_sym_group *out);
/* ---- The shared symmetry state of a run (src/aim_sym_state.c) ----
 * One certificate per run: the driver (aim_h5_run_project_*) builds the state once after the load, installs it on the
 * context, and every stage asks aim_sym_get_* for its group, which is a copy of the certified group while the installed
 * state describes the same object and tolerances, and a fresh certificate otherwise (library calls outside a run). The
 * mode (auto, report, off) is looked up per call: report and off hand every stage the trivial group. */
enum { AIM_SYM_MODE_AUTO = 0, AIM_SYM_MODE_REPORT = 1, AIM_SYM_MODE_OFF = 2 };
/* what proves the group on the state: the sampling stencil with its site sentinel today; AIM_SYM_CERT_ORBITAL is the hook
 * for the representation matrices U_mn = <phi_m | g phi_n> on the occupied space (unitary within the tolerance) */
enum { AIM_SYM_CERT_NONE = 0, AIM_SYM_CERT_GEOMETRY = 1, AIM_SYM_CERT_SAMPLING = 2, AIM_SYM_CERT_ORBITAL = 3 };
enum { AIM_SYM_TOL_DEFAULT = 0, AIM_SYM_TOL_DECLARED = 1, AIM_SYM_TOL_USER = 2 };
/* a rejected operation whose residual is within this factor of its tolerance is a near miss worth a notice */
#define AIM_SYM_NOTICE_RATIO 100.0
enum { AIM_SYM_KIND_WFN = 1, AIM_SYM_KIND_SOURCE = 2, AIM_SYM_KIND_4C = 3 };

typedef struct aim_sym_counters {
    int64_t n_certificates; /* full state certificates evaluated (wavefunction, source, four-component) */
    /* work counters of the stages that exploit the group (the tests assert on them): AIM_SYM_WORK_* */
    int64_t work[8];
    /* wall time of the pieces of the AOM stage and of the stage itself, in ns (AIM_SYM_STAGE_*): where the non-BIE time of
     * a run goes; the project driver writes them to /aim/debug/stage_times */
    int64_t stage_ns[8];
} aim_sym_counters;
enum {
    AIM_SYM_STAGE_AOM_SETUP = 0, /* attractors and capture radii of the basin field */
    AIM_SYM_STAGE_AOM_TUNE,      /* the radial rule and the angular ladder of the multicentre grid */
    AIM_SYM_STAGE_AOM_GRID,      /* the grids of the representatives: ownership ascent and orbital values at every point */
    AIM_SYM_STAGE_AOM_PARTNER,   /* the grids of the other atoms: images of the representatives' points and their orbitals */
    AIM_SYM_STAGE_AOM_ACCUM,     /* the sums of the overlap matrices (and the rotations of the partners' blocks) */
    AIM_SYM_STAGE_AOM_CPS,       /* the critical-point search and the bond graph that follow the integration */
    AIM_SYM_STAGE_AOM,           /* the whole of aim_compute_aom_localization */
    AIM_SYM_STAGE_INTS,          /* the one-electron integrals that a run stores */
    AIM_SYM_STAGE_N = 8
};
enum {
    AIM_SYM_WORK_AOM_PSI = 0,   /* grid points at which the AOM evaluated the orbitals */
    AIM_SYM_WORK_AOM_OWNER,     /* grid points whose owner an ascent found */
    AIM_SYM_WORK_AOM_ROTATED,   /* atomic overlap blocks made as U M U^T from the block of the atom they are the image of */
    AIM_SYM_WORK_RSP_PSI,       /* grid points at which the electric response evaluated the (response) orbitals */
    AIM_SYM_WORK_PAIRS,         /* pairs of atoms or basins whose coupling or F(A, B) was computed (the others are copied) */
    AIM_SYM_WORK_VXC_OWNER,     /* points of the V_xc pair term whose owner an ascent found (the others are images of those) */
    AIM_SYM_WORK_N = 8
};

/* The tolerances of one run, derived once from sym.geom_tol, sym.state_tol, sym.site_tol and what the state declares. */
typedef struct aim_sym_tols {
    double  geom_tol;          /* bohr: an atom maps to an atom within this */
    double  field_tol;         /* declared fields, nuclear velocities and the like: the sym.state_tol parameter */
    double  state_tol;         /* density tests: field_tol, or 10 x the declared SCF convergence when that is larger */
    double  site_tol;          /* bohr: a derived site (attractor, bond point, ...) matches an image within this */
    double  declared_conv;     /* the SCF convergence the state declares (0: none) */
    int32_t state_tol_source;  /* AIM_SYM_TOL_* */
    int32_t site_tol_user;     /* 1: sym.site_tol was set */
} aim_sym_tols;

/* a stage that used a subgroup of the certified group because its sites did not close under all of it */
typedef struct aim_sym_site_note {
    char    stage[24];
    int32_t n_before, n_after;
    double  worst_dev;  /* bohr: the largest miss of an image from a site, among the operations dropped */
    double  site_tol;
    char    text[320];  /* a note in words (aim_sym_state_note_text); then the counts and distances above are unused */
} aim_sym_site_note;

typedef struct aim_sym_state {
    int32_t        kind;               /* AIM_SYM_KIND_* */
    const void    *object;             /* the wavefunction or density described (compared, dereferenced only when live) */
    uint64_t       fingerprint;        /* geometry and a few density values: tells a new object at an old address */
    int32_t        n_atoms;
    aim_sym_tols   tols;
    int32_t        certificate_kind;   /* AIM_SYM_CERT_* */
    int32_t        sentinel;           /* the site-local sentinel is part of the certificate */
    int32_t        residuals;          /* per-operation residuals were measured (0: pass/fail only) */
    aim_sym_group  found;              /* the nuclear frame, the fields and the declared Hamiltonian, before the state test */
    aim_sym_group  used;               /* the certified subgroup */
    int32_t        n_found, n_used, n_rejected, n_near_miss;
    aim_sym_op_report *ops;            /* [n_found] */
    double         worst_rejected_ratio, worst_rejected_rho, worst_rejected_grad, worst_kept_ratio;
    double         worst_rejected_leak, worst_rejected_unitary, worst_rejected_occupation; /* the orbital certificate's residuals */
    int32_t        worst_rejected_obs; /* AIM_SYM_OBS_* of the worst rejected residual */
    int32_t        n_antiunitary;      /* operations that reverse B: symmetries only with time reversal, not evaluated */
    int32_t        hamiltonian_pv;     /* the declared Hamiltonian names a parity-violating term: improper operations removed */
    int32_t        closure_repaired;   /* the certified set was not closed under multiplication and was reduced */
    int32_t        n_site_notes;       /* stages that dropped operations at the site tolerance (aim_sym_state_note_site_closure) */
    aim_sym_site_note site_notes[4];
    /* the notice: the certified group is a proper subgroup of the frame's and some of the operations it left out miss
     * their tolerance by less than AIM_SYM_NOTICE_RATIO; the state is certified again at the tolerance that admits them
     * (not counted among the run's certificates) and the notice names the group that gives */
    int32_t        notice_n_window;    /* rejected operations within AIM_SYM_NOTICE_RATIO x their tolerance (0: no notice) */
    int32_t        notice_n_used;      /* operations certified at notice_tol */
    double         notice_ratio;       /* the largest residual over tolerance among those operations */
    double         notice_rho, notice_grad; /* their largest residuals in rho and grad rho */
    double         notice_tol;         /* the sym.state_tol (--sym-state-tol) that certifies them, two digits, rounded up */
    char           notice_group[16];   /* the group it certifies */
    char           notice[640];        /* the notice in words, one line; empty when there is none */
    int64_t        certificates;       /* state certificates evaluated to build this state */
    char           not_evaluated[256]; /* what the metadata cannot show, in words */
    char           orbital_why[160];   /* why the orbital certificate was not used (empty: it was, or the state has no orbitals) */
    char           summary[768];       /* the one-line report */
} aim_sym_state;

AIM_INTERNAL int32_t aim_sym_mode(const aim_ctx *ctx);
AIM_INTERNAL int32_t aim_sym_tolerances(const aim_ctx *ctx, double declared_conv, aim_sym_tols *out);
AIM_INTERNAL int32_t aim_sym_state_build_wfn(const aim_ctx *ctx, const aim_wfn *wfn, aim_sym_state **out);
AIM_INTERNAL void    aim_sym_state_free(aim_sym_state *st);
AIM_INTERNAL void    aim_sym_state_clear(aim_ctx *ctx);
/* the four-component certificate and the install of a state are also what a library call of the four-component BIE
 * uses to certify once for the flow and for itself, with or without the HDF5 code */
AIM_INTERNAL int32_t aim_sym_state_build_4c(const aim_ctx *ctx, const aim_wfx_4c_density *density, aim_sym_state **out);
AIM_INTERNAL void    aim_sym_state_install(aim_ctx *ctx, aim_sym_state *st); /* takes ownership, frees the previous one */
#ifdef AIM_HAVE_HDF5 /* the run drivers, their report and the tests that count are built with the HDF5 code */
AIM_INTERNAL void    aim_sym_run_mode_set(aim_ctx *ctx, int32_t mode_or_minus1);
AIM_INTERNAL int64_t aim_sym_certificate_count(const aim_ctx *ctx);
AIM_INTERNAL const char *aim_sym_mode_name(int32_t mode);
#endif
AIM_INTERNAL const aim_sym_state *aim_sym_state_installed(const aim_ctx *ctx);
/* the operations of grp that take the given sites onto the sites within grp->site_tol, closed to a group, replace grp;
 * what was left out is recorded in the run's state under the stage's name */
AIM_INTERNAL int32_t aim_sym_group_filter_sites(
    const aim_ctx *ctx, aim_sym_group *grp, int32_t n_sites, const double *xyz, const char *stage);
/* a stage that works with sites reports the subgroup it had to use (n_after < n_before) */
AIM_INTERNAL void aim_sym_state_note_site_closure(
    const aim_ctx *ctx, const char *stage, int32_t n_before, int32_t n_after, double worst_dev, double site_tol);
/* the flow's wedge of one basin was reduced because streams along the images of a direction disagreed (relative) */
AIM_INTERNAL void aim_sym_state_note_wedge(const aim_ctx *ctx, int32_t n_before, int32_t n_after, double worst_rel);
/* a stage that computed part of its work without the symmetry that the state certifies, and why (no effect without a
 * state; a stage that notes again replaces its text) */
AIM_INTERNAL void aim_sym_state_note_text(const aim_ctx *ctx, const char *stage, const char *text);
AIM_INTERNAL int32_t aim_sym_get_wfn(const aim_ctx *ctx, const aim_wfn *wfn, aim_sym_group *out);
AIM_INTERNAL int32_t aim_sym_get_source(const aim_ctx *ctx, const aim_density_source *src, aim_sym_group *out);
/* as aim_sym_get_source; the calls of the source callback that a certificate made here (none when the run's state answers) are
 * added to *n_calls (may be NULL), so that a search can count every call it caused */
AIM_INTERNAL int32_t aim_sym_get_source_n(const aim_ctx *ctx, const aim_density_source *src, aim_sym_group *out, int64_t *n_calls);
/* the group of the run's state if it describes src, the trivial group if not (the density is never called) */
AIM_INTERNAL int32_t aim_sym_get_source_installed(const aim_ctx *ctx, const aim_density_source *src, aim_sym_group *out);
AIM_INTERNAL int32_t aim_sym_get_4c(const aim_ctx *ctx, const aim_wfx_4c_density *density, aim_sym_group *out);
AIM_INTERNAL void    aim_sym_count_certificate(const aim_ctx *ctx);
static inline int64_t aim_sym_now_ns(void)
{
    struct timespec ts;
    memset(&ts, 0, sizeof(ts));
#if !defined(_WIN32) && !defined(__wasm__) && defined(CLOCK_MONOTONIC)
    if (clock_gettime(CLOCK_MONOTONIC, &ts) == 0) return (int64_t)ts.tv_sec * 1000000000LL + (int64_t)ts.tv_nsec;
#endif
#if !defined(__wasm__) && defined(TIME_UTC)
    if (timespec_get(&ts, TIME_UTC) != 0) return (int64_t)ts.tv_sec * 1000000000LL + (int64_t)ts.tv_nsec;
#endif
    return 0; /* no clock (the WebAssembly sandbox): the stage times read zero */
}
/* The wall-clock budget of a basin integration that carries the BIE (basin.max_seconds) is spent. Populations-only
 * integrations (no BIE, no regional channels) are never cut, so that a refused BIE can fall back on them. */
static inline int aim_basin_budget_spent(const aim_basin_field *fd)
{
    if (!(fd->deadline_ns > 0 && (fd->compute_bie || fd->channels != NULL) && aim_sym_now_ns() > fd->deadline_ns)) return 0;
    if (fd->deadline_cut) *fd->deadline_cut = 1;
    return 1;
}
static inline void aim_sym_stage_add(const aim_ctx *ctx, int32_t which, int64_t t0_ns)
{
    if (ctx && ctx->sym_count && which >= 0 && which < AIM_SYM_STAGE_N) ctx->sym_count->stage_ns[which] += aim_sym_now_ns() - t0_ns;
}
static inline AIM_MAYBE_UNUSED int64_t aim_sym_stage_ns(const aim_ctx *ctx, int32_t which)
{
    return (ctx && ctx->sym_count && which >= 0 && which < AIM_SYM_STAGE_N) ? ctx->sym_count->stage_ns[which] : 0;
}
static inline void aim_sym_work_add(const aim_ctx *ctx, int32_t which, int64_t n)
{
    if (ctx && ctx->sym_count && which >= 0 && which < AIM_SYM_WORK_N) ctx->sym_count->work[which] += n;
}
static inline AIM_MAYBE_UNUSED int64_t aim_sym_work_count(const aim_ctx *ctx, int32_t which)
{
    return (ctx && ctx->sym_count && which >= 0 && which < AIM_SYM_WORK_N) ? ctx->sym_count->work[which] : 0;
}

/* ---- Field-free atomic rotations (src/aim_atomic_angular.c) ----
 * A spin-free term has two_j=-1, l=L and two_s=2S. Its members are in
 * ascending M_L, then ascending M_S (fast). A relativistic term has
 * l=two_s=-1, two_j=2J, members in ascending M_J. Parity is +1 or -1.
 * This is the continuous representation, independent of the finite site group. */
typedef struct aim_atomic_term {
    int32_t l, two_s, two_j, parity;
} aim_atomic_term;

/* Orthonormal *complex spherical* orbitals, unique radial index within l,j.
 * LS: two_j=-1, two_m=2m_l, two_ms=+1 (alpha) or -1 (beta).
 * J: two_j=2j=2l+/-1, two_m=2m_j, two_ms=0. l refers to the large component.
 * phase=+/-1 relative to the Condon-Shortley ket (including a KR pair sign). */
typedef struct aim_atomic_orbital {
    int32_t radial, l, two_j, two_m, two_ms, phase;
} aim_atomic_orbital;

/* Coefficients on the normalized real GTO shell (p: x,y,z, otherwise -l..l),
 * [AO][alpha,beta]. For J, the lower angular spinor uses l'=2j-l and an
 * external i multiplying its real radial function. No radial or RKB fit. */
typedef struct aim_atomic_column {
    double re[2 * (2 * AIM_MAX_ANGULAR_MOMENTUM + 1)];
    double im[2 * (2 * AIM_MAX_ANGULAR_MOMENTUM + 1)];
    int32_t kappa, parity, time_reverse_phase; /* T maps to canonical -m ket */
    double z, raise, lower; /* generators on the canonical j or l shell */
} aim_atomic_column;

typedef struct aim_atomic_space aim_atomic_space;
typedef struct aim_atomic_sector {
    aim_atomic_term term;
    int32_t n_det, n_member, n_copy;
    double *basis; /* row-major [member][det][copy], highest member last */
} aim_atomic_sector;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_shell_column(
    const aim_atomic_orbital *orbital, aim_atomic_column *out);
/* Bit p occupies orbital p in increasing creation order. Supply a fixed
 * particle-number determinant basis closed under every ladder, in any order. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_space_create(
    int32_t n_orb, const aim_atomic_orbital *orb, int32_t n_det, const uint64_t *mask, aim_atomic_space **out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_atomic_space_destroy(aim_atomic_space *space);
/* Hermiticity, parity and continuous-generator commutators in the supplied
 * orthonormal determinant basis. Absolute maximum element, no averaging. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_scalar_check(
    const aim_atomic_space *space, const double *h_re, const double *h_im, double tol, double *defect);
/* Zero-initialize the sector. A valid absent term returns n_copy=0. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_sector_build(
    const aim_atomic_space *space, const aim_atomic_term *term, aim_atomic_sector *out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_atomic_sector_free(aim_atomic_sector *sector);
/* One complete multiplet. CI arrays [det][member] in canonical M order,
 * arbitrary column phases. Energies in Hartree, weights normalized within
 * this single multiplet. P=sum_M |M><M|, row-major [det][det], both
 * outputs optional together. The caller certifies the CI eigen-equations. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_multiplet_projector(
    const aim_atomic_sector *sector, int32_t n_states, const double *ci_re, const double *ci_im,
    const double *energies, const double *weights, double energy_tol, double state_tol,
    double *projector_re, double *projector_im);
/* <final|T^rank_q|initial> = factor * reduced matrix element, rank 0..2,
 * parity +/-1 of T. For LS, a spin scalar. Forbidden gives AIM_OK and zero.
 * Nonzero is only angular permission. Member indices are zero-based. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_tensor_factor(
    const aim_atomic_term *initial, int32_t initial_member, const aim_atomic_term *final_term,
    int32_t final_member, int32_t rank, int32_t q, int32_t parity, double *factor);

/* Dense finite-space control. One reduced eigensolve per angular term.
 * The caller supplies the actual determinant Hamiltonian, including its
 * core energy. A restricted GAS is exact only within that chosen space. */
typedef struct aim_atomic_block {
    aim_atomic_sector sector;
    double *h_re, *h_im;    /* highest-member block [copy][copy] */
    double *energy;         /* [root], n_copy roots in ascending energy */
    double *ci_re, *ci_im;  /* [root][det][member] */
} aim_atomic_block;
typedef struct aim_atomic_resolution {
    int32_t n_det, n_block;
    aim_atomic_block *block;
    double scalar_defect, reconstruction_defect, identity_defect;
} aim_atomic_resolution;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_resolution_build(
    const aim_atomic_space *space, const double *h_re, const double *h_im,
    double energy_tol, double state_tol, aim_atomic_resolution *out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_atomic_resolution_free(aim_atomic_resolution *resolution);
/* Exact state-vector overlap for matched native atomic CI orbital bases. The
 * selected states must share an LS term and member. This private view supports
 * nested-space convergence controls without exposing determinant coefficients
 * in the public atomic API. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_atomic_ci_state_overlap_internal(
    const aim_atomic_ci_result *left, int64_t left_state_id,
    const aim_atomic_ci_result *right, int64_t right_state_id,
    double *overlap_real_out, double *overlap_imag_out);
AIM_INTERNAL int32_t aim_fci_atomic_basis(int32_t z, const char *name, aim_wfn **out);

/* ---- The representation of the group on the orbitals (src/aim_sym_orbital.c) ----
 * U_mn = <phi_m | g phi_n> on the n_no orbitals of a wavefunction, for real spherical and Cartesian Gaussian shells: a
 * shell (centre a, l, exponents) goes to the shell at g(a) with the Wigner matrix of R. Unitary on the occupied space of
 * each spin channel and commuting with the occupations is the proof that g leaves the density, the spin density and the
 * determinant pair density invariant; it is the certificate of the state where the orbitals exist (AIM_SYM_CERT_ORBITAL).
 * S_{gA} = U(g) S_A U(g)^T for the atomic overlap matrices of the AOM. */
typedef struct aim_sym_orbital aim_sym_orbital;
typedef struct aim_sym_orbital_report {
    int32_t closed;          /* the basis is mapped onto itself: every shell has an image shell with its exponents */
    double  res_closure;     /* the best fit of the rotated functions by the image shell, relative */
    double  res_leak;        /* the leakage of the image of the occupied space out of itself: sqrt(lambda_max(L^T S L)),
                              * L = T C - C U, the sine of the largest principal angle; first order, the verdict */
    double  res_unitary;     /* max |U^T U - 1| over the occupied orbitals of each spin channel: the same, squared */
    double  res_occupation;  /* max |U_ij (n_j - n_i)| over the occupied orbitals of a spin channel (0 for a determinant) */
} aim_sym_orbital_report;
/* AIM_ERR_UNSUPPORTED, with the reason in why: no orbital representation for this state (complex orbitals, a correlated
 * pair density, EDF core densities, a basis off the shells, orbitals that are not orthonormal) */
AIM_INTERNAL int32_t aim_sym_orbital_create(const aim_wfn *wfn, aim_sym_orbital **out, char *why, size_t why_cap);
AIM_INTERNAL void    aim_sym_orbital_destroy(aim_sym_orbital *o);
AIM_INTERNAL double  aim_sym_orbital_baseline(const aim_sym_orbital *o); /* residual of the identity: orthonormality */
AIM_INTERNAL int32_t aim_sym_orbital_count(const aim_sym_orbital *o);    /* n_no */
/* U[m * n_no + n] for operation op of grp; rep nullable. AIM_ERR_UNSUPPORTED (rep->closed == 0): the basis is not mapped
 * onto itself by the operation. */
AIM_INTERNAL int32_t aim_sym_orbital_op_matrix(
    const aim_sym_orbital *o, const aim_sym_group *grp, int32_t op, double *U, aim_sym_orbital_report *rep,
    const int32_t *set, int32_t n_set, double *set_leak);
AIM_INTERNAL int32_t aim_sym_orbital_matrix(
    const aim_sym_orbital *o, const double R[9], const double com[3], const double t[3], double match_tol,
    double *U, aim_sym_orbital_report *rep, const int32_t *set, int32_t n_set, double *set_leak);
/* aim_sym_orbital_rep: the matrix of operation op of grp on the n_no orbitals of wfn, U[m * n_no + n] = <phi_m | g phi_n>
 * (builds and frees the shells and the overlap on each call: a stage that needs several operations makes one
 * aim_sym_orbital and asks it for each). static inline: it has no caller inside the library, only in tests and in hosts. */
static inline AIM_MAYBE_UNUSED int32_t aim_sym_orbital_rep(const aim_wfn *wfn, const aim_sym_group *grp, int32_t op, double *U)
{
    aim_sym_orbital *o = NULL;
    int32_t rc = aim_sym_orbital_create(wfn, &o, NULL, 0);
    if (rc != AIM_OK) return rc;
    rc = aim_sym_orbital_op_matrix(o, grp, op, U, NULL, NULL, 0, NULL);
    aim_sym_orbital_destroy(o);
    return rc;
}
/* the certificate of the operations of the nuclear frame by the orbitals; AIM_ERR_UNSUPPORTED: keep the sampling one */
AIM_INTERNAL int32_t aim_sym_certify_wfn_orbital(
    const aim_wfn *wfn, double geom_tol, double field_tol, double density_tol,
    aim_sym_group *found_out, aim_sym_op_report *reports, char *why, size_t why_cap);
/* "E", "i", "sigma", "C3", "S4" ... */
AIM_INTERNAL void    aim_sym_op_label(const aim_sym_op *op, char *buf, size_t cap);

/* The representation of the group on the Kramers spinors of a four-component state (aim_sym_orbital.c): the SU(2) lift of the
 * proper part of an operation acts on the spin of the large and the small components, the improper operations carry the
 * parity of the small component, and the signs of the double group are tracked. U[p * m + q] = <psi_p | g psi_q> on the m
 * active spinors; rep carries the same residuals as the orbital certificate (first-order leakage, U^+ U - 1, the commutator
 * with the 1-RDM). */
typedef struct aim_sym_spinor aim_sym_spinor;
typedef struct aim_sym_spinor_report {
    int32_t closed;                                          /* the basis is mapped onto itself by the operation */
    double  res_closure, res_leak, res_unitary, res_occupation;
} aim_sym_spinor_report;
AIM_INTERNAL void    aim_sym_spinor_quaternion(const aim_sym_op *op, double q[4]);
AIM_INTERNAL void    aim_sym_spinor_matrix(const double q[4], double ur[4], double ui[4]);
AIM_INTERNAL int32_t aim_sym_double_group_signs(const aim_sym_group *grp, int8_t *sign, int32_t *product, double *worst_dev);
AIM_INTERNAL int32_t aim_sym_spinor_create(const aim_wfx_4c_density *d, aim_sym_spinor **out, char *why, size_t why_cap);
AIM_INTERNAL void    aim_sym_spinor_destroy(aim_sym_spinor *sp);
AIM_INTERNAL int32_t aim_sym_spinor_op_matrix(const aim_sym_spinor *sp, const aim_sym_group *grp, int32_t op, double *Ure,
                                              double *Uim, aim_sym_spinor_report *rep);
/* The continuous axial group of a four-component state about the axis through `com` along `axis`: the SU(2) lift of rotations by two
 * irrational angles, each applied to the active spinors as for a finite operation, with the leakage of the image out of the occupied
 * space and the commutator of the rotation with the 1-RDM. `worst` receives the largest residuals of the two angles (closed is 1 only when
 * the basis is mapped onto itself by both); the state is axially invariant to the tolerance of the caller when closed and both
 * res_leak and res_occupation are below it. The external E and B fields of the state must lie along the axis (field_tol, relative).
 * AIM_ERR_UNSUPPORTED (with `why`) for a correlated pair density, an incomplete basis or a field across the axis. */
AIM_INTERNAL int32_t aim_sym_spinor_axial_check(const aim_wfx_4c_density *d, const double axis[3], const double com[3], double match_tol,
                                                double field_tol, aim_sym_spinor_report *worst, char *why, size_t why_cap);
AIM_INTERNAL int32_t aim_sym_spinor_count(const aim_sym_spinor *sp);
AIM_INTERNAL double  aim_sym_spinor_baseline(const aim_sym_spinor *sp);
AIM_INTERNAL int32_t aim_sym_certify_4c_orbital(const aim_wfx_4c_density *d, double geom_tol, double field_tol, double density_tol,
                                                aim_sym_group *found_out, aim_sym_op_report *reports, char *why, size_t why_cap);
/* The overlap matrix of the image of a region under an operation: S_{g(A)} = U S_A U^+, with U = U(g) of aim_sym_spinor_op_matrix
 * and S_A(p, q) = int_A psi_p^+ psi_q (complex Hermitian, m x m, row-major real and imaginary parts; out may not alias in).
 * For orbitals that are real the matrices are real and this is U S U^T. A partner basin of a four-component run takes its AOM
 * from its representative's by this instead of from its own points. */
static inline AIM_MAYBE_UNUSED int32_t aim_sym_spinor_rotate_overlap(int32_t m, const double *Ur, const double *Ui, const double *Sr, const double *Si,
                                                    double *Or, double *Oi)
{
    if (m <= 0 || !Ur || !Ui || !Sr || !Si || !Or || !Oi) return AIM_ERR_ARG;
    const size_t mm = (size_t)m * (size_t)m;
    double *Tr = (double *)malloc(mm * sizeof(double)), *Ti = (double *)malloc(mm * sizeof(double));
    if (!Tr || !Ti) { free(Tr); free(Ti); return AIM_ERR_NOMEM; }
    int32_t rc = aim_dgemm(0, 0, m, m, m, 1.0, Ur, Sr, 0.0, Tr);                 /* T = U S */
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, -1.0, Ui, Si, 1.0, Tr);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, 1.0, Ur, Si, 0.0, Ti);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, 1.0, Ui, Sr, 1.0, Ti);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, m, 1.0, Tr, Ur, 0.0, Or);        /* O = T U^+ */
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, m, 1.0, Ti, Ui, 1.0, Or);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, m, -1.0, Tr, Ui, 0.0, Oi);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, m, 1.0, Ti, Ur, 1.0, Oi);
    free(Tr); free(Ti);
    return rc;
}

/* Pairs of sites in orbits under the group (aim_sym_pairs.c): rep_a/rep_b[a * n + b] is the first pair of the orbit of the
 * unordered pair {a, b} (lowest a, then b, a <= b), is_rep[a * n + b] is 1 for that pair itself; a quantity that is a scalar of
 * the pair, symmetric in its two sites, is computed on the representatives and copied to the other members. */
typedef struct aim_sym_pair_map {
    int32_t  n_sites, n_unique;
    int32_t *rep_a, *rep_b;
    int32_t *is_rep;
} aim_sym_pair_map;
AIM_INTERNAL int32_t aim_sym_site_perm(const aim_sym_group *grp, int32_t n_sites, const double *xyz, int32_t *perm);
AIM_INTERNAL int32_t aim_sym_pair_map_build(const aim_sym_group *grp, int32_t n_sites, const double *xyz, aim_sym_pair_map *out);
AIM_INTERNAL void    aim_sym_pair_map_free(aim_sym_pair_map *pm);

/* ---- Point-group reduction of the direct Fock build of the native SCF (src/aim_ints_sym.c, src/aim_ints_md.c) ----
 * A group G of operations that map the nuclei, the basis set and the one-electron integrals onto themselves acts on
 * the AOs by T(g) (the Wigner matrices of each shell, with the shell permutation of the atoms). For a density D with
 * T D T^t = D the Coulomb and exchange matrices of a shell-quartet class c obey J(g c) = T(g^-1)^t J(c) T(g^-1), so
 *     J = P [ sum over representatives c of w(c) J(c) ],  P[X] = (1/|G|) sum_g T(g)^t X T(g),  w(c) = |G| / |stab c|
 * and only the representatives, one canonical quartet per orbit, are evaluated. P runs on the finished matrices. */
typedef struct aim_ints_sym aim_ints_sym;

typedef struct aim_ints_shell_data {
    int32_t        l, ncart, nfunc, nprim;
    const double  *center; /* [3] */
    const double  *alpha;  /* [nprim] */
    const double  *W;      /* [nprim * nfunc * ncart], W[(p * nfunc + f) * ncart + c]: the contraction of function f */
    const int32_t *ao;     /* [nfunc] */
} aim_ints_shell_data;

typedef struct aim_ints_sym_view {
    int32_t        n_act;  /* operations in use, the identity first */
    int32_t        nsh;
    const int32_t *sperm;  /* [n_act * nsh]: the image of each shell under each operation */
    int32_t       *owned;  /* the storage of sperm when it is not the object's own table (aim_ints_sym_view_free) */
} aim_ints_sym_view;

typedef struct aim_ints_sym_counts {
    int64_t n_quartets;    /* canonical shell quartets visited */
    int64_t n_screened;    /* skipped by the Cauchy-Schwarz bound */
    int64_t n_images;      /* skipped because the representative of their orbit stands for them */
    int64_t n_computed;    /* evaluated: the representatives */
    int64_t n_equivalent;  /* evaluated by the same build in C1: the sum of the orbit sizes of the representatives */
} aim_ints_sym_counts;

AIM_INTERNAL int32_t aim_ints_shell_data_get(const aim_ints *in, int32_t shell, aim_ints_shell_data *out);
/* Verified group of an integral handle. grp: the nuclear frame (and field) group of the atoms atom_xyz (nullable: the
 * atom permutation of the operations is then not cross-checked); S and H: the overlap and the core Hamiltonian of the
 * handle's AOs, [nao * nao]. Keeps the operations that map the basis onto itself and leave S and H invariant (relative
 * residual tol_ints), closed to a group; *out is NULL (and AIM_OK returned) when only the identity is left. rep
 * (nullable) receives the counts and the reasons. */
AIM_INTERNAL int32_t aim_ints_sym_create(
    const aim_ints *in, const aim_sym_group *grp, const double *atom_xyz, const double *S, const double *H,
    double tol_ints, aim_ints_sym **out, aim_scf_sym_report *rep);
AIM_INTERNAL void    aim_ints_sym_destroy(aim_ints_sym *sy);
AIM_INTERNAL int32_t aim_ints_sym_n_ops(const aim_ints_sym *sy);

/* The group of the density of the closed shell of the orbitals C (leading dimension nao, the first n_closed occupied) against the group
 * of the integrals sym, labelled label: the counts and the defects go into the density_group_* fields of srep, which also supplies
 * the orbital gradient that sets the tolerance (normal_newton_gradient_max). */
AIM_INTERNAL void aim_scf_density_group(const aim_ints_sym *sym, aim_scf_sym_report *srep, const char *label, int32_t nao,
                                        int32_t n_closed, const double *C);
/* Operations of the verified group under which every density of D[n_dm * nao * nao] is invariant to
 * tol (absolute, relative to the largest element), closed to a group: active[n_ops] (identity always set), the number
 * of operations returned; *defect_out receives the worst invariance defect among the active ones. */
AIM_INTERNAL int32_t aim_ints_sym_select(
    const aim_ints_sym *sy, int32_t n_dm, const double *D, double tol, uint8_t *active, double *defect_out);
/* the covariant projection P_H[X] = (1/|H|) sum_{g in H} T(g)^t X T(g) of n_mat matrices [nao * nao] in place (the
 * Coulomb and exchange matrices, Fock matrices); and the contravariant one, (1/|H|) sum_{g in H} T(g) X T(g)^t, which
 * projects a density (X = 0 where the density has no invariant part). Neither is used on a result without being
 * asked for: the SCF builds with the first and only measures the invariance of its densities. */
AIM_INTERNAL int32_t aim_ints_sym_project(const aim_ints_sym *sy, const uint8_t *active, int32_t n_mat, double *X);
AIM_INTERNAL int32_t aim_ints_sym_project_density(const aim_ints_sym *sy, const uint8_t *active, int32_t n_mat, double *X);
/* the number of distinct permutations of the shells among the active operations: the order of the group that acts on
 * the shell quartets (an operation that moves no shell, like the plane of a planar molecule, only acts inside blocks) */
AIM_INTERNAL int32_t aim_ints_sym_n_perm(const aim_ints_sym *sy, const uint8_t *active);
/* table of the distinct permutations of the active operations for the quartet loop */
AIM_INTERNAL int32_t aim_ints_sym_view_make(const aim_ints_sym *sy, const uint8_t *active, aim_ints_sym_view *view);
AIM_INTERNAL void    aim_ints_sym_view_free(aim_ints_sym_view *view);
/* The store of the canonical shell-quartet blocks of an integral handle (src/aim_ints_md.c). The J/K builds with tau = 0
 * evaluate every quartet whatever the density, so the handle keeps the blocks: the first build only counts, the C1 build
 * after it evaluates and keeps them (every quartet owns its block, filled in parallel), and every later build, C1 or
 * group-reduced, digests the kept blocks with the arithmetic of the direct build, so J and K are the same bits. The
 * store is bounded (aim_ints_store_set_limit, bytes, default 2 GiB, 0 for none): a handle whose blocks do not fit stays
 * direct. A build with tau > 0 never reads it, except aim_ints_jk_response below. The report is cumulative over the
 * builds of the handle. */
enum { AIM_INTS_STORE_EMPTY = 0, AIM_INTS_STORE_FILLING = 1, AIM_INTS_STORE_READY = 2, AIM_INTS_STORE_OFF = 3 };
typedef struct aim_ints_store_report {
    int32_t  state;          /* AIM_INTS_STORE_*: OFF is a budget that is too small, memory that is not there, or no store */
    int32_t  n_fills;        /* 1 once filled */
    uint64_t limit_bytes;    /* the budget */
    uint64_t bytes;          /* what the store holds */
    int64_t  n_builds;       /* J/K builds with tau = 0, and response builds, on the handle */
    int64_t  n_evaluated;    /* canonical shell quartets that the engine evaluated for J/K builds (the filling one included) */
    int64_t  n_replayed;     /* canonical shell quartets digested from the store */
} aim_ints_store_report;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_store_info(const aim_ints *in, aim_ints_store_report *out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_store_set_limit(aim_ints *in, uint64_t bytes);
AIM_INTERNAL int32_t aim_ints_store_warm(aim_ctx *ctx, const aim_ints *in);
/* aim_ints_jk with the representatives of the orbits of the active group: D must be invariant under it (select) */
AIM_INTERNAL int32_t aim_ints_jk_sym(
    aim_ctx *ctx, const aim_ints *in, const aim_ints_sym *sy, const uint8_t *active, int32_t n_dm, const double *D,
    double tau, double *J_out, double *K_out, aim_ints_sym_counts *counts_out);
/* the operations of the object as a caller needs them: the product g_i g_j (-1: not in the object), the matrix R of g_k, and
 * the image of n_vec orbitals (C [n_vec * nao], one per row) under g_k */
AIM_INTERNAL int32_t aim_ints_sym_mul(const aim_ints_sym *sy, int32_t i, int32_t j);
AIM_INTERNAL int32_t aim_ints_sym_op_matrix(const aim_ints_sym *sy, int32_t k, double R[9]);
AIM_INTERNAL int32_t aim_ints_sym_ao_image(const aim_ints_sym *sy, int32_t op, int32_t n_vec, const double *C_in, double *C_out);
/* densities (and Coulomb matrices) that transform as one-dimensional representations chi[m * n_ops + k] = +-1 of the
 * active operations: T D T^t = chi D. The defect of n_dm densities, the projection of n_mat matrices onto the part that
 * transforms so, and the Coulomb matrices of such densities from the quartet orbits (the reduction does not depend on chi) */
AIM_INTERNAL int32_t aim_ints_sym_defect_chi(
    const aim_ints_sym *sy, const uint8_t *active, const int8_t *chi, int32_t n_dm, const double *D, double *defect_out);
AIM_INTERNAL int32_t aim_ints_sym_project_chi(
    const aim_ints_sym *sy, const uint8_t *active, const int8_t *chi, int32_t n_mat, double *X);
AIM_INTERNAL int32_t aim_ints_jk_sym_chi(
    aim_ctx *ctx, const aim_ints *in, const aim_ints_sym *sy, const uint8_t *active, const int8_t *chi, int32_t n_dm,
    const double *D, double tau, double *J_out, aim_ints_sym_counts *counts_out);
/* J and K of a response density (the trial density of a Hessian-vector product, linear in the vector that makes it), with
 * screening relative to its scale: a shell quartet is skipped when its Cauchy-Schwarz bound times the density elements it
 * multiplies is below eps_rel max|D| (eps_rel = 0: nothing skipped), so the decisions and the error scale with D. The
 * blocks are exact, read from the store of the handle (aim_ints_store_info) when it holds them or evaluated, so the result
 * does not depend on the store. sy and active (nullable) reduce the quartets to the orbits of the active group as
 * aim_ints_jk_sym does: D must be invariant under it. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_jk_response(
    aim_ctx *ctx, const aim_ints *in, const aim_ints_sym *sy, const uint8_t *active, int32_t n_dm, const double *D,
    double eps_rel, double *J_out, double *K_out, aim_ints_sym_counts *counts_out);
/* explicit (no symmetry, no screening) J and K blocks of a few shell pairs against J_sym and K_sym of a reduced
 * build: the largest difference, absolute */
AIM_INTERNAL int32_t aim_ints_sym_check_blocks(
    const aim_ints *in, int32_t n_dm, const double *D, const double *J_sym, const double *K_sym, double *max_err_out);

/* ---- Real irreducible representations of a certified finite molecular point group (src/aim_sym_rep.c) ----
 * The input multiplication table and the faithful spatial-vector action R(g) generate the complete real irrep set.
 * Tensor powers of the faithful O(3) action are decomposed by the symmetric commutant; this includes partner dimensions
 * (E/T/etc.), rather than replacing them by characters of an Abelian subgroup. Real irreps of complex type are represented
 * by their real partner space; `schur_dim` is 1, 2 or 4 and the character projector factor is d/(|G| schur_dim).
 * Callers must refuse this finite algebra for `aim_sym_group.is_linear` or `is_axial_exact`; their sampled operation
 * lists are not the continuous axial representation. Spinor double groups may use the generic faithful real-action
 * constructor below after the exact complex spinor action has been realified. */
typedef struct aim_sym_rep aim_sym_rep;
enum { AIM_SYM_REP_FINGERPRINT_CAP = 33, AIM_SYM_REP_IDENTITY_CAP = 96 };
/* Shared finite/continuous representation fingerprint accumulator.
 * Each identity uses a distinct schema and ordered binary input. */
static inline AIM_MAYBE_UNUSED void aim_sym_fingerprint_byte(uint64_t *hi, uint64_t *lo, uint8_t byte)
{
    *hi = (*hi ^ (uint64_t)byte) * UINT64_C(1099511628211);
    *lo ^= (uint64_t)byte + UINT64_C(0x9e3779b97f4a7c15) + (*lo << 6) + (*lo >> 2);
    *lo *= UINT64_C(0xd6e8feb86659fd93);
    *lo ^= *lo >> 32;
}
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_create(
    int32_t n_ops, const int32_t *mul, const double *R, double tol, aim_sym_rep **out);
/* Generate complete real irreps from any certified faithful finite real
 * representation. This is used for realified spinor double-group actions; the
 * fingerprint includes the faithful representation dimension and matrices. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_create_faithful(
    int32_t n_ops, const int32_t *mul, int32_t faithful_dimension,
    const double *faithful_action, double tol, aim_sym_rep **out);
AIM_INTERNAL void    aim_sym_rep_destroy(aim_sym_rep *rep);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_n_irrep(const aim_sym_rep *rep);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_n_ops(const aim_sym_rep *rep);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_irrep_dim(const aim_sym_rep *rep, int32_t irrep);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_irrep_schur_dim(const aim_sym_rep *rep, int32_t irrep);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_product(const aim_sym_rep *rep, int32_t left, int32_t right);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_character(
    const aim_sym_rep *rep, int32_t irrep, int32_t op, double *out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_irrep_matrix(
    const aim_sym_rep *rep, int32_t irrep, int32_t op, double *gamma_out);
/* Canonical opaque identity for an exact finite table. Fingerprints include the ordered multiplication table and spatial
 * matrices; irrep tokens are tied to that fingerprint plus the generated index, real dimension, and Schur type. These
 * tokens are not conventional point-group labels and must never be inferred from an Abelian XOR sector. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_identity(
    const aim_sym_rep *rep, int32_t irrep, char *fingerprint_out, size_t fingerprint_cap,
    char *irrep_token_out, size_t token_cap, int32_t *dimension_out, int32_t *partner_count_out);
/* Zero requested dimensions/counts are inferred only from an exact canonical token; positive values are checked. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_resolve_identity(
    const aim_sym_rep *rep, const char *fingerprint, const char *irrep_token,
    int32_t requested_dimension, int32_t requested_partner_count, int32_t *irrep_out);
/* Central projector P_irrep = d/(|G| nu) sum_g chi(g) U(g), on a checked real orthogonal representation U. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_project(
    const aim_sym_rep *rep, int32_t irrep, int32_t n, const double *U, const double *x, double *y);
/* Full d-dimensional partner copies spanning the isotypic subspace; basis is [max_copies][d][n]. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_partner_bases(
    const aim_sym_rep *rep, int32_t irrep, int32_t n, const double *U, int32_t max_copies,
    double *basis, int32_t *n_copies_out, double *residual_out);
/* Stream the induced alpha/beta determinant action from signed minors; no CI representation matrix is materialized.
 * This exact reference path is intentionally capped at 256 determinants; larger production CI actions need the
 * Givens/exterior-power solver path and are refused here. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_ci_action(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const double *U, const double *c_in, double *c_out);
typedef struct aim_sym_rep_ci_projector_plan aim_sym_rep_ci_projector_plan;
/* Reusable root-major central CI projector. orb_space optionally labels closed GAS spaces; a group action that does not
 * preserve the supplied determinant manifold is refused rather than truncated. Generator actions are retained to certify
 * closure; only operations with nonzero character are applied during projection. */
AIM_INTERNAL int32_t aim_sym_rep_ci_projector_plan_create(
    const aim_sym_rep *rep, int32_t irrep, int32_t n_orb, int32_t n_det,
    const uint32_t *det_a, const uint32_t *det_b, const int32_t *orb_space,
    const double *U_all_ops, aim_sym_rep_ci_projector_plan **plan_out);
/* Exact matrix-unit P^Gamma_aa plan for a real-type irrep (Schur type 1). Non-real Schur types need an explicit partner
 * basis identity and return AIM_ERR_UNSUPPORTED through this scalar real API. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_ci_component_projector_plan_create(
    const aim_sym_rep *rep, int32_t irrep, int32_t component, int32_t n_orb, int32_t n_det,
    const uint32_t *det_a, const uint32_t *det_b, const int32_t *orb_space,
    const double *U_all_ops, aim_sym_rep_ci_projector_plan **plan_out);
AIM_INTERNAL int32_t aim_sym_rep_ci_projector_plan_apply(
    const aim_sym_rep_ci_projector_plan *plan, int32_t n_vec, const double *in_root_major, double *out_root_major);
AIM_INTERNAL void    aim_sym_rep_ci_projector_plan_destroy(aim_sym_rep_ci_projector_plan *plan);
/* Direct adapter for the callback contract used by the multi-root CI solver. context is a projector plan; n_det must
 * equal the determinant dimension certified at plan creation. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_ci_projector_callback(
    void *context, int32_t n_det, int32_t n_vec, const double *in_root_major, double *out_root_major);
/* One-shot convenience wrapper for the reusable plan. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_ci_project_batch(
    const aim_sym_rep *rep, int32_t irrep, int32_t n_orb, int32_t n_det, const uint32_t *det_a,
    const uint32_t *det_b, const int32_t *orb_space, int32_t n_vec, const double *U,
    const double *in, double *out);
/* Check complete, equally weighted and energy-degenerate real-irrep partner multiplets, then check covariance of the
 * weighted spin-free 1- and 2-RDMs under a generating set of the finite group. RDM layouts are [state][n][n] and
 * [state][n][n][n][n], respectively. Pair this ensemble-density check with aim_sym_rep_ci_multiplet_check for the
 * componentwise CI representation certificate. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_multiplet_check(
    const aim_sym_rep *rep, int32_t n, const double *U, int32_t n_state, const int32_t *multiplet_id,
    const int32_t *irrep_id, const int32_t *partner_id, const double *energy, const double *weight,
    const double *rdm1, const double *rdm2, double tol, double *defect_out);
/* Verify that every normalized, complete CI partner family transforms componentwise as its generated Gamma(g), using
 * the exact induced determinant action. ci_root_major is [n_state][n_det]; every family uses the same determinant basis. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_ci_multiplet_check(
    const aim_sym_rep *rep, int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U_all_ops, int32_t n_state, const int32_t *multiplet_id,
    const int32_t *irrep_id, const int32_t *partner_id, const double *ci_root_major,
    double tol, double *defect_out);
/* Gauge-free whole-multiplet certificate. The d CI rows must span one complete
 * copy of the named real irrep; the induced d-by-d root action is recovered
 * from exact determinant actions, checked against the generated character and
 * multiplication table, and paired with an equal-weight energy/RDM covariance
 * check. RDM layouts are [state][n][n] and [state][n][n][n][n]. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_rep_ci_bundle_check(
    const aim_sym_rep *rep, int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U_all_ops, int32_t irrep, int32_t n_state,
    const double *ci_root_major, const double *energy, const double *weight,
    const double *rdm1, const double *rdm2, double tol, double *defect_out);

/* Owned KR corepresentation metadata stored alongside the expanded ordinary
 * state rows. The token and fingerprint borrow storage from the owning
 * ensemble spec. */
struct aim_gasscf_ensemble_spec;
typedef struct aim_gasscf_corep_request_internal {
    int32_t has_bundle_id;
    int64_t bundle_id;
    const char *double_group;
    const char *symmetry_fingerprint;
    const char *corepresentation;
    int32_t real_irrep_dimension;
    int32_t schur_dimension;
    int32_t central_character;
    int32_t time_reversal_square;
    int32_t state_count;
    int64_t multiplet_ordinal;
    double raw_weight;
} aim_gasscf_corep_request_internal;
AIM_INTERNAL int32_t aim_gasscf_ensemble_spec_create_corepresentations_internal(
    size_t n_corepresentations, const aim_gasscf_corep_request_internal *corepresentations,
    struct aim_gasscf_ensemble_spec **spec_out);
AIM_INTERNAL size_t aim_gasscf_ensemble_spec_corepresentation_count_internal(
    const struct aim_gasscf_ensemble_spec *spec);
AIM_INTERNAL int32_t aim_gasscf_ensemble_spec_corepresentation_request_internal(
    const struct aim_gasscf_ensemble_spec *spec, size_t index,
    aim_gasscf_corep_request_internal *request_out);
AIM_INTERNAL int32_t aim_gasscf_ensemble_spec_corepresentation_state_range_internal(
    const struct aim_gasscf_ensemble_spec *spec, size_t index,
    size_t *first_state_out, size_t *state_count_out);
AIM_INTERNAL int32_t aim_gasscf_ensemble_spec_state_corepresentation_index_internal(
    const struct aim_gasscf_ensemble_spec *spec, size_t state_index);
AIM_INTERNAL struct aim_gasscf_ensemble_spec *aim_gasscf_ensemble_spec_clone_internal(
    const struct aim_gasscf_ensemble_spec *spec);

AIM_INTERNAL void    aim_density_contract_mo_batch(
    int32_t n_mo, int32_t n_ao, int32_t n_comp,
    const double *coeff, const double *ao, double *mo_jet);
/* The basis functions as aim_eval_ao_jet gives them for a state without London phases, and for one with them the real
 * Gaussian factors alone, which aim_london_apply_jets completes (aim_eval_ao_jet refuses such a state). */
AIM_INTERNAL int32_t aim_eval_ao_jet_raw(const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out);
/* London orbitals (aim_london.c). Support: AIM_OK where the state can be evaluated, AIM_ERR_UNSUPPORTED with the reason
 * in why (nullable) where it cannot (an effective-core density, an explicit vector potential or a pulse, a basis
 * function with terms on more than one centre). */
AIM_INTERNAL int32_t aim_wfn_london_supported(const aim_wfn *wfn, char *why, size_t why_cap);
/* The vector potential A(r) = (1/2) B x (r - O) of the field of the state, in the gauge of its phases. */
AIM_INTERNAL void    aim_london_vector_potential(const aim_wfn *wfn, const double xyz[3], double a[3]);
/* The real and imaginary parts of the basis functions and of their derivatives to order (the layout of aim_eval_ao_jet,
 * [comp * nao + mu]) from the real Gaussian jets ao of aim_eval_ao_jet_raw: d^a (g exp(i k.r)) = exp(i k.r) sum_b
 * C(a, b) (i k)^(a - b) d^b g. Orders above 2 allocate; AIM_ERR_NOMEM then, with the outputs unspecified. */
AIM_INTERNAL int32_t aim_london_apply_jets(const aim_wfn *wfn, const double xyz[3], int32_t order, const double *ao,
                                           double *ao_re, double *ao_im);
/* The bounds ba and the estimates ea of the rounding error of each part of aim_london_apply_jets' output, from the real jets
 * g and their bounds bv and estimates ev (aim_ao_jet_rounding): the Leibniz sum of the bounds, and the rounding of the
 * sum, of the argument k.r of the phase and of its sine and cosine. */
AIM_INTERNAL int32_t aim_london_jet_bounds(const aim_wfn *wfn, const double xyz[3], int32_t order, const double *g,
                                           const double *bv, const double *ev, double *ba, double *ea);
/* psi = (cr + i ci) (a_re + i a_im) for count <= 32 orbitals (the rows of cr and of ci, nullable) and n_comp <= 10
 * consecutive components of the complex jets: out_re and out_im are [count * n_comp]. */
AIM_INTERNAL void    aim_london_contract_mo_batch(int32_t count, int32_t nao, int32_t n_comp, const double *cr,
                                                  const double *ci, const double *a_re, const double *a_im,
                                                  double *out_re, double *out_im);
/* The overlap <chi_mu|chi_nu> of the London basis functions, nao x nao row-major, real and imaginary parts (analytic). */
AIM_INTERNAL int32_t aim_london_overlap(const aim_wfn *wfn, double *s_re, double *s_im);
/* Hermitian [nao x nao] kinetic energy of the mechanical momentum (1/2)(-i grad + A)^2, the attraction of the wavefunction's
 * nuclei (point or Gaussian, as it declares) and the position operator relative to dipole_origin ([3][nao x nao]) of the
 * phased functions (any output but t may be NULL, as the pair of its parts). The state must be London-active. */
AIM_INTERNAL int32_t aim_london_one_electron(const aim_ctx *ctx, const aim_wfn *wfn, const double dipole_origin[3],
                                             double *t_re, double *t_im, double *v_re, double *v_im,
                                             double *d_re, double *d_im);
/* After a state has been given its field or has been loaded: the orbitals' overlap with the London metric replaces the
 * field-free one (norm_n and the orthonormality error, which ortho_err_out, nullable, receives), and the pair density is
 * withheld with its reason. Nothing for a state without London phases. */
AIM_INTERNAL int32_t aim_wfn_london_refresh(aim_wfn *wfn, double *ortho_err_out);
AIM_INTERNAL void    aim_eval_density_point_buf(
    const aim_wfn *wfn,
    const double *xyz,
    int32_t req_order,
    double *ao_scratch,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p);
AIM_INTERNAL int32_t aim_eval_wfn_current_point(
    const aim_wfn *wfn,
    double time_au,
    const double xyz[3],
    double *ao_scratch,
    double *rho_out,
    double grad_out[3],
    double current_out[3],
    double *div_current_out);
AIM_INTERNAL int32_t aim_wfx_4c_density_eval_current_div(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    double j_out[3],
    double *div_j_out);
/* The prepared field may set all_s only after checking every primitive's three Cartesian powers. */
AIM_INTERNAL int32_t aim_eval_logdensity_ext(
    const aim_wfn *wfn, const int32_t *group, const int32_t *lead, int32_t n_group,
    const int32_t *orbital_offsets, const aim_logdensity_term *orbital_terms, int32_t all_s,
    int32_t n_extra_edf, const aim_edf_term *extra_edf, const double *xyz,
    double *scratch, double *ln_rho, double g[3]);
AIM_INTERNAL int32_t aim_eval_logdensity(
    const aim_wfn *wfn,
    const int32_t *group,
    const int32_t *lead,
    int32_t n_group,
    const int32_t *orbital_offsets,
    const aim_logdensity_term *orbital_terms,
    const double *xyz,
    double *scratch,
    double *ln_rho,
    double g[3]);
/* Set lead[k] to -1 when grouped primitive terms have exactly zero weight in every occupied real/imaginary MO. */
AIM_INTERNAL int32_t aim_logdensity_mark_active_groups(
    const aim_wfn *wfn,
    const int32_t *group,
    int32_t *lead,
    int32_t n_group);

/* Steps of the region report (src/aim_cps.c) that tests/test_cps_guards.c calls with synthetic densities. */
AIM_INTERNAL double  aim_cps_cosine(const double a[3], const double b[3]);
AIM_INTERNAL int     aim_cps_step_up(double r0, double r1, double dr, int up);
AIM_INTERNAL int32_t aim_cps_fit_ball(
    const aim_density_source *src,
    const double x_a[3],
    double floor,
    const double lo[3],
    const double hi[3],
    double *r_io,
    double *scratch);
AIM_INTERNAL int32_t aim_cps_eig_step(
    const aim_density_source *src,
    const double x[3],
    double rho,
    const double v[3],
    double e2,
    double step0,
    double floor,
    const double lo[3],
    const double hi[3],
    double *scratch,
    double y[3],
    double *ry_out,
    double gy[3],
    int *ok);

/* ---- the critical-point search as the multipole-approximate-density-seeded search uses it (src/aim_cps.c) ----
 * admit (may be NULL) is asked about every seed before its Newton iteration: it returns 0 to refuse the seed and any other
 * value to let it start (it cannot fail), and it is not asked about the nuclei and the
 * caller's extra seeds of the first round, which always start; screen_face (may be NULL) is asked about every point of
 * the box-face mesh and may refuse the evaluation of the density there. Both are pure
 * functions of the point, called concurrently. The caller zeroes the structure and then sets the members it uses: a
 * member left at NULL or 0 does nothing. The search sets the three counts, from zero, whatever they held: n_eval is the
 * number of calls of the density callback, summed in seed order, so it does not depend on the backend or the thread
 * count; n_seed_refused and n_face_refused count what admit and screen_face refused. With stop_on_sum
 * the search stops at the end of its third round if the Poincare-Hopf sum of the points found is not 1, where it would
 * go on to its last round to look for the points that are missing (a caller that falls back to the full search
 * anyway has no use for those rounds).
 *
 * The group, only where cp.seed_thinning is on (off by default: the search has no group and starts every seed of the C1
 * search). group (may be NULL) is the certified group of the density, which the search copies instead of asking the
 * run's state (aim_sym_get_source) for one; group_sites_filtered says that the caller has already restricted it to the
 * centers (aim_sym_group_filter_sites). With a group of more than one operation the search works on orbit
 * representatives: it seeds and refines one point of each orbit of nuclei, pair lines, centroids and shell directions,
 * one Halton point of each orbit, follows graph seeds from the representatives only, and unfolds the points it finds by
 * the group; it evaluates the density at one image of every orbit it unfolds and falls back to explicit seeds at the
 * images of an orbit that fails (CONVENTIONS.md Principle 1). out_rep and out_op (may be NULL, out_cap entries each) receive,
 * for each point the search writes, the output index of the representative whose image it is (its own index for a
 * representative) and the index of the operation of group that takes the representative onto it. n_eval also counts the
 * calls that the certificate of a source makes when the search has to certify it (outside a run). The counts below the
 * line are results too: the operations used, the orbits unfolded and the ones searched explicitly, the seeds that
 * started, and the parts of n_eval made by the Newton iterations from the seeds, by the box-face mesh and by the check
 * at the images, and by the scan of the axes of rotation (n_eval_scan, n_axes_scanned: the one-dimensional search on the
 * axes that the most operations fix; the rest is the description of the points found, the seeds from their Hessians, and the
 * connectivity of the maxima); n_eval_attractors counts the calls of the near-nuclear ascents that aim_cps_search_wfn_ext makes before
 * the search (not in n_eval). */
typedef struct aim_cps_ext {
    int32_t (*admit)(void *user, const double x[3]);
    void     *admit_user;
    int32_t (*screen_face)(void *user, const double x[3]);
    void     *screen_user;
    int32_t   stop_on_sum;
    int64_t   n_eval;
    int64_t   n_seed_refused;
    int64_t   n_face_refused;
    const aim_sym_group *group;
    int32_t   group_sites_filtered;
    int32_t  *out_rep;
    int32_t  *out_op;
    int32_t   out_cap;
    int32_t   n_ops_used;
    int32_t   n_orbits_unfolded;
    int32_t   n_orbits_explicit;
    int64_t   n_seeds_started;
    int64_t   n_eval_seeds;
    int64_t   n_eval_faces;
    int64_t   n_eval_verify;
    int64_t   n_eval_attractors;
    int64_t   n_eval_scan;
    int32_t   n_axes_scanned;
} aim_cps_ext;

AIM_INTERNAL int32_t aim_cps_search_ext(aim_ctx *ctx, const aim_density_source *src,
                                            const aim_cp_search_options *options, int32_t max_cps, aim_cp *cps_out,
                                            aim_cp_search_report *report, aim_cps_ext *ext);
/* as aim_cps_search_ext for a wavefunction's density, with the near-nuclear seeds of aim_search_critical_points */
AIM_INTERNAL int32_t aim_cps_search_wfn_ext(aim_ctx *ctx, const aim_wfn *wfn,
                                                const aim_cp_search_options *options, int32_t max_cps,
                                                aim_cp *cps_out, aim_cp_search_report *report, aim_cps_ext *ext);
/* scratch for a caller of the density callback: n_scratch doubles and, after them, the call counter that the search
 * adds to (aim_cps_jet); release it with free. A direct call of the callback leaves the counter alone. */
AIM_INTERNAL double *aim_cps_scratch_new(const aim_density_source *src);
/* Newton on the density from seed, as the search runs it. Returns 1 when it reached a point the search would list (in
 * xyz_out), 0 when it did not, and -1 when the density callback failed, with the status that it returned in
 * *source_status (0 otherwise; the pointer may be NULL). The calls made are added to *n_eval, whatever the outcome. */
AIM_INTERNAL int32_t aim_cps_refine_point(const aim_density_source *src, double rho_floor, const double lo[3],
                                              const double hi[3], const double seed[3], double *scratch,
                                              double xyz_out[3], int64_t *n_eval, int32_t *source_status);
/* The arguments of a density source that the searches take as given: the callback, at least one center, and the extra
 * seeds and the mirror planes with their data, all finite. AIM_OK or AIM_ERR_ARG. */
AIM_INTERNAL int32_t aim_cps_check_source(const aim_density_source *src);
/* Whether the critical-point search and the multipole approximate density work on orbit representatives of the certified group:
 * the parameter cp.seed_thinning, off by default. Off, they have no group and the search is the search of --symmetry off. */
AIM_INTERNAL int32_t aim_cps_seed_thinning(const aim_ctx *ctx);
/* Is img (the image of a critical point under an operation of the group) a critical point of the density of the same kind?
 * One call of the density callback at img: the Newton step there is at most pos_tol bohr, the density and the eigenvalues
 * of the Hessian agree with rho_ref and eig_ref (ascending; rank_ref = 3 is required) to rel_tol (of the density, and of
 * the largest eigenvalue). *ok = 1 when they do, 0 otherwise (a Hessian without rank 3 has no step to take: 0). */
AIM_INTERNAL int32_t aim_cps_check_image(const aim_density_source *src, const double img[3], double rho_ref,
                                         const double eig_ref[3], int32_t rank_ref, double pos_tol, double rel_tol,
                                         double eigen_tol, double *scratch, int *ok);
/* The tolerances of that check for a group: the Newton step at an image, the relative agreement of the density and the Hessian. */
AIM_INTERNAL void aim_cps_image_tolerances(const aim_sym_group *grp, double *pos_tol, double *rel_tol);
/* The check for a critical point rep_xyz of the density and the point img that the group takes it to: two calls of the
 * density (added to *n_calls), at the two points. *from_source = 0 when the status AIM_ERR_NOMEM is the library's (no call
 * was made), 1 when any status other than AIM_OK is the callback's. */
AIM_INTERNAL int32_t aim_cps_verify_image_of(const aim_density_source *src, const double rep_xyz[3], const double img[3],
                                             double pos_tol, double rel_tol, double eigen_tol, int64_t *n_calls, int *ok,
                                             int *from_source);

/* Centralized Tsit5(4) + Rodas5P adaptive ODE engine (src/aim_ode.c). */
enum { AIM_ODE_MAX_DIM = 66 };

typedef int32_t (*aim_ode3_jet_fn)(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9]);

typedef int32_t (*aim_ode3_guard_fn)(
    void *user, const double x_start[3], const double x_stage[3]);

typedef struct aim_ode3_problem {
    aim_ode3_jet_fn   eval_jet;
    aim_ode3_guard_fn stage_guard;    /* optional: returns 1 if allowed, 0 to reject/shrink */
    void             *user;
    int32_t           direction_sign; /* +1 ascent, -1 descent */
    double            grad_floor;     /* e.g. 1e-13 */
} aim_ode3_problem;

typedef struct aim_ode3_ctrl {
    double  pos_tol;
    double  rel_scale;                  /* 0.0 -> Euclidean ||err||_2 <= pos_tol; >0 -> componentwise RMS */
    double  du_lim;                     /* <= 0 disables tangent-turn gate; > 0 caps ||end_u - u0||_2 */
    double  h_min;
    double  h_max;
    double  mono_abs_slack;             /* < 0 disables monotonicity gate */
    double  mono_rel_slack;
    double  rodas_jac_thresh;
    int32_t reject_thresh;
    int32_t rodas_burst;
    int32_t rodas_budget;               /* 0 unlimited, < 0 disabled, > 0 cap */
    int32_t allow_stiff_stall_fallback; /* 1 tries Rodas5P when explicit Tsit5 stalls at h_min */
    int32_t accept_at_h_min;            /* 1 accepts monotonic step at h <= 1.5*h_min if error exceeds tol */
} aim_ode3_ctrl;

AIM_INTERNAL int32_t aim_ode3_unit_jacobian(
    const double g[3], const double hess[9], int32_t direction_sign, double grad_floor,
    double jac_out[3][3], double *norm_inf_out);

AIM_INTERNAL int32_t aim_ode3_eval_unit(
    const aim_ode3_problem *prob, const double xyz[3], double u_out[3],
    double *val_out, double grad_out[3], double *gn_out, int32_t *evals_io);

AIM_INTERNAL int32_t aim_ode3_advance(
    const aim_ode3_problem *prob, const aim_ode3_ctrl *ctrl, const double x_guard[3],
    double x_io[3], double *val_io, double g_io[3], double *gn_io, double u_io[3],
    double *h_io, int32_t *explicit_rejections_io, int32_t *rodas_steps_left_io,
    int32_t *rodas_count_io, int32_t *evals_io, double *accepted_step_out,
    int32_t *used_rodas_out);

typedef int32_t (*aim_oden_rhs_fn)(
    void *user, const double *y, double *dy_out, double *aux_scalar_out);

typedef int32_t (*aim_oden_jac_fn)(
    void *user, const double *y, const double *dy, double *jac_rowmajor, double *norm_out);

AIM_INTERNAL int32_t aim_oden_tsit5_step(
    int32_t dim, aim_oden_rhs_fn rhs_fn, void *user, const double *y, const double *dy0,
    double h, double *fine, double *coarse_opt, double *end_dy_opt,
    double *end_aux_opt, int32_t weight_row, double *weighted_inc_out);

AIM_INTERNAL int32_t aim_oden_rodas5p_step(
    int32_t dim, aim_oden_rhs_fn rhs_fn, void *user, const double *y, const double *dy0,
    const double *jac_rowmajor, double h, double *fine, double *coarse_opt,
    double *end_dy_opt, double *end_aux_opt, int32_t weight_row, double *weighted_inc_out);

AIM_INTERNAL int32_t aim_oden_advance_step(
    int32_t dim, aim_oden_rhs_fn rhs_fn, aim_oden_jac_fn jac_fn, void *user,
    double abs_tol, double rel_tol, double h_min, double h_max,
    int32_t reject_thresh, double rodas_jac_thresh, int32_t rodas_burst,
    double *y_io, double *dy_io, double *h_io,
    int32_t *explicit_rejections_io, int32_t *rodas_steps_left_io,
    double *err_out, double *accepted_step_out, int32_t *used_rodas_out);

/* One adaptive unit-speed steepest-ascent step for a topology path. Tsit5 is
 * the workhorse; Rodas5P is tried after repeated explicit rejections where the
 * exact Hessian Jacobian indicates stiffness. */
AIM_INTERNAL int32_t aim_topology_flow_advance(
    const aim_density_source *src, double *scratch, const double xyz[3], int32_t direction_sign,
    double max_step, double *step_size_io, int32_t *explicit_rejections_io,
    double xyz_next[3], double *accepted_step_out);

/* Critical-point search seeded with an already-built multipole approximate density guide (danger-zone culled). Returns
 * AIM_ERR_UNSUPPORTED if guide is not a compatible multipole approximate density source, so the caller may use generic seeding. */
AIM_INTERNAL int32_t aim_multipole_approx_density_search_guide(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_density_source *guide,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_mad_search_source_retain(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *copts,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_multipole_approx_density_report *crep_out,
    aim_multipole_approx_density **retained_out);
#endif

/* The fundamental wedge of the stabilizer of a site in the angular chart of the basin flow (src/aim_flow_wedge.c): the
 * directions z = cos(theta) in [z_lo, z_hi] about the pole e3 and phi in [phi_lo, phi_hi] from e1 (chart coordinate
 * t = ((z + 1) / 2)^(1/4)), which the `fold` operations of the subgroup that the wedge stands for tile exactly once.
 * fold 1 is the whole sphere. The projector of the whole stabilizer takes the vector quantities (the dipole) onto the
 * vectors that it fixes. */
enum { AIM_FLOW_WEDGE_MAX_OPS = 64 };
typedef struct aim_flow_sector {
    int32_t fold;
    int32_t n_ops;                                /* the operations of the subgroup, the identity first */
    double  ops[9 * AIM_FLOW_WEDGE_MAX_OPS];      /* row-major matrices that fix `center` */
    double  frame[9];                             /* rows e1, e2, e3 */
    double  z_lo, z_hi, t_lo, t_hi, phi_lo, phi_hi;
    int32_t n_lo, n_hi;                           /* the powers of the chart at z = -1 and z = +1: z = 2 I_t(n_lo, n_hi) - 1 */
    double q_lo, q_hi;                            /* lambda_parallel / |lambda_perp| of an axial saddle straight along the pole, or 0 */
    double  center[3];
    double  proj[9], abs_proj[9];
    int32_t stab_pos[AIM_FLOW_WEDGE_MAX_OPS];     /* position of each operation in the stabilizer list the wedge was built from */
    char    label[16];
} aim_flow_sector;
AIM_INTERNAL void aim_flow_sector_full(const double center[3], const double prefer[3], aim_flow_sector *out);
/* The polar map z(t) = 2 I_t(n_lo, n_hi) - 1 of the chart on [0, 1], with r = sqrt(1 - z^2) and dz/dt. */
enum { AIM_FLOW_CHART_MAX_POWER = 32 };
AIM_INTERNAL void aim_flow_chart_polar(int32_t n_lo, int32_t n_hi, double t, double *z, double *r, double *dz_dt);
/* The power that a pole needs for a bond critical point whose Hessian has the ratio q = lambda_parallel / |lambda_perp|. */
AIM_INTERNAL int32_t aim_flow_chart_power(double q);
AIM_INTERNAL void aim_flow_sector_set_chart(aim_flow_sector *sec, int32_t n_lo, int32_t n_hi);
AIM_INTERNAL void aim_flow_sector_cuts(const aim_flow_sector *sec, const double *dirs, int32_t n_dirs, double *t_cuts,
                                       int32_t *n_t, double *phi_cuts, int32_t *n_az, int32_t cap);
/* The run-time proof of a wedge: streams launched along the images of eight directions of the wedge under every
 * operation of it carry the same radial integrals; the operations whose images disagree by more than `tolerance`
 * (relative) are marked in bad[position in the stabilizer list given to aim_flow_sector_build]. Returns 1 if all agree,
 * 0 if some do not, -1 if the check could not run; *worst_out is the largest relative disagreement. */
AIM_INTERNAL AIM_MAYBE_UNUSED int aim_flow_sector_spot_check(aim_ctx *ctx, const aim_wfn *wfn, const aim_density_source *source,
                                            const double center[3], const double origin[3], double beta, double cutoff,
                                            double step_tolerance, double radial_tolerance, int32_t max_radial_panels,
                                            double tolerance, const aim_flow_sector *sector, uint8_t *bad,
                                            double *worst_out);
/* The wedge of the stabilizer stab[0..n_stab) (positions in grp->ops) of the site `center`: the largest fundamental domain
 * that is a rectangle of the chart, the whole sphere (fold 1) if there is none. prefer: the direction to the nearest
 * attractor; sing: the unit directions towards the attractors near enough to share a surface with the site (n_sing of
 * them, nearest first), at which the integrand of the flow is singular: of the wedges of the same size the one that has
 * one at its pole is taken. */
AIM_INTERNAL int32_t aim_flow_sector_build(
    const aim_sym_group *grp, const int32_t *stab, int32_t n_stab, const double center[3], const double prefer[3],
    const double *sing, int32_t n_sing, aim_flow_sector *out);
/* A second exact chart for a sector subgroup: full z in [-1,1] and phi in [0,2*pi/fold]. This succeeds only when
 * the subgroup acts faithfully on azimuth, every operation preserves the z-axis line, and reflective interval edges are
 * actual reflection boundaries in the supplied frame. The caller uses the sector's fold as the angular multiplicity. */
AIM_INTERNAL int32_t aim_flow_sector_phi_only_fold(const aim_flow_sector *sec, int32_t *fold_out);
/* A product rule on the wedge (Gauss-Legendre in z, midpoints in phi), exact for the polynomials of the given degree that the
 * group of the wedge leaves invariant when its images are summed; variant 1 is a second rule with other nodes for the error
 * estimate. Directions (3 n), weights (n, summing to the solid angle of the wedge): the caller frees them. */
AIM_INTERNAL int32_t aim_flow_sector_rule(const aim_flow_sector *sec, int32_t degree, int32_t variant, int32_t *n_out,
                                          double **dir3_out, double **wts_out);
AIM_INTERNAL void aim_flow_sector_point(const aim_flow_sector *sec, int32_t k, const double p[3], double out[3]);
AIM_INTERNAL void aim_flow_sector_project(const aim_flow_sector *sec, const double v[3], double out[3]);
AIM_INTERNAL void aim_flow_sector_project_error(const aim_flow_sector *sec, const double e[3], double out[3]);
AIM_INTERNAL void aim_flow_sector_direction(const aim_flow_sector *sec, double t, double phi, double out[3]);

/* Leaf quadrature sample emitter for Biegler-Koenig flow basins */
typedef int32_t (*aim_flow_sample_sink_fn)(
    int32_t basin_idx,
    int32_t atom_idx,
    int32_t tid,
    aim_int n_pts,
    const double *xyz_pts,
    const double *weights,
    void *user);

/* What a sample sink declares to the flow and what the flow reports back. The default (no contract) is every basin's
 * full image set, which is what a sink that uses the points as sources, or accumulates anything orbital, needs.
 *
 * sector_folded = 1 is for a sink that integrates scalar invariants of the stabilizer and uses the points as targets
 * only: the flow then gives it every sector sample once, with the weight of the 2^n_mirror mirror images that it would
 * otherwise push, and no samples at all for a basin that is the image of another (its values are the representative's:
 * representative[] and operation_index[] are the flow's own map, written after the retries and the Becke fallback, and
 * the only map that a sink may use for the copy). The basins that the Becke partition integrated carry full images
 * (fold[b] == 1) and the map of the operations that the partition used. */
typedef struct aim_flow_sink_contract {
    int32_t  sector_folded;      /* in */
    int32_t  capacity;           /* in: length of the arrays that follow */
    int32_t *representative;     /* out [capacity]: the basin whose values stand for basin b (b: computed) */
    int32_t *operation_index;    /* out [capacity]: the flow's operation that takes the representative to b (0: identity) */
    int32_t *fold;               /* out [capacity]: images that each sample of basin b stands for (1: the full set) */
    int32_t  n_basins;           /* out: attractors that the map covers */
    int32_t  map_valid;          /* out: 1 once the arrays are written */
    int32_t  n_computed;         /* out: representatives that the flow integrated */
} aim_flow_sink_contract;

/* Optional finite-domain scalar punctured-Maxwell field observable carried by the existing flow property vector.
 * The current density-cutoff trace cannot prove the omitted domain lies outside tail_radius, so it always reports
 * tail_covered = 0. A supplied bound alone is not a coverage certificate. */
typedef struct aim_flow_scalar_bie_result {
    double finite_volume;                 /* integrated (8 pi)^-1 field volume on the sampled flow domain */
    double tail_origin[3];                 /* common origin associated with the reported outer bound */
    double tail_radius;                   /* radius associated with the supplied outer bound */
    double radial_error_estimate;         /* embedded GK15/G7 difference */
    double angular_error_estimate;        /* sum of embedded angular-rule differences */
    double trajectory_error_estimate;     /* accumulated accepted ODE fine/coarse difference */
    double tail_abs_bound;                /* caller's absolute field bound outside tail_radius */
    double total_error_estimate;          /* finite estimates plus covered tail bound; INFINITY when coverage is unproved */
    int32_t finite_converged;             /* radial/angular/trajectory estimates fit the requested tolerance */
    int32_t tail_covered;                 /* caller established the omitted flow domain is outside tail_radius */
    int32_t converged;                    /* finite convergence and a complete tail contract */
    int32_t status;                       /* AIM_OK only when converged; otherwise AIM_ERR_CONVERGE */
} aim_flow_scalar_bie_result;

typedef struct aim_flow_scalar_bie_control {
    int32_t enabled;                      /* in: add the scalar field volume to adaptive flow properties */
    int32_t close_exterior;               /* in: 1 integrates the field energy outside the density cutoff on cones to infinity */
    double absolute_tolerance;            /* in: Hartree error allocation for one basin row */
    double tail_origin[3];                /* in: common origin associated with the supplied outer bound */
    double tail_radius;                   /* in: common origin-centered radius associated with the supplied bound */
    double outer_field_abs_bound;         /* in: absolute bound outside tail_radius; NaN means unavailable */
    int32_t capacity;                     /* in: number of basin results available */
    aim_flow_scalar_bie_result *basins;    /* out [capacity] */
} aim_flow_scalar_bie_control;

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_integrate_wfn_basins_flow_scalar_bie(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_scalar_bie_control *scalar_bie);

AIM_INTERNAL int32_t aim_integrate_density_basins_flow_sampled(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink,
    void *sample_user);
AIM_INTERNAL int32_t aim_integrate_density_basins_flow_sampled_sym(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t sym_mode,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink,
    void *sample_user);
#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_integrate_density_basins_flow_scaled(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    double becke_scale_factor);
AIM_INTERNAL int32_t aim_integrate_density_basins_flow_source_scaled(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    double becke_scale_factor);
/* the wavefunction flow with a sample sink and its contract (NULL: the default, every basin's full image set) */
AIM_INTERNAL int32_t aim_integrate_wfn_basins_flow_sampled_contract(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink,
    void *sample_user,
    double becke_scale_factor,
    aim_flow_sink_contract *contract);
#endif


typedef struct aim_native_4c_operator_metadata {
    int32_t present;
    int32_t version;
    int32_t wfx_state;
    int64_t state_id;
    int32_t has_state_id;
    int64_t native_root;
    int32_t has_native_root;
    int32_t root_index_base; /* -1 when not applicable */
    char gaunt_current_scope[24];
    char retardation_current_scope[24];
    int32_t gaunt_included;
    int32_t retardation_included;
    int32_t complete;
    char operator[16];
    char kernel[48];
    char frequency_model[32];
    char sign_convention[32];
    char treatment[24];
    char term_source[32];
    char manifest_state[128];
    char density_kind[64];
    char method[64];
    char symmetry[64];
    char spin_sector[32];
    char operator_match[16];
    double state_energy_hartree;
    double c_au;
    double scale;
} aim_native_4c_operator_metadata;

struct aim_wfx_4c_density {
    int32_t n_atoms;
    int32_t real_n_atoms;
    int32_t n_prims;
    int32_t n_prim_l;
    int32_t n_prim_s;
    int32_t n_spinors;
    int32_t n_active_spinors;
    int32_t wfx_state;
    int32_t source_root;
    int32_t source_symmetry;
    char density_kind[64];
    char hamiltonian[64];
    aim_wfx_state_identity state_identity;
    double scf_conv;         /* declared density-convergence criterion, 0 when absent */
    double electron_count;
    double rdm_trace;
    double c_light;
    double mass_me;          /* the mass of the Dirac particle in electron masses; 0 (a file's electrons) is 1 */
    int32_t xc_tier;
    int32_t pair_unavailable;
    int32_t fixed_number_zero_pair;
    int32_t has_active_2rdm;
    int32_t n_k2_act;
    double  rdm2_trace;
    int32_t *k2_act_spinors;
    double  *k2_re;
    double  *k2_im;
    double  *k2_cum_re;
    double  *k2_cum_im;
    double *atomic_Z;
    double *nuclear_zeta;
    uint8_t *center_role;  /* nullable [n_atoms]: AIM_CENTER_* of each centre */
    double *real_atomic_Z;
    double state_energy;
    double total_energy;
    double *atom_xyz;
    double *real_atom_xyz;
    int32_t *real_atom_map;
    aim_prim_term *terms;
    double *l_re, *l_im;
    double *s_re, *s_im;
    double *d_re, *d_im;
    int32_t *active_spinors;
    int32_t *nz_ai_p, *nz_ai_q;
    size_t *nz_c_off;
    int32_t *nz_c_ai;
    double *nz_c_re, *nz_c_im;
    size_t n_nz;
    int32_t *nz_p, *nz_q;
    double *nz_re, *nz_im;
    uint8_t *prim_comp_base;
    int32_t n_shells;
    size_t *shell_off;
    double *prim_cmax;
    double *prim_log_cmax; /* immutable log(prim_cmax) for scaled log-density jets */
    int32_t n_acc_chunks;
    size_t *sh_chunk_off;
    size_t *chunk_prim_off;
    uint8_t *chunk_comp_base;
    size_t *chunk_act_off;
    size_t *chunk_data_off;
    int32_t *chunk_ai;
    double *chunk_c_re;
    double *chunk_c_im;
    double *chunk_row_re_max;
    double *chunk_row_im_max;
    uint8_t *shell_active;
    uint8_t *chunk_sp_mask;
    double max_abs_chunk_c;
    int32_t j0_ready;
    int32_t j0_nl;
    int32_t j0_ns;
    int32_t j0_stride_l;
    int32_t j0_stride_s;
    int32_t j0_rank_l;
    int32_t j0_rank_s;
    int32_t j0_rstride_l;
    int32_t j0_rstride_s;
    int32_t j0_n_eg;
    int32_t *j0_slot_mu;
    uint8_t *j0_sh_lmax;
    uint16_t *j0_sh_eg;
    uint8_t *j0_sh_comp;
    int32_t j0_n_l_runs;
    int32_t j0_n_s_runs;
    int32_t *j0_l_runs;
    int32_t *j0_s_runs;
    uint8_t *j0_l_lxyz;
    uint8_t *j0_s_lxyz;
    int32_t *j0_sh_slot_range;
    double *j0_eg_meta;
    double *j0_vec_l;
    double *j0_vec_s;
    double *j0_vec_l_T;
    double *j0_vec_s_T;
    int32_t j0_grp_ready;
    int32_t j0_n_ctr;
    double *j0_ctr_xyz;       /* [3 * j0_n_ctr] unique active centers */
    uint8_t *j0_eg_cid;       /* [j0_n_eg] center index for each eg */
    double *j0_eg_alpha;      /* [j0_n_eg] pre-validated positive finite alpha */
    uint8_t *j0_ctr_lmax;     /* [j0_n_ctr] max angular exponent per center */
    int32_t j0_n_rprof;
    int32_t *j0_rad_off;      /* [j0_n_rprof + 1] offsets into rad_eg/rad_w0/rad_w1 */
    uint16_t *j0_rad_eg;      /* [n_rad_terms] eg index */
    double *j0_rad_w0;        /* [n_rad_terms] contraction weight w_m */
    double *j0_rad_w1;        /* [n_rad_terms] -2 * alpha_m * w_m */
    int32_t j0_ngl;
    int32_t j0_ngs;
    int32_t j0_grank_l;
    int32_t j0_grank_s;
    int32_t j0_grstride_l;
    int32_t j0_grstride_s;
    uint8_t *j0_gl_cid;       /* [j0_ngl] center index */
    uint8_t *j0_gs_cid;       /* [j0_ngs] center index */
    uint16_t *j0_gl_rad;      /* [j0_ngl] radial profile index */
    uint16_t *j0_gs_rad;      /* [j0_ngs] radial profile index */
    uint8_t *j0_gl_lxyz;      /* [3 * j0_ngl] */
    uint8_t *j0_gs_lxyz;      /* [3 * j0_ngs] */
    double *j0_gvec_l_T;      /* [j0_ngl * j0_grstride_l] */
    double *j0_gvec_s_T;      /* [j0_ngs * j0_grstride_s] */
    double  em_efield[3];
    double  em_bfield[3];
    double  em_gauge_origin[3];
    int32_t em_has_gauge_origin;
    double  em_vec_potential[3];
    int32_t em_has_vec_potential;
    int32_t em_london_giao;
    double  em_time_au;
    int32_t em_time_step_index;
    int32_t em_frame_index;
    int32_t em_has_field_frame;
    int32_t em_has_time_metadata; /* WFX/H5 tag-presence diagnostic; zero static serialization is not time evolution */
    int32_t em_has_frames;
    int32_t em_time_dependent_state;
    int32_t em_n_pulse_modes;
    aim_em_pulse_mode *em_pulse_modes;
    int32_t n_freq1;
    void   *freq1_blocks;
    int32_t n_freq2;
    void   *freq2_blocks;
    double *nuclear_vel;
    /* Native SCF operator description and energy-term manifest exported by the host
     * (AIM-WFX-3.0 <AIM Two-Electron Integral Classes>, <AIM Small-Small Model>,
     * <AIM Small Component Atomic Charges>, <AIM Native Energy Terms>; CONVENTIONS.md 4.4). */
    int32_t native_op_has_classes;
    int32_t native_op_classes[4];       /* LL, SL, SS, Gaunt flags (0/1); -1 when unknown */
    aim_native_4c_operator_metadata native_4c_operator;
    int32_t native_two_electron_approximation_present;
    char    native_ss_model[32];        /* NONE, LVCORR_TABULATED, LVCORR_MULLIKEN, ONECAP; "" unknown */
    int32_t native_has_ss_model_energy;
    double  native_ss_model_energy;     /* host value of the small-small model energy (hartree) */
    double *native_sc_charges;          /* [n_atoms] small-component atomic charges, or NULL */
    int32_t n_native_terms;
    char   *native_term_names;          /* n_native_terms rows of native_term_stride bytes, any length of name */
    size_t  native_term_stride;
    double *native_term_values;         /* [n_native_terms] */
};

typedef struct aim_freq_rdm_block {
    int32_t block_index;
    char    label[64];
    double  omega_au;
    double  damping_au;
    int32_t is_4c;
    int32_t dim;
    double *re;
    double *im;
} aim_freq_rdm_block;

AIM_INTERNAL void aim_freq_rdm_blocks_free(void *blocks, int32_t count);

/* Element symbol of atomic number z in 1..118, else NULL. */
AIM_INTERNAL const char *aim_element_symbol(int32_t z);
AIM_INTERNAL int32_t aim_charges_are_elements(const double *Z, int32_t n);
AIM_INTERNAL int aim_det_spin_occ(const aim_wfn *wfn, int32_t i, int *na, int *nb);

AIM_INTERNAL int32_t aim_flow_center_for_attractor(const aim_density_source *source, const double xyz[3]);

/* CONVENTIONS.md K3. For each center a with owns_basin[a] == 0 (a nucleus of positive charge that no listed attractor
 * belongs to), host_out[a] is the index of the listed attractor whose basin contains it: the steepest ascent of the
 * density from the nucleus ends within a capture ball of that attractor, and so does the ascent from six points 1e-3
 * bohr from the nucleus on the axes. Where the seven ascents do not agree, or one does not end in a capture ball, the
 * nucleus is taken to lie on a zero-flux surface (or to be unresolved) and host_out[a] is -1. For a center with
 * owns_basin[a] != 0, host_out[a] is -2 and nothing is evaluated. */
AIM_INTERNAL int32_t aim_flow_nucleus_hosts(
    const aim_density_source *source, int32_t n_attractors, const double *attractor_xyz,
    int32_t n_centers, const double *center_xyz, const int32_t *owns_basin, int32_t *host_out);
/* CONVENTIONS.md K3 for tables with one row per nucleus, as the one-by-one integration of aim_integrate_atom_adaptive
 * gives (aim refine --basins, the WebAssembly module). aim_flow_nuclear_hosts reads the nuclei off the listed
 * attractors: the nucleus that owns an attractor is the nearest one of positive charge within 0.3 bohr. For each center a,
 * host_nucleus_out[a] is -2 when it owns an attractor (or carries no charge), the nucleus that owns the attractor whose
 * basin holds it (aim_flow_nucleus_hosts) when it does not, and -1 when it lies on a zero-flux surface or is held by a
 * basin that no nucleus owns. aim_k3_hold_nucleus_rows then writes that into the rows (rows[i].atom_index is the
 * nucleus): the row of a held nucleus gives all it found (the ball around the nucleus that the ascent could not give to
 * the host) and its charge to the row of the host, keeps only the nucleus, and has host_basin = 1 + the row of the host;
 * the host row carries the charge of all the nuclei it holds, whether or not they are rows, and q = Z - N; a nucleus
 * with host -1 gets host_basin -1. Nothing changes for a row of a nucleus that owns an attractor, but its charge. */
AIM_INTERNAL int32_t aim_flow_nuclear_hosts(
    const aim_density_source *source, int32_t n_attractors, const double *attractor_xyz,
    int32_t n_centers, const double *center_xyz, const double *center_Z, int32_t *host_nucleus_out);
AIM_INTERNAL void aim_k3_hold_nucleus_rows(
    int32_t n_centers, const double *center_Z, const int32_t *host_nucleus, int32_t n_rows, aim_atom_result *rows);
/* The row of a nucleus that is not integrated (held, or on a surface): the nucleus, its charge, nothing else; the energies
 * are 0, or NAN when has_bie is 0. */
AIM_INTERNAL void aim_k3_empty_nucleus_row(int32_t atom, double Z, const double xyz[3], int32_t has_bie,
                                           aim_atom_result *row);
AIM_INTERNAL int32_t aim_integrate_basins_tol_estimates(
    aim_ctx *ctx, const aim_wfn *wfn,
    double tol_N, double tol_L, int32_t compute_bie,
    aim_atom_result *atoms_out, aim_basin_error *errors_out,
    double *radial_error_E_estimate_out, double *angular_error_E_estimate_out);
enum aim_wfn_regional_tolerance_scope {
    AIM_WFN_REGIONAL_TOL_PER_REGION = 0,
    AIM_WFN_REGIONAL_TOL_TOTAL_BUDGET = 1
};
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_integrate_wfn_regional_adaptive(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_sym_group *symmetry,
    const aim_cp *cps, const aim_cp_search_report *search,
    double tol_N, double tol_E, int64_t max_rays, int32_t max_basins,
    int32_t tolerance_scope, aim_atom_result *atoms_out, aim_basin_report *reports_out,
    aim_basin_error *errors_out,
    double *radial_error_E_estimate_out, double *angular_error_E_estimate_out,
    int32_t *n_basins_out, int32_t *required_rows_out);
AIM_INTERNAL int32_t aim_wfx_4c_bie_basin_errors(
    aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_4c_bie_options *options,
    int32_t max_atoms, aim_4c_atom_bie *atoms_out, double *delta_ab_out,
    aim_4c_bie_report *report_out, aim_basin_error *errors_out);
AIM_INTERNAL int32_t aim_wfx_4c_eval_amplitudes(
    const aim_wfx_4c_density *density,
    const double xyz[3],
    double *psi_re_out,
    double *psi_im_out,
    double *chi_buf);
/* Strict-owner J0 log jet. scratch has 80 * max(n_active_spinors, 1) doubles. Primitive Gaussian
 * amplitudes are accumulated with one pointwise common logarithmic scale and without radius, row or
 * chunk cutoffs; the returned gradient and Hessian are those of ln(J0), not scaled-density derivatives.
 * AIM_ERR_RANGE covers nonfinite arithmetic and points where the represented J0 is nonpositive or unresolved;
 * caller outputs are unchanged on failure. */
AIM_INTERNAL int32_t aim_wfx_4c_log_density_jet(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *scratch,
    double *ln_rho_out,
    double grad_ln_rho_out[3],
    double hess_ln_rho_out[9]);

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL uint32_t aim_wfx_4c_operator(const char *hamiltonian);
AIM_INTERNAL double aim_wfx_4c_density_min_alpha(const aim_wfx_4c_density *density);
#endif


/* The density of the small components alone, rho_S = psi_S^dagger psi_S, with gradient and Hessian by deriv_order (0 to 2). The
 * scratch holds 80 doubles per active spinor, the size the density source declares. A state without small components has
 * rho_S = 0. */
AIM_INTERNAL int32_t aim_wfx_4c_density_eval_small(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho_out, double grad_out[3], double hess_out[9]);

/* Combined 4c source + T_Dirac kinetic fast path sharing one jet pass when both match aim_wfx_4c_density.
 * Returns 1 if handled (with status in *rc_out), 0 if caller should use generic source->eval + kinetic_eval. */
AIM_INTERNAL int aim_wfx_4c_try_eval_with_kinetic(
    const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval,
    void *kinetic_user,
    const double xyz[3],
    int32_t deriv_order,
    double *scratch,
    double *rho_out,
    double grad_out[3],
    double hess_out[9],
    double *G_out,
    double *K_out,
    int32_t *rc_out);

AIM_INTERNAL int32_t aim_cps_refine_certify_source(
    const aim_density_source *src,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    aim_cp *cp_out);

/* Bounded-ball Zero-ODE IAS patch geometry + spherical cap quadrature generated from any density source */
typedef struct aim_ias_patch_geometry {
    double  bcp_xyz[3];
    double  bcp_rho;
    double  r0_bcp;
    double  r_ball;
    double  rms_zero_flux_cos;
    double  ias_area;
    int32_t n_iters;
    int32_t mirror_exact;
    int32_t nq_tot;  /* nodes of the rule of the integrals (adaptive rows x ias.n_azimuth): area, flux, cap */
    int32_t nq_cap;
    int32_t nq_exp;  /* samples of the exported mesh: ias.n_polar x ias.n_azimuth, the caller's size */
    double *Pq_ias; /* [3 * nq_tot] */
    double *Nq_ias; /* [3 * nq_tot] */
    double *Pq_cap; /* [3 * nq_tot] */
    double *Nq_cap; /* [3 * nq_tot] */
    double *Pq_exp; /* [3 * nq_exp] positions of the exported mesh, row by row in ias.n_azimuth samples */
    double *Nq_exp; /* [3 * nq_exp] its area-weighted normals */
} aim_ias_patch_geometry;

AIM_INTERNAL int32_t aim_ias_solve_patch_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_ias_patch_geometry *geom_out);

AIM_INTERNAL void aim_ias_patch_geometry_free(aim_ias_patch_geometry *geom);
AIM_INTERNAL int aim_scene_bent_hydride_axes(const aim_scene *sc, double right[3], double up[3], double origin[3]);
AIM_INTERNAL AIM_MAYBE_UNUSED int aim_scene_water_axes(const aim_scene *sc, double right[3], double up[3], double origin[3]);
AIM_INTERNAL int32_t aim_scene_add_basin_sections_for_planes(
    const aim_ctx *ctx, const aim_wfn *wfn, const aim_cp *cps, int32_t n_cps,
    const aim_sym_group *grp, aim_scene_basin_section *sections, int32_t n_sections, aim_scene *sc);

/* True O_h-symmetric Lebedev-Laikov quadrature rules on S^2 (N = 6..5810, L = 3..131).
 * Weights sum to 4 * pi on the unit sphere. */
AIM_INTERNAL int32_t aim_lebedev_select_count(int32_t requested_n, int32_t positive_only);
AIM_INTERNAL int32_t aim_lebedev_select_for_degree(int32_t min_degree, int32_t positive_only);
AIM_INTERNAL int32_t aim_lebedev_sphere(
    int32_t requested_n,
    int32_t positive_only,
    double **ang_d3_out,
    double **ang_w_out,
    int32_t *n_ang_out);

/* ---- Mandatory Centralized Adaptive Quadrature Engine (src/aim_quad.c) ---- */
enum aim_quad_rad_map_kind {
    AIM_QUAD_RAD_MK       = 0,
    AIM_QUAD_RAD_TREUTLER = 1,
    AIM_QUAD_RAD_BECKE    = 2
};

typedef int32_t (*aim_quad_fn1d)(double x, double *f_out, void *user);
typedef int32_t (*aim_quad_fn2d)(double u, double v, double *f_out, void *user);
typedef int32_t (*aim_quad_save_fn)(void *state_buf, void *user);
typedef int32_t (*aim_quad_restore_fn)(const void *state_buf, void *user);

typedef struct aim_quad_1d_opts {
    double         abs_tol;
    double         rel_tol;
    int32_t        max_panels;
    int32_t        max_depth;
    int32_t        high_order;
    int32_t        n_splits;
    const double  *splits;
} aim_quad_1d_opts;

typedef struct aim_quad_1d_report {
    double  err_est;
    int32_t n_panels;
    int32_t n_evals;
    int32_t unconverged;
} aim_quad_1d_report;

AIM_INTERNAL double  aim_quad_ctx_tol(const aim_ctx *ctx);
AIM_INTERNAL int32_t aim_quad_ctx_max_radial_panels(const aim_ctx *ctx);
AIM_INTERNAL int32_t aim_quad_ctx_max_lebedev(const aim_ctx *ctx);
AIM_INTERNAL void    aim_quad_g7k15_node(int32_t i, double *x_out, double *wk_out, double *wg_out);
AIM_INTERNAL void    aim_quad_g15k31_node(int32_t i, double *x_out, double *wk_out, double *wg_out);
AIM_INTERNAL int32_t aim_quad_sample_gauss_n(int32_t n, double **x_out, double **w_out);
#ifdef AIM_HAVE_HDF5
AIM_INTERNAL void    aim_quad_unit_gauss_node(int32_t order, int32_t idx, double *u_out, double *w_out);
#endif

AIM_INTERNAL int32_t aim_quad_1d_vec(
    const aim_ctx *ctx,
    double a,
    double b,
    int32_t n_comp,
    aim_quad_fn1d fn,
    void *user,
    const aim_quad_1d_opts *opts_opt,
    double *integral_out,
    aim_quad_1d_report *report_out);

AIM_INTERNAL int32_t aim_quad_1d_mono(
    const aim_ctx *ctx,
    double a,
    double b,
    int32_t n_comp,
    size_t state_bytes,
    aim_quad_save_fn save_state,
    aim_quad_restore_fn restore_state,
    aim_quad_fn1d fn,
    void *user,
    const aim_quad_1d_opts *opts_opt,
    double *integral_out,
    aim_quad_1d_report *report_out);

AIM_INTERNAL int32_t aim_quad_build_rule_1d(
    const aim_ctx *ctx,
    double a,
    double b,
    int32_t n_probe,
    aim_quad_fn1d probe_fn,
    void *probe_user,
    const aim_quad_1d_opts *opts_opt,
    int32_t *n_pts_out,
    double **x_out,
    double **wk_out,
    double **wg_opt_out);

AIM_INTERNAL int32_t aim_quad_build_becke_rad_rule(
    const aim_ctx *ctx,
    int32_t map_kind,
    double R_mk,
    double cutoff_r,
    int32_t n_probe,
    aim_quad_fn1d probe_r_fn,
    void *probe_user,
    const aim_quad_1d_opts *opts_opt,
    int32_t *n_r_pts_out,
    double **r_out,
    double **w_r_k15_out,
    double **w_r_g7_out);

AIM_INTERNAL int32_t aim_quad_2d_vec(
    const aim_ctx *ctx,
    double ua, double ub,
    double va, double vb,
    int32_t n_comp,
    aim_quad_fn2d fn,
    void *user,
    const aim_quad_1d_opts *opts_opt,
    double *integral_out,
    aim_quad_1d_report *report_out);

/* Experimental one-electron spatial Galerkin channel for the H4^3+ scaled
 * coordinate y=r/a. The C0 tensor spectral-element basis vanishes on the
 * cube boundary and is projected exactly onto Td A1 by nodal orbits. All
 * matrices are dense row-major [n_basis][n_basis]. T_y is
 * 1/2 <grad_y phi_i|grad_y phi_j>; V_y is the negative point-Coulomb
 * electron-nuclear matrix; D_y is <phi_i|G|phi_j>, G=y.grad_y+3/2; Q_y is
 * formed directly as <G phi_i|G phi_j>, not inferred from D_y^T D_y. The
 * scaled electronic Hamiltonian is h_e(a)=T_y/a^2+V_y/a. */
typedef struct aim_h4_fedvr_options {
    int32_t polynomial_degree;        /* 2..6 Chebyshev-Lobatto local nodes */
    int32_t cusp_refinement_level;    /* 0..2 symmetric local knot refinements */
    double  half_width_y;             /* Dirichlet cube [-L,L]^3, in y units */
    double  potential_abs_tol;        /* global embedded-quadrature target */
    double  potential_rel_tol;
    int32_t quadrature_max_panels;
    int32_t quadrature_max_depth;
} aim_h4_fedvr_options;

typedef struct aim_h4_fedvr_report {
    int32_t polynomial_degree;
    int32_t cusp_refinement_level;
    int32_t n_elements_per_axis;
    int32_t n_raw_basis;
    int32_t n_basis;
    int32_t n_td_operations;
    int32_t dirichlet_boundary;
    int32_t potential_unconverged;
    int64_t potential_n_evals;
    double  half_width_y;
    double  td_geometry_residual;
    double  td_mesh_residual;
    double  td_projector_residual;
    double  dilation_antisymmetry_defect;
    double  potential_symmetry_defect;
    double  q_symmetry_defect;
    double  potential_error_estimate; /* nested embedded-rule estimate, not a bound */
} aim_h4_fedvr_report;

typedef struct aim_h4_fedvr_space {
    int32_t n_basis;
    int32_t n_raw_basis;
    int32_t n_1d;
    int32_t n_elements_per_axis;
    int32_t polynomial_degree;
    double *knots_y;                  /* n_elements_per_axis + 1 shared symmetric knots */
    int32_t *raw_to_a1;               /* n_raw_basis -> A1 basis index */
    double *raw_a1_coefficient;       /* 1/sqrt(size of the raw Td orbit) */
    double *S;
    double *T_y;
    double *V_y;
    double *D_y;
    double *Q_y;
    aim_h4_fedvr_report report;
} aim_h4_fedvr_space;

AIM_INTERNAL int32_t aim_h4_fedvr_build_td_a1(
    const aim_ctx *ctx,
    const aim_h4_fedvr_options *options,
    int32_t n_centres,
    const double *nuclear_charges,
    const double *centres_y,
    aim_h4_fedvr_space **space_out);
/* Small direct-cell quadrature reference used to audit Td cell-orbit reuse. */
AIM_INTERNAL int32_t aim_h4_fedvr_build_td_a1_direct_cells(
    const aim_ctx *ctx,
    const aim_h4_fedvr_options *options,
    int32_t n_centres,
    const double *nuclear_charges,
    const double *centres_y,
    aim_h4_fedvr_space **space_out);
AIM_INTERNAL void aim_h4_fedvr_space_destroy(aim_h4_fedvr_space *space);
/* Lowest generalized A1 Ritz pair for H(a)=T_y/a^2+V_y/a. coefficients_out may
 * be NULL; otherwise it receives an S-normalized vector. residual_out may be
 * NULL; otherwise it receives ||Hc-ESc|| / max(1, ||Hc||+|E| ||Sc||). */
AIM_INTERNAL int32_t aim_h4_fedvr_ground_a1(
    const aim_h4_fedvr_space *space,
    double scale_a,
    double *energy_out,
    double *coefficients_out,
    double *residual_out);

AIM_INTERNAL int32_t aim_quad_s2_next_level(int32_t current_n, int32_t max_n);

AIM_INTERNAL int32_t aim_quad_s2_rule(
    const aim_sym_site_wedge *wedge_opt,
    int32_t requested_n,
    int32_t positive_only,
    int32_t *n_pts_out,
    double **dir3_out,
    double **wts_out);

AIM_INTERNAL int32_t aim_quad_s2_rule_for_degree(
    int32_t min_degree,
    int32_t shifted,
    int32_t *n_pts_out,
    double **dir3_out,
    double **wts_out);

/* Becke's weight of the cell of centre target at r, 1 for one centre: the weight that the multicentre rules below are built for */
AIM_INTERNAL double  aim_quad_becke_weight(int32_t nat, const double *at_xyz, int32_t target, const double r[3]);

AIM_INTERNAL int32_t aim_quad_build_multicenter_grid(
    aim_ctx *ctx,
    int32_t map_kind,
    double R_mk,
    double cutoff_r,
    const aim_basin_field *bf,
    int32_t n_centers,
    const double *centers_xyz,
    const aim_sym_orbits *sym_orb_opt,
    int32_t min_lebedev,
    int32_t *n_r_pts_out,
    double **rad_r_out,
    double **rad_w_out,
    int32_t *n_ang_out,
    double **ang_d3_out,
    double **ang_w_out);
AIM_INTERNAL int32_t aim_quad_build_multicenter_grid_tol(
    aim_ctx *ctx,
    double tol, /* <= 0: the context's quad.tol */
    int32_t map_kind,
    double R_mk,
    double cutoff_r,
    const aim_basin_field *bf,
    int32_t n_centers,
    const double *centers_xyz,
    const aim_sym_orbits *sym_orb_opt,
    int32_t min_lebedev,
    int32_t *n_r_pts_out,
    double **rad_r_out,
    double **rad_w_out,
    int32_t *n_ang_out,
    double **ang_d3_out,
    double **ang_w_out);

AIM_INTERNAL char *aim_wfx_read_file_buf(const char *path, size_t *len_out, int32_t *status_out);
AIM_INTERNAL char *aim_wfx_read_raw_file_buf(const char *path, size_t *len_out, int32_t *status_out);
/* The Molden reader (aim_molden.c). aim_molden_buffer_looks_like: the first non-blank line of the text is [Molden Format].
 * aim_molden_buffer_to_wfx: the AIM-WFX-3.0 text (malloc'd, NUL-terminated; its length in len_out) of the Molden text buf[0..len),
 * with the import record that it carries (rec_out nullable), or NULL with a status and aim_last_error_detail. The conversion is
 * the only route from a Molden file to a handle: every consumer (the loader, the AIM-H5 import, the JSON container) reads this text. */
AIM_INTERNAL int aim_molden_buffer_looks_like(const char *buf, size_t len);
/* 1 when the file at path is to be read as Molden: its name ends .molden or .molden.input, or the text begins [Molden Format]. */
AIM_INTERNAL int aim_molden_wants_path(const char *path, const char *buf, size_t len);
/* The bytes of the file, as they are on disk (aim_wfx_read_raw_file_buf converts a Molden file to its WFX text). */
AIM_INTERNAL char *aim_wfx_read_plain_file_buf(const char *path, size_t *len_out, int32_t *status_out);
AIM_INTERNAL char *aim_molden_buffer_to_wfx(
    const char *buf, size_t len, const aim_molden_options *options, size_t *len_out, aim_import_record *rec_out,
    int32_t *status_out);
/* The WFX record <AIM Import Record>: aim_import_record_format writes the tag (opening line to closing line, newline-ended) into
 * out and returns its length, or -1 when cap is too small; aim_wfx_parse_import_record reads the one in the WFX text buf
 * (AIM_OK with present 0 when there is none, AIM_ERR_PARSE and a detail for a record that cannot be read). */
AIM_INTERNAL int aim_import_record_format(const aim_import_record *rec, char *out, size_t cap);
AIM_INTERNAL int32_t aim_wfx_parse_import_record(const char *buf, aim_import_record *out);
/* The combination of the shell of angular momentum l into the lexicographic Cartesian monomials (lx from l down to 0, then ly from
 * l - lx down to 0): out[component * n_cart + monomial], component in the order of the basis (m = -l..l for a spherical shell,
 * the monomials themselves for a Cartesian one). It is what aim_wfn_create_gto expands a normalized primitive with: the primitive
 * N(alpha, l) c x^lx y^ly z^lz exp(-alpha r^2) with N = (2 alpha / pi)^(3/4) ((4 alpha)^l / (2l-1)!!)^(1/2). Returns the number of
 * components (2l + 1 or (l + 1)(l + 2)/2), or a negative status; cap is the number of doubles out can hold. */
AIM_INTERNAL int32_t aim_wfn_shell_expansion(int32_t l, int32_t cart, double *out, size_t cap);
AIM_INTERNAL double aim_wfx_strtod_fortran(const char *s, char **endptr);
/* Why the block open ("<name>") could not be read as n values (a value that is not a decimal number, too few, text where
 * the block should end), into aim_last_error_detail; p starts the values, end ends the block's text (NULL: the string's end). */
AIM_INTERNAL void aim_wfx_block_fail_detail(const char *open, const char *p, const char *end, size_t n, int is_real);
AIM_INTERNAL aim_wfn *aim_wfx_load_wfn_buffer_internal(
    const char *buf,
    size_t len,
    int32_t *status_out);

/* aim_mc.c: read-only views of a multicomponent state for the basin-energy module (aim_mc_bie.c) and the comparators. The arrays
 * belong to the state and live as long as it does. A species supplied by callbacks has no primitives (is_callback, n_prims 0). */
/* The registry id whose status a state has, from the picture of its electrons and the frame it declares (static string) */
const char *aim_mc_registry_id(int32_t electron_field, const char *coordinate_frame);

typedef struct aim_mc_species_view {
    const char   *symbol;
    double        mass_me, charge, spin, n_particles;
    int32_t       statistics, is_callback, n_prims, n_orb;
    const double *center_xyz;   /* [3 * n_prims] */
    const int32_t *prim_lxyz;   /* [3 * n_prims] */
    const double *prim_exp;     /* [n_prims] */
    const double *gamma_prim;   /* [n_prims * n_prims] symmetric 1-RDM in the primitive basis */
    const double *mo_occ;       /* [n_orb] natural-orbital occupations, NULL when the species has only a primitive 1-RDM */
    const double *mo_C;         /* [n_orb * n_prims] natural-orbital coefficients on the primitives */
    int32_t       has_ea_2rdm;  /* the electron-species pair tensor is attached */
} aim_mc_species_view;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_species_view(const aim_mc_state *mc, int32_t quantum_species_idx, aim_mc_species_view *out);
/* The electronic wavefunction of the state (owned or borrowed), NULL for a state with an electron callback source or none */
AIM_INTERNAL AIM_MAYBE_UNUSED const aim_wfn *aim_mc_state_electron_wfn(const aim_mc_state *mc);
AIM_INTERNAL AIM_MAYBE_UNUSED double aim_mc_state_electron_count(const aim_mc_state *mc);
/* aim_mc_bie.c: the classical point charges of the state's energy (the nuclei no quantum species replaces); malloc'ed arrays */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_bie_classical_charges(const aim_mc_state *mc, int32_t *n_out, double **z_out, double **xyz_out);
/* The four-component electrons of the state (borrowed or owned), NULL when the electron slot is not a four-component density */
AIM_INTERNAL AIM_MAYBE_UNUSED const aim_wfx_4c_density *aim_mc_state_electron_4c(const aim_mc_state *mc);
/* The electron slot as a four-component density that the state owns (a density made in process, aim_fci_4c_density.c): attached as
 * aim_mc_state_attach_electrons_4c attaches it, and destroyed with the state. On failure nothing is attached and the caller keeps it. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_attach_electrons_4c_owned(aim_mc_state *mc, aim_wfx_4c_density *density);
/* Every quantum species of the state is a positive-energy Dirac particle (the Dirac-Coulomb-Gaunt route of aim_run_fci): its entry holds
 * the scalar J^0 = psi^dagger psi marginal, not the spinors, so that its kinetic energy, its pair cumulants with the other species and
 * the Gaunt channel are not those of a Schroedinger particle. The basin interaction energies refuse such a state by name. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_declare_dirac_species(aim_mc_state *mc);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_species_dirac(const aim_mc_state *mc);
/* The Dirac particles of the state: the natural spinors of each component (0 the electrons, k >= 1 the species k - 1) on its raw primitives,
 * [primitive][component][spinor] with the components (large alpha, large beta, small alpha, small beta); a species also hands over its
 * four-component density (the state owns it: the Dirac kinetic energy density and the small-component density of the species come from it).
 * The pair 2-RDM of two components x < y in their natural spinors, Gamma[(a b),(c d)] = sum_rest C_{a b rest} C^*_{c d rest} with a, c the
 * spinors of x and b, d those of y, stored [nx][ny][nx][ny] complex; and the references of the producing route: the expectation values
 * of its kinetic operators and of the Coulomb and the remaining pair operators, hartree. */
typedef struct aim_mc_dirac_input {
    int32_t n_raw, n_nat;
    const aim_prim_term *terms;  /* [n_raw] */
    const double *occ;           /* [n_nat] */
    const double *re, *im;       /* [n_raw][4][n_nat] */
} aim_mc_dirac_input;
typedef struct aim_mc_dirac_view {
    int32_t n_raw, n_nat;
    const aim_prim_term *terms;
    const double *occ, *re, *im;
} aim_mc_dirac_view;
typedef struct aim_mc_dirac_refs {
    int32_t n_comp;                                               /* the electrons and the species */
    double  kinetic[AIM_MC_MAX_SPECIES];                          /* <c alpha.p + (beta - 1) m c^2> of each component */
    double  coulomb[AIM_MC_MAX_SPECIES][AIM_MC_MAX_SPECIES];      /* <q_x q_y / r_xy> of the pair x < y */
    double  other[AIM_MC_MAX_SPECIES][AIM_MC_MAX_SPECIES];        /* the rest of the pair operator, x < y: the Gaunt term (and the contact term of a finite charge radius) */
    int32_t unlocated;                                            /* terms of the pair operator that the rows do not locate: bit 1 the contact term of a finite
                                                                     nuclear charge radius, bit 2 the Breit retardation; the state is refused by name when set */
    double  total;                                                /* the eigenvalue of the state */
} aim_mc_dirac_refs;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_set_dirac_spinors(aim_mc_state *mc, int32_t comp, const aim_mc_dirac_input *in,
                                                                      aim_wfx_4c_density *species_density);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_set_dirac_pair(aim_mc_state *mc, int32_t x, int32_t y, int32_t nx, int32_t ny,
                                                                   const double *g_re, const double *g_im);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_set_dirac_refs(aim_mc_state *mc, const aim_mc_dirac_refs *refs);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_dirac_view(const aim_mc_state *mc, int32_t comp, aim_mc_dirac_view *out);
AIM_INTERNAL AIM_MAYBE_UNUSED const double *aim_mc_state_dirac_pair_view(const aim_mc_state *mc, int32_t x, int32_t y, int32_t *nx_out,
                                                                          int32_t *ny_out, const double **im_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_dirac_refs(const aim_mc_state *mc, aim_mc_dirac_refs *out);
AIM_INTERNAL AIM_MAYBE_UNUSED const aim_wfx_4c_density *aim_mc_state_dirac_d4(const aim_mc_state *mc, int32_t comp);
/* The natural spinors of the one-matrix of a particle of an in-process relativistic NEO-FCI state (aim_fci_4c_density.c). The
 * positive-energy spinors u_j of the particle are given by their complex coefficients on the raw Cartesian primitives,
 * [primitive][component][spinor] with the components (large alpha, large beta, small alpha, small beta); g_ij = <a_j^+ a_i> is the
 * one-matrix over them (trace = the number of particles, 1 for a distinguishable particle). g = V diag(n) V^+; the natural spinors
 * chi_a = sum_j V[j][a] u_j with n_a > 0, in decreasing order of n_a, carry the density rho = sum_a n_a chi_a^+ chi_a. */
typedef struct aim_fci_natural_spinors {
    int32_t n_raw, n_spinors, n_nat;
    double *occ;          /* [n_nat] */
    double *v_re, *v_im;  /* [n_spinors][n_nat] */
    double *re, *im;      /* [n_raw][4][n_nat]: the natural spinors on the raw primitives */
} aim_fci_natural_spinors;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_fci_natural_spinors_build(int32_t n_raw, int32_t n_spinors, const double *re, const double *im,
                                                                      const double *g_re, const double *g_im, double particle_count,
                                                                      aim_fci_natural_spinors *out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_fci_natural_spinors_free(aim_fci_natural_spinors *n);
/* The natural spinors of a particle as a four-component density: the text of an extended WFX state (kind CI_UNRELAXED, the label of the
 * route, every double with 17 significant digits) read by the loader of the files, so that the density of an in-process state is the
 * density its file would load as. Every primitive sits on one of the atoms. mass_me is the mass of the Dirac particle in electron masses
 * (the Dirac kinetic energy density of the density carries it). AIM_ERR_UNSUPPORTED: the small components are zero everywhere (the large
 * component is the whole density; the nonrelativistic limit). */
typedef struct aim_fci_4c_density_input {
    int32_t n_atoms;
    const double *atomic_Z;      /* [n_atoms] */
    const double *atom_xyz;      /* [3 n_atoms] */
    int32_t n_raw;
    const aim_prim_term *terms;  /* [n_raw] centre, angular exponents, exponent */
    const aim_fci_natural_spinors *nat;
    double c_light;
    double mass_me;
    double particle_count;       /* an integer; the occupations of the natural spinors add up to it */
    const char *hamiltonian;     /* the label of the state, first token "4C-" */
} aim_fci_4c_density_input;
AIM_INTERNAL AIM_MAYBE_UNUSED aim_wfx_4c_density *aim_fci_4c_density_create(const aim_fci_4c_density_input *in, int32_t *status_out);
/* The electron-species tensor Gamma[i_e, a_s, j_e, b_s] of the quantum species, with its orbital counts; NULL when none is attached */
AIM_INTERNAL AIM_MAYBE_UNUSED const double *aim_mc_state_ea_tensor(const aim_mc_state *mc, int32_t quantum_species_idx,
                                                                   int32_t *n_e_orb_out, int32_t *n_sp_orb_out);
/* The species-species tensor Gamma[a1, b1, a2, b2] of the pair a < b with its orbital counts; NULL when none is attached */
AIM_INTERNAL AIM_MAYBE_UNUSED const double *aim_mc_state_ss_tensor(const aim_mc_state *mc, int32_t a, int32_t b,
                                                                   int32_t *n_a_orb_out, int32_t *n_b_orb_out);
/* A Hartree product of the distinguishable components is declared for the pair sectors that carry no tensor (the NEO-HF models) */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_product_declared(const aim_mc_state *mc);
/* 1 and *q_out when the file declares a net charge, else 0 */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_declared_net_charge(const aim_mc_state *mc, double *q_out);
/* Scratch size (doubles) of aim_mc_state_eval_all, and the evaluation of every species at a point with a caller's scratch */
AIM_INTERNAL AIM_MAYBE_UNUSED size_t aim_mc_state_scratch_doubles(const aim_mc_state *mc);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_eval_all(const aim_mc_state *mc, const double xyz[3], int32_t deriv_order,
                                                            double *scratch, double *gamma_out, double grad_out[3],
                                                            double hess_out[9], double *rho_sp_out, double *G_sp_out,
                                                            double *K_sp_out);
/* The orbital 1-RDM (n x n, row-major, n = natural orbitals) of the electrons (component -1) or of quantum species `component`
 * in the orbitals that the pair tensors use; the caller frees *D_out */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mc_state_orbital_rdm(const aim_mc_state *mc, int32_t component, double **D_out,
                                                               int32_t *n_orb_out);
/* The overlap of a Cartesian Gaussian primitive basis and the orbital 1-RDM C S P S C^T of orthonormal orbitals (aim_mc.c) */
AIM_INTERNAL int32_t aim_mc_gto_overlap_matrix(int32_t n_prims, const double *center_xyz, const int32_t *prim_lxyz,
                                               const double *prim_exp, double *overlap_out);
AIM_INTERNAL int32_t aim_mc_build_orbital_rdm(int32_t n_ao, int32_t n_orb, const double *C, const double *P, const double *S,
                                              double *rdm_out);
AIM_INTERNAL int32_t aim_unfold_raw_primitives_ex(
    const aim_wfn *wfn,
    int32_t **ctr_out,
    int32_t **typ_out,
    int32_t **lxyz_out,
    double **exp_out,
    double **mo_prim_out,
    double **mo_prim_im_out);
#if defined(AIM_HAVE_HDF5) || defined(__wasm__)
AIM_INTERNAL size_t aim_wfx_strip_result_sections(char *buf, size_t len);
#endif
#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_wfx_unfold_raw_primitives_internal(
    const aim_wfn *wfn,
    int32_t **ctr_out,
    int32_t **typ_out,
    int32_t **lxyz_out,
    double **exp_out,
    double **mo_prim_re_out,
    double **mo_prim_im_out);
#endif
AIM_INTERNAL int aim_h5_buf_has_magic(const char *buf, size_t len);
AIM_INTERNAL int aim_h5_file_has_magic(const char *path);
AIM_INTERNAL int32_t aim_h5_validate_exact_state_path(const char *path);
AIM_INTERNAL char *aim_h5_read_as_wfx_buf(const char *h5_path, size_t *len_out, int32_t *status_out);
AIM_INTERNAL int32_t aim_h5_read_completed_scene_topology(
    const char *h5_spec, aim_cp **cps_out, int32_t *n_cps_out,
    int32_t *saved_out, int32_t *eval_mode_out, int32_t *pauli_2c_out);
/* The nuclei of a project (/geometry): atomic numbers and coordinates in bohr, newly allocated; *n_out is their count.
 * AIM_ERR_UNSUPPORTED without HDF5 or without a geometry group. */
AIM_INTERNAL int32_t aim_h5_read_project_nuclei(
    const char *h5_path, int32_t *n_out, double **atomic_numbers_out, double **xyz_out);

/* Cross-module helpers exposed from modular AIM core splits */
AIM_INTERNAL void aim_eval_maxwell_point(
    const aim_wfn *wfn,
    const double *pt,
    int32_t punctured_atom_A,
    double *mode_scratch,
    double *phi_tot_p,
    double *E_tot_p,
    double *phi_e_p,
    double *E_e_p,
    double *u_bie_p);
AIM_INTERNAL int32_t aim_eval_maxwell_bie_energy_point(
    const aim_wfn *wfn,
    const double pt[3],
    int32_t punctured_atom_A,
    double *mode_scratch,
    double *u_bie_out);
/* Exact pointwise vector in the scalar Green identity for the regional P2 potential. Its geometric IAS-plus-outer-cap
 * integral divided by 8 pi is the signed surface contribution; the analytic point-charge puncture limit is represented
 * once in the source term. mode_scratch has 4 * (1 + n_xc_modes) doubles. External point-charge mutual repulsion is
 * excluded, matching aim_eval_maxwell_point and CONVENTIONS.md §3. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eval_maxwell_green_flux_point(
    const aim_wfn *wfn,
    const double pt[3],
    double *mode_scratch,
    double flux_out[3]);
/* Private, geometry-independent scalar exterior enclosure for the source table already stored on a scalar wfn.
 * full_sphere_cap_leading is the analytic monopole term C/(2R). The exact-arithmetic bounds cover the corresponding
 * cap, exterior volume and source quantities without sampled geometry. Floating results are conservative numerical
 * estimates, pending interval certification and separate IAS ownership, inner integration and fit provenance checks. */
typedef struct aim_scalar_tail_enclosure {
    double radius;
    double monopole;
    double monopole_error_bound;
    double dipole[3];
    double dipole_error_bound[3];
    double full_sphere_cap_leading;
    double full_sphere_cap_remainder_bound;
    double cap_abs_bound;
    double outer_field_volume_abs_bound;
    double outer_source_abs_bound;
    double outer_green_flux_abs_bound;
} aim_scalar_tail_enclosure;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_scalar_tail_enclose(
    const aim_wfn *wfn,
    const double origin[3],
    double radius,
    aim_scalar_tail_enclosure *out);
/* For signed A = V_ne,electron and B = sum_C Z_C phi_e(R_C) conventions, return the confirmed half-difference
 * (A - B)/2 used to connect the electron-owned and symmetric ownership terms. */
AIM_INTERNAL AIM_MAYBE_UNUSED double aim_bie_signed_ownership_delta(
    double signed_vne_electron, double signed_vne_nuclear);
AIM_INTERNAL aim_wfn *aim_wfn_scf_shells_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_sh,
    const int32_t *sh_a,
    const int32_t *sh_l,
    const int32_t *sh_n,
    const double *exps,
    const double *cfs,
    int32_t is_cartesian,
    int32_t coeffs_are_norm,
    int32_t net_charge,
    int32_t multiplicity,
    const double electric_field_xyz[3],
    double *scf_energy_out);
/* The compact built-in basis of aim_wfn_from_geometry_field with an SCF target (AIM_SCF_TARGET_FULL_GROUP asks for the stationary
 * determinant that keeps the certified group, the cylindrical state of a linear molecule, which can be a saddle). */
AIM_INTERNAL aim_wfn *aim_wfn_from_geometry_target_field(
    aim_ctx *ctx, int32_t n_atoms, const double *atomic_Z, const double *atom_xyz, int32_t net_charge, int32_t multiplicity,
    aim_scf_state_target target, const double electric_field_xyz[3], double *scf_energy_out);

AIM_INTERNAL aim_wfn *aim_wfn_scf_shells_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_sh,
    const int32_t *sh_a,
    const int32_t *sh_l,
    const int32_t *sh_n,
    const double *exps,
    const double *cfs,
    int32_t is_cartesian,
    int32_t coeffs_are_norm,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const double electric_field_xyz[3],
    double *scf_energy_out);
/* An internal target of the native SCF that the public entry points refuse (their targets are AIM_SCF_TARGET_LOWEST and
 * AIM_SCF_TARGET_FULL_GROUP): the average-of-configuration reference of a closed-shell count whose cutoff ends inside a shell of
 * the group (aim_wfx_write.c, the open degenerate shell of the full-group target). The electrons of that shell are shared equally
 * by its members, the density has the whole group of the integrals, and the wavefunction returned holds the canonical orbitals of
 * the Fock operator of that density in ascending energy with their occupations (2 below the shell, 2 times the pairs per member in
 * it, 0 above): a seed whose orbital spaces are closed under the group for GASSCF with the shell active, not a determinant. */
#define AIM_SCF_TARGET_AVERAGE_INTERNAL 2
AIM_INTERNAL aim_wfn *aim_wfn_from_geometry_shells_target_impl(
    aim_ctx *ctx, int32_t n_atoms, const double *atomic_Z, const double *atom_xyz, int32_t net_charge, int32_t multiplicity,
    int32_t target, const aim_wfn_basis_shells *basis, const double electric_field_xyz[3], double *scf_energy_out);
AIM_INTERNAL AIM_MAYBE_UNUSED aim_wfn *aim_wfn_from_geometry_basis_average(
    aim_ctx *ctx, int32_t n_atoms, const double *Z, const double *xyz, int32_t net_charge, const char *basis_name,
    double *scf_energy_out);
AIM_INTERNAL void aim_gasscf_state_destroy(aim_gasscf_state *st);
AIM_INTERNAL int32_t aim_gasscf_ci_ground_full(const aim_gasscf_state *st, double *c0_out, double *e_out, double *s2_out);
AIM_INTERNAL int32_t aim_gasscf_ci_probe(
    int32_t n_act, int32_t n_a, int32_t n_b, const int32_t *label, int32_t n_irrep, const double *h, const double *eri, int32_t *info,
    double *e_blk, double *e_full, double *c_blk, double *c_full);
/* ---- The point group in aim's own GASSCF (src/aim_gasscf_sym.c) ----
 * One object per run: the group of the integrals (the nuclear frame, the basis, S and the core Hamiltonian, as in the
 * native SCF), the verified reduced Fock passes and their counts. A run with sym.mode report or off, or in C1, builds
 * every pass as aim_ints_jk does. */
typedef struct aim_gas_sym aim_gas_sym;
enum { AIM_GAS_PASS_FOCK = 0, AIM_GAS_PASS_PAIR = 1 };
AIM_INTERNAL aim_gas_sym *aim_gas_sym_create(
    aim_ctx *ctx, const aim_wfn *rw, const aim_ints *ints, const double *S, const double *h_ao);
AIM_INTERNAL void aim_gas_sym_destroy(aim_gas_sym *gs);
AIM_INTERNAL const aim_gasscf_sym_report *aim_gas_sym_report_get(const aim_gas_sym *gs);
AIM_INTERNAL int32_t aim_gas_sym_is_exact_axial(const aim_gas_sym *gs);
AIM_INTERNAL int32_t aim_gas_sym_rep_create(const aim_gas_sym *gs, aim_sym_rep **rep_out);
AIM_INTERNAL int32_t aim_gas_sym_active_rep_actions(
    const aim_gas_sym *gs, int32_t n_active, int32_t nao, const double *S_ao,
    const double *C_active, double **U_all_ops_out, int32_t *n_ops_out);
/* Certified finite action of a subgroup of the geometry/integral parent on the represented frame. The parent may be
 * continuous axial, but the returned identity is always a finite sampled subgroup. Per-space right-polar Q matrices are
 * used consistently for active CI and full-frame orbital projections; reported electron-number-scaled bounds enclose
 * their displacement from the AO-induced actions and their group-law defects. The active h/ERI covariance check is
 * performed by the ensemble caller. Determinant/GAS and spin closure remain the responsibility of exact CI/spin plans.
 * The object owns rep and all arrays. View pointers are borrowed until destroy. An uncertifiable action returns an error. */
typedef struct aim_gas_sym_stabilizer aim_gas_sym_stabilizer;
typedef struct aim_gas_sym_stabilizer_view {
    const aim_sym_rep *rep;
    const double *U_all_ops;               /* [n_ops][n_active][n_active], operation-major */
    const double *U_frame_all_ops;         /* [n_ops][n_mo][n_mo], block-polar frame action */
    const int32_t *parent_operation_index; /* [n_ops], actual parent geometry operation indices */
    const int32_t *sym_operation_index;    /* [n_ops], exact aim_ints_sym operation indices */
    const int32_t *multiplication_table;   /* [n_ops][n_ops], indices in this view */
    int32_t n_ops;                         /* selected operation count, identical to subgroup_order */
    int32_t n_parent_ops;                  /* finite operation table available from parent geometry */
    int32_t n_active;
    int32_t n_mo;
    int32_t subgroup_order;                 /* exact order of the returned finite stabilizer */
    int32_t parent_geometry_order;         /* -1 for exact continuous axial parent, else n_parent_ops */
    int32_t parent_geometry_is_continuous;
    const char *subgroup_label;            /* canonical finite geometric label, not an axial label */
    const char *subgroup_fingerprint;      /* exact finite parent-operation subset identity */
    const char *parent_geometry_group;     /* full geometry label, e.g. Dinfh */
    double metric_defect;                  /* max Gram residual and normalized symmetry defect of S */
    double max_cross_gas_leak;             /* max |U_pq| across distinct orbital-space tags in subgroup */
    double max_space_action_defect;        /* max S-norm AO residual and within-space U orthogonality residual */
    double max_representation_defect;      /* active U orthogonality and multiplication-table residual */
    double max_action_projection_defect;   /* Frobenius distance from AO-induced active U to block-polar Q */
    double max_induced_action_projection_bound; /* N_active-electron bound on determinant-action displacement */
    double max_induced_group_law_bound;    /* N_active-electron bound on Q_g Q_h - Q_gh */
    double max_frame_action_projection_defect; /* Frobenius distance from full-MO action to block-polar Q */
    double max_induced_frame_action_projection_bound; /* N-electron bound on full-frame action displacement */
    double max_induced_frame_group_law_bound; /* N-electron bound on full-frame Q_g Q_h - Q_gh */
    double action_tolerance;               /* state tolerance used for action, group-law, and covariance certificates */
    double integral_defect;                /* parent one-electron S/H invariance residual */
} aim_gas_sym_stabilizer_view;
AIM_INTERNAL int32_t aim_gas_ensemble_effective_action_check(
    const aim_gas_sym_stabilizer_view *view, int32_t n_active,
    const double *h_active, const double *eri_active,
    double *h_defect_out, double *eri_defect_out);
AIM_INTERNAL int32_t aim_gas_sym_stabilizer_create(
    const aim_gas_sym *gs, const double *S, int32_t n_mo, int32_t n_inact, int32_t n_act,
    int32_t n_active_electrons, const int32_t *orb_space, const double *C_mo,
    aim_gas_sym_stabilizer **out);
AIM_INTERNAL int32_t aim_gas_sym_stabilizer_view_get(
    const aim_gas_sym_stabilizer *st, aim_gas_sym_stabilizer_view *view_out);
AIM_INTERNAL void aim_gas_sym_stabilizer_destroy(aim_gas_sym_stabilizer *st);
AIM_INTERNAL int32_t aim_gas_sym_stabilizer_subset_label(
    const aim_gas_sym *gs, const aim_gas_sym_stabilizer_view *view,
    const int32_t *group_index, int32_t n_group, char *label_out, size_t label_capacity);
AIM_INTERNAL int32_t aim_gas_sym_stabilizer_frame_action_check(
    const aim_gas_sym *gs, const aim_gas_sym_stabilizer_view *view,
    const double *S_ao, int32_t n_mo, int32_t n_inactive, int32_t n_active, int32_t n_electrons,
    const int32_t *orb_space, const double *C_mo,
    const int32_t *group_index, int32_t n_group, double *defect_out);
typedef struct aim_gas_sym_orbital_projector aim_gas_sym_orbital_projector;
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_sym_orbital_projector_create(
    const aim_gas_sym *gs, const double *S, int32_t n_mo, int32_t n_inactive, int32_t n_active,
    const int32_t *orb_space, const double *C_mo, const int32_t *sym_operation_index,
    int32_t n_ops, aim_gas_sym_orbital_projector **projector_out, double *defect_out);
AIM_INTERNAL int32_t aim_gas_sym_stabilizer_orbital_projector_create(
    const aim_gas_sym_stabilizer_view *view, const int32_t *group_index, int32_t n_group,
    aim_gas_sym_orbital_projector **projector_out, double *defect_out);
AIM_INTERNAL int32_t aim_gas_sym_orbital_projector_apply(
    const aim_gas_sym_orbital_projector *projector, double *K_mo);
AIM_INTERNAL void aim_gas_sym_orbital_projector_destroy(aim_gas_sym_orbital_projector *projector);
/* The orbitals C [m * nao] of the orbital spaces orb_space[m] (-1 inactive, 0.. each GAS space, then the secondary orbitals)
 * adapted to the irreps of the largest Abelian subgroup of D2h under which the spaces are closed, and labelled; C is replaced by
 * the adapted orbitals (restored if the adaptation does not verify). The labels make the active integrals (tu|vw) vanish
 * unless the product of the four irreps is the totally symmetric one (aim_gas_sym_mask_eri, _mask_h set them to zero and
 * return what an explicit evaluation gave for them), and the pair densities of the active orbitals transform as the product
 * of their irreps (aim_gas_sym_pair_j). */
AIM_INTERNAL int32_t aim_gas_sym_adapt(
    aim_gas_sym *gs, const double *S, int32_t m, int32_t n_inact, int32_t n_act, const int32_t *orb_space, double *C);
AIM_INTERNAL int32_t aim_gas_sym_clean_rows(aim_gas_sym *gs, const double *S, int32_t m, double *C);
/* AO densities projected onto their part that is invariant under the subgroup of the group of the integrals that they are invariant
 * under to the state tolerance; the order of that subgroup and the largest relative change are returned. */
AIM_INTERNAL int32_t aim_gas_sym_symmetrize_densities(
    const aim_gas_sym *gs, int32_t n_dm, double *D, int32_t *n_ops_out, double *change_out);
/* The operations of the group of the integrals under which the spaces of a partition are closed to the state tolerance, and the
 * largest leak between spaces among the others, measured as _adapt measures them but without adapting anything. */
AIM_INTERNAL int32_t aim_gas_sym_partition_closure(
    const aim_gas_sym *gs, const double *S, int32_t m, int32_t n_inact, int32_t n_act, const int32_t *orb_space,
    const double *C, int32_t *n_ops_out, int32_t *n_closed_out, double *dropped_leak_out);
AIM_INTERNAL int32_t aim_gas_sym_label(const aim_gas_sym *gs, int32_t p);
AIM_INTERNAL int32_t aim_gas_sym_n_irrep(const aim_gas_sym *gs);
AIM_INTERNAL double  aim_gas_sym_mask_eri(aim_gas_sym *gs, int32_t n_act, double *eri);
AIM_INTERNAL double  aim_gas_sym_mask_h(aim_gas_sym *gs, int32_t n_act, double *h);
#define AIM_GAS_SYM_DERIV_DENSITY_TOL 1e-12
AIM_INTERNAL int32_t aim_gas_sym_pair_j_tol(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t n_act, const double *C_act, int32_t n_ap, const double *M_ap,
    double density_tol, double *J_ap);
AIM_INTERNAL int32_t aim_gas_sym_pair_j(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t n_act, const double *C_act, int32_t n_ap, const double *M_ap,
    double *J_ap);
AIM_INTERNAL void aim_gas_sym_final_check(aim_gas_sym *gs, const double *S, int32_t m, const double *C);
/* The orbital rotations that keep the symmetry of the orbitals are the ones that commute with U(g) for every operation g under which
 * the spaces are closed: K -> (1/|G|) sum_g U(g) K U(g)^t. With the Abelian subgroup alone (the labels) a group such as D3h or Td is
 * kept only as C2v or D2. _prepare computes U(g) for the orbitals C and checks that the spaces are closed and that the active density
 * gamma1 commutes with them (the state has the symmetry); it returns the number of operations, the identity included (0: nothing
 * to project on, the labels keep the whole group; -1: the invariants do not hold) and the largest defect of the checks. _apply
 * projects the antisymmetric matrix K [m*m] in place. */
AIM_INTERNAL int32_t aim_gas_sym_proj_prepare(
    aim_gas_sym *gs, const double *S, int32_t m, int32_t n_inact, int32_t n_act, const int32_t *orb_space, const double *C,
    const double *gamma1_act, double *defect_out);
AIM_INTERNAL int32_t aim_gas_sym_proj_apply(const aim_gas_sym *gs, double *K);
/* the tolerance of the run for the symmetry of the state (ten times the convergence of the seed, at least 1e-8) */
AIM_INTERNAL double aim_gas_sym_state_tol(const aim_gas_sym *gs);
/* the report's constrained flag and words, from its mode, group, labels and projection: a symmetry-adapted GASSCF is a constrained
 * optimization, and the words say which group it was constrained to */
AIM_INTERNAL void aim_gas_sym_constraint_text(aim_gasscf_sym_report *rep, int32_t iterations);
/* aim_ints_jk at tau = 0 (J or K may be NULL), with the group of the densities when they are invariant */
AIM_INTERNAL int32_t aim_gas_sym_jk_tol(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t pass, int32_t n_dm, const double *D,
    double density_tol, double *J, double *K);
AIM_INTERNAL int32_t aim_gas_sym_jk(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t pass, int32_t n_dm, const double *D, double *J,
    double *K);
AIM_INTERNAL int32_t aim_gasscf_ci_apply_1e(
    const aim_gasscf_state *st,
    const double *M_act,
    int spin_diff,
    double *out_det);
AIM_INTERNAL int32_t aim_gasscf_ci_solve_linear(
    const aim_gasscf_state *st,
    int apply_spin_shift,
    int32_t n_rhs,
    const double *rhs_det,
    double *sol_det);
/* KR building blocks use split-complex, row-major complex matrices with
 * explicit spinor/determinant/root time-reversal partner and phase maps.
 * The convenience tangent projector also accepts adjacent pair order
 * (u_0,T u_0,u_1,T u_1,...). Rank-1 RDM entries are <a^+_p a_q>; rank-2 entries are
 * <a^+_p a^+_r a_s a_q> in the canonical create-then-annihilate ordering.
 * The two-electron tensor is antisymmetrized in both pairs,
 * g[p,r,q,s] = <p r|q s> - <p s|q r>, and its energy and all orbital
 * derivatives use H2 = (1/4) sum(g[p,r,q,s] Gamma2[p,r,q,s]). The spinor
 * determinant basis uses one uint64_t occupation mask per determinant (at
 * most 64 spinors); CI vectors are row-major [basis,root]. The legacy root
 * response requires a complete eigenbasis and caller-certified time-reversal
 * maps. The directional RDM Hessian holds both RDMs fixed; the joint Newton
 * kernel adds the nonstationary CI residual and mixed orbital/CI blocks, then
 * returns simultaneous updates for external retraction and actual-trial
 * acceptance. Exact S and multiplicity labels are valid only for a spin-free
 * Hamiltonian that commutes with S^2. With SOC, report spin character or
 * expectation values. */
AIM_INTERNAL int aim_kr_complex_arrays_finite(size_t count, const double *re, const double *im);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_project_tangent(
    int32_t n_kramers_pairs,
    const double *generator_re,
    const double *generator_im,
    double *tangent_re,
    double *tangent_im,
    double *discarded_frobenius_norm_out);
AIM_INTERNAL int32_t aim_gasscf_kr_project_tangent_map(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *generator_re,
    const double *generator_im,
    double *tangent_re,
    double *tangent_im,
    double *discarded_frobenius_norm_out);
AIM_INTERNAL int32_t aim_gasscf_kr_build_orbital_tangent_basis(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const int32_t *orbital_space_by_spinor,
    int32_t max_basis,
    double tolerance,
    double *basis_re_out,
    double *basis_im_out,
    int32_t *n_basis_out);
AIM_INTERNAL int32_t aim_gasscf_kr_operator_direction(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *tangent_re,
    const double *tangent_im,
    double tolerance,
    double *dh_re_out,
    double *dh_im_out,
    double *dg_re_out,
    double *dg_im_out);
AIM_INTERNAL int32_t aim_gasscf_kr_orbital_retract_transform(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *generator_re,
    const double *generator_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    double tolerance,
    double *unitary_re_out,
    double *unitary_im_out,
    double *rotated_h_re_out,
    double *rotated_h_im_out,
    double *rotated_g_re_out,
    double *rotated_g_im_out);
AIM_INTERNAL int32_t aim_gasscf_kr_average_rdms(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    int32_t n_states,
    const double *weights,
    const double *gamma1_re_by_state,
    const double *gamma1_im_by_state,
    const double *gamma2_re_by_state,
    const double *gamma2_im_by_state,
    double *gamma1_re_out,
    double *gamma1_im_out,
    double *gamma2_re_out,
    double *gamma2_im_out,
    double tolerance,
    double *time_reversal_defect_out);
AIM_INTERNAL int32_t aim_gasscf_kr_ci_transition_rdm1(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const double *bra_re,
    const double *bra_im,
    const double *ket_re,
    const double *ket_im,
    double *gamma_re_out,
    double *gamma_im_out);
AIM_INTERNAL int32_t aim_gasscf_kr_ci_transition_rdm2(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const double *bra_re,
    const double *bra_im,
    const double *ket_re,
    const double *ket_im,
    double *gamma2_re_out,
    double *gamma2_im_out);
AIM_INTERNAL int32_t aim_gasscf_kr_ci_build_hamiltonian(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    double tolerance,
    double *hamiltonian_re_out,
    double *hamiltonian_im_out);
/* Factored finite weighted CI delta. The reported absolute bound includes
 * arithmetic on represented H/C inputs and the full Gram-defect correction
 * to the nearby polar-orthonormal Stiefel frames. */
AIM_INTERNAL int32_t aim_gasscf_kr_ci_energy_change(
    int32_t dimension,
    int32_t n_states,
    const double *hamiltonian_base_re,
    const double *hamiltonian_base_im,
    const double *hamiltonian_trial_re,
    const double *hamiltonian_trial_im,
    const double *ci_base_re,
    const double *ci_base_im,
    const double *ci_trial_re,
    const double *ci_trial_im,
    const double *weights,
    double *delta_energy_out,
    double *roundoff_bound_out);
AIM_INTERNAL int32_t aim_gasscf_kr_ci_build_time_reverse_map(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    int32_t *det_time_reverse_partner_out,
    double *det_time_reverse_phase_re_out,
    double *det_time_reverse_phase_im_out);
/* Diagonalize the complete finite CI Hamiltonian once and return its
 * time-reversal-closed lowest root bundle. Optional outputs report each
 * returned root's Rayleigh energy and direct Hamiltonian residual, plus the
 * full-spectrum gap immediately above the requested bundle when a complement
 * exists. */
AIM_INTERNAL int32_t aim_gasscf_kr_ci_lowest_bundle(
    int32_t dimension,
    int32_t n_states,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    double tolerance,
    double degeneracy_tolerance,
    const double *weights,
    double *ci_re_out,
    double *ci_im_out,
    int32_t *root_time_reverse_partner_out,
    double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out,
    double *root_energy_out,
    double *root_residual_norm_out,
    double *cutoff_gap_out);
AIM_INTERNAL int32_t aim_gasscf_kr_ci_bundle_gauge_check(
    int32_t dimension,
    int32_t n_states,
    const double *weights,
    const double *reference_ci_re,
    const double *reference_ci_im,
    const double *candidate_ci_re,
    const double *candidate_ci_im,
    double tolerance,
    double *weighted_projector_defect_out,
    double *cross_weight_overlap_norm_out);
AIM_INTERNAL int32_t aim_gasscf_kr_gas_enumerate(
    int32_t n_kramers_pairs,
    int32_t n_electrons_total,
    int32_t n_gas,
    const int32_t *pair_first_spinor,
    const int32_t *pair_second_spinor,
    const int32_t *pair_space,
    const int32_t *gas_norb,
    const int32_t *cum_min,
    const int32_t *cum_max,
    int32_t max_determinants,
    uint64_t **determinants_out,
    int32_t *n_determinants_out);
/* A certified finite unitary group acting in the current positive-energy
 * spinor span. `product[a*n_elements+b]` is the exact finite multiplication
 * table; matrices are split-complex, row-major, and form its unitary
 * representation. */
typedef struct aim_gasscf_kr_group_action {
    int32_t n_elements;
    const int32_t *product;
    const double *matrix_re; /* [n_elements][n_spinors][n_spinors] */
    const double *matrix_im;
} aim_gasscf_kr_group_action;
/* Exact complex character projector onto one generated real double-group
 * isotypic/corepresentation block. It verifies the full determinant action
 * table, Hermitian/idempotent projector rank, and commutation with the supplied
 * antiunitary determinant T map before applying the projector. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_group_irrep_projector_apply(
    const aim_sym_rep *rep, int32_t irrep, int32_t n_determinants,
    const int32_t *product, const double *det_action_re, const double *det_action_im,
    int32_t time_reversal_square, const int32_t *det_partner,
    const double *det_phase_re, const double *det_phase_im, int32_t n_vectors,
    const double *input_re, const double *input_im, double *output_re, double *output_im,
    int32_t *projector_rank_out, double tolerance, double *defect_out);
/* Exact named T-compatible finite-group CI bundle selected inside one central
 * isotypic block. The returned root subspace is checked against its complete
 * generated corepresentation character and the supplied antiunitary map.
 * Root energy and residual arrays, and the optional cutoff gap, may be NULL
 * when the caller only needs the selected vectors and root time-reversal map. */
AIM_INTERNAL int32_t aim_gasscf_kr_ci_corepresentation_bundle(
    int32_t n_determinants, int32_t n_total_states, int32_t first_state, int32_t state_count,
    int64_t multiplet_ordinal, int32_t time_reversal_square,
    const aim_sym_rep *rep, int32_t irrep, const aim_gasscf_kr_group_action *group,
    const double *det_action_re, const double *det_action_im,
    const int32_t *det_partner, const double *det_phase_re, const double *det_phase_im,
    const double *hamiltonian_re, const double *hamiltonian_im,
    double tolerance, double degeneracy_tolerance,
    double *ci_re_out, double *ci_im_out, int32_t *root_partner_out,
    double *root_phase_re_out, double *root_phase_im_out,
    double *root_energy_out, double *root_residual_norm_out, double *cutoff_gap_out);
/* Shared exact finite-group tangent builders used by the stationary KR solve
 * and its analytic fixed-span response path. */
AIM_INTERNAL int32_t aim_kr_group_build_determinant_actions(
    int32_t n_spinors, int32_t n_determinants, const uint64_t *determinants,
    const aim_gasscf_kr_group_action *group, int32_t n_electrons, double tolerance,
    double **action_re_out, double **action_im_out);
AIM_INTERNAL int32_t aim_kr_group_ci_root_representations(
    int32_t dimension, int32_t n_states, int32_t n_elements,
    const double *determinant_action_re, const double *determinant_action_im,
    const double *ci_re, const double *ci_im, const double *weights, double tolerance,
    double *root_representation_re_out, double *root_representation_im_out);
AIM_INTERNAL int32_t aim_kr_group_project_orbital_basis(
    int32_t n_spinors, const aim_gasscf_kr_group_action *group, int32_t n_basis_in,
    const double *basis_re_in, const double *basis_im_in, int32_t max_basis,
    const int32_t *time_reverse_partner, const double *time_reverse_phase_re,
    const double *time_reverse_phase_im, double tolerance,
    double *basis_re_out, double *basis_im_out, int32_t *n_basis_out);
AIM_INTERNAL int32_t aim_kr_group_ci_tangent_basis(
    int32_t dimension, int32_t n_states, int32_t time_reversal_square,
    const int32_t *det_partner, const double *det_phase_re, const double *det_phase_im,
    const int32_t *root_partner, const double *root_phase_re, const double *root_phase_im,
    int32_t n_elements, const double *det_action_re, const double *det_action_im,
    const double *weights, const double *ci_re, const double *ci_im, int32_t max_tangents,
    double tolerance, double *tangent_re_out, double *tangent_im_out, int32_t *n_tangents_out);
/* Exact second-order state-averaged joint tangent step. orbital_h1 is
 * [n_orbital_coordinates][dimension][dimension], orbital_hessian_fixed is
 * the symmetric fixed-CI orbital Hessian in those projected coordinates,
 * ci is [dimension][n_states], and ci_tangent is
 * [n_ci_tangents][dimension][n_states]. H and every H' must be Hermitian
 * and time-reversal even under the supplied determinant map. The CI columns
 * and tangent basis must obey the supplied root/determinant time-reversal
 * maps; the basis must also be tangent to the complex Stiefel manifold.
 * The returned orbital coefficients and CI tangent are one simultaneous
 * regularized Newton proposal. The caller applies the orbital unitary and
 * polar Stiefel retractions, then accepts it only after the actual trial
 * Hamiltonian energy/residual trust check. No inner CI diagonalization is
 * performed by this routine. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_joint_newton_step(
    int32_t dimension,
    int32_t n_states,
    int32_t n_orbital_coordinates,
    int32_t n_ci_tangents,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *orbital_h1_re,
    const double *orbital_h1_im,
    const double *orbital_hessian_fixed,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    double degeneracy_tolerance,
    double tolerance,
    double trust_radius,
    double *orbital_step_out,
    double *ci_step_re_out,
    double *ci_step_im_out,
    double *gradient_norm_out,
    double *predicted_reduction_out,
    double *regularization_shift_out);
/* Exact coupled-perturbed solve in the same projected orbital/CI Hessian.
 * gradient_rhs is the analytical derivative of the stationarity gradient
 * with respect to an external parameter; the routine solves H x = -rhs
 * without trust clipping or finite differences and refuses singular tangent
 * modes. The tangent bases must already satisfy the requested symmetry. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_joint_response_step(
    int32_t dimension,
    int32_t n_states,
    int32_t n_orbital_coordinates,
    int32_t n_ci_tangents,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *orbital_h1_re,
    const double *orbital_h1_im,
    const double *orbital_hessian_fixed,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    const double *gradient_rhs,
    double degeneracy_tolerance,
    double tolerance,
    double *orbital_response_out,
    double *ci_response_re_out,
    double *ci_response_im_out,
    double *rhs_norm_out,
    double *linear_residual_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_ci_tangent_basis(
    int32_t dimension,
    int32_t n_states,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *ci_re,
    const double *ci_im,
    int32_t max_tangents,
    double tolerance,
    double *tangent_re_out,
    double *tangent_im_out,
    int32_t *n_tangents_out);
/* Analytic CP response for requested zero-weight eigenstates. The weighted
 * tangent solve supplies ci_bundle_response; this routine fills the omitted
 * zero-only external and zero/zero root directions by a projected shifted
 * Hermitian solve, with no CI diagonalization. It returns the linearized
 * per-root eigen-residual norm and refuses unresolved degenerate mixing. */
AIM_INTERNAL int32_t aim_gasscf_kr_ci_zero_weight_cp(
    int32_t dimension,
    int32_t n_states,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *perturbation_re,
    const double *perturbation_im,
    const double *ci_re,
    const double *ci_im,
    const double *ci_bundle_response_re,
    const double *ci_bundle_response_im,
    const double *weights,
    double degeneracy_tolerance,
    double tolerance,
    double *zero_response_re_out,
    double *zero_response_im_out,
    double *linearized_residual_max_out);
typedef struct aim_gasscf_kr_model_report {
    double linear_term; /* gradient dot weighted orbital/CI Newton proposal */
    double quadratic_term; /* one half proposal dot weighted Hessian times proposal */
    double roundoff_bound; /* arithmetic bound for this weighted tangent model */
} aim_gasscf_kr_model_report;
AIM_INTERNAL int32_t aim_gasscf_kr_model_scaled_prediction(
    double linear_term,
    double quadratic_term,
    double roundoff_bound,
    double alpha,
    double *prediction_out,
    double *roundoff_bound_out);
AIM_INTERNAL int32_t aim_gasscf_kr_joint_step_from_operator(
    int32_t n_spinors,
    int32_t n_determinants,
    int32_t n_states,
    int32_t n_orbital_coordinates,
    int32_t n_ci_tangents,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    const uint64_t *determinants,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *orbital_basis_re,
    const double *orbital_basis_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    double degeneracy_tolerance,
    double tolerance,
    double trust_radius,
    double *orbital_step_out,
    double *ci_step_re_out,
    double *ci_step_im_out,
    double *gradient_norm_out,
    double *predicted_reduction_out,
    double *regularization_shift_out,
    aim_gasscf_kr_model_report *model_report_out);
/* Analytical coupled response for an externally supplied T-even operator
 * derivative (d h/dlambda, d g/dlambda) in the same certified fixed span.
 * The operator derivative and all supplied tangents must preserve the full
 * supplied unitary group; perturbations in other spatial irreps and T-odd
 * directions are refused by this slice. The caller supplies a converged joint
 * stationary point (including its actual gradient/residual check) and the
 * complete projected orbital/CI tangent bases. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_joint_response_from_operator(
    int32_t n_spinors,
    int32_t n_determinants,
    int32_t n_states,
    int32_t n_orbital_coordinates,
    int32_t n_ci_tangents,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    const uint64_t *determinants,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *perturbation_h_re,
    const double *perturbation_h_im,
    const double *perturbation_g_re,
    const double *perturbation_g_im,
    const double *orbital_basis_re,
    const double *orbital_basis_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    const aim_gasscf_kr_group_action *group,
    double degeneracy_tolerance,
    double tolerance,
    double *orbital_response_out,
    double *ci_response_re_out,
    double *ci_response_im_out,
    double *rhs_norm_out,
    double *linear_residual_out);
typedef struct aim_gasscf_kr_operator_spec {
    int32_t n_electrons;
    int32_t n_gas;
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES];
    int32_t cum_min[AIM_GASSCF_MAX_SPACES];
    int32_t cum_max[AIM_GASSCF_MAX_SPACES];
    int32_t n_states;
    int32_t max_determinants; /* <= 128 in this dense, checked source slice */
    int32_t max_iterations;
    int32_t max_backtracks;
    double grad_tolerance;
    double residual_tolerance;
    double degeneracy_tolerance;
    double numerical_tolerance;
    double initial_trust_radius;
    /* Optional exact named corepresentation partition. When nonzero, the
     * roots are supplied as complete T-compatible bundles in contiguous
     * output slots. Identity and dimensions have already been resolved
     * against `corepresentation_rep`; the solver rechecks the projected
     * determinant action, corepresentation dimension and energy isolation. */
    int32_t n_corepresentations;
    const aim_sym_rep *corepresentation_rep;
    const int32_t *corepresentation_irrep;
    const int32_t *corepresentation_first_root;
    const int32_t *corepresentation_state_count;
    const int64_t *corepresentation_ordinal;
} aim_gasscf_kr_operator_spec;
typedef struct aim_gasscf_kr_operator_report {
    int32_t status;
    int32_t converged;
    int32_t iterations; /* accepted macro steps */
    int32_t rejected_trials;
    int32_t n_spinors;
    int32_t n_kramers_pairs;
    int32_t n_determinants;
    int32_t n_states;
    int32_t n_group_elements;
    int32_t n_orbital_coordinates;
    int32_t n_ci_tangents;
    int32_t operator_kind; /* 4c DC, DCG, or DCB; exact spin is not asserted */
    int32_t spin_label_valid; /* 0 for the relativistic operators accepted here */
    int32_t kinetic_balance;
    int32_t normalization_verified;
    double overlap_defect;
    double normalization_tolerance;
    double initial_weighted_energy_ha;
    double weighted_energy_ha;
    double energy_change_ha;
    double joint_gradient_norm;
    double ci_stiefel_residual_norm;
    double zero_weight_root_residual_norm;
    double time_reversal_defect;
    double accepted_trust_radius;
    double regularization_shift;
    double last_orbital_step_norm;
    double last_ci_step_norm;
    char detail[192];
} aim_gasscf_kr_operator_report;
/* Exact coupled KR-SA-GASSCF with the complete supplied finite spatial
 * double-group action. Incomplete state sectors or determinant-action work
 * beyond the bounded dense source slice are refused. */
AIM_INTERNAL int32_t aim_gasscf_kr_solve_operator_group(
    int32_t operator_kind,
    int32_t positive_energy_asserted,
    int32_t fixed_projector_rank,
    int32_t kinetic_balance,
    int32_t normalization_verified,
    double overlap_defect,
    double normalization_tolerance,
    double nuclear_repulsion_ha,
    int32_t n_spinors,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    int32_t n_kramers_pairs,
    const int32_t *pair_first_spinor,
    const int32_t *pair_second_spinor,
    const int32_t *pair_space,
    const aim_gasscf_kr_group_action *group,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const aim_gasscf_kr_operator_spec *spec,
    const double *weights,
    uint64_t *determinants_out,
    double *orbital_unitary_re_out,
    double *orbital_unitary_im_out,
    double *ci_re_out,
    double *ci_im_out,
    int32_t *root_time_reverse_partner_out,
    double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out,
    aim_gasscf_kr_operator_report *report_out);
/* Transactional coupled KR-SA-GASSCF over a certified, field-free, positive-energy
 * no-pair operator in one fixed span. `pair_space` is one entry per complete
 * Kramers pair: -1 means doubly occupied inactive, [0,n_gas) means GAS, and
 * n_gas means empty secondary. Output buffers are sized by max_determinants,
 * n_states, and n_spinors. On AIM_OK or accepted AIM_ERR_CONVERGE they receive
 * the final determinant masks, accumulated orbital unitary U, and row-major
 * [determinant,root] CI coefficients. h/g are transformed exactly by U at every
 * trial, preserving the fixed positive-energy projector. The entry requires
 * verified RKB kinetic balance, positive-energy/no-pair rank, and orbital
 * orthonormality; it rejects unsupported or time-reversal-breaking operators.
 * No inner CI diagonalization occurs after initial root construction. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_solve_operator(
    int32_t operator_kind,
    int32_t positive_energy_asserted,
    int32_t fixed_projector_rank,
    int32_t kinetic_balance,
    int32_t normalization_verified,
    double overlap_defect,
    double normalization_tolerance,
    double nuclear_repulsion_ha,
    int32_t n_spinors,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    int32_t n_kramers_pairs,
    const int32_t *pair_first_spinor,
    const int32_t *pair_second_spinor,
    const int32_t *pair_space,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const aim_gasscf_kr_operator_spec *spec,
    const double *weights,
    uint64_t *determinants_out,
    double *orbital_unitary_re_out,
    double *orbital_unitary_im_out,
    double *ci_re_out,
    double *ci_im_out,
    int32_t *root_time_reverse_partner_out,
    double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out,
    aim_gasscf_kr_operator_report *report_out);
AIM_INTERNAL int32_t aim_gasscf_kr_ci_stiefel_retract(
    int32_t dimension,
    int32_t n_states,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *ci_re,
    const double *ci_im,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    double step_scale,
    double tolerance,
    double *ci_trial_re_out,
    double *ci_trial_im_out);
AIM_INTERNAL int32_t aim_gasscf_kr_rdm_directional_hessian(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *gamma1_re,
    const double *gamma1_im,
    const double *gamma2_re,
    const double *gamma2_im,
    const double *tangent_re,
    const double *tangent_im,
    double tolerance,
    double *energy_out,
    double *first_derivative_out,
    double *second_derivative_out);
AIM_INTERNAL int32_t aim_gasscf_kr_rdm_mixed_hessian(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *gamma1_re,
    const double *gamma1_im,
    const double *gamma2_re,
    const double *gamma2_im,
    const double *tangent_a_re,
    const double *tangent_a_im,
    const double *tangent_b_re,
    const double *tangent_b_im,
    double tolerance,
    double *mixed_second_derivative_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_kr_ci_response(
    int32_t dimension,
    int32_t time_reversal_square,
    const double *eigenvalues,
    const double *eigenvectors_re,
    const double *eigenvectors_im,
    const double *perturbation_re,
    const double *perturbation_im,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    int32_t n_model_states,
    const int32_t *model_roots,
    const double *model_weights,
    double degeneracy_tolerance,
    double *energy_derivative_by_state_out,
    double *ensemble_energy_derivative_out,
    double *response_vectors_re_out,
    double *response_vectors_im_out,
    double *response_residual_max_out);
AIM_INTERNAL void aim_gasscf_build_1rdm_transition(
    const aim_gasscf_state *st,
    const double *vec_r,
    int spin_diff,
    double *tdm_act_out);
AIM_INTERNAL int32_t aim_rsp_recontract_wfx_basis_ext(
    const aim_wfn *source,
    int allow_open_shell,
    aim_wfn **owned_out,
    const aim_wfn **basis_out);

/* ---- static magnetic response of a correlated state (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF) ----
 * D1 is the first-order density per unit Gaussian field in the extended London basis, the matrices aim_rsp_london_cphf
 * produces for a determinant, so aim_eval_magnetic_response consumes both alike. The gauge origin is in the frame of the
 * wfn that carries the response. */
typedef struct aim_mag_response {
    int32_t nao;               /* AO count n of the basis; D1 is over m = 4 n extended functions (london) or n */
    int32_t london;            /* 1: London (GIAO) orbitals; 0: one common gauge origin */
    int32_t kind;              /* 1: one state, 2: state average */
    double  gauge_origin[3];
    double  moment_origin[3];  /* origin of the current moment: R_charge when london=1, gauge_origin when london=0 */
    double  c_au;
    double *D1;                /* [3][m][m] */
    double *D0;                /* [nao][nao]: the zero-order AO density of the state the response belongs to (an identity check) */
    double  chi[9];            /* current-moment magnetizability from D1, Gaussian atomic units, entry 3 a + b = d m_a / d B_b */
    double  min_curvature;     /* smallest eigenvalue of the Schur-complemented orbital Hessian, NaN without pairs */
    int32_t n_negative;        /* its negative eigenvalues */
    int32_t n_pair;
    int32_t diagnostics;       /* bitmask of enum aim_gas_mag_diagnostic */
    double  max_equation_residual;
    int32_t two_spin_S;        /* 2S (largest among weighted roots for kind=2) */
    int32_t orbital_only;      /* 1 when two_spin_S > 0: spin-Zeeman excluded */
    int32_t n_multiplets;
    double  max_multiplet_zeeman_norm;
} aim_mag_response;
AIM_INTERNAL void aim_mag_response_destroy(aim_mag_response *r);

/* First-order tensors of the Hamiltonian family of a uniform magnetic field b (atomic units, b = B, no 1/c) in the AO
 * basis of w, with London phases exp(i b k_mu.(r - R_mu)) on every function (the dropped-phase convention of the HF code,
 * k = (R_mu - O) x e_b / 2) or without them (london = 0: one gauge origin). In an orthonormalized basis of the field the
 * Hamiltonian is H(b) = H0 + i b H1 with
 *   S(b) = S0 + i b s,  h(b) = h0 + i b t,  (mu nu|rho sigma)(b) = g0 + i b G,
 * s, t real antisymmetric, G antisymmetric under (mu nu, rho sigma) -> (nu mu, sigma rho) and symmetric under pair
 * exchange. t carries the London part of T + V and the real Zeeman term -(i/2) L_b = -(1/2) ((r - O) x grad)_b.
 * The gauge origin O enters the London phases, the Zeeman term and the diamagnetic term of the current; moment_origin
 * enters the current-moment magnetizability and the flux lever arm (R_charge when london=1, O when london=0). */
typedef struct aim_london_family {
    int32_t n;                 /* nao of w */
    int32_t m;                 /* 4 n with London orbitals, n without */
    int32_t london;
    double  origin[3];         /* the gauge origin O */
    double  moment_origin[3];  /* the origin of the moment of the current */
    double  c_au;
    double *S0, *h0, *g0;      /* [n*n], [n*n], [n^4] */
    double *s[3], *t[3], *G[3];/* [n*n], [n*n], [n^4] per field direction */
    double *kvec;              /* [3 b][3 d][n]: k^b_d(mu) */
    double *ang;               /* [3][m*m]: angular momentum integrals (a.u.) about the gauge origin, extended basis: the Zeeman term */
    double *ang_m;             /* [3][m*m]: the same about the moment origin: the paramagnetic part of the moment of the current */
    double *d1;                /* [3][n*n]: first moments about the moment origin */
    double *q2;                /* [6][n*n]: second moments about the moment origin, order xx xy xz yy yz zz */
} aim_london_family;
AIM_INTERNAL int32_t aim_london_family_build(
    aim_ctx *ctx, const aim_wfn *w, const double origin[3], const double moment_origin[3], int london, size_t max_bytes,
    aim_london_family *out);
AIM_INTERNAL void aim_london_family_destroy(aim_london_family *f);
/* d m_a / d B_b of the moment about f->moment_origin of the current of the first-order density D1 (convention of aim_mag_response)
 * and the zero-order AO density */
AIM_INTERNAL void aim_london_chi(const aim_london_family *f, const double *D1, const double *dm1_ao, double chi[9]);
AIM_INTERNAL void aim_rsp_center_of_charge_wfn(const aim_wfn *wfn, double coc[3]);
/* the coupled-perturbed Hartree-Fock London response of a closed-shell determinant in the basis of w (no centered view):
 * D1[3][m][m], m = 4 nao, in the convention of aim_mag_response; chi[9] */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_rsp_hf_london_response(aim_ctx *ctx, const aim_wfn *w, const double origin[3], double *D1, double chi[9],
                                                double *min_curvature, int32_t *n_negative);
#ifdef AIM_HAVE_HDF5
AIM_INTERNAL void aim_eval_wfn_bie_potentials_point(
    const aim_wfn *wfn,
    const double *pt,
    double *ao_and_mode_scratch,
    double *rho_out,
    double *vne_out,
    double *vh_out,
    double *vxc_out);
AIM_INTERNAL void aim_eval_wfn_bie_rho_vne_point(
    const aim_wfn *wfn,
    const double pt[3],
    double *ao_scratch,
    double *rho_out,
    double *vne_out,
    double *max_chi2_out);
AIM_INTERNAL int32_t aim_eval_density_jet_with_len(
    const aim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double jet_length_bohr,
    double *rho_out,
    double *bound_out,
    double *estimate_out,
    int32_t *imprecise_out);
AIM_INTERNAL int32_t aim_eval_wfn_hermite_potentials_jet2(
    const aim_wfn *wfn,
    const double pt[3],
    double *mode_pot_field_hessian10);
AIM_INTERNAL int32_t aim_eval_wfn_bie_vee_from_jet2_pair_point(
    const aim_wfn *wfn,
    const double pt[3],
    const double coarse_center[3],
    const double *coarse_jet,
    const double fine_center[3],
    const double *fine_jet,
    double rho_pt,
    double *ao_mode_scratch,
    int32_t *ao_indices_scratch,
    double *vh_coarse_out,
    double *vxc_coarse_out,
    double *vh_fine_out,
    double *vxc_fine_out);
#endif

#define AIM_MAD_LMAX_MAX    16
#define AIM_MAD_EXPS        17    /* exponents 0..16 of a monomial */
#define AIM_MAD_NPOLY       (AIM_MAD_EXPS * AIM_MAD_EXPS * AIM_MAD_EXPS)
#define AIM_MAD_NMON_MAX    969   /* monomials of degree <= 16: 17*18*19/6 */

struct aim_multipole_approx_density {
    int32_t    n_atoms, lmax, nlm, nmon, nterm;
    double    *xyz;       /* [3 n_atoms] */
    int32_t   *n_node;    /* [n_atoms] nodes in t, t[0] = 0 */
    aim_int *t_off;     /* [n_atoms + 1] offsets into t */
    double    *t;         /* node abscissae t = r^2 */
    double    *coef;      /* [4 nlm t_off[n_atoms]]: atom A, channel lm, node i, then 4 spline coefficients */
    double    *kappa;     /* [n_atoms] decay rate in t beyond the last node */
    int32_t   *mon;       /* [3 nmon] exponents of the monomials */
    int32_t   *ptr;       /* [10 nlm + 1] CSR rows: S, Sx, Sy, Sz, Sxx, Sxy, Sxz, Syy, Syz, Szz of each lm */
    int32_t   *mi;        /* [nterm] */
    double    *cf;        /* [nterm] */
    int32_t    n_angular; /* points of the angular rule of the build */
    int32_t   *rep;       /* [n_atoms] or NULL: the center whose shells this center's are the rotation of (itself: it was sampled) */
};

AIM_INTERNAL int32_t aim_mad_check_source(const aim_density_source *src);
AIM_INTERNAL int32_t aim_mad_wfn_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9]);
AIM_INTERNAL int32_t aim_mad_uf_find(int32_t *parent, int32_t a);
AIM_INTERNAL void aim_mad_sort_idx(int32_t *idx, int32_t n, const double *v, int descending);

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_mad_export_raw(
    const aim_multipole_approx_density *approx,
    int32_t *n_atoms_out,
    int32_t *lmax_out,
    int32_t *nlm_out,
    int32_t *n_angular_out,
    const double **xyz_out,
    const int32_t **n_node_out,
    const aim_int **t_off_out,
    const double **t_out,
    const double **coef_out,
    const double **kappa_out);
AIM_INTERNAL aim_multipole_approx_density *aim_mad_import_raw(
    int32_t n_atoms,
    int32_t lmax,
    int32_t n_angular,
    const double *xyz,
    const int32_t *n_node,
    const aim_int *t_off,
    const double *t,
    const double *coef,
    const double *kappa,
    int32_t *status_out);
#endif

AIM_INTERNAL int32_t aim_ctx_df_mode_is_explicit(const aim_ctx *ctx);
AIM_INTERNAL int32_t aim_ctx_has_df_options(const aim_ctx *ctx);

typedef struct aim_param_val {
    int64_t i64;
    double  f64;
    uint8_t is_set;
} aim_param_val;

AIM_INTERNAL int32_t aim_params_init_ctx(aim_ctx *ctx);
AIM_INTERNAL void    aim_params_free_ctx(aim_ctx *ctx);
AIM_INTERNAL int32_t aim_ctx_reconfigure_exec(aim_ctx *ctx, int32_t backend, int32_t n_threads);
AIM_INTERNAL int32_t aim_ctx_param_is_set_key(const aim_ctx *ctx, const char *key);
AIM_INTERNAL int64_t aim_ctx_param_i64_or(const aim_ctx *ctx, const char *key, int64_t fallback);
AIM_INTERNAL double  aim_ctx_param_f64_or(const aim_ctx *ctx, const char *key, double fallback);
/* Seconds of the BIE-stage budget of one run (0: none): the explicit basin.max_seconds, else for mode auto the default
 * basin.bie_auto_seconds (*from_default_out set), else none. */
#ifdef AIM_HAVE_HDF5
AIM_INTERNAL double  aim_ctx_bie_budget_seconds(const aim_ctx *ctx, int32_t bie_mode_is_auto, int32_t *from_default_out);
#endif
AIM_INTERNAL void    aim_params_sync_from_df_options(aim_ctx *ctx, const aim_gaussian_df_options *opt, int32_t is_set);
AIM_INTERNAL void    aim_params_sync_df_mode(aim_ctx *ctx, int32_t df_mode);

AIM_INTERNAL int32_t aim_ints_3c_contract_dms(
    aim_ctx *ctx,
    const aim_ints *orb,
    const aim_ints *aux,
    int32_t n_dms,
    const double *dms_sym,
    double *b_out,
    double *max_pair_diag_out);

AIM_INTERNAL int32_t aim_eto_run_dm_internal(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg_in,
    int compute_nmr,
    aim_eto_dm_result *out);

typedef struct aim_eto_series_topology {
    int32_t counts[4], stationary_rank, event_rank, event_sig;
    double bcp_z, event_t, event_z, gap;
} aim_eto_series_topology;

AIM_INTERNAL int32_t aim_eto_clamped_series_topology(
    const aim_eto_dm_config *cfg, aim_eto_series_topology *topology);

typedef struct aim_eto_stark_result {
    double E0_ha;
    double c2_exact_ha;
    double c2_model_ha;
    double regional_c2_ha[2];
    double kinetic_c2_ha;
    double alpha_au;
    double dN_A_dF;
    double dz_bcp_dF;
    double origin_shift_10bohr_err;
    double lchem_energy_closure_err;
} aim_eto_stark_result;

AIM_INTERNAL int32_t aim_eto_eval_stark_response(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg_in,
    int axis,
    aim_eto_stark_result *out);

AIM_INTERNAL void aim_eto_prolate_radial(int n, int m, double zeta, double u,
                                         double *value, double *derivative);
AIM_INTERNAL void aim_eto_prolate_angular(int n, int m, double theta,
                                          double *value, double *derivative);
typedef struct aim_eto_joint3_summary {
    double  E0_ha;
    double  nu01_cm1;
    double  T_elec_ha;
    double  T_nuc_A_ha;
    double  T_nuc_B_ha;
    double  small_comp_elec;
    double  exp_z_A_bohr;
    double  exp_z_B_bohr;
    double  exp_R_bohr;
    double  exp_inv_R_au;
    double  exp_ze_rel_bohr;
    double  joint_R_star_bohr;
    double  joint_ze_rel_star_bohr;
    int32_t joint_hess_rank;
    int32_t joint_hess_sig;
    double  joint_N_A;
    double  joint_N_B;
    double  comp_line_N_A;
    double  comp_line_N_B;
    double  comp_line_z_bcp_bohr;
    double  N_A;
    double  N_B;
    double  z_bcp_bohr;
    double  mu_z_cm_au;
    double  cusp_slope_ratio_A;
    double  alpha_par_au;
    double  alpha_perp_au;
    double  sigma_A_ppm;
    double  sigma_B_ppm;
    double  sigma_dia_A_ppm;
    double  sigma_dia_B_ppm;
    double  sigma_pauli_ppm[2];
    double  sigma_pauli_electron_ppm;
    double  sigma_pauli_ground_energy_ha;
    int32_t sigma_pauli_modes_radial, sigma_pauli_nxi, sigma_pauli_neta;
    double  origin_shift_10bohr_err;
    double  matrix_energy_closure_err_ha;
    double  regional_energy_closure_err_ha;
    double  regional_c2_par_ha[2];
    aim_eto_series_topology marginal_topology;
} aim_eto_joint3_summary;

AIM_INTERNAL int32_t aim_eto_joint_pauli_shielding(int32_t is_hd_plus, aim_eto_joint3_summary *out);
AIM_INTERNAL int32_t aim_eto_joint_nr_fundamental(
    int32_t is_hd_plus, double *ground_ha, double *fundamental_cm1);

AIM_INTERNAL int32_t aim_eto_solve_joint_3body(
    aim_ctx *ctx,
    int32_t is_hd_plus,
    double R_cl,
    double c_au,
    int32_t finite_nucleus,
    int32_t compute_response,
    aim_eto_joint3_summary *out);

AIM_INTERNAL int32_t aim_gaussian_df_kinetic_eval(
    void *user,
    const double xyz[3],
    double *scratch,
    double *G_out,
    double *K_out);
AIM_INTERNAL double aim_bragg_slater_radius_bohr(double z);
#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_gaussian_df_kinetic_n_scratch(
    const aim_gaussian_df *gdf,
    aim_int *n_scratch_out);
AIM_INTERNAL int32_t aim_gaussian_df_eval_bie_point(
    const aim_gaussian_df *gdf,
    const double pt[3],
    double *rho_out,
    double *vne_out,
    double *vh_out,
    double *vxc_out);
AIM_INTERNAL void aim_gaussian_df_get_raw_arrays(
    const aim_gaussian_df *gdf,
    const aim_wfn **aux_wfn_out,
    aim_gaussian_df_options *opt_out,
    const double **c_coul_out,
    const double **c_sob_out,
    int32_t *n_xc_out,
    const double **xc_lambdas_out,
    const double **c_xc_modes_out,
    int32_t *n_tier2_out,
    const double **tier2_occ_out,
    const double **tier2_coeffs_out,
    const double **c_current_4c_out);
AIM_INTERNAL aim_gaussian_df *aim_gaussian_df_from_raw(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const aim_wfn_basis_shells *aux_shells,
    const aim_gaussian_df_report *rep,
    const aim_gaussian_df_options *opt_in,
    const double *c_coul,
    const double *c_sob,
    int32_t n_xc,
    const double *xc_lambdas_opt,
    const double *c_xc_modes_opt,
    int32_t n_tier2,
    const double *tier2_occ_opt,
    const double *tier2_coeffs_opt,
    const double *c_current_4c_opt,
    int32_t *status_out_opt);
#endif

/* Test-only verifier for the coupled scalar GASSCF Hessian-vector fusion.
 * begin() enables a same-state comparison against the unfused analytic block
 * assembly on each production Krylov direction plus one projected-HVP
 * bilinear-symmetry check; end() disables it and returns those receipts. */
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_test_hvp_reference_verify_begin(aim_ctx *ctx);
/* Test-only: the orbital frame [n_mo * nao] that the joint solver starts from for a seed and a specification, allocated for the
 * caller (free), as the shared setup leaves it. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_test_seed_frame(
    aim_ctx *ctx, const aim_wfn *seed, const aim_gasscf_spec *spec, int32_t *n_mo_out, double **C_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_test_hvp_reference_verify_end(
    aim_ctx *ctx, int64_t *calls_out, double *max_scaled_defect_out,
    int32_t *saw_orbital_out, int32_t *saw_ci_out,
    int64_t *explicit_calls_out, double *explicit_max_scaled_defect_out,
    double *explicit_max_masked_effect_out,
    int32_t *explicit_saw_subgroup_out, int32_t *explicit_saw_parent_mixing_out,
    int64_t *symmetry_calls_out, double *symmetry_max_scaled_defect_out);


/* Matrix-free tensor-product CI over distinguishable species (aim_tp_ci.c, CONVENTIONS.md 4.15). The product space of S
 * species of dimensions dim_s[a] carries H = sum_a h_a + sum_{a<b} K_ab + constant, with the one-body matrices h_a (row-major,
 * Hermitian, imaginary part NULL when real) and the pair kernels K_ab[i, i', j, j'] = <i j | K | i' j'> stored
 * ((i na + i') nb + j) nb + j'. A vector is the row-major array over (i_0, ..., i_{S-1}). */
#define AIM_TP_MAX_SPECIES 6
#define AIM_TP_MAX_PAIRS 15
typedef struct aim_tp_operator {
    int32_t n_species;
    int32_t dim_s[AIM_TP_MAX_SPECIES];
    const double *h_re[AIM_TP_MAX_SPECIES], *h_im[AIM_TP_MAX_SPECIES];
    int32_t n_pairs;
    int32_t pair_a[AIM_TP_MAX_PAIRS], pair_b[AIM_TP_MAX_PAIRS];
    const double *k_re[AIM_TP_MAX_PAIRS], *k_im[AIM_TP_MAX_PAIRS];
    double constant;
} aim_tp_operator;
typedef struct aim_tp_report {
    int32_t n_iter, n_matvec, converged;
    double max_residual;
    int64_t dim;
} aim_tp_report;
/* The dimension of the product space and the bytes of the iteration's own arrays for n_vectors roots (the caller adds its
 * kernels); AIM_ERR_RANGE for a product that exceeds 4e9 elements. */
AIM_INTERNAL int32_t aim_tp_dimension(const aim_tp_operator *op, int32_t n_vectors, int64_t *dim_out, double *bytes_out);
/* The subspace size of aim_tp_lowest for n_roots (pass it as n_vectors to aim_tp_dimension). */
AIM_INTERNAL int32_t aim_tp_subspace_size(const aim_tp_operator *op, int32_t n_roots);
/* The n_roots lowest eigenpairs by block Davidson to a residual norm of tol. vec_re (and vec_im, required when any matrix has
 * an imaginary part) are [n_roots][dim]. AIM_ERR_CONVERGE when max_iter is reached; the vectors are then the last Ritz ones. */
AIM_INTERNAL int32_t aim_tp_lowest(const aim_tp_operator *op, int32_t n_roots, double tol, int32_t max_iter,
                                   double *energy, double *vec_re, double *vec_im, aim_tp_report *rep);
/* The one-species reduced density matrix g[i i'] = sum_rest v[i, rest] conj(v[i', rest]) of species `species`. */
AIM_INTERNAL int32_t aim_tp_marginal(const aim_tp_operator *op, int32_t species, const double *v_re, const double *v_im,
                                     double *g_re, double *g_im);

#ifdef AIM_ENABLE_LEGACY_LITERATURE
/* aim_mc_iqa_engine.c: the six-dimensional Coulomb sums of the Shahbazian MC-IQA literature comparator on the quadrature
 * cloud of the Gamma_MC basins (a point, a positive weight and the owning basin per sample). */
typedef struct aim_mciqa_cloud {
    aim_int        n;
    int32_t        n_basins;
    const double  *xyz;    /* [3 n] */
    const double  *w;      /* [n] cell volumes of the quadrature */
    const int32_t *basin;  /* [n] */
} aim_mciqa_cloud;
typedef struct aim_mciqa_engine_opts {
    int32_t order;   /* solid-harmonic order of the multipole expansion, 1 .. 8; <= 0: 4 */
    double  theta;   /* opening angle, 0 < theta < 1; <= 0: 0.6 */
    int32_t leaf;    /* points of a leaf; <= 0: 48 */
    double  prune;   /* fraction of the total |factor| mass of the sources and of the targets that may be dropped; < 0: 1e-11 */
} aim_mciqa_engine_opts;
typedef struct aim_mciqa_engine_stats {
    int64_t n_targets, n_sources, n_far, n_near;
    int32_t order;
    double  theta;
} aim_mciqa_engine_stats;
/* B[m * nb * nb + p * nb + q] = sum over the cloud points i of basin p and j of basin q (i != j) of tgt[m][i] src[m][j] / |x_i - x_j|,
 * plus the cell correction (6/5) tgt[m][i] src[m][i] / R_i of the left-out point with itself; the factors already hold the weights. */
AIM_INTERNAL int32_t aim_mciqa_pair_sums(aim_ctx *ctx, const aim_mciqa_cloud *cl, int32_t n_modes, const double *const *tgt,
                                         const double *const *src, const aim_mciqa_engine_opts *opts, double *B,
                                         aim_mciqa_engine_stats *stats);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_mciqa_pair_sums_direct(const aim_mciqa_cloud *cl, int32_t n_modes, const double *const *tgt,
                                                const double *const *src, double *B);
#endif

#endif /* AIM_INTERNAL_H */
