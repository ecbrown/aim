/*
 * aim_toy.h -- a MODEL density with a handful of continuous parameters, for exercising topology searches and
 * basin integrators. It is not a molecular calculation and nothing computed from it is a molecular result.
 *
 *     rho(r, t) = sum_g w_g |psi_g(r, t)|^2,    psi_g = sum_{modes k in g} exp(-i E_k t) sum_i c_ki phi_i(r - R_c(i)(t))
 *
 * Units: hbar = 1, Coulomb constant 1; with m = 1 and |q| = 1 these are Hartree atomic units.
 * See TOY_MODEL.md for what is exact and what is only a model.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TOY_H
#define AIM_TOY_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#define QTOY_MAX_CENTERS 8
#define QTOY_MAX_ORBITALS 24
#define QTOY_MAX_MODES 8
#define QTOY_MAX_GROUPS 6

enum qtoy_kind {
    QTOY_SLATER_1S = 0, /* N exp(-zeta r),                zeta = scale / a_c */
    QTOY_SLATER_2S = 1, /* N (2 - zeta r) exp(-zeta r/2), the hydrogenic 2s at scale 1 */
    QTOY_SLATER_2P = 2, /* N x_axis exp(-zeta r/2),       the hydrogenic 2p at scale 1 */
    QTOY_GAUSS_S = 3,   /* N exp(-alpha r^2),             alpha = (scale / a_c)^2 */
    QTOY_GAUSS_P = 4    /* N x_axis exp(-alpha r^2) */
};

typedef struct qtoy_center {
    double R0[3];    /* mean position */
    double Z;        /* nuclear charge, > 0 */
    double M;        /* nuclear mass, > 0; HUGE_VAL for a clamped nucleus */
    double amp[3];   /* prescribed motion R(t) = R0 + amp sin(omega t + phase) */
    double omega;
    double phase;
    double smooth;   /* finite-nucleus length b >= 0: Slater radii become sqrt(r^2 + b^2) */
} qtoy_center;

typedef struct qtoy_orbital {
    int32_t center;
    int32_t kind;  /* enum qtoy_kind */
    int32_t axis;  /* 0, 1, 2 for p functions */
    double  scale; /* multiplies the hydrogenic inverse length 1 / a_c, > 0 */
} qtoy_orbital;

typedef struct qtoy_mode {
    int32_t group;  /* coherent group */
    double  energy; /* the mode turns as exp(-i energy t) */
    double  re[QTOY_MAX_ORBITALS];
    double  im[QTOY_MAX_ORBITALS];
} qtoy_mode;

typedef struct qtoy_model {
    double       m;      /* mass of the particle */
    double       q;      /* its charge; only |q Z| enters the lengths */
    int32_t      n_center, n_orbital, n_mode, n_group;
    double       weight[QTOY_MAX_GROUPS]; /* incoherent weights, >= 0 */
    qtoy_center  center[QTOY_MAX_CENTERS];
    qtoy_orbital orbital[QTOY_MAX_ORBITALS];
    qtoy_mode    mode[QTOY_MAX_MODES];
} qtoy_model;

/* ---- construction ---- */
void    qtoy_model_init(qtoy_model *md, double m, double q);
int32_t qtoy_add_center(qtoy_model *md, double x, double y, double z, double Z, double M); /* index, or -1 */
int32_t qtoy_add_orbital(qtoy_model *md, int32_t center, int32_t kind, int32_t axis, double scale);
int32_t qtoy_add_mode(qtoy_model *md, int32_t group, double energy); /* all coefficients zero */
int32_t qtoy_set_coef(qtoy_model *md, int32_t mode, int32_t orbital, double re, double im);
int32_t qtoy_check(const qtoy_model *md); /* 0 when every index and value is in range */
double  qtoy_reduced_mass(const qtoy_model *md, int32_t center);   /* m M / (m + M) */
double  qtoy_length(const qtoy_model *md, int32_t center);         /* a_c = 1 / (mu |q| Z) */
double  qtoy_level(const qtoy_model *md, int32_t center, int n);   /* -mu q^2 Z^2 / (2 n^2) */
double  qtoy_vibration_frequency(double spring, double M);         /* sqrt(spring / M) */
void    qtoy_center_position(const qtoy_model *md, int32_t center, double t, double R[3]);
double  qtoy_extent(const qtoy_model *md); /* smallest orbital length: the scale of the tolerances */

/* ---- jets ----
 * Symmetric index order: second derivatives xx yy zz xy xz yz; third xxx yyy zzz xxy xxz xyy yyz xzz yzz xyz. */
typedef struct qtoy_jet {
    double rho;
    double g[3], h[6], d3[10];         /* spatial derivatives of orders 1 to 3 */
    double rt, rtt, gt[3], ht[6];      /* d/dt rho, d2/dt2 rho, d/dt grad, d/dt hess */
    double G, K;                       /* (1/2m) sum w |grad psi|^2, -(1/2m) sum w Re psi* lap psi */
    double abs_rho, abs_h[6], abs_t[5]; /* sums of absolute values of the terms: rt rtt gt: abs_t[0], [1], [2..4] */
    double log_shift;                  /* every member is to be multiplied by exp(log_shift) */
    int32_t at_cusp;                   /* the point lies on a point-nucleus Slater centre */
} qtoy_jet;

/* order 0..3: highest spatial derivative; with_time != 0 fills the time members; scaled != 0 factors out the largest
 * exponential of the basis, so that ln rho stays finite far in the tails (log_shift), else log_shift = 0 */
void qtoy_eval(const qtoy_model *md, const double r[3], double t, int order, int with_time, int scaled, qtoy_jet *j);
void qtoy_hessian3(const qtoy_jet *j, double H[9]);
void qtoy_hessian4(const qtoy_jet *j, double H[16]); /* coordinate order x y z t */
double qtoy_third(const qtoy_jet *j, int a, int b, int c);

/* ---- small linear algebra ---- */
void qtoy_sym_eig(int n, const double *A, double *w, double *V); /* n <= 8; ascending, eigenvectors in columns */
/* Sylvester inertia of a symmetric n x n matrix (n <= 4) whose entry (i,j) was summed from terms of total absolute
 * size abs_a[i n + j] (may be NULL). Entries within roundoff of zero are zeroed, the matrix is equilibrated by a
 * diagonal congruence, and eigenvalues below the larger of the roundoff bound and rtol times the norm count as zero.
 * w receives the eigenvalues of A itself. */
void qtoy_inertia(int n, const double *A, const double *abs_a, double rtol, int *n_pos, int *n_neg, double *w);

/* ---- critical points ---- */
enum qtoy_cp_flag {
    QTOY_CP_NODE = 1,       /* rho = 0 to roundoff */
    QTOY_CP_CUSP = 2,       /* a point-nucleus cusp: no Hessian; signature -3 for a cusp maximum */
    QTOY_CP_DEGENERATE = 4  /* rank below the dimension */
};

typedef struct qtoy_cp {
    double  x[3];
    double  t;
    double  rho;
    double  eig[4];
    int32_t rank, signature, flags, center; /* center: of a cusp, else -1 */
} qtoy_cp;

typedef struct qtoy_search {
    double  box_lo[3], box_hi[3];
    int32_t n_grid;    /* seeds per axis of the spatial grid */
    int32_t n_time;    /* time samples of the spacetime and fold seeds */
    double  t0, t1;
    double  rtol;      /* rank decision, see qtoy_inertia */
    double  rho_floor; /* points of lower density that are not nodes are dropped */
} qtoy_search;

void    qtoy_search_default(const qtoy_model *md, qtoy_search *s);
/* spatial critical points at time t; returns the number found (at most max_cp are stored) */
int32_t qtoy_find_cps(const qtoy_model *md, const qtoy_search *s, double t, qtoy_cp *cp, int32_t max_cp);
/* zeros of (grad rho, d rho/dt) in box x [t0, t1): rank and signature of the 4 x 4 matrix */
int32_t qtoy_find_spacetime_cps(const qtoy_model *md, const qtoy_search *s, qtoy_cp *cp, int32_t max_cp);
int32_t qtoy_newton(const qtoy_model *md, const qtoy_search *s, int dim, double x[4], qtoy_cp *out);

typedef struct qtoy_fold {
    double  x[3], t;
    double  v[3];        /* null direction of the spatial Hessian */
    double  rho;
    double  a, b;        /* v v v : third derivative, and v . d/dt grad */
    int32_t birth;       /* 1: a pair exists after t; 0: before; -1: a or b vanishes (higher catastrophe) */
    int32_t sig_lo, sig_hi; /* signatures of the pair: (-3,-1), (-1,+1) or (+1,+3) */
    int32_t nullity;     /* number of vanishing spatial eigenvalues */
} qtoy_fold;

int32_t qtoy_find_folds(const qtoy_model *md, const qtoy_search *s, qtoy_fold *f, int32_t max_f);
int32_t qtoy_fold_newton(const qtoy_model *md, const qtoy_search *s, double x[3], double *t, double v[3],
                         qtoy_fold *out);

/* -3 (cusp maximum), +3 (cusp minimum) or 0 for centre c at time t; margin = (|isotropic slope| - |smooth
 * gradient|) / (rho / a_c), which changes sign where a saddle runs into the cusp. 0 for smoothed centres. */
int32_t qtoy_cusp_kind(const qtoy_model *md, int32_t c, double t, double *rho, double *margin);

/* counts[0..3] = n b r c over non-degenerate and cusp-maximum points; returns n - b + r - c */
int32_t qtoy_poincare_hopf(const qtoy_cp *cp, int32_t n, int32_t counts[4]);

/* ---- gradient paths ---- */
/* steepest ascent from x at fixed t to one of the maxima among cp; returns its index in cp or -1 */
int32_t qtoy_ascend(const qtoy_model *md, double t, const double x[3], const qtoy_cp *cp, int32_t n_cp,
                    double end[3]);
/* the two maxima joined by the bond path through the (3,-1) point cp[b] */
void    qtoy_bond_path(const qtoy_model *md, double t, const qtoy_cp *cp, int32_t n_cp, int32_t b, int32_t ends[2]);

/* ---- spacetime gradient flows: the metric is a choice, not a property of the density ---- */
enum qtoy_metric { QTOY_EUCLIDEAN = 0, QTOY_LORENTZIAN = 1 };
/* dX/ds = g^{-1} d rho with X = (x, y, z, t), g = diag(1, 1, 1, +-c^2); dir = +1 ascends, -1 descends */
void    qtoy_flow4_rhs(const qtoy_model *md, int metric, double c, const double X[4], double F[4]);
/* eigenvalues (re, im) of the linearised flow at a spacetime critical point with 4 x 4 Hessian H */
void    qtoy_flow4_spectrum(const double H[16], int metric, double c, double re[4], double im[4]);

/* ---- closed-form integrals at fixed t ----
 * Return 0, or -1 when a pair of orbitals has no closed form here (two-centre pairs other than Gaussians and
 * unsmoothed 1s Slaters, and any smoothed Slater). */
int32_t qtoy_whole_space(const qtoy_model *md, double t, double *N, double *G);
/* population of the ball of radius R about centre 0 for a model whose orbitals are all unsmoothed s Slaters on it */
int32_t qtoy_ball_population(const qtoy_model *md, double t, double R, double *N);

/* ---- text form, one model per file (reproducers) ---- */
void    qtoy_model_write(const qtoy_model *md, FILE *f);
int32_t qtoy_model_read(qtoy_model *md, FILE *f);

/* ---- named presets ---- */
int32_t     qtoy_preset_count(void);
const char *qtoy_preset_name(int32_t i);
const char *qtoy_preset_about(int32_t i);
/* fills the model and a suggested time window; returns 0, or -1 for an unknown index */
int32_t     qtoy_preset(int32_t i, qtoy_model *md, double *t0, double *t1);
int32_t     qtoy_preset_index(const char *name);

#endif
