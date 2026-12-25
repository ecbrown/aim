/*
 * aim_gasscf_sym.c -- the point group in aim's own GASSCF
 *
 * The GASSCF of aim_gasscf.c builds Coulomb and exchange matrices of the inactive and the active density (the core
 * Fock operators of every macro-iteration, and of the seed) and Coulomb matrices of the pair densities of the active
 * orbitals (the active integrals (tu|vw) and the generalized Fock matrix). For a molecule whose nuclei, basis set and
 * one-electron integrals a group G maps onto themselves, a density that G leaves invariant gives matrices that G leaves
 * invariant, and one shell quartet per G-orbit is enough (aim_ints_jk_sym: the direct build of the native SCF). This file
 * holds what the GASSCF needs on top of that: the group of the integrals, the verified reduced passes, and their counts.
 *
 * Nothing is taken on trust. The group is the one of the native SCF (aim_ints_sym_create: the nuclear frame and the
 * declared fields, the basis mapped onto itself, S and the core Hamiltonian invariant to 1e-10); every pass measures
 * the invariance defect of its densities and uses the largest subgroup under which they are invariant (the plain build
 * when that leaves nothing), and the first reduced pass of each group is checked on sampled shell-pair blocks against
 * explicit integrals. Nothing is symmetrized: a density that is not invariant is built in a smaller group.
 *
 * The orbitals are labelled by the irreducible representations of an Abelian subgroup A of the group (the largest
 * subgroup of D2h that the group has, with the real characters of its elements): U_mn = <phi_m | g phi_n> of an operation
 * g of A is a symmetric orthogonal matrix on each orbital space (the inactive, each GAS space, the secondary space; no
 * rotation among different spaces is a redundant one, so the spaces are adapted one by one), and the orbitals of a space
 * that are not already of one irreducible representation (the members of a degenerate pair, a seed that carries the
 * noise of its convergence) are replaced by the S-orthonormalised projections P_gamma c on the representations they
 * belong to, P_gamma = (1/|A|) sum_g chi_gamma(g) T(g). The adaptation is verified on the result (U is block diagonal in
 * the adapted basis to the state tolerance, the orbitals orthonormal) and undone if it does not hold. With the labels,
 * the active integrals (tu|vw) vanish unless the product of the four irreps is the totally symmetric one: the Coulomb
 * matrix of the pair density phi_v phi_w transforms as the product of their irreps, and aim_ints_jk_sym_chi evaluates it
 * from the same quartet orbits, projected onto that representation.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define AIM_GAS_SYM_DENSITY_TOL 1e-9 /* invariance defect of a density, relative to its largest element */
#define AIM_GAS_SYM_BLOCK_TOL   1e-8 /* sampled blocks of a reduced pass against explicit integrals, relative */

struct aim_gas_sym {
    int32_t               nao;
    aim_ints_sym         *sy;   /* the verified group of the integrals; NULL: C1 */
    aim_sym_group         parent_geometry; /* original nuclear/field group; distinct from any finite GAS stabilizer */
    int32_t               parent_geometry_valid;
    int32_t               is_linear;
    int32_t               is_axial_exact;
    aim_gasscf_sym_report rep;
    double                state_tol;   /* the state tolerance of the run: closure, purity, and block diagonality */
    /* the Abelian subgroup A of the labels */
    int32_t               n_gen, n_elem;       /* A is elementary abelian of order n_elem = 2^n_gen; element e is the product of the generators in the bits of e */
    int32_t               elem_op[8];          /* operation of the object that is element e */
    uint8_t               act_A[AIM_SYM_MAX_OPS]; /* the elements of A as the active flags of the quartet loop */
    int32_t               blocks;              /* the orbitals are adapted and labelled, and the integrals use the labels */
    int32_t              *irrep;               /* [m] irrep (bits: character -1 on generator j) of each orbital */
    int32_t               m, n_inact, n_act;
    int32_t               pair_ok;             /* the twisted pair passes have not been dropped by a failed check */
    int32_t               pair_sampled;        /* the first reduced pair pass was compared with explicit integrals */
    /* the group of the spaces: the operations under which every space is closed, and U(g) of them for the projection of the rotations */
    uint8_t               keep_ops[AIM_SYM_MAX_OPS];
    int32_t               n_keep;
    double               *proj_U[AIM_SYM_MAX_OPS];
    int32_t               proj_m, proj_n;
    double               *proj_t1, *proj_t2;
};

struct aim_gas_sym_stabilizer {
    aim_sym_rep *rep;
    double *U_all_ops;
    double *U_frame_all_ops;
    int32_t *parent_operation_index;
    int32_t *sym_operation_index;
    int32_t *multiplication_table;
    int32_t n_ops;
    int32_t n_parent_ops;
    int32_t n_active;
    int32_t n_mo;
    int32_t subgroup_order;
    int32_t parent_geometry_order;
    int32_t parent_geometry_is_continuous;
    char subgroup_label[16];
    char subgroup_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    char parent_geometry_group[16];
    double metric_defect;
    double max_cross_gas_leak;
    double max_space_action_defect;
    double max_representation_defect;
    double max_action_projection_defect;
    double max_induced_action_projection_bound;
    double max_induced_group_law_bound;
    double max_frame_action_projection_defect;
    double max_induced_frame_action_projection_bound;
    double max_induced_frame_group_law_bound;
    double action_tolerance;
    double integral_defect;
};

struct aim_gas_sym_orbital_projector {
    int32_t n_mo;
    int32_t n_ops;
    double *U_all_ops; /* [n_ops][n_mo][n_mo] */
};

AIM_INTERNAL aim_gas_sym *aim_gas_sym_create(
    aim_ctx *ctx, const aim_wfn *rw, const aim_ints *ints, const double *S, const double *h_ao)
{
    if (!ctx || !rw) return NULL;
    aim_gas_sym *gs = (aim_gas_sym *)calloc(1u, sizeof(*gs));
    if (!gs) return NULL;
    gs->nao = rw->nao;
    gs->pair_ok = 1;
    aim_gasscf_sym_report *rep = &gs->rep;
    rep->mode = aim_sym_mode(ctx);
    rep->block_check = -1;
    snprintf(rep->label, sizeof(rep->label), "%s", "C1");
    if (!ints || !S || !h_ao || rep->mode != AIM_SYM_MODE_AUTO) return gs;
    aim_sym_tols tols;
    aim_sym_group grp;
    if (aim_sym_tolerances(ctx, rw->scf_conv, &tols) != AIM_OK ||
        aim_sym_detect_atoms(rw->atomic_Z, NULL, rw->ext_efield, rw->ext_bfield, rw->n_atoms, rw->atom_xyz,
                             tols.geom_tol, tols.field_tol, &grp) != AIM_OK) {
        return gs;
    }
    gs->is_linear = grp.is_linear;
    gs->is_axial_exact = grp.is_axial_exact;
    gs->state_tol = tols.state_tol;
    if (aim_sym_group_copy(&grp, &gs->parent_geometry) == AIM_OK) gs->parent_geometry_valid = 1;
    aim_scf_sym_report srep;
    memset(&srep, 0, sizeof(srep));
    srep.block_check = -1;
    if (aim_ints_sym_create(ints, &grp, rw->atom_xyz, S, h_ao, 1e-10, &gs->sy, &srep) != AIM_OK) {
        aim_ints_sym_destroy(gs->sy);
        gs->sy = NULL;
    }
    aim_sym_group_free(&grp);
    rep->n_found = srep.n_found;
    rep->n_basis = srep.n_basis;
    rep->n_verified = srep.n_verified;
    rep->integral_residual = srep.integral_residual;
    snprintf(rep->label, sizeof(rep->label), "%s", srep.label[0] ? srep.label : "C1");
    snprintf(rep->note, sizeof(rep->note), "%s", srep.note);
    return gs;
}

AIM_INTERNAL int32_t aim_gas_sym_rep_create(const aim_gas_sym *gs, aim_sym_rep **rep_out)
{
    if (!gs || !rep_out) return AIM_ERR_ARG;
    *rep_out = NULL;
    if (gs->is_linear || gs->is_axial_exact) return AIM_ERR_UNSUPPORTED;
    const int32_t n_ops = gs->sy ? aim_ints_sym_n_ops(gs->sy) : 1;
    if (n_ops < 1 || n_ops > AIM_SYM_MAX_OPS) return AIM_ERR_UNSUPPORTED;
    const size_t n_table = (size_t)n_ops * (size_t)n_ops;
    int32_t *mul = (int32_t *)malloc(n_table * sizeof(int32_t));
    double *R = (double *)malloc((size_t)n_ops * 9u * sizeof(double));
    if (!mul || !R) { free(mul); free(R); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    if (gs->sy) {
        for (int32_t i = 0; i < n_ops && rc == AIM_OK; ++i) {
            rc = aim_ints_sym_op_matrix(gs->sy, i, R + 9u * (size_t)i);
            for (int32_t j = 0; j < n_ops && rc == AIM_OK; ++j) {
                const int32_t product = aim_ints_sym_mul(gs->sy, i, j);
                if (product < 0 || product >= n_ops) rc = AIM_ERR_UNSUPPORTED;
                else mul[(size_t)i * (size_t)n_ops + (size_t)j] = product;
            }
        }
    } else {
        memset(mul, 0, sizeof(int32_t));
        memset(R, 0, 9u * sizeof(double));
        R[0] = R[4] = R[8] = 1.0;
    }
    if (rc == AIM_OK) rc = aim_sym_rep_create(n_ops, mul, R, aim_gas_sym_state_tol(gs), rep_out);
    free(mul);
    free(R);
    return rc;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_sym_active_rep_actions(
    const aim_gas_sym *gs, int32_t n_active, int32_t nao, const double *S_ao,
    const double *C_active, double **U_all_ops_out, int32_t *n_ops_out)
{
    if (!gs || !S_ao || !C_active || !U_all_ops_out || !n_ops_out || n_active < 1 || nao < 1 || gs->nao != nao)
        return AIM_ERR_ARG;
    *U_all_ops_out = NULL;
    *n_ops_out = 0;
    if (gs->is_linear || gs->is_axial_exact) return AIM_ERR_UNSUPPORTED;
    const int32_t n_ops = gs->sy ? aim_ints_sym_n_ops(gs->sy) : 1;
    const size_t n2 = (size_t)n_active * (size_t)n_active;
    if ((size_t)n_ops > SIZE_MAX / n2 / sizeof(double) ||
        (size_t)n_active > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    double *U = (double *)calloc((size_t)n_ops * n2, sizeof(double));
    double *image = (double *)calloc((size_t)n_active * (size_t)nao, sizeof(double));
    double *CS = (double *)calloc((size_t)n_active * (size_t)nao, sizeof(double));
    if (!U || !image || !CS) { free(U); free(image); free(CS); return AIM_ERR_NOMEM; }
    int32_t rc = aim_dgemm(0, 0, n_active, nao, nao, 1.0, C_active, S_ao, 0.0, CS);
    const double tol = aim_gas_sym_state_tol(gs);
    for (int32_t g = 0; g < n_ops && rc == AIM_OK; ++g) {
        double *Ug = U + (size_t)g * n2;
        if (gs->sy) rc = aim_ints_sym_ao_image(gs->sy, g, n_active, C_active, image);
        else memcpy(image, C_active, (size_t)n_active * (size_t)nao * sizeof(double));
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_active, n_active, nao, 1.0, CS, image, 0.0, Ug);
        if (rc != AIM_OK) break;
        double max_residual = 0.0, max_image = 0.0;
        for (int32_t i = 0; i < n_active; ++i) {
            for (int32_t mu = 0; mu < nao; ++mu) {
                double projected = 0.0;
                for (int32_t j = 0; j < n_active; ++j)
                    projected += Ug[(size_t)j * (size_t)n_active + (size_t)i] * C_active[(size_t)j * (size_t)nao + (size_t)mu];
                const double value = image[(size_t)i * (size_t)nao + (size_t)mu];
                max_residual = fmax(max_residual, fabs(value - projected));
                max_image = fmax(max_image, fabs(value));
            }
        }
        if (max_residual > tol * fmax(1.0, max_image)) rc = AIM_ERR_UNSUPPORTED;
    }
    free(image);
    free(CS);
    if (rc != AIM_OK) { free(U); return rc; }
    *U_all_ops_out = U;
    *n_ops_out = n_ops;
    return AIM_OK;
}

static void gas_proj_release(aim_gas_sym *gs)
{
    for (int32_t k = 0; k < AIM_SYM_MAX_OPS; ++k) { free(gs->proj_U[k]); gs->proj_U[k] = NULL; }
    free(gs->proj_t1); free(gs->proj_t2);
    gs->proj_t1 = gs->proj_t2 = NULL;
    gs->proj_n = 0;
}

AIM_INTERNAL void aim_gas_sym_destroy(aim_gas_sym *gs)
{
    if (!gs) return;
    gas_proj_release(gs);
    aim_ints_sym_destroy(gs->sy);
    if (gs->parent_geometry_valid) aim_sym_group_free(&gs->parent_geometry);
    free(gs->irrep);
    free(gs);
}

AIM_INTERNAL const aim_gasscf_sym_report *aim_gas_sym_report_get(const aim_gas_sym *gs)
{
    return gs ? &gs->rep : NULL;
}

AIM_INTERNAL int32_t aim_gas_sym_is_exact_axial(const aim_gas_sym *gs)
{
    return gs && gs->is_linear && gs->is_axial_exact;
}

/* The Coulomb and exchange matrices of n_dm densities, at tau = 0 as the GASSCF has always built them. With the group
 * the pass evaluates one quartet per orbit of the operations under which every density is invariant (measured here, in
 * every call) and projects the matrices onto the invariant ones; the first reduced pass of each group is checked on
 * sampled blocks against explicit integrals and, if it differs, the run drops the group. */
AIM_INTERNAL int32_t aim_gas_sym_jk_tol(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t pass, int32_t n_dm, const double *D,
    double density_tol, double *J, double *K)
{
    if (!ints || !D || n_dm < 1 || (!J && !K)) return AIM_ERR_ARG;
    aim_gasscf_sym_report *rep = gs ? &gs->rep : NULL;
    int32_t rc = AIM_OK;
    if (rep) {
        if (pass == AIM_GAS_PASS_PAIR) ++rep->pair_builds;
        else ++rep->fock_builds;
    }
    if (gs && gs->sy && rep->block_check != 0 && pass == AIM_GAS_PASS_FOCK) {
        const size_t nn = (size_t)gs->nao * (size_t)gs->nao;
        uint8_t act[AIM_SYM_MAX_OPS];
        double defect = 0.0;
        const int32_t n_act = aim_ints_sym_select(gs->sy, n_dm, D, density_tol, act, &defect);
        if (n_act < 0) return n_act;
        /* operations that move no shell leave the quartets where they are: with only those, the build is the C1 build */
        if (n_act > 1 && aim_ints_sym_n_perm(gs->sy, act) > 1) {
            uint32_t sig = 2166136261u;
            for (int32_t k = 0; k < aim_ints_sym_n_ops(gs->sy); ++k) sig = (sig ^ (uint32_t)(k == 0 || act[k])) * 16777619u;
            int seen = 0;
            for (int32_t i = 0; i < rep->n_checked && !seen; ++i) seen = (rep->checked_sig[i] == sig);
            const int check = !seen && rep->n_checked < 8;
            double *Jt = J, *Kt = K, *Jown = NULL, *Kown = NULL;
            if (check) {
                /* the sampled check compares both matrices: a pass that wants one of them builds the other as well */
                if (!Jt) Jt = Jown = (double *)malloc((size_t)n_dm * nn * sizeof(double));
                if (!Kt) Kt = Kown = (double *)malloc((size_t)n_dm * nn * sizeof(double));
                if (!Jt || !Kt) { free(Jown); free(Kown); return AIM_ERR_NOMEM; }
            }
            aim_ints_sym_counts c;
            rc = aim_ints_jk_sym(ctx, ints, gs->sy, act, n_dm, D, 0.0, Jt, Kt, &c);
            int dropped = 0;
            if (rc == AIM_OK && check) {
                double err = 0.0, scale = 1.0;
                rc = aim_ints_sym_check_blocks(ints, n_dm, D, Jt, Kt, &err);
                for (size_t i = 0; rc == AIM_OK && i < (size_t)n_dm * nn; ++i) {
                    if (fabs(Jt[i]) > scale) scale = fabs(Jt[i]);
                }
                if (rc == AIM_OK) {
                    rep->checked_sig[rep->n_checked++] = sig;
                    if (err > rep->block_error) rep->block_error = err;
                    if (err <= AIM_GAS_SYM_BLOCK_TOL * scale) {
                        if (rep->block_check < 0) rep->block_check = 1;
                    } else {
                        rep->block_check = 0;
                        snprintf(rep->note, sizeof(rep->note),
                                 "the reduced Fock pass differs from explicit integrals by %.1e: the group was dropped", err);
                        snprintf(rep->label, sizeof(rep->label), "%s", "C1");
                        dropped = 1;
                    }
                }
            }
            free(Jown); free(Kown);
            if (rc != AIM_OK) return rc;
            if (!dropped) {
                if (pass == AIM_GAS_PASS_PAIR) { ++rep->pair_reduced; rep->pair_computed += c.n_computed; rep->pair_equivalent += c.n_equivalent; }
                else { ++rep->fock_reduced; rep->fock_computed += c.n_computed; rep->fock_equivalent += c.n_equivalent; }
                rep->n_used = n_act;
                if (defect > rep->density_defect) rep->density_defect = defect;
                return AIM_OK;
            }
        }
    }
    aim_ints_stats st;
    memset(&st, 0, sizeof(st));
    rc = aim_ints_jk(ctx, ints, n_dm, D, 0.0, J, K, &st);
    if (rc != AIM_OK) return rc;
    if (rep) {
        const int64_t n = st.n_quartets - st.n_screened;
        if (pass == AIM_GAS_PASS_PAIR) { rep->pair_computed += n; rep->pair_equivalent += n; }
        else { rep->fock_computed += n; rep->fock_equivalent += n; }
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_gas_sym_jk(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t pass, int32_t n_dm, const double *D, double *J,
    double *K)
{
    return aim_gas_sym_jk_tol(gs, ctx, ints, pass, n_dm, D, AIM_GAS_SYM_DENSITY_TOL, J, K);
}

/* ---------------------------------------------------------------------------------------------------------------
 * the Abelian subgroup of the labels, its irreps and their names
 * ------------------------------------------------------------------------------------------------------------ */

enum { GAS_OP_E = 0, GAS_OP_C2 = 1, GAS_OP_I = 2, GAS_OP_SIG = 3, GAS_OP_OTHER = 4 };
enum { GAS_C1 = 0, GAS_CI, GAS_CS, GAS_C2, GAS_C2V, GAS_D2, GAS_C2H, GAS_D2H };

/* the unit vector of the axis of a half turn (s = +1) or the normal of a mirror (s = -1): (I + s R) / 2 = n n^t */
static void gas_axis(const double R[9], double s, double n[3])
{
    double M[9];
    for (int i = 0; i < 9; ++i) M[i] = 0.5 * (((i % 4) == 0 ? 1.0 : 0.0) + s * R[i]);
    int j = 0;
    for (int k = 1; k < 3; ++k) if (M[4 * k] > M[4 * j]) j = k;
    const double d = sqrt(fabs(M[4 * j]));
    for (int i = 0; i < 3; ++i) n[i] = d > 0.0 ? M[3 * i + j] / d : 0.0;
}

static int gas_op_kind(const double R[9], double n[3])
{
    const double det = R[0] * (R[4] * R[8] - R[5] * R[7]) - R[1] * (R[3] * R[8] - R[5] * R[6]) + R[2] * (R[3] * R[7] - R[4] * R[6]);
    const double tr = R[0] + R[4] + R[8];
    n[0] = n[1] = n[2] = 0.0;
    if (det > 0.0) {
        if (tr > 2.5) return GAS_OP_E;
        if (tr < -0.5 && tr > -1.5) { gas_axis(R, 1.0, n); return GAS_OP_C2; }
        return GAS_OP_OTHER;
    }
    if (tr < -2.5) return GAS_OP_I;
    if (tr > 0.5 && tr < 1.5) { gas_axis(R, -1.0, n); return GAS_OP_SIG; }
    return GAS_OP_OTHER;
}

static int gas_parity(int32_t x)
{
    int p = 0;
    while (x) { p ^= (x & 1); x >>= 1; }
    return p;
}

/* the character of the irrep gamma (bit j set: -1 on generator j) on the element e (the product of the generators in the bits of e) */
static int gas_chi(int32_t gamma, int32_t e) { return gas_parity(gamma & e) ? -1 : 1; }

/* the elements of A that name its irreps: the half turns about x, y, z, the inversion, the mirrors */
typedef struct gas_abel {
    int32_t kind;
    int32_t e_x, e_y, e_z;   /* half turns (D2h, D2); the only half turn of C2, C2v, C2h is e_z */
    int32_t e_sxz, e_syz;    /* the mirrors of C2v; the mirror of Cs is e_sxz; the horizontal mirror of C2h is e_sxz */
    int32_t e_i;
} gas_abel;

static void gas_abel_describe(const aim_ints_sym *sy, const int32_t *elem_op, int32_t n_elem, gas_abel *ab, char *label, size_t cap)
{
    memset(ab, 0, sizeof(*ab));
    int32_t c2[8], sg[8], nc2 = 0, nsg = 0;
    double nc[8][3], ns[8][3];
    for (int32_t e = 1; e < n_elem; ++e) {
        double R[9], n[3];
        if (aim_ints_sym_op_matrix(sy, elem_op[e], R) != AIM_OK) continue;
        const int kind = gas_op_kind(R, n);
        if (kind == GAS_OP_I) ab->e_i = e;
        else if (kind == GAS_OP_C2) { c2[nc2] = e; memcpy(nc[nc2], n, sizeof(n)); ++nc2; }
        else if (kind == GAS_OP_SIG) { sg[nsg] = e; memcpy(ns[nsg], n, sizeof(n)); ++nsg; }
    }
    const char *name = "C1";
    ab->kind = GAS_C1;
    if (n_elem == 2) {
        if (ab->e_i) { ab->kind = GAS_CI; name = "Ci"; }
        else if (nsg == 1) { ab->kind = GAS_CS; name = "Cs"; ab->e_sxz = sg[0]; }
        else if (nc2 == 1) { ab->kind = GAS_C2; name = "C2"; ab->e_z = c2[0]; }
    } else if (n_elem == 4) {
        if (nc2 == 1 && nsg == 2) {
            ab->kind = GAS_C2V; name = "C2v"; ab->e_z = c2[0];
            /* the mirror whose normal lies more along x is the plane yz */
            if (fabs(ns[0][0]) >= fabs(ns[1][0])) { ab->e_syz = sg[0]; ab->e_sxz = sg[1]; }
            else { ab->e_syz = sg[1]; ab->e_sxz = sg[0]; }
        } else if (nc2 == 3) {
            ab->kind = GAS_D2; name = "D2";
        } else if (nc2 == 1 && nsg == 1 && ab->e_i) {
            ab->kind = GAS_C2H; name = "C2h"; ab->e_z = c2[0]; ab->e_sxz = sg[0];
        }
    } else if (n_elem == 8 && nc2 == 3 && nsg == 3 && ab->e_i) {
        ab->kind = GAS_D2H; name = "D2h";
    }
    if (nc2 == 3) {
        /* z: the axis along the lab z, then y along the lab y among the others, x the last */
        int iz = 0;
        for (int k = 1; k < 3; ++k) if (fabs(nc[k][2]) > fabs(nc[iz][2])) iz = k;
        int iy = -1;
        for (int k = 0; k < 3; ++k) if (k != iz && (iy < 0 || fabs(nc[k][1]) > fabs(nc[iy][1]))) iy = k;
        const int ix = 3 - iz - iy;
        ab->e_z = c2[iz]; ab->e_y = c2[iy]; ab->e_x = c2[ix];
    }
    snprintf(label, cap, "%s", name);
}

static void gas_irrep_name(const gas_abel *ab, int32_t gamma, char *out, size_t cap)
{
    const int cz = gas_chi(gamma, ab->e_z), cy = gas_chi(gamma, ab->e_y), cx = gas_chi(gamma, ab->e_x);
    const int ci = ab->e_i ? gas_chi(gamma, ab->e_i) : 1;
    const int cs = ab->e_sxz ? gas_chi(gamma, ab->e_sxz) : 1, cv = ab->e_syz ? gas_chi(gamma, ab->e_syz) : 1;
    const char *nm = NULL;
    char buf[3];
    switch (ab->kind) {
    case GAS_C1: nm = "A"; break;
    case GAS_CI: nm = ci > 0 ? "Ag" : "Au"; break;
    case GAS_CS: nm = cs > 0 ? "A'" : "A''"; break;
    case GAS_C2: nm = cz > 0 ? "A" : "B"; break;
    case GAS_C2V:
        nm = (cz > 0) ? (cs > 0 ? "A1" : "A2") : (cs > 0 ? "B1" : "B2");
        break;
    case GAS_D2:
        nm = (cz > 0 && cy > 0) ? "A" : (cz > 0 ? "B1" : (cy > 0 ? "B2" : "B3"));
        break;
    case GAS_C2H:
        nm = (cz > 0) ? (ci > 0 ? "Ag" : "Au") : (ci > 0 ? "Bg" : "Bu");
        break;
    case GAS_D2H:
        if (cz > 0 && cy > 0) nm = ci > 0 ? "Ag" : "Au";
        else if (cz > 0) nm = ci > 0 ? "B1g" : "B1u";
        else if (cy > 0) nm = ci > 0 ? "B2g" : "B2u";
        else nm = ci > 0 ? "B3g" : "B3u";
        break;
    default: break;
    }
    (void)cx; (void)cv;
    if (!nm) {
        /* The Abelian subgroup has at most eight irreps, indexed 0 through 7. */
        buf[0] = 'G';
        buf[1] = gamma >= 0 && gamma < 8 ? (char)('0' + gamma) : '?';
        buf[2] = '\0';
        nm = buf;
    }
    snprintf(out, cap, "%s", nm);
}

/* the largest Abelian subgroup of exponent 2 (the subgroups of D2h) among the operations flagged in keep, the one that holds
 * the inversion among equals; elem_op[e] is the operation that is the product of the generators in the bits of e. Returns
 * the order. */
static int32_t gas_find_abelian(const aim_ints_sym *sy, const uint8_t *keep, int32_t *elem_op)
{
    const int32_t n_ops = aim_ints_sym_n_ops(sy);
    int32_t inv[AIM_SYM_MAX_OPS], ni = 0;
    for (int32_t k = 1; k < n_ops && ni < AIM_SYM_MAX_OPS; ++k) {
        if (keep[k] && aim_ints_sym_mul(sy, k, k) == 0) inv[ni++] = k;
    }
    int32_t best_h = 1, best_el[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    int best_inv = 0;
    for (int32_t ia = 0; ia < ni; ++ia) {
        const int32_t a = inv[ia];
        for (int32_t level = 0; level < 3; ++level) {
            /* level 0: {E, a}; level 1: with b; level 2: with b and c */
            for (int32_t ib = (level >= 1 ? ia + 1 : ia); ib < (level >= 1 ? ni : ia + 1); ++ib) {
                const int32_t b = inv[ib];
                int32_t ab = -1;
                if (level >= 1) {
                    ab = aim_ints_sym_mul(sy, a, b);
                    if (ab <= 0 || !keep[ab] || aim_ints_sym_mul(sy, b, a) != ab) continue;
                }
                for (int32_t ic = (level >= 2 ? ib + 1 : ib); ic < (level >= 2 ? ni : ib + 1); ++ic) {
                    const int32_t c = inv[ic];
                    int32_t el[8] = {0, a, 0, 0, 0, 0, 0, 0}, h = 2;
                    if (level >= 1) { el[2] = b; el[3] = ab; h = 4; }
                    if (level >= 2) {
                        const int32_t ac = aim_ints_sym_mul(sy, a, c), bc = aim_ints_sym_mul(sy, b, c);
                        const int32_t abc = (ac > 0) ? aim_ints_sym_mul(sy, ab, c) : -1;
                        if (c == ab || ac <= 0 || bc <= 0 || abc <= 0 || !keep[ac] || !keep[bc] || !keep[abc] ||
                            aim_ints_sym_mul(sy, c, a) != ac || aim_ints_sym_mul(sy, c, b) != bc) continue;
                        el[4] = c; el[5] = ac; el[6] = bc; el[7] = abc; h = 8;
                    }
                    int has_inv = 0;
                    for (int e = 1; e < h; ++e) {
                        double R[9], n[3];
                        if (aim_ints_sym_op_matrix(sy, el[e], R) == AIM_OK && gas_op_kind(R, n) == GAS_OP_I) has_inv = 1;
                    }
                    if (h > best_h || (h == best_h && has_inv && !best_inv)) {
                        best_h = h; best_inv = has_inv;
                        memcpy(best_el, el, sizeof(best_el));
                    }
                }
            }
        }
    }
    memcpy(elem_op, best_el, sizeof(best_el));
    return best_h;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the adaptation of the orbitals to the irreps of A, space by space
 * ------------------------------------------------------------------------------------------------------------ */

#define AIM_GAS_PURE_TOL   1e-13  /* an orbital whose projection on one irrep differs from it by less than this is left as it is */
#define AIM_GAS_ADAPT_TOL  1e-10  /* U of the adapted orbitals is diagonal, and the orbitals orthonormal, to this */

/* the operations of keep[] shrunk to a group: of two whose product is not kept, the one with the larger badness goes */
static void gas_keep_closure(const aim_ints_sym *sy, uint8_t *keep, const double *bad)
{
    const int32_t n = aim_ints_sym_n_ops(sy);
    for (int pass = 0; pass < 4 * n + 4; ++pass) {
        int changed = 0;
        for (int32_t i = 1; i < n && !changed; ++i) {
            if (!keep[i]) continue;
            for (int32_t j = 1; j < n && !changed; ++j) {
                if (!keep[j]) continue;
                const int32_t k = aim_ints_sym_mul(sy, i, j);
                if (k >= 0 && keep[k]) continue;
                keep[bad[i] > bad[j] ? i : j] = 0;
                changed = 1;
            }
        }
        if (!changed) break;
    }
}

static int gas_stab_size_mul(size_t a, size_t b, size_t *out)
{
    if (!out || (a != 0u && b > SIZE_MAX / a)) return 0;
    *out = a * b;
    return 1;
}

static double gas_stab_mat_diff_inf(const double A[9], const double B[9])
{
    double defect = 0.0;
    for (int32_t k = 0; k < 9; ++k) defect = fmax(defect, fabs(A[k] - B[k]));
    return defect;
}

static int32_t gas_stab_eval_op(
    const aim_gas_sym *gs, int32_t op, int32_t n_mo, const int32_t *orb_space, const double *S, const double *C,
    const double *CS, double *image, double *U, double *cross_leak_out, double *space_defect_out)
{
    if (!gs || !orb_space || !S || !C || !CS || !image || !U || !cross_leak_out || !space_defect_out || n_mo < 1)
        return AIM_ERR_ARG;
    const int32_t nao = gs->nao;
    int32_t rc = AIM_OK;
    if (gs->sy) rc = aim_ints_sym_ao_image(gs->sy, op, n_mo, C, image);
    else memcpy(image, C, (size_t)n_mo * (size_t)nao * sizeof(double));
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, CS, image, 0.0, U);
    if (rc != AIM_OK) return rc;

    double cross_leak = 0.0, residual = 0.0;
    for (int32_t p = 0; p < n_mo; ++p) {
        for (int32_t mu = 0; mu < nao; ++mu) {
            const double v = image[(size_t)p * (size_t)nao + (size_t)mu];
            if (!isfinite(v)) return AIM_ERR_PRECISION;
        }
        for (int32_t q = 0; q < n_mo; ++q) {
            const double v = U[(size_t)p * (size_t)n_mo + (size_t)q];
            if (!isfinite(v)) return AIM_ERR_PRECISION;
            if (orb_space[p] != orb_space[q]) cross_leak = fmax(cross_leak, fabs(v));
        }
    }
    for (int32_t p = 0; p < n_mo; ++p) {
        for (int32_t mu = 0; mu < nao; ++mu) {
            double projected = 0.0;
            for (int32_t q = 0; q < n_mo; ++q) {
                if (orb_space[q] == orb_space[p])
                    projected += U[(size_t)q * (size_t)n_mo + (size_t)p] * C[(size_t)q * (size_t)nao + (size_t)mu];
            }
            image[(size_t)p * (size_t)nao + (size_t)mu] -= projected;
        }
        double residual2 = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            double s_residual = 0.0;
            for (int32_t nu = 0; nu < nao; ++nu) {
                const double smn = S[(size_t)mu * (size_t)nao + (size_t)nu];
                s_residual += smn * image[(size_t)p * (size_t)nao + (size_t)nu];
            }
            residual2 += image[(size_t)p * (size_t)nao + (size_t)mu] * s_residual;
        }
        /* The orbital image has unit S norm because the frame is S-orthonormal and the parent operation preserves S. */
        if (!isfinite(residual2) || residual2 < -1e-12) return AIM_ERR_PRECISION;
        residual = fmax(residual, sqrt(fmax(0.0, residual2)));
    }
    double orth_defect = 0.0;
    for (int32_t p = 0; p < n_mo; ++p) {
        for (int32_t q = 0; q < n_mo; ++q) {
            if (orb_space[p] != orb_space[q]) continue;
            double value = 0.0;
            for (int32_t k = 0; k < n_mo; ++k) {
                if (orb_space[k] == orb_space[p])
                    value += U[(size_t)k * (size_t)n_mo + (size_t)p] * U[(size_t)k * (size_t)n_mo + (size_t)q];
            }
            if (!isfinite(value)) return AIM_ERR_PRECISION;
            orth_defect = fmax(orth_defect, fabs(value - (p == q ? 1.0 : 0.0)));
        }
    }
    *cross_leak_out = cross_leak;
    *space_defect_out = fmax(orth_defect, residual);
    return AIM_OK;
}

static int32_t gas_stab_parent_index(const aim_gas_sym *gs, int32_t op, int32_t *parent_index_out)
{
    if (!gs || !parent_index_out || !gs->parent_geometry_valid) return AIM_ERR_UNSUPPORTED;
    const aim_sym_group *parent = &gs->parent_geometry;
    if (parent->n_ops < 1 || !parent->ops) return AIM_ERR_UNSUPPORTED;
    double R[9];
    int32_t rc = gs->sy ? aim_ints_sym_op_matrix(gs->sy, op, R) : AIM_OK;
    if (!gs->sy) {
        memset(R, 0, sizeof(R));
        R[0] = R[4] = R[8] = 1.0;
    }
    if (rc != AIM_OK) return rc;
    const double tol = fmax(1e-10, parent->op_tol > 0.0 ? parent->op_tol : 1e-5);
    int32_t best = -1, matches = 0;
    double best_defect = INFINITY;
    for (int32_t k = 0; k < parent->n_ops; ++k) {
        const double defect = gas_stab_mat_diff_inf(R, parent->ops[k].R);
        if (defect <= tol) {
            ++matches;
            if (defect < best_defect) { best = k; best_defect = defect; }
        }
    }
    if (matches != 1 || best < 0) return AIM_ERR_UNSUPPORTED;
    if (op == 0 && best != 0) return AIM_ERR_UNSUPPORTED;
    *parent_index_out = best;
    return AIM_OK;
}

static double gas_stab_parent_product_defect(
    const aim_sym_group *parent, int32_t left, int32_t right, int32_t product, double r_tol, double t_tol)
{
    if (!parent || !parent->ops || left < 0 || right < 0 || product < 0 || left >= parent->n_ops ||
        right >= parent->n_ops || product >= parent->n_ops) return INFINITY;
    const aim_sym_op *a = &parent->ops[left], *b = &parent->ops[right], *c = &parent->ops[product];
    double r_defect = 0.0, t_defect = 0.0;
    for (int32_t i = 0; i < 3; ++i) {
        for (int32_t j = 0; j < 3; ++j) {
            double value = 0.0;
            for (int32_t k = 0; k < 3; ++k) value += a->R[3 * i + k] * b->R[3 * k + j];
            r_defect = fmax(r_defect, fabs(value - c->R[3 * i + j]));
        }
        double t = a->t[i];
        for (int32_t k = 0; k < 3; ++k) t += a->R[3 * i + k] * b->t[k];
        t_defect = fmax(t_defect, fabs(t - c->t[i]));
    }
    if (parent->n_atoms > 0 && a->atom_perm && b->atom_perm && c->atom_perm) {
        for (int32_t atom = 0; atom < parent->n_atoms; ++atom) {
            const int32_t b_image = b->atom_perm[atom];
            if (b_image < 0 || b_image >= parent->n_atoms || a->atom_perm[b_image] != c->atom_perm[atom]) return INFINITY;
        }
    }
    return fmax(r_defect / fmax(1e-10, r_tol), t_defect / fmax(1e-10, t_tol));
}

static double gas_stab_active_representation_defect(
    int32_t n_ops, int32_t n_active, const int32_t *mul, const double *U)
{
    if (n_ops < 1 || n_active < 1 || !mul || !U) return INFINITY;
    const size_t n2 = (size_t)n_active * (size_t)n_active;
    double defect = 0.0;
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *Ug = U + (size_t)g * n2;
        for (int32_t p = 0; p < n_active; ++p) {
            for (int32_t q = 0; q < n_active; ++q) {
                double value = 0.0;
                for (int32_t k = 0; k < n_active; ++k)
                    value += Ug[(size_t)k * (size_t)n_active + (size_t)p] *
                             Ug[(size_t)k * (size_t)n_active + (size_t)q];
                if (!isfinite(value)) return INFINITY;
                defect = fmax(defect, fabs(value - (p == q ? 1.0 : 0.0)));
            }
        }
    }
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *Ug = U + (size_t)g * n2;
        for (int32_t h = 0; h < n_ops; ++h) {
            const double *Uh = U + (size_t)h * n2;
            const int32_t gh = mul[(size_t)g * (size_t)n_ops + (size_t)h];
            if (gh < 0 || gh >= n_ops) return INFINITY;
            const double *Ugh = U + (size_t)gh * n2;
            for (int32_t p = 0; p < n_active; ++p) {
                for (int32_t q = 0; q < n_active; ++q) {
                    double value = 0.0;
                    for (int32_t k = 0; k < n_active; ++k)
                        value += Ug[(size_t)p * (size_t)n_active + (size_t)k] *
                                 Uh[(size_t)k * (size_t)n_active + (size_t)q];
                    if (!isfinite(value)) return INFINITY;
                    defect = fmax(defect, fabs(value - Ugh[(size_t)p * (size_t)n_active + (size_t)q]));
                }
            }
        }
    }
    return defect;
}

/* Replace the compression of a spatial operation to each GAS block by its right polar factor. The polar factor is an
 * orthogonal action on the represented GAS block; its distance from the AO-induced compression is returned so callers
 * can certify the induced determinant action rather than silently treating a leaking compression as a representation. */
static int32_t gas_stab_block_polar(
    int32_t n, const int32_t *space, const double *raw, double *orthogonal,
    double *defect_out, double *orthogonality_out)
{
    if (!space || !raw || !orthogonal || !defect_out || !orthogonality_out || n < 1) return AIM_ERR_ARG;
    *defect_out = 0.0;
    *orthogonality_out = INFINITY;
    if ((size_t)n > SIZE_MAX / (size_t)n || (size_t)n * (size_t)n > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n * (size_t)n;
    int32_t *index = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    uint8_t *seen = (uint8_t *)calloc((size_t)n, sizeof(uint8_t));
    double *gram = (double *)calloc(n2, sizeof(double));
    double *eigenvalue = (double *)calloc((size_t)n, sizeof(double));
    double *eigenvector = (double *)calloc(n2, sizeof(double));
    double *inverse_root = (double *)calloc(n2, sizeof(double));
    double *block = (double *)calloc(n2, sizeof(double));
    if (!index || !seen || !gram || !eigenvalue || !eigenvector || !inverse_root || !block) {
        free(index); free(seen); free(gram); free(eigenvalue); free(eigenvector); free(inverse_root); free(block);
        return AIM_ERR_NOMEM;
    }
    memset(orthogonal, 0, n2 * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t seed = 0; seed < n && rc == AIM_OK; ++seed) {
        if (seen[seed]) continue;
        int32_t count = 0;
        for (int32_t p = seed; p < n; ++p) if (!seen[p] && space[p] == space[seed]) {
            index[count++] = p;
            seen[p] = 1u;
        }
        if (count < 1) { rc = AIM_ERR_PRECISION; break; }
        memset(gram, 0, n2 * sizeof(double));
        memset(eigenvector, 0, n2 * sizeof(double));
        memset(inverse_root, 0, n2 * sizeof(double));
        memset(block, 0, n2 * sizeof(double));
        for (int32_t i = 0; i < count; ++i)
            for (int32_t j = 0; j < count; ++j) {
                long double value = 0.0L;
                for (int32_t k = 0; k < count; ++k)
                    value += (long double)raw[(size_t)index[k] * (size_t)n + (size_t)index[i]] *
                             (long double)raw[(size_t)index[k] * (size_t)n + (size_t)index[j]];
                gram[(size_t)i * (size_t)count + (size_t)j] = (double)value;
            }
        rc = aim_dsyev(count, gram, eigenvalue, eigenvector);
        double largest = 0.0;
        if (rc == AIM_OK) for (int32_t k = 0; k < count; ++k) {
            if (!isfinite(eigenvalue[k])) { rc = AIM_ERR_PRECISION; break; }
            largest = fmax(largest, eigenvalue[k]);
        }
        const double floor = fmax(DBL_MIN, 512.0 * DBL_EPSILON * (double)count * fmax(1.0, largest));
        if (rc == AIM_OK && (!(largest > 0.0) || eigenvalue[0] <= floor)) rc = AIM_ERR_UNSUPPORTED;
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < count; ++i)
                for (int32_t j = 0; j < count; ++j) {
                    long double value = 0.0L;
                    for (int32_t k = 0; k < count; ++k)
                        value += (long double)eigenvector[(size_t)i * (size_t)count + (size_t)k] *
                                 (long double)eigenvector[(size_t)j * (size_t)count + (size_t)k] /
                                 sqrt(eigenvalue[k]);
                    inverse_root[(size_t)i * (size_t)count + (size_t)j] = (double)value;
                }
            for (int32_t i = 0; i < count; ++i)
                for (int32_t j = 0; j < count; ++j) {
                    long double value = 0.0L;
                    for (int32_t k = 0; k < count; ++k)
                        value += (long double)raw[(size_t)index[i] * (size_t)n + (size_t)index[k]] *
                                 (long double)inverse_root[(size_t)k * (size_t)count + (size_t)j];
                    block[(size_t)i * (size_t)count + (size_t)j] = (double)value;
                }
            for (int32_t i = 0; i < count; ++i)
                for (int32_t j = 0; j < count; ++j)
                    orthogonal[(size_t)index[i] * (size_t)n + (size_t)index[j]] =
                        block[(size_t)i * (size_t)count + (size_t)j];
        }
    }
    if (rc == AIM_OK) {
        long double defect2 = 0.0L;
        for (size_t k = 0u; k < n2; ++k) {
            const double delta = raw[k] - orthogonal[k];
            if (!isfinite(delta)) { rc = AIM_ERR_PRECISION; break; }
            defect2 += (long double)delta * (long double)delta;
        }
        if (rc == AIM_OK) {
            *defect_out = sqrt((double)defect2);
            if (!isfinite(*defect_out)) rc = AIM_ERR_PRECISION;
        }
        double orthogonality = 0.0;
        long double orthogonality2 = 0.0L;
        if (rc == AIM_OK) for (int32_t i = 0; i < n; ++i)
            for (int32_t j = 0; j < n; ++j) {
                long double value = 0.0L;
                for (int32_t k = 0; k < n; ++k)
                    value += (long double)orthogonal[(size_t)k * (size_t)n + (size_t)i] *
                             (long double)orthogonal[(size_t)k * (size_t)n + (size_t)j];
                const double delta = (double)value - (i == j ? 1.0 : 0.0);
                orthogonality = fmax(orthogonality, fabs(delta));
                orthogonality2 += (long double)delta * (long double)delta;
            }
        if (rc == AIM_OK) {
            *orthogonality_out = sqrt((double)orthogonality2);
            if (!isfinite(orthogonality) || !isfinite(*orthogonality_out) || orthogonality > 1e-10)
                rc = AIM_ERR_PRECISION;
        }
    }
    free(index); free(seen); free(gram); free(eigenvalue); free(eigenvector); free(inverse_root); free(block);
    return rc;
}

/* Construct a finite parent-operation subset with certified block-polar actions on every tagged orbital space. The
 * effective Q actions and their parent-operation displacement/group-law bounds are retained together for all consumers. */
AIM_INTERNAL int32_t aim_gas_sym_stabilizer_create(
    const aim_gas_sym *gs, const double *S, int32_t n_mo, int32_t n_inact, int32_t n_act,
    int32_t n_active_electrons, const int32_t *orb_space, const double *C_mo,
    aim_gas_sym_stabilizer **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!gs || !S || !orb_space || !C_mo || gs->nao < 1 || n_mo < 1 || n_inact < 0 || n_act < 1 ||
        n_inact > n_mo || n_act > n_mo - n_inact || n_active_electrons < 0 ||
        (int64_t)n_active_electrons > 2 * (int64_t)n_act) return AIM_ERR_ARG;
    const int64_t n_total_electrons_64 = (int64_t)n_active_electrons + 2 * (int64_t)n_inact;
    if (n_total_electrons_64 < 0 || n_total_electrons_64 > INT32_MAX) return AIM_ERR_RANGE;
    const double n_total_electrons = (double)n_total_electrons_64;
    const int32_t nao = gs->nao;
    const int32_t n_parent = gs->parent_geometry_valid ? gs->parent_geometry.n_ops : 1;
    const int32_t n_group_ops = gs->sy ? aim_ints_sym_n_ops(gs->sy) : 1;
    if (n_parent < 1 || n_group_ops < 1 || n_group_ops > AIM_SYM_MAX_OPS) return AIM_ERR_UNSUPPORTED;
    if (gs->parent_geometry_valid && (!gs->parent_geometry.ops || gs->parent_geometry.n_ops < 1)) return AIM_ERR_UNSUPPORTED;
    if (!gs->parent_geometry_valid && n_group_ops > 1) return AIM_ERR_UNSUPPORTED;

    size_t mnao = 0, mm = 0, s2 = 0;
    if (!gas_stab_size_mul((size_t)n_mo, (size_t)nao, &mnao) ||
        !gas_stab_size_mul((size_t)n_mo, (size_t)n_mo, &mm) ||
        !gas_stab_size_mul((size_t)nao, (size_t)nao, &s2) ||
        mnao > SIZE_MAX / sizeof(double) || mm > SIZE_MAX / sizeof(double) || s2 > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    const double state_tol = (gs->state_tol > 0.0 && isfinite(gs->state_tol)) ? gs->state_tol : 1e-8;
    /* Certificates below advertise state_tol. Do not silently widen the metric or representation checks when a
     * caller asks for a stricter state tolerance; if roundoff cannot support it, construction must refuse. */
    const double metric_tol = state_tol;
    const double action_tol = state_tol;
    const double induced_group_tol = state_tol;
    double *CS = (double *)malloc(mnao * sizeof(double));
    double *gram = (double *)malloc(mm * sizeof(double));
    double *image = (double *)malloc(mnao * sizeof(double));
    double *Ufull = (double *)malloc(mm * sizeof(double));
    double *bad = (double *)calloc((size_t)n_group_ops, sizeof(double));
    double *cross = (double *)calloc((size_t)n_group_ops, sizeof(double));
    double *space_defect = (double *)calloc((size_t)n_group_ops, sizeof(double));
    double *projection_defect = (double *)calloc((size_t)n_group_ops, sizeof(double));
    double *frame_projection_defect = (double *)calloc((size_t)n_group_ops, sizeof(double));
    double *active_orthogonality_defect = (double *)calloc((size_t)n_group_ops, sizeof(double));
    double *frame_orthogonality_defect = (double *)calloc((size_t)n_group_ops, sizeof(double));
    double **effective_ops = (double **)calloc((size_t)n_group_ops, sizeof(double *));
    double **effective_frame_ops = (double **)calloc((size_t)n_group_ops, sizeof(double *));
    uint8_t *keep = (uint8_t *)calloc((size_t)n_group_ops, sizeof(uint8_t));
    int32_t *selected = (int32_t *)malloc((size_t)n_group_ops * sizeof(int32_t));
    int32_t *parent_index_all = (int32_t *)malloc((size_t)n_group_ops * sizeof(int32_t));
    if (!CS || !gram || !image || !Ufull || !bad || !cross || !space_defect || !projection_defect ||
        !frame_projection_defect || !active_orthogonality_defect || !frame_orthogonality_defect ||
        !effective_ops || !effective_frame_ops || !keep || !selected || !parent_index_all) {
        free(CS); free(gram); free(image); free(Ufull); free(bad); free(cross); free(space_defect);
        free(projection_defect); free(frame_projection_defect); free(active_orthogonality_defect);
        free(frame_orthogonality_defect); free(effective_ops); free(effective_frame_ops); free(keep);
        free(selected); free(parent_index_all);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (size_t k = 0; k < mnao; ++k)
        if (!isfinite(C_mo[k])) { rc = AIM_ERR_PRECISION; break; }
    for (size_t k = 0; rc == AIM_OK && k < s2; ++k)
        if (!isfinite(S[k])) { rc = AIM_ERR_PRECISION; break; }
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, S, 0.0, CS);
    for (size_t k = 0; rc == AIM_OK && k < mnao; ++k)
        if (!isfinite(CS[k])) { rc = AIM_ERR_PRECISION; break; }
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, CS, C_mo, 0.0, gram);
    double metric_defect = 0.0;
    if (rc == AIM_OK) {
        double s_scale = 0.0, s_asym = 0.0;
        for (size_t k = 0; k < s2; ++k) {
            if (!isfinite(S[k])) { rc = AIM_ERR_PRECISION; break; }
            s_scale = fmax(s_scale, fabs(S[k]));
        }
        for (int32_t i = 0; rc == AIM_OK && i < nao; ++i)
            for (int32_t j = 0; j < nao; ++j)
                s_asym = fmax(s_asym, fabs(S[(size_t)i * (size_t)nao + (size_t)j] -
                                               S[(size_t)j * (size_t)nao + (size_t)i]));
        metric_defect = s_asym / fmax(1.0, s_scale);
        for (int32_t i = 0; rc == AIM_OK && i < n_mo; ++i) {
            for (int32_t j = 0; j < n_mo; ++j) {
                const double v = gram[(size_t)i * (size_t)n_mo + (size_t)j];
                if (!isfinite(v)) { rc = AIM_ERR_PRECISION; break; }
                metric_defect = fmax(metric_defect, fabs(v - (i == j ? 1.0 : 0.0)));
            }
        }
        if (rc == AIM_OK && metric_defect > metric_tol) rc = AIM_ERR_PRECISION;
    }
    if (rc != AIM_OK) {
        free(CS); free(gram); free(image); free(Ufull); free(bad); free(cross); free(space_defect);
        free(projection_defect); free(frame_projection_defect); free(active_orthogonality_defect);
        free(frame_orthogonality_defect); free(effective_ops); free(effective_frame_ops); free(keep);
        free(selected); free(parent_index_all);
        return rc;
    }

    keep[0] = 1u;
    for (int32_t g = 0; g < n_group_ops && rc == AIM_OK; ++g) {
        rc = gas_stab_eval_op(gs, g, n_mo, orb_space, S, C_mo, CS, image, Ufull,
            &cross[g], &space_defect[g]);
        if (rc != AIM_OK) break;
        /* Reject an operation before forming block polar factors when its raw action already violates a bound that
         * the final induced-action score includes. In particular, a parent operation that mixes GAS blocks can make
         * one compressed block singular; that is a symmetry-space exclusion, not a precision failure for the whole
         * stabilizer. This prefilter is equivalent to the later `bad[g] <= state_tol` test because every term below
         * is a nonnegative lower bound on `bad[g]`. The identity remains mandatory and is checked without this skip. */
        if (g != 0) {
            const double active_space_lower = fmax(1.0, (double)n_active_electrons) *
                sqrt((double)n_act) * space_defect[g];
            const double frame_space_lower = fmax(1.0, n_total_electrons) *
                sqrt((double)n_mo) * space_defect[g];
            const double raw_lower = fmax(fmax(cross[g], space_defect[g]),
                fmax(active_space_lower, frame_space_lower));
            if (!isfinite(raw_lower)) { rc = AIM_ERR_PRECISION; break; }
            if (raw_lower > state_tol) {
                bad[g] = INFINITY;
                keep[g] = 0u;
                continue;
            }
        }
        effective_ops[g] = (double *)calloc((size_t)n_act * (size_t)n_act, sizeof(double));
        effective_frame_ops[g] = (double *)calloc(mm, sizeof(double));
        double *raw_active = (double *)calloc((size_t)n_act * (size_t)n_act, sizeof(double));
        if (!effective_ops[g] || !effective_frame_ops[g] || !raw_active) {
            free(raw_active);
            rc = AIM_ERR_NOMEM;
            break;
        }
        const int32_t frame_polar_rc = gas_stab_block_polar(n_mo, orb_space,
            Ufull, effective_frame_ops[g], &frame_projection_defect[g], &frame_orthogonality_defect[g]);
        if (frame_polar_rc == AIM_ERR_UNSUPPORTED) {
            free(effective_frame_ops[g]);
            effective_frame_ops[g] = NULL;
            free(effective_ops[g]);
            effective_ops[g] = NULL;
            bad[g] = INFINITY;
            keep[g] = 0u;
            free(raw_active);
            continue;
        }
        if (frame_polar_rc != AIM_OK) { free(raw_active); rc = frame_polar_rc; break; }
        for (int32_t p = 0; p < n_act; ++p)
            for (int32_t q = 0; q < n_act; ++q)
                raw_active[(size_t)p * (size_t)n_act + (size_t)q] =
                    Ufull[(size_t)(n_inact + p) * (size_t)n_mo + (size_t)(n_inact + q)];
        const int32_t polar_rc = gas_stab_block_polar(n_act, orb_space + n_inact,
            raw_active, effective_ops[g], &projection_defect[g], &active_orthogonality_defect[g]);
        free(raw_active);
        if (polar_rc == AIM_ERR_UNSUPPORTED) {
            free(effective_ops[g]);
            effective_ops[g] = NULL;
            free(effective_frame_ops[g]);
            effective_frame_ops[g] = NULL;
            bad[g] = INFINITY;
            keep[g] = 0u;
            continue;
        }
        if (polar_rc != AIM_OK) { rc = polar_rc; break; }
        double active_frame_consistency = 0.0;
        for (int32_t p = 0; p < n_act; ++p) for (int32_t q = 0; q < n_act; ++q) {
            const double frame_value = effective_frame_ops[g][(size_t)(n_inact + p) * (size_t)n_mo +
                (size_t)(n_inact + q)];
            const double active_value = effective_ops[g][(size_t)p * (size_t)n_act + (size_t)q];
            if (!isfinite(frame_value) || !isfinite(active_value)) { rc = AIM_ERR_PRECISION; break; }
            active_frame_consistency = fmax(active_frame_consistency, fabs(frame_value - active_value));
        }
        if (rc == AIM_OK && fmax(1.0, n_total_electrons) * active_frame_consistency > state_tol)
            rc = AIM_ERR_PRECISION;
        if (rc != AIM_OK) break;
        const double induced_projection = fmax(1.0, (double)n_active_electrons) *
            (projection_defect[g] + active_orthogonality_defect[g] + sqrt((double)n_act) * space_defect[g]);
        const double induced_frame_projection = fmax(1.0, n_total_electrons) *
            (frame_projection_defect[g] + frame_orthogonality_defect[g] + sqrt((double)n_mo) * space_defect[g]);
        bad[g] = fmax(fmax(fmax(cross[g], space_defect[g]), induced_projection), induced_frame_projection);
        keep[g] = (uint8_t)(g == 0 || (effective_ops[g] && bad[g] <= state_tol));
    }
    if (rc == AIM_OK && (!keep[0] || !effective_ops[0])) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK && gs->sy) gas_keep_closure(gs->sy, keep, bad);

    /* Certify Q_g Q_h = Q_gh on the induced active-electron Fock space. A failed product removes a nonidentity
     * operation and reruns closure; only non-null, independently certified Q matrices can enter the final view. */
    int law_changed = 1;
    for (int pass = 0; rc == AIM_OK && law_changed && pass < 4 * n_group_ops + 4; ++pass) {
        law_changed = 0;
        for (int32_t g = 0; g < n_group_ops && !law_changed && rc == AIM_OK; ++g) {
            if (!keep[g]) continue;
            for (int32_t h = 0; h < n_group_ops && !law_changed && rc == AIM_OK; ++h) {
                if (!keep[h]) continue;
                const int32_t product = gs->sy ? aim_ints_sym_mul(gs->sy, g, h) : 0;
                if (product < 0 || product >= n_group_ops) { rc = AIM_ERR_PRECISION; break; }
                double induced_law = INFINITY, induced_frame_law = INFINITY;
                if (keep[product] && effective_ops[g] && effective_ops[h] && effective_ops[product]) {
                    long double defect2 = 0.0L;
                    const double *Ug = effective_ops[g], *Uh = effective_ops[h], *Up = effective_ops[product];
                    for (int32_t p = 0; p < n_act; ++p)
                        for (int32_t q = 0; q < n_act; ++q) {
                            long double value = 0.0L;
                            for (int32_t k = 0; k < n_act; ++k)
                                value += (long double)Ug[(size_t)p * (size_t)n_act + (size_t)k] *
                                         (long double)Uh[(size_t)k * (size_t)n_act + (size_t)q];
                            const long double delta = value -
                                (long double)Up[(size_t)p * (size_t)n_act + (size_t)q];
                            defect2 += delta * delta;
                        }
                    const double active_law = sqrt((double)defect2) +
                        active_orthogonality_defect[g] +
                        (1.0 + active_orthogonality_defect[g]) * active_orthogonality_defect[h] +
                        active_orthogonality_defect[product];
                    induced_law = fmax(1.0, (double)n_active_electrons) * active_law;
                    defect2 = 0.0L;
                    const double *Fg = effective_frame_ops[g], *Fh = effective_frame_ops[h];
                    const double *Fp = effective_frame_ops[product];
                    if (!Fg || !Fh || !Fp) { rc = AIM_ERR_PRECISION; break; }
                    for (int32_t p = 0; p < n_mo; ++p)
                        for (int32_t q = 0; q < n_mo; ++q) {
                            long double value = 0.0L;
                            for (int32_t k = 0; k < n_mo; ++k)
                                value += (long double)Fg[(size_t)p * (size_t)n_mo + (size_t)k] *
                                         (long double)Fh[(size_t)k * (size_t)n_mo + (size_t)q];
                            const long double delta = value - (long double)Fp[(size_t)p * (size_t)n_mo + (size_t)q];
                            defect2 += delta * delta;
                        }
                    const double frame_law = sqrt((double)defect2) +
                        frame_orthogonality_defect[g] +
                        (1.0 + frame_orthogonality_defect[g]) * frame_orthogonality_defect[h] +
                        frame_orthogonality_defect[product];
                    induced_frame_law = fmax(1.0, n_total_electrons) * frame_law;
                }
                if (isfinite(induced_law) && induced_law <= induced_group_tol &&
                    isfinite(induced_frame_law) && induced_frame_law <= induced_group_tol) continue;
                int32_t drop = -1;
                const int32_t candidates[3] = {g, h, product};
                for (int32_t c = 0; c < 3; ++c) {
                    const int32_t candidate = candidates[c];
                    if (candidate < 0 || candidate >= n_group_ops || candidate == 0 || !keep[candidate]) continue;
                    if (drop < 0 || bad[candidate] > bad[drop] ||
                        (bad[candidate] == bad[drop] && candidate > drop)) drop = candidate;
                }
                if (drop < 0) { rc = AIM_ERR_PRECISION; break; }
                keep[drop] = 0u;
                bad[drop] = INFINITY;
                if (gs->sy) gas_keep_closure(gs->sy, keep, bad);
                law_changed = 1;
            }
        }
    }
    if (rc == AIM_OK && law_changed) rc = AIM_ERR_PRECISION;
    int32_t n_keep = 0;
    for (int32_t g = 0; g < n_group_ops && rc == AIM_OK; ++g) {
        if (keep[g]) selected[n_keep++] = g;
        if (keep[g]) {
            if (n_parent > 1 || gs->parent_geometry_valid) {
                rc = gas_stab_parent_index(gs, g, &parent_index_all[g]);
                if (rc != AIM_OK) break;
            } else parent_index_all[g] = 0;
        }
    }
    if (rc != AIM_OK || n_keep < 1) {
        free(CS); free(gram); free(image); free(Ufull); free(bad); free(cross); free(space_defect);
        free(projection_defect); free(frame_projection_defect);
        free(active_orthogonality_defect); free(frame_orthogonality_defect);
        for (int32_t g = 0; g < n_group_ops; ++g) free(effective_ops[g]);
        for (int32_t g = 0; g < n_group_ops; ++g) free(effective_frame_ops[g]);
        free(effective_ops); free(effective_frame_ops); free(keep);
        free(selected); free(parent_index_all);
        return rc != AIM_OK ? rc : AIM_ERR_UNSUPPORTED;
    }

    size_t n2_active = 0, U_count = 0, U_frame_count = 0, mul_count = 0;
    if (!gas_stab_size_mul((size_t)n_act, (size_t)n_act, &n2_active) ||
        !gas_stab_size_mul((size_t)n_keep, n2_active, &U_count) ||
        !gas_stab_size_mul((size_t)n_keep, mm, &U_frame_count) ||
        !gas_stab_size_mul((size_t)n_keep, (size_t)n_keep, &mul_count) ||
        U_count > SIZE_MAX / sizeof(double) || U_frame_count > SIZE_MAX / sizeof(double) ||
        mul_count > SIZE_MAX / sizeof(int32_t) ||
        (size_t)n_keep > SIZE_MAX / 9u / sizeof(double)) rc = AIM_ERR_RANGE;
    double *U_active = rc == AIM_OK ? (double *)calloc(U_count, sizeof(double)) : NULL;
    double *U_frame = rc == AIM_OK ? (double *)calloc(U_frame_count, sizeof(double)) : NULL;
    double *R = rc == AIM_OK ? (double *)malloc((size_t)n_keep * 9u * sizeof(double)) : NULL;
    int32_t *mul = rc == AIM_OK ? (int32_t *)malloc(mul_count * sizeof(int32_t)) : NULL;
    int32_t *sy_to_selected = rc == AIM_OK ? (int32_t *)malloc((size_t)n_group_ops * sizeof(int32_t)) : NULL;
    int32_t *selected_parent = rc == AIM_OK ? (int32_t *)malloc((size_t)n_keep * sizeof(int32_t)) : NULL;
    if (rc == AIM_OK && (!U_active || !U_frame || !R || !mul || !sy_to_selected || !selected_parent)) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        for (int32_t g = 0; g < n_group_ops; ++g) sy_to_selected[g] = -1;
        for (int32_t a = 0; a < n_keep; ++a) {
            const int32_t g = selected[a];
            sy_to_selected[g] = a;
            selected_parent[a] = parent_index_all[g];
            if (!effective_ops[g]) { rc = AIM_ERR_PRECISION; break; }
            memcpy(U_active + (size_t)a * n2_active, effective_ops[g], n2_active * sizeof(double));
            if (!effective_frame_ops[g]) { rc = AIM_ERR_PRECISION; break; }
            memcpy(U_frame + (size_t)a * mm, effective_frame_ops[g], mm * sizeof(double));
        }
    }
    if (rc == AIM_OK) {
        for (int32_t a = 0; a < n_keep && rc == AIM_OK; ++a) {
            const int32_t ga = selected[a];
            if (gs->sy) rc = aim_ints_sym_op_matrix(gs->sy, ga, R + 9u * (size_t)a);
            else {
                memset(R + 9u * (size_t)a, 0, 9u * sizeof(double));
                R[9u * (size_t)a + 0u] = R[9u * (size_t)a + 4u] = R[9u * (size_t)a + 8u] = 1.0;
            }
            for (int32_t b = 0; b < n_keep && rc == AIM_OK; ++b) {
                const int32_t gb = selected[b];
                const int32_t product = gs->sy ? aim_ints_sym_mul(gs->sy, ga, gb) : 0;
                if (product < 0 || product >= n_group_ops || sy_to_selected[product] < 0) rc = AIM_ERR_UNSUPPORTED;
                else mul[(size_t)a * (size_t)n_keep + (size_t)b] = sy_to_selected[product];
            }
        }
    }

    aim_sym_rep *rep = NULL;
    if (rc == AIM_OK) rc = aim_sym_rep_create(n_keep, mul, R, action_tol, &rep);
    double representation_defect = INFINITY;
    if (rc == AIM_OK) {
        representation_defect = gas_stab_active_representation_defect(n_keep, n_act, mul, U_active);
        if (!isfinite(representation_defect) || representation_defect > action_tol) rc = AIM_ERR_PRECISION;
    }

    char subgroup_label[16] = "C1";
    if (rc == AIM_OK && gs->parent_geometry_valid) {
        uint8_t *parent_keep = (uint8_t *)calloc((size_t)n_parent, sizeof(uint8_t));
        if (!parent_keep) rc = AIM_ERR_NOMEM;
        else {
            for (int32_t a = 0; a < n_keep && rc == AIM_OK; ++a) {
                const int32_t pa = selected_parent[a];
                if (pa < 0 || pa >= n_parent || parent_keep[pa]) { rc = AIM_ERR_UNSUPPORTED; break; }
                parent_keep[pa] = 1u;
                for (int32_t b = 0; b < n_keep; ++b) {
                    const int32_t pb = selected_parent[b];
                    const int32_t pc = selected_parent[mul[(size_t)a * (size_t)n_keep + (size_t)b]];
                    const double geom_defect = gas_stab_parent_product_defect(
                        &gs->parent_geometry, pa, pb, pc, gs->parent_geometry.op_tol, gs->parent_geometry.geom_tol);
                    if (!isfinite(geom_defect) || geom_defect > 1.0) { rc = AIM_ERR_UNSUPPORTED; break; }
                }
            }
            if (rc == AIM_OK) {
                aim_sym_group subgroup;
                rc = aim_sym_group_subset(&gs->parent_geometry, parent_keep, &subgroup);
                if (rc == AIM_OK) {
                    /* This is a finite subgroup of the sampled parent table, never a claim of continuous axial symmetry. */
                    subgroup.is_linear = 0;
                    subgroup.is_axial_exact = 0;
                    aim_sym_assign_label(&subgroup);
                    snprintf(subgroup_label, sizeof(subgroup_label), "%s", subgroup.schoenflies[0] ? subgroup.schoenflies : "C1");
                    aim_sym_group_free(&subgroup);
                }
            }
            free(parent_keep);
        }
    } else if (rc == AIM_OK && n_keep != 1) {
        rc = AIM_ERR_UNSUPPORTED;
    }

    aim_gas_sym_stabilizer *st = NULL;
    if (rc == AIM_OK) {
        st = (aim_gas_sym_stabilizer *)calloc(1u, sizeof(*st));
        if (!st) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        st->rep = rep;
        rep = NULL;
        st->U_all_ops = U_active;
        U_active = NULL;
        st->U_frame_all_ops = U_frame;
        U_frame = NULL;
        st->parent_operation_index = selected_parent;
        selected_parent = NULL;
        st->sym_operation_index = selected;
        selected = NULL;
        st->multiplication_table = mul;
        mul = NULL;
        st->n_ops = n_keep;
        st->n_parent_ops = n_parent;
        st->n_active = n_act;
        st->n_mo = n_mo;
        st->subgroup_order = n_keep;
        st->parent_geometry_is_continuous = gs->parent_geometry_valid &&
            gs->parent_geometry.is_linear && gs->parent_geometry.is_axial_exact;
        st->parent_geometry_order = st->parent_geometry_is_continuous ? -1 : n_parent;
        snprintf(st->subgroup_label, sizeof(st->subgroup_label), "%s", subgroup_label);
        snprintf(st->parent_geometry_group, sizeof(st->parent_geometry_group), "%s",
                 gs->parent_geometry_valid && gs->parent_geometry.schoenflies[0] ?
                     gs->parent_geometry.schoenflies : "C1");
        st->metric_defect = metric_defect;
        st->max_cross_gas_leak = 0.0;
        st->max_space_action_defect = 0.0;
        st->max_action_projection_defect = 0.0;
        st->max_induced_action_projection_bound = 0.0;
        st->max_induced_group_law_bound = 0.0;
        st->max_frame_action_projection_defect = 0.0;
        st->max_induced_frame_action_projection_bound = 0.0;
        st->max_induced_frame_group_law_bound = 0.0;
        st->action_tolerance = state_tol;
        for (int32_t a = 0; a < n_keep; ++a) {
            const int32_t g = st->sym_operation_index[a];
            st->max_cross_gas_leak = fmax(st->max_cross_gas_leak, cross[g]);
            st->max_space_action_defect = fmax(st->max_space_action_defect, space_defect[g]);
            st->max_action_projection_defect = fmax(st->max_action_projection_defect, projection_defect[g]);
            st->max_frame_action_projection_defect = fmax(st->max_frame_action_projection_defect,
                frame_projection_defect[g]);
            st->max_induced_action_projection_bound = fmax(st->max_induced_action_projection_bound,
                fmax(1.0, (double)n_active_electrons) *
                    (projection_defect[g] + active_orthogonality_defect[g] +
                        sqrt((double)n_act) * space_defect[g]));
            st->max_induced_frame_action_projection_bound = fmax(st->max_induced_frame_action_projection_bound,
                fmax(1.0, n_total_electrons) *
                    (frame_projection_defect[g] + frame_orthogonality_defect[g] +
                        sqrt((double)n_mo) * space_defect[g]));
            for (int32_t b = 0; b < n_keep; ++b) {
                const int32_t product = st->multiplication_table[(size_t)a * (size_t)n_keep + (size_t)b];
                if (product < 0 || product >= n_keep) { rc = AIM_ERR_PRECISION; break; }
                long double defect2 = 0.0L;
                const double *Ug = st->U_all_ops + (size_t)a * n2_active;
                const double *Uh = st->U_all_ops + (size_t)b * n2_active;
                const double *Up = st->U_all_ops + (size_t)product * n2_active;
                for (int32_t i = 0; i < n_act; ++i) for (int32_t j = 0; j < n_act; ++j) {
                    long double value = 0.0L;
                    for (int32_t k = 0; k < n_act; ++k)
                        value += (long double)Ug[(size_t)i * (size_t)n_act + (size_t)k] *
                                 (long double)Uh[(size_t)k * (size_t)n_act + (size_t)j];
                    const long double delta = value - (long double)Up[(size_t)i * (size_t)n_act + (size_t)j];
                    defect2 += delta * delta;
                }
                st->max_induced_group_law_bound = fmax(st->max_induced_group_law_bound,
                    fmax(1.0, (double)n_active_electrons) *
                        (sqrt((double)defect2) + active_orthogonality_defect[st->sym_operation_index[a]] +
                         (1.0 + active_orthogonality_defect[st->sym_operation_index[a]]) *
                            active_orthogonality_defect[st->sym_operation_index[b]] +
                         active_orthogonality_defect[st->sym_operation_index[product]]));
                defect2 = 0.0L;
                const double *Fg = st->U_frame_all_ops + (size_t)a * mm;
                const double *Fh = st->U_frame_all_ops + (size_t)b * mm;
                const double *Fp = st->U_frame_all_ops + (size_t)product * mm;
                for (int32_t i = 0; i < n_mo; ++i) for (int32_t j = 0; j < n_mo; ++j) {
                    long double value = 0.0L;
                    for (int32_t k = 0; k < n_mo; ++k)
                        value += (long double)Fg[(size_t)i * (size_t)n_mo + (size_t)k] *
                                 (long double)Fh[(size_t)k * (size_t)n_mo + (size_t)j];
                    const long double delta = value - (long double)Fp[(size_t)i * (size_t)n_mo + (size_t)j];
                    defect2 += delta * delta;
                }
                st->max_induced_frame_group_law_bound = fmax(st->max_induced_frame_group_law_bound,
                    fmax(1.0, n_total_electrons) *
                        (sqrt((double)defect2) + frame_orthogonality_defect[st->sym_operation_index[a]] +
                         (1.0 + frame_orthogonality_defect[st->sym_operation_index[a]]) *
                            frame_orthogonality_defect[st->sym_operation_index[b]] +
                         frame_orthogonality_defect[st->sym_operation_index[product]]));
            }
        }
        st->max_representation_defect = representation_defect;
        st->integral_defect = gs->rep.integral_residual;
        char token[AIM_SYM_REP_IDENTITY_CAP];
        int32_t dim = 0, partners = 0;
        if (rc == AIM_OK) rc = aim_sym_rep_identity(st->rep, 0, st->subgroup_fingerprint, sizeof(st->subgroup_fingerprint),
                                  token, sizeof(token), &dim, &partners);
        if (rc == AIM_OK) *out = st;
    }

    if (rc != AIM_OK) {
        if (st) aim_gas_sym_stabilizer_destroy(st);
        aim_sym_rep_destroy(rep);
        free(U_active);
        free(U_frame);
        free(selected_parent);
    }
    free(CS); free(gram); free(image); free(Ufull); free(bad); free(cross); free(space_defect);
    free(projection_defect); free(frame_projection_defect);
    free(active_orthogonality_defect); free(frame_orthogonality_defect);
    for (int32_t g = 0; g < n_group_ops; ++g) free(effective_ops[g]);
    for (int32_t g = 0; g < n_group_ops; ++g) free(effective_frame_ops[g]);
    free(effective_ops); free(effective_frame_ops); free(keep);
    free(selected); free(parent_index_all); free(R); free(mul); free(sy_to_selected);
    return rc;
}

AIM_INTERNAL int32_t aim_gas_sym_stabilizer_view_get(
    const aim_gas_sym_stabilizer *st, aim_gas_sym_stabilizer_view *view_out)
{
    if (!st || !view_out) return AIM_ERR_ARG;
    memset(view_out, 0, sizeof(*view_out));
    view_out->rep = st->rep;
    view_out->U_all_ops = st->U_all_ops;
    view_out->U_frame_all_ops = st->U_frame_all_ops;
    view_out->parent_operation_index = st->parent_operation_index;
    view_out->sym_operation_index = st->sym_operation_index;
    view_out->multiplication_table = st->multiplication_table;
    view_out->n_ops = st->n_ops;
    view_out->n_parent_ops = st->n_parent_ops;
    view_out->n_active = st->n_active;
    view_out->n_mo = st->n_mo;
    view_out->subgroup_order = st->subgroup_order;
    view_out->parent_geometry_order = st->parent_geometry_order;
    view_out->parent_geometry_is_continuous = st->parent_geometry_is_continuous;
    view_out->subgroup_label = st->subgroup_label;
    view_out->subgroup_fingerprint = st->subgroup_fingerprint;
    view_out->parent_geometry_group = st->parent_geometry_group;
    view_out->metric_defect = st->metric_defect;
    view_out->max_cross_gas_leak = st->max_cross_gas_leak;
    view_out->max_space_action_defect = st->max_space_action_defect;
    view_out->max_representation_defect = st->max_representation_defect;
    view_out->max_action_projection_defect = st->max_action_projection_defect;
    view_out->max_induced_action_projection_bound = st->max_induced_action_projection_bound;
    view_out->max_induced_group_law_bound = st->max_induced_group_law_bound;
    view_out->max_frame_action_projection_defect = st->max_frame_action_projection_defect;
    view_out->max_induced_frame_action_projection_bound = st->max_induced_frame_action_projection_bound;
    view_out->max_induced_frame_group_law_bound = st->max_induced_frame_group_law_bound;
    view_out->action_tolerance = st->action_tolerance;
    view_out->integral_defect = st->integral_defect;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_gas_sym_stabilizer_frame_action_check(
    const aim_gas_sym *gs, const aim_gas_sym_stabilizer_view *view,
    const double *S, int32_t n_mo, int32_t n_inactive, int32_t n_active, int32_t n_electrons,
    const int32_t *orb_space, const double *C_mo,
    const int32_t *group_index, int32_t n_group, double *defect_out)
{
    if (defect_out) *defect_out = 0.0;
    if (!gs || !view || !S || !orb_space || !C_mo || !group_index || !defect_out ||
        n_mo < 1 || n_inactive < 0 || n_active < 1 || n_inactive > n_mo ||
        n_active > n_mo - n_inactive || n_electrons < 1 || n_group < 1 || n_group > view->n_ops ||
        !view->U_all_ops || !view->U_frame_all_ops || !view->sym_operation_index ||
        view->n_active != n_active || view->n_mo != n_mo)
        return AIM_ERR_ARG;
    const double tol = gs->state_tol > 0.0 ? gs->state_tol : 1e-8;
    if (!isfinite(view->action_tolerance) || view->action_tolerance != tol) return AIM_ERR_PRECISION;
    if ((size_t)n_mo > SIZE_MAX / (size_t)n_mo ||
        (size_t)n_mo > SIZE_MAX / (size_t)gs->nao) return AIM_ERR_RANGE;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    const size_t mn = (size_t)n_mo * (size_t)gs->nao;
    if (mm > SIZE_MAX / sizeof(double) || mn > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *CS = (double *)malloc(mn * sizeof(double));
    double *image = (double *)malloc(mn * sizeof(double));
    double *U = (double *)calloc(mm, sizeof(double));
    double *effective_frame = (double *)calloc(mm, sizeof(double));
    double *raw_active = (double *)calloc((size_t)n_active * (size_t)n_active, sizeof(double));
    double *effective_active = (double *)calloc((size_t)n_active * (size_t)n_active, sizeof(double));
    if (!CS || !image || !U || !effective_frame || !raw_active || !effective_active) {
        free(CS); free(image); free(U); free(effective_frame); free(raw_active); free(effective_active);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_dgemm(0, 0, n_mo, gs->nao, gs->nao, 1.0, C_mo, S, 0.0, CS);
    for (int32_t k = 0; k < n_group && rc == AIM_OK; ++k) {
        const int32_t index = group_index[k];
        if (index < 0 || index >= view->n_ops) { rc = AIM_ERR_RANGE; break; }
        double cross = 0.0, space = 0.0;
        rc = gas_stab_eval_op(gs, view->sym_operation_index[index], n_mo, orb_space,
            S, C_mo, CS, image, U, &cross, &space);
        if (rc != AIM_OK) break;
        double frame_projection = 0.0, frame_orthogonality = 0.0;
        rc = gas_stab_block_polar(n_mo, orb_space, U, effective_frame,
            &frame_projection, &frame_orthogonality);
        if (rc != AIM_OK) break;
        for (int32_t p = 0; p < n_active; ++p)
            for (int32_t q = 0; q < n_active; ++q)
                raw_active[(size_t)p * (size_t)n_active + (size_t)q] =
                    U[(size_t)(n_inactive + p) * (size_t)n_mo + (size_t)(n_inactive + q)];
        double projection = 0.0, active_orthogonality = 0.0;
        rc = gas_stab_block_polar(n_active, orb_space + n_inactive,
            raw_active, effective_active, &projection, &active_orthogonality);
        if (rc != AIM_OK) break;
        long double active_difference2 = 0.0L, frame_difference2 = 0.0L;
        double defect = fmax(cross, space);
        const double *active_reference = view->U_all_ops + (size_t)index *
            (size_t)n_active * (size_t)n_active;
        for (int32_t p = 0; p < n_active && rc == AIM_OK; ++p)
            for (int32_t q = 0; q < n_active; ++q) {
                const double current = effective_active[(size_t)p * (size_t)n_active + (size_t)q];
                const double expected = active_reference[(size_t)p * (size_t)n_active + (size_t)q];
                if (!isfinite(current) || !isfinite(expected)) { rc = AIM_ERR_PRECISION; break; }
                const double delta = current - expected;
                active_difference2 += (long double)delta * (long double)delta;
            }
        const double *frame_reference = view->U_frame_all_ops + (size_t)index * mm;
        for (size_t element_index = 0u; element_index < mm && rc == AIM_OK; ++element_index) {
            const double delta = effective_frame[element_index] - frame_reference[element_index];
            if (!isfinite(delta)) { rc = AIM_ERR_PRECISION; break; }
            frame_difference2 += (long double)delta * (long double)delta;
        }
        if (rc == AIM_OK) {
            const double induced_projection = fmax(1.0, (double)n_electrons) *
                (projection + active_orthogonality + sqrt((double)n_active) * space);
            const double induced_frame_projection = fmax(1.0, (double)n_electrons) *
                (frame_projection + frame_orthogonality + sqrt((double)n_mo) * space);
            const double induced_active_frame = fmax(1.0, (double)n_electrons) * sqrt((double)active_difference2);
            const double induced_frame = fmax(1.0, (double)n_electrons) * sqrt((double)frame_difference2);
            defect = fmax(defect, fmax(fmax(induced_projection, induced_active_frame),
                fmax(induced_frame_projection, induced_frame)));
        }
        *defect_out = fmax(*defect_out, defect);
        if (rc == AIM_OK && defect > tol) rc = AIM_ERR_PRECISION;
    }
    free(CS); free(image); free(U); free(effective_frame); free(raw_active); free(effective_active);
    return rc;
}

AIM_INTERNAL void aim_gas_sym_stabilizer_destroy(aim_gas_sym_stabilizer *st)
{
    if (!st) return;
    aim_sym_rep_destroy(st->rep);
    free(st->U_all_ops);
    free(st->U_frame_all_ops);
    free(st->parent_operation_index);
    free(st->sym_operation_index);
    free(st->multiplication_table);
    free(st);
}

AIM_INTERNAL int32_t aim_gas_sym_stabilizer_subset_label(
    const aim_gas_sym *gs, const aim_gas_sym_stabilizer_view *view,
    const int32_t *group_index, int32_t n_group, char *label_out, size_t label_capacity)
{
    if (!gs || !view || !group_index || n_group < 1 || n_group > view->n_ops ||
        !view->parent_operation_index || !label_out || label_capacity < 2u) return AIM_ERR_ARG;
    label_out[0] = '\0';
    if (!gs->parent_geometry_valid || gs->parent_geometry.n_ops < 1) {
        if (n_group != 1) return AIM_ERR_UNSUPPORTED;
        snprintf(label_out, label_capacity, "%s", "C1");
        return AIM_OK;
    }
    const int32_t n_parent = gs->parent_geometry.n_ops;
    uint8_t *keep = (uint8_t *)calloc((size_t)n_parent, sizeof(uint8_t));
    if (!keep) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    int32_t identity_seen = 0;
    for (int32_t k = 0; k < n_group; ++k) {
        const int32_t index = group_index[k];
        if (index < 0 || index >= view->n_ops) { rc = AIM_ERR_RANGE; break; }
        const int32_t parent = view->parent_operation_index[index];
        if (parent < 0 || parent >= n_parent || keep[parent]) { rc = AIM_ERR_UNSUPPORTED; break; }
        keep[parent] = 1u;
        if (parent == 0) identity_seen = 1;
    }
    if (rc == AIM_OK && !identity_seen) rc = AIM_ERR_UNSUPPORTED;
    aim_sym_group subset;
    memset(&subset, 0, sizeof(subset));
    if (rc == AIM_OK) rc = aim_sym_group_subset(&gs->parent_geometry, keep, &subset);
    if (rc == AIM_OK) {
        subset.is_linear = 0;
        subset.is_axial_exact = 0;
        aim_sym_assign_label(&subset);
        const char *name = subset.schoenflies[0] ? subset.schoenflies : "C1";
        const size_t name_len = strlen(name);
        if (name_len >= label_capacity) rc = AIM_ERR_RANGE;
        else memcpy(label_out, name, name_len + 1u);
    }
    if (subset.ops) aim_sym_group_free(&subset);
    free(keep);
    return rc;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_sym_orbital_projector_create(
    const aim_gas_sym *gs, const double *S, int32_t n_mo, int32_t n_inactive, int32_t n_active,
    const int32_t *orb_space, const double *C_mo, const int32_t *sym_operation_index,
    int32_t n_ops, aim_gas_sym_orbital_projector **projector_out, double *defect_out)
{
    if (projector_out) *projector_out = NULL;
    if (defect_out) *defect_out = 0.0;
    if (!projector_out || !gs || gs->nao < 1 || !S || !orb_space || !C_mo || !sym_operation_index ||
        n_mo < 1 || n_inactive < 0 || n_active < 1 || n_inactive > n_mo ||
        n_active > n_mo - n_inactive || n_ops < 1 || n_ops > AIM_SYM_MAX_OPS) return AIM_ERR_ARG;
    const int32_t n_group = gs->sy ? aim_ints_sym_n_ops(gs->sy) : 1;
    if (n_group < 1 || n_group > AIM_SYM_MAX_OPS || n_ops > n_group) return AIM_ERR_UNSUPPORTED;
    if ((size_t)n_mo > SIZE_MAX / (size_t)n_mo ||
        (size_t)n_mo > SIZE_MAX / (size_t)gs->nao) return AIM_ERR_RANGE;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    const size_t mn = (size_t)n_mo * (size_t)gs->nao;
    if (mm > SIZE_MAX / (size_t)n_ops || mm * (size_t)n_ops > SIZE_MAX / sizeof(double) ||
        mn > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    int32_t *op_to_selected = (int32_t *)malloc((size_t)n_group * sizeof(int32_t));
    int32_t *mul = (int32_t *)malloc((size_t)n_ops * (size_t)n_ops * sizeof(int32_t));
    double *CS = (double *)malloc(mn * sizeof(double));
    double *image = (double *)malloc(mn * sizeof(double));
    double *U = (double *)calloc(mm * (size_t)n_ops, sizeof(double));
    if (!op_to_selected || !mul || !CS || !image || !U) {
        free(op_to_selected); free(mul); free(CS); free(image); free(U);
        return AIM_ERR_NOMEM;
    }
    for (int32_t op = 0; op < n_group; ++op) op_to_selected[op] = -1;
    int32_t rc = AIM_OK;
    for (int32_t k = 0; k < n_ops; ++k) {
        const int32_t op = sym_operation_index[k];
        if (op < 0 || op >= n_group || op_to_selected[op] >= 0) { rc = AIM_ERR_UNSUPPORTED; break; }
        op_to_selected[op] = k;
    }
    if (rc == AIM_OK && op_to_selected[0] < 0) rc = AIM_ERR_UNSUPPORTED;
    const double tol = gs->state_tol > 0.0 ? gs->state_tol : 1e-8;
    double max_defect = 0.0;
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, gs->nao, gs->nao, 1.0, C_mo, S, 0.0, CS);
    for (int32_t k = 0; k < n_ops && rc == AIM_OK; ++k) {
        double cross = 0.0, space = 0.0;
        rc = gas_stab_eval_op(gs, sym_operation_index[k], n_mo, orb_space, S, C_mo, CS, image,
            U + (size_t)k * mm, &cross, &space);
        max_defect = fmax(max_defect, fmax(cross, space));
        if (rc == AIM_OK && fmax(cross, space) > tol) rc = AIM_ERR_PRECISION;
    }
    for (int32_t i = 0; i < n_ops && rc == AIM_OK; ++i) for (int32_t j = 0; j < n_ops && rc == AIM_OK; ++j) {
        const int32_t product = gs->sy ? aim_ints_sym_mul(gs->sy,
            sym_operation_index[i], sym_operation_index[j]) : 0;
        if (product < 0 || product >= n_group || op_to_selected[product] < 0) rc = AIM_ERR_UNSUPPORTED;
        else mul[(size_t)i * (size_t)n_ops + (size_t)j] = op_to_selected[product];
    }
    if (rc == AIM_OK) {
        const double action_defect = gas_stab_active_representation_defect(n_ops, n_mo, mul, U);
        max_defect = fmax(max_defect, action_defect);
        if (!isfinite(action_defect) || action_defect > tol) rc = AIM_ERR_PRECISION;
    }
    aim_gas_sym_orbital_projector *projector = NULL;
    if (rc == AIM_OK) {
        projector = (aim_gas_sym_orbital_projector *)calloc(1u, sizeof(*projector));
        if (!projector) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        projector->n_mo = n_mo;
        projector->n_ops = n_ops;
        projector->U_all_ops = U;
        U = NULL;
        *projector_out = projector;
        if (defect_out) *defect_out = max_defect;
    } else {
        aim_gas_sym_orbital_projector_destroy(projector);
    }
    free(op_to_selected); free(mul); free(CS); free(image); free(U);
    return rc;
}

AIM_INTERNAL int32_t aim_gas_sym_stabilizer_orbital_projector_create(
    const aim_gas_sym_stabilizer_view *view, const int32_t *group_index, int32_t n_group,
    aim_gas_sym_orbital_projector **projector_out, double *defect_out)
{
    if (projector_out) *projector_out = NULL;
    if (defect_out) *defect_out = 0.0;
    if (!view || !group_index || !projector_out || !defect_out || view->n_ops < 1 || view->n_mo < 1 ||
        n_group < 1 || n_group > view->n_ops || !view->multiplication_table || !view->U_frame_all_ops)
        return AIM_ERR_ARG;
    if (!isfinite(view->action_tolerance) || view->action_tolerance <= 0.0 ||
        !isfinite(view->max_induced_frame_action_projection_bound) ||
        !isfinite(view->max_induced_frame_group_law_bound) ||
        view->max_induced_frame_action_projection_bound > view->action_tolerance ||
        view->max_induced_frame_group_law_bound > view->action_tolerance) return AIM_ERR_PRECISION;
    if ((size_t)view->n_mo > SIZE_MAX / (size_t)view->n_mo) return AIM_ERR_RANGE;
    const size_t mm = (size_t)view->n_mo * (size_t)view->n_mo;
    if (mm > SIZE_MAX / (size_t)n_group || mm * (size_t)n_group > SIZE_MAX / sizeof(double) ||
        (size_t)view->n_ops > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    int32_t *op_to_selected = (int32_t *)malloc((size_t)view->n_ops * sizeof(int32_t));
    double *U = (double *)calloc(mm * (size_t)n_group, sizeof(double));
    if (!op_to_selected || !U) {
        free(op_to_selected); free(U);
        return AIM_ERR_NOMEM;
    }
    for (int32_t op = 0; op < view->n_ops; ++op) op_to_selected[op] = -1;
    int32_t rc = AIM_OK;
    for (int32_t k = 0; k < n_group && rc == AIM_OK; ++k) {
        const int32_t op = group_index[k];
        if (op < 0 || op >= view->n_ops || op_to_selected[op] >= 0) rc = AIM_ERR_UNSUPPORTED;
        else op_to_selected[op] = k;
    }
    if (rc == AIM_OK && op_to_selected[0] < 0) rc = AIM_ERR_UNSUPPORTED;
    for (int32_t k = 0; k < n_group && rc == AIM_OK; ++k) {
        const int32_t op = group_index[k];
        memcpy(U + (size_t)k * mm, view->U_frame_all_ops + (size_t)op * mm, mm * sizeof(double));
        for (size_t i = 0u; i < mm; ++i) if (!isfinite(U[(size_t)k * mm + i])) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        const double *Uk = U + (size_t)k * mm;
        for (int32_t i = 0; i < view->n_mo && rc == AIM_OK; ++i)
            for (int32_t j = 0; j < view->n_mo; ++j) {
                long double value = 0.0L;
                for (int32_t p = 0; p < view->n_mo; ++p)
                    value += (long double)Uk[(size_t)p * (size_t)view->n_mo + (size_t)i] *
                             (long double)Uk[(size_t)p * (size_t)view->n_mo + (size_t)j];
                if (!isfinite((double)value) || fabs((double)value - (i == j ? 1.0 : 0.0)) >
                    view->action_tolerance) { rc = AIM_ERR_PRECISION; break; }
            }
    }
    for (int32_t i = 0; i < n_group && rc == AIM_OK; ++i)
        for (int32_t j = 0; j < n_group && rc == AIM_OK; ++j) {
            const int32_t source_i = group_index[i], source_j = group_index[j];
            const int32_t product = view->multiplication_table[(size_t)source_i * (size_t)view->n_ops +
                (size_t)source_j];
            if (product < 0 || product >= view->n_ops || op_to_selected[product] < 0) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            const double *Ui = U + (size_t)i * mm;
            const double *Uj = U + (size_t)j * mm;
            const double *Up = U + (size_t)op_to_selected[product] * mm;
            long double defect2 = 0.0L;
            for (int32_t p = 0; p < view->n_mo; ++p)
                for (int32_t q = 0; q < view->n_mo; ++q) {
                    long double value = 0.0L;
                    for (int32_t k = 0; k < view->n_mo; ++k)
                        value += (long double)Ui[(size_t)p * (size_t)view->n_mo + (size_t)k] *
                                 (long double)Uj[(size_t)k * (size_t)view->n_mo + (size_t)q];
                    const long double delta = value - (long double)Up[(size_t)p * (size_t)view->n_mo + (size_t)q];
                    defect2 += delta * delta;
                }
            if (!isfinite((double)defect2) || sqrt((double)defect2) > view->action_tolerance)
                rc = AIM_ERR_PRECISION;
        }
    aim_gas_sym_orbital_projector *projector = NULL;
    if (rc == AIM_OK) {
        projector = (aim_gas_sym_orbital_projector *)calloc(1u, sizeof(*projector));
        if (!projector) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        projector->n_mo = view->n_mo;
        projector->n_ops = n_group;
        projector->U_all_ops = U;
        U = NULL;
        *projector_out = projector;
        *defect_out = fmax(view->max_induced_frame_action_projection_bound,
            view->max_induced_frame_group_law_bound);
    } else {
        aim_gas_sym_orbital_projector_destroy(projector);
    }
    free(op_to_selected); free(U);
    return rc;
}

AIM_INTERNAL int32_t aim_gas_sym_orbital_projector_apply(
    const aim_gas_sym_orbital_projector *projector, double *K_mo)
{
    if (!projector || !K_mo || projector->n_mo < 1 || projector->n_ops < 1 ||
        !projector->U_all_ops) return AIM_ERR_ARG;
    const int32_t m = projector->n_mo;
    if ((size_t)m > SIZE_MAX / (size_t)m) return AIM_ERR_RANGE;
    const size_t mm = (size_t)m * (size_t)m;
    if (mm > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *acc = (double *)calloc(mm, sizeof(double));
    double *tmp = (double *)calloc(mm, sizeof(double));
    double *image = (double *)calloc(mm, sizeof(double));
    if (!acc || !tmp || !image) { free(acc); free(tmp); free(image); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    for (int32_t op = 0; op < projector->n_ops && rc == AIM_OK; ++op) {
        const double *U = projector->U_all_ops + (size_t)op * mm;
        rc = aim_dgemm(0, 0, m, m, m, 1.0, U, K_mo, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, m, 1.0, tmp, U, 0.0, image);
        if (rc == AIM_OK) for (size_t k = 0u; k < mm; ++k) acc[k] += image[k];
    }
    if (rc == AIM_OK) {
        const double inv = 1.0 / (double)projector->n_ops;
        for (size_t k = 0u; k < mm; ++k) K_mo[k] = acc[k] * inv;
    }
    free(acc); free(tmp); free(image);
    return rc;
}

AIM_INTERNAL void aim_gas_sym_orbital_projector_destroy(aim_gas_sym_orbital_projector *projector)
{
    if (!projector) return;
    free(projector->U_all_ops);
    free(projector);
}

typedef struct gas_ws {
    int32_t  h;            /* order of A */
    double  *SC;           /* [m * nao] C S */
    double  *TC[8];        /* [m * nao] the images of the orbitals under the elements of A */
    double  *U[8];         /* [m * m] their matrices */
} gas_ws;

static void gas_ws_free(gas_ws *ws)
{
    free(ws->SC);
    for (int e = 0; e < 8; ++e) { free(ws->TC[e]); free(ws->U[e]); }
    memset(ws, 0, sizeof(*ws));
}

/* SC = C S, the images of the orbitals under the elements of A and their matrices U = SC TC^t */
static int32_t gas_ws_fill(const aim_gas_sym *gs, const double *S, int32_t m, const double *C, gas_ws *ws)
{
    const int32_t nao = gs->nao;
    const size_t mn = (size_t)m * (size_t)nao, mm = (size_t)m * (size_t)m;
    free(ws->SC);
    ws->SC = (double *)malloc(mn * sizeof(double));
    if (!ws->SC) return AIM_ERR_NOMEM;
    int32_t rc = aim_dgemm(0, 0, m, nao, nao, 1.0, C, S, 0.0, ws->SC);
    for (int32_t e = 1; e < ws->h && rc == AIM_OK; ++e) {
        free(ws->TC[e]); free(ws->U[e]);
        ws->TC[e] = (double *)malloc(mn * sizeof(double));
        ws->U[e] = (double *)malloc(mm * sizeof(double));
        if (!ws->TC[e] || !ws->U[e]) return AIM_ERR_NOMEM;
        rc = aim_ints_sym_ao_image(gs->sy, gs->elem_op[e], m, C, ws->TC[e]);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, nao, 1.0, ws->SC, ws->TC[e], 0.0, ws->U[e]);
    }
    return rc;
}

/* the AO vector (1/h) sum_e chi_gamma(e) T(e) c_i, the projection of orbital i on the irrep gamma */
static void gas_project(const gas_ws *ws, const double *C, int32_t nao, int32_t i, int32_t gamma, double *z)
{
    const double *ci = C + (size_t)i * (size_t)nao;
    for (int32_t mu = 0; mu < nao; ++mu) z[mu] = ci[mu];
    for (int32_t e = 1; e < ws->h; ++e) {
        const double chi = (double)gas_chi(gamma, e);
        const double *te = ws->TC[e] + (size_t)i * (size_t)nao;
        for (int32_t mu = 0; mu < nao; ++mu) z[mu] += chi * te[mu];
    }
    const double inv = 1.0 / (double)ws->h;
    for (int32_t mu = 0; mu < nao; ++mu) z[mu] *= inv;
}

/* the residuals of the orbitals C against the labels: U diagonal (+-1 as the label says), and orthonormality */
static int32_t gas_residuals(const aim_gas_sym *gs, const double *S, int32_t m, const double *C, const int32_t *irrep, gas_ws *ws,
                             double *u_off, double *u_diag, double *orth)
{
    const int32_t nao = gs->nao;
    int32_t rc = gas_ws_fill(gs, S, m, C, ws);
    if (rc != AIM_OK) return rc;
    double off = 0.0, dg = 0.0;
    for (int32_t e = 1; e < ws->h; ++e) {
        for (int32_t p = 0; p < m; ++p) {
            for (int32_t q = 0; q < m; ++q) {
                const double u = ws->U[e][(size_t)p * (size_t)m + (size_t)q];
                if (p == q) {
                    const double d = fabs(u - (double)gas_chi(irrep[p], e));
                    if (!(d <= dg)) dg = d;
                } else if (!(fabs(u) <= off)) {
                    off = fabs(u);
                }
            }
        }
    }
    double *O = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    if (!O) return AIM_ERR_NOMEM;
    rc = aim_dgemm(0, 1, m, m, nao, 1.0, ws->SC, C, 0.0, O);
    double ob = 0.0;
    for (int32_t p = 0; rc == AIM_OK && p < m; ++p) {
        for (int32_t q = 0; q < m; ++q) {
            const double d = fabs(O[(size_t)p * (size_t)m + (size_t)q] - (p == q ? 1.0 : 0.0));
            if (!(d <= ob)) ob = d;
        }
    }
    free(O);
    *u_off = off; *u_diag = dg; *orth = ob;
    return rc;
}

/* The orbitals vecs [nI * nao] (rows) with the irreps gamma[nI] they belong to, replaced by the exact projections on those
 * irreps, P_gamma c = (1/h) sum_e chi_gamma(e) T(e) c, and orthonormalised within each irrep symmetrically in the S metric
 * (the projections of different irreps are orthogonal). out [nI * nao]. A change of the orbitals by the noise they carry, or
 * nothing when they are exact. */
static int32_t gas_polish(const aim_gas_sym *gs, const double *S, int32_t nI, const double *vecs, const int32_t *gamma, double *out)
{
    const int32_t nao = gs->nao, h = gs->n_elem;
    const size_t cnt = (size_t)nI * (size_t)nao;
    int32_t rc = AIM_OK;
    double *Z = (double *)malloc(cnt * sizeof(double));
    double *SZ = (double *)malloc(cnt * sizeof(double));
    double *TC = (double *)malloc(cnt * sizeof(double));
    int32_t *which = (int32_t *)malloc((size_t)nI * sizeof(int32_t));
    if (!Z || !SZ || !TC || !which) { free(Z); free(SZ); free(TC); free(which); return AIM_ERR_NOMEM; }
    memcpy(Z, vecs, cnt * sizeof(double));
    for (int32_t e = 1; e < h && rc == AIM_OK; ++e) {
        rc = aim_ints_sym_ao_image(gs->sy, gs->elem_op[e], nI, vecs, TC);
        for (int32_t a = 0; rc == AIM_OK && a < nI; ++a) {
            const double chi = (double)gas_chi(gamma[a], e);
            double *za = Z + (size_t)a * (size_t)nao;
            const double *ta = TC + (size_t)a * (size_t)nao;
            for (int32_t mu = 0; mu < nao; ++mu) za[mu] += chi * ta[mu];
        }
    }
    for (size_t i = 0; rc == AIM_OK && i < cnt; ++i) Z[i] /= (double)h;
    for (int32_t a = 0; rc == AIM_OK && a < nI; ++a) {
        rc = aim_dgemv(0, nao, nao, 1.0, S, Z + (size_t)a * (size_t)nao, 0.0, SZ + (size_t)a * (size_t)nao);
    }
    for (int32_t g = 0; g < h && rc == AIM_OK; ++g) {
        int32_t k = 0;
        for (int32_t a = 0; a < nI; ++a) if (gamma[a] == g) which[k++] = a;
        if (k == 0) continue;
        double *G = (double *)malloc((size_t)k * (size_t)k * sizeof(double));
        double *ev = (double *)malloc((size_t)k * sizeof(double));
        double *V = (double *)malloc((size_t)k * (size_t)k * sizeof(double));
        if (!G || !ev || !V) rc = AIM_ERR_NOMEM;
        for (int32_t p = 0; rc == AIM_OK && p < k; ++p) {
            for (int32_t q = 0; q < k && rc == AIM_OK; ++q) {
                double d = 0.0;
                rc = aim_ddot(nao, Z + (size_t)which[p] * (size_t)nao, SZ + (size_t)which[q] * (size_t)nao, &d);
                G[(size_t)p * (size_t)k + (size_t)q] = d;
            }
        }
        if (rc == AIM_OK) rc = aim_dsyev(k, G, ev, V);
        if (rc == AIM_OK && !(ev[0] > 1e-4)) rc = AIM_ERR_UNSUPPORTED;
        for (int32_t j = 0; rc == AIM_OK && j < k; ++j) {
            double *dst = out + (size_t)which[j] * (size_t)nao;
            for (int32_t mu = 0; mu < nao; ++mu) dst[mu] = 0.0;
            for (int32_t p = 0; p < k; ++p) {
                /* X[p][j] of G^{-1/2} = V diag(ev^{-1/2}) V^t */
                double x = 0.0;
                for (int32_t r = 0; r < k; ++r) x += V[(size_t)p * (size_t)k + (size_t)r] * V[(size_t)j * (size_t)k + (size_t)r] / sqrt(ev[r]);
                const double *zp = Z + (size_t)which[p] * (size_t)nao;
                for (int32_t mu = 0; mu < nao; ++mu) dst[mu] += x * zp[mu];
            }
        }
        free(G); free(ev); free(V);
    }
    free(Z); free(SZ); free(TC); free(which);
    return rc;
}

/* The orbitals of one space that are mixed between irreps (the members of a degenerate multiplet in an orientation that A does
 * not share): B[nB], with the matrices U_e of the elements of A on the current orbitals (ws) and their weights w on the irreps.
 * The joint eigenvectors of the commuting involutions, M = sum_j 2^j U(g_j) over the generators, whose eigenvalue
 * is different for every irrep, are the orbitals of definite irreps; they replace the mixed ones (slot by slot, each new orbital in the
 * slot of the old one it resembles most) and are then made exact by gas_polish. */
static int32_t gas_adapt_mixed(const aim_gas_sym *gs, const double *S, int32_t m, const double *w, const gas_ws *ws, const int32_t *B,
                               int32_t nB, double *C, int32_t *irrep)
{
    const int32_t nao = gs->nao, h = ws->h;
    double lambda[8], kappa[8];
    int32_t quota[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    /* the generators (the elements e = 1, 2, 4) with the weights 1, 2, 4: the eigenvalue of an irrep is sum_j +-2^j, which is
     * different for every irrep (odd integers apart by two) */
    for (int32_t e = 1; e < h; ++e) kappa[e] = ((e & (e - 1)) == 0) ? (double)e : 0.0;
    for (int32_t g = 0; g < h; ++g) {
        lambda[g] = 0.0;
        for (int32_t e = 1; e < h; ++e) lambda[g] += kappa[e] * (double)gas_chi(g, e);
        double sum = 0.0;
        for (int32_t a = 0; a < nB; ++a) sum += w[(size_t)g * (size_t)m + (size_t)B[a]];
        quota[g] = (int32_t)floor(sum + 0.5);
        if (fabs(sum - (double)quota[g]) > 1e-3) return AIM_ERR_UNSUPPORTED;
    }
    int32_t rc = AIM_OK;
    const size_t nb2 = (size_t)nB * (size_t)nB, cnt = (size_t)nB * (size_t)nao;
    double *M = (double *)calloc(nb2, sizeof(double)), *ev = (double *)malloc((size_t)nB * sizeof(double));
    double *Y = (double *)malloc(nb2 * sizeof(double)), *rows = (double *)malloc(cnt * sizeof(double));
    double *newC = (double *)malloc(cnt * sizeof(double)), *outC = (double *)malloc(cnt * sizeof(double));
    int32_t *gam = (int32_t *)malloc((size_t)nB * sizeof(int32_t)), *slot = (int32_t *)malloc((size_t)nB * sizeof(int32_t));
    uint8_t *used = (uint8_t *)calloc((size_t)nB, 1u);
    if (!M || !ev || !Y || !rows || !newC || !outC || !gam || !slot || !used) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < nB; ++p) {
            memcpy(rows + (size_t)p * (size_t)nao, C + (size_t)B[p] * (size_t)nao, (size_t)nao * sizeof(double));
            for (int32_t q = 0; q < nB; ++q) {
                double acc = 0.0;
                for (int32_t e = 1; e < h; ++e) acc += kappa[e] * 0.5 * (ws->U[e][(size_t)B[p] * (size_t)m + (size_t)B[q]] + ws->U[e][(size_t)B[q] * (size_t)m + (size_t)B[p]]);
                M[(size_t)p * (size_t)nB + (size_t)q] = acc;
            }
        }
        rc = aim_dsyev(nB, M, ev, Y);
    }
    int32_t got[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    for (int32_t j = 0; rc == AIM_OK && j < nB; ++j) {
        int32_t gb = 0;
        for (int32_t g = 1; g < h; ++g) if (fabs(ev[j] - lambda[g]) < fabs(ev[j] - lambda[gb])) gb = g;
        if (fabs(ev[j] - lambda[gb]) > 0.05) rc = AIM_ERR_UNSUPPORTED;
        gam[j] = gb;
        ++got[gb];
    }
    for (int32_t g = 0; rc == AIM_OK && g < h; ++g) if (got[g] != quota[g]) rc = AIM_ERR_UNSUPPORTED;
    if (rc == AIM_OK) {
        /* the new orbital j = sum_p Y[p][j] (old orbital p) */
        rc = aim_dgemm(1, 0, nB, nao, nB, 1.0, Y, rows, 0.0, newC);
    }
    if (rc == AIM_OK) rc = gas_polish(gs, S, nB, newC, gam, outC);
    if (rc == AIM_OK) {
        /* the slots: the new orbital j goes to the unused slot p with the largest |Y[p][j]| (the old orbital it resembles most) */
        for (int32_t j = 0; j < nB; ++j) {
            int32_t pb = -1;
            for (int32_t p = 0; p < nB; ++p) {
                if (used[p]) continue;
                if (pb < 0 || fabs(Y[(size_t)p * (size_t)nB + (size_t)j]) > fabs(Y[(size_t)pb * (size_t)nB + (size_t)j])) pb = p;
            }
            used[pb] = 1;
            slot[j] = pb;
        }
        for (int32_t j = 0; j < nB; ++j) {
            memcpy(C + (size_t)B[slot[j]] * (size_t)nao, outC + (size_t)j * (size_t)nao, (size_t)nao * sizeof(double));
            irrep[B[slot[j]]] = gam[j];
        }
    }
    free(M); free(ev); free(Y); free(rows); free(newC); free(outC); free(gam); free(slot); free(used);
    return rc;
}

/* The AO densities D [n_dm * nao * nao] (the alpha and beta densities of a determinant seed), each projected onto its part that is
 * invariant under the largest subgroup of the group of the integrals under which all of them are invariant to the state tolerance
 * (relative to the largest element): D -> (1/|H|) sum_{g in H} T(g) D T(g)^t. *n_ops_out is the order of that subgroup (1: nothing
 * to project on, D is left alone) and *change_out the largest element that the projection changed, relative to the largest element
 * of D. A seed that is symmetric only to its own convergence has this much asymmetry in its density; the projection is the
 * symmetric density that the asymmetry is noise of. Without the group, D is left alone. */
AIM_INTERNAL int32_t aim_gas_sym_symmetrize_densities(
    const aim_gas_sym *gs, int32_t n_dm, double *D, int32_t *n_ops_out, double *change_out)
{
    if (!gs || !D || n_dm < 1 || !n_ops_out || !change_out) return AIM_ERR_ARG;
    *n_ops_out = 1;
    *change_out = 0.0;
    if (!gs->sy || gs->nao < 1) return AIM_OK;
    const size_t nn = (size_t)gs->nao * (size_t)gs->nao;
    if ((size_t)n_dm > SIZE_MAX / nn / sizeof(double)) return AIM_ERR_RANGE;
    const double tol = gs->state_tol > 0.0 ? gs->state_tol : 1e-8;
    uint8_t active[AIM_SYM_MAX_OPS];
    memset(active, 0, sizeof(active));
    double defect = 0.0;
    const int32_t n_active = aim_ints_sym_select(gs->sy, n_dm, D, tol, active, &defect);
    if (n_active < 0) return n_active;
    if (n_active <= 1) return AIM_OK;
    double *before = (double *)malloc((size_t)n_dm * nn * sizeof(double));
    if (!before) return AIM_ERR_NOMEM;
    memcpy(before, D, (size_t)n_dm * nn * sizeof(double));
    int32_t rc = aim_ints_sym_project_density(gs->sy, active, n_dm, D);
    double scale = 1.0, change = 0.0;
    for (size_t i = 0u; rc == AIM_OK && i < (size_t)n_dm * nn; ++i) {
        scale = fmax(scale, fabs(before[i]));
        change = fmax(change, fabs(D[i] - before[i]));
    }
    if (rc != AIM_OK) memcpy(D, before, (size_t)n_dm * nn * sizeof(double));
    free(before);
    if (rc != AIM_OK) return rc;
    *n_ops_out = n_active;
    *change_out = change / scale;
    return AIM_OK;
}

/* The rows C [m * nao] adapted, as one space, to the irreps of the largest Abelian subgroup of the group of the integrals, as a
 * trial: the rows that carry the noise of a seed (an admixture of another irrep up to a few hundredths) are replaced by their
 * projections and orthonormalised within each irrep, the members of a multiplet in an orientation the subgroup does not share are
 * rotated to one it does, and the rows are restored when that does not verify. The labels, counts and note that the adaptation of
 * the run itself sets are left exactly as they were: this is a preparation of the seed, not the adaptation of the spaces. */
AIM_INTERNAL int32_t aim_gas_sym_clean_rows(aim_gas_sym *gs, const double *S, int32_t m, double *C)
{
    if (!gs || !S || !C || m < 1) return AIM_ERR_ARG;
    if (!gs->sy) return AIM_OK;
    int32_t *one_space = (int32_t *)calloc((size_t)m, sizeof(int32_t));
    if (!one_space) return AIM_ERR_NOMEM;
    const aim_gas_sym saved = *gs;
    gs->irrep = NULL; /* the adaptation frees the labels it replaces; the saved ones are restored below */
    const int32_t rc = aim_gas_sym_adapt(gs, S, m, m, 0, one_space, C);
    free(gs->irrep);
    *gs = saved;
    free(one_space);
    return rc;
}

/* The closure of a partition into orbital spaces under the group of the integrals, measured as aim_gas_sym_adapt measures it
 * but without adapting anything: of the n_ops operations, n_closed leave every space closed to the state tolerance (the
 * identity included, and the product of two of them is one of them), and dropped_leak is the largest element of U(g) between
 * orbitals of different spaces among the operations that do not. A leak at the level of the noise of a seed (below 1e-2, say)
 * says that the supplied orbitals are a poor basis of spaces that a better basis would keep closed; a leak of order one
 * says that a multiplet is split between two spaces. Without the group: one operation, closed, leak zero. */
AIM_INTERNAL int32_t aim_gas_sym_partition_closure(
    const aim_gas_sym *gs, const double *S, int32_t m, int32_t n_inact, int32_t n_act, const int32_t *orb_space,
    const double *C, int32_t *n_ops_out, int32_t *n_closed_out, double *dropped_leak_out)
{
    if (!n_ops_out || !n_closed_out || !dropped_leak_out) return AIM_ERR_ARG;
    *n_ops_out = 1;
    *n_closed_out = 1;
    *dropped_leak_out = 0.0;
    if (!gs || !S || !orb_space || !C || m < 1 || n_inact < 0 || n_act < 0 || n_inact + n_act > m) return AIM_ERR_ARG;
    if (!gs->sy) return AIM_OK;
    const int32_t nao = gs->nao, n_ops = aim_ints_sym_n_ops(gs->sy), nb = n_inact + n_act;
    if (n_ops < 1 || n_ops > AIM_SYM_MAX_OPS) return AIM_ERR_UNSUPPORTED;
    *n_ops_out = n_ops;
    if (nb < 1) { *n_closed_out = n_ops; return AIM_OK; }
    if ((size_t)m > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    const double tol = gs->state_tol > 0.0 ? gs->state_tol : 1e-8;
    double *SC = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    double *TCb = (double *)malloc((size_t)nb * (size_t)nao * sizeof(double));
    double *Ucols = (double *)malloc((size_t)m * (size_t)nb * sizeof(double));
    if (!SC || !TCb || !Ucols) { free(SC); free(TCb); free(Ucols); return AIM_ERR_NOMEM; }
    uint8_t keep[AIM_SYM_MAX_OPS];
    double leak[AIM_SYM_MAX_OPS];
    memset(keep, 0, sizeof(keep));
    memset(leak, 0, sizeof(leak));
    keep[0] = 1;
    int32_t rc = aim_dgemm(0, 0, m, nao, nao, 1.0, C, S, 0.0, SC);
    for (int32_t k = 1; k < n_ops && rc == AIM_OK; ++k) {
        rc = aim_ints_sym_ao_image(gs->sy, k, nb, C, TCb);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, nb, nao, 1.0, SC, TCb, 0.0, Ucols);
        double lk = 0.0;
        for (int32_t p = 0; rc == AIM_OK && p < m; ++p)
            for (int32_t q = 0; q < nb; ++q)
                if (orb_space[p] != orb_space[q]) lk = fmax(lk, fabs(Ucols[(size_t)p * (size_t)nb + (size_t)q]));
        leak[k] = lk;
        keep[k] = (uint8_t)(lk <= tol);
    }
    free(SC); free(TCb); free(Ucols);
    if (rc != AIM_OK) return rc;
    gas_keep_closure(gs->sy, keep, leak);
    int32_t n_closed = 0;
    double dropped = 0.0;
    for (int32_t k = 0; k < n_ops; ++k) {
        n_closed += keep[k] ? 1 : 0;
        if (!keep[k] && isfinite(leak[k])) dropped = fmax(dropped, leak[k]);
    }
    *n_closed_out = n_closed;
    *dropped_leak_out = dropped;
    return AIM_OK;
}

/* Adapts the orbitals C [m * nao] (rows) of the orbital spaces orb_space[m] (the inactive, each GAS space, the secondary orbitals)
 * to the irreps of the Abelian subgroup A of the operations under which every space is closed, and labels them. The orbitals
 * that are of one irrep to AIM_GAS_PURE_TOL are not touched; the others are replaced by their projections (the members of a
 * degenerate pair, or the noise of a seed that is symmetric only to its convergence). The result is verified (U diagonal, the
 * orbitals orthonormal) and the orbitals restored if it does not hold; the report says why. */
AIM_INTERNAL int32_t aim_gas_sym_adapt(
    aim_gas_sym *gs, const double *S, int32_t m, int32_t n_inact, int32_t n_act, const int32_t *orb_space, double *C)
{
    if (!gs || !S || !orb_space || !C || m < 1) return AIM_ERR_ARG;
    aim_gasscf_sym_report *rep = &gs->rep;
    if (!gs->sy) return AIM_OK;
    const int32_t nao = gs->nao, n_ops = aim_ints_sym_n_ops(gs->sy), nb = n_inact + n_act;
    const size_t mn = (size_t)m * (size_t)nao;
    const double tol = gs->state_tol > 0.0 ? gs->state_tol : 1e-8;
    int32_t rc = AIM_OK;
    gas_ws ws;
    memset(&ws, 0, sizeof(ws));
    double *C0 = (double *)malloc(mn * sizeof(double));
    double *TCb = (double *)malloc((size_t)(nb > 0 ? nb : 1) * (size_t)nao * sizeof(double));
    double *Ucols = (double *)malloc((size_t)m * (size_t)(nb > 0 ? nb : 1) * sizeof(double));
    double *SC = (double *)malloc(mn * sizeof(double));
    if (!C0 || !TCb || !Ucols || !SC) { free(C0); free(TCb); free(Ucols); free(SC); return AIM_ERR_NOMEM; }
    memcpy(C0, C, mn * sizeof(double));
    /* the operations under which every space is closed: the image of an orbital of the inactive or an active space has no
     * component on another space (the secondary space is then closed too, as the complement) */
    uint8_t keep[AIM_SYM_MAX_OPS];
    double leak[AIM_SYM_MAX_OPS];
    memset(keep, 0, sizeof(keep));
    memset(leak, 0, sizeof(leak));
    keep[0] = 1;
    rc = aim_dgemm(0, 0, m, nao, nao, 1.0, C, S, 0.0, SC);
    for (int32_t k = 1; k < n_ops && rc == AIM_OK && k < AIM_SYM_MAX_OPS; ++k) {
        rc = aim_ints_sym_ao_image(gs->sy, k, nb, C, TCb);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, nb, nao, 1.0, SC, TCb, 0.0, Ucols);
        double lk = 0.0;
        for (int32_t p = 0; rc == AIM_OK && p < m; ++p) {
            for (int32_t q = 0; q < nb; ++q) {
                if (orb_space[p] != orb_space[q]) lk = fmax(lk, fabs(Ucols[(size_t)p * (size_t)nb + (size_t)q]));
            }
        }
        leak[k] = lk;
        keep[k] = (uint8_t)(lk <= tol);
    }
    free(TCb); free(Ucols); free(SC);
    if (rc != AIM_OK) { free(C0); return rc; }
    gas_keep_closure(gs->sy, keep, leak);
    int32_t n_closed = 0;
    double worst_leak = INFINITY; /* the nearest miss: the smallest leak among the operations that were dropped */
    for (int32_t k = 0; k < n_ops; ++k) {
        n_closed += keep[k] ? 1 : 0;
        if (!keep[k] && leak[k] < worst_leak) worst_leak = leak[k];
    }
    rep->n_closed = n_closed;
    memcpy(gs->keep_ops, keep, sizeof(gs->keep_ops));
    gs->n_keep = n_closed;
    int32_t elem_op[8];
    const int32_t h = gas_find_abelian(gs->sy, keep, elem_op);
    if (h < 2) {
        snprintf(rep->note, sizeof(rep->note),
                 "no operation of the group leaves the orbital spaces closed to %.0e (the nearest miss is %.1e): the orbitals are not labelled",
                 tol, worst_leak);
        free(C0);
        return AIM_OK;
    }
    const size_t irrep_capacity = sizeof(rep->irrep_name) / sizeof(rep->irrep_name[0]);
    if ((size_t)h > irrep_capacity) {
        free(C0);
        return AIM_ERR_RANGE;
    }
    gs->n_elem = h;
    gs->n_gen = (h == 2) ? 1 : (h == 4 ? 2 : 3);
    memcpy(gs->elem_op, elem_op, sizeof(elem_op));
    memset(gs->act_A, 0, sizeof(gs->act_A));
    for (int32_t e = 0; e < h; ++e) gs->act_A[elem_op[e]] = 1;
    gas_abel ab;
    gas_abel_describe(gs->sy, elem_op, h, &ab, rep->abelian, sizeof(rep->abelian));
    rep->order_abelian = h;
    rep->n_irrep = h;
    for (int32_t g = 0; g < h && (size_t)g < irrep_capacity; ++g)
        gas_irrep_name(&ab, g, rep->irrep_name[g], sizeof(rep->irrep_name[g]));

    ws.h = h;
    rc = gas_ws_fill(gs, S, m, C, &ws);
    double *w = (double *)malloc((size_t)h * (size_t)m * sizeof(double));
    int32_t *irrep = (int32_t *)calloc((size_t)m, sizeof(int32_t));
    int32_t *idx = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    int32_t *imp = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    int32_t *mix = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    double *z = (double *)malloc((size_t)nao * sizeof(double));
    if (rc == AIM_OK && (!w || !irrep || !idx || !imp || !mix || !z)) rc = AIM_ERR_NOMEM;
    int32_t n_adapted = 0;
    if (rc == AIM_OK) {
        for (int32_t g = 0; g < h; ++g) {
            for (int32_t i = 0; i < m; ++i) {
                double acc = 1.0;
                for (int32_t e = 1; e < h; ++e) acc += (double)gas_chi(g, e) * ws.U[e][(size_t)i * (size_t)m + (size_t)i];
                w[(size_t)g * (size_t)m + (size_t)i] = acc / (double)h;
            }
        }
        /* the spaces, one by one, in the order of their first orbital */
        uint8_t *done = (uint8_t *)calloc((size_t)m, 1u);
        if (!done) rc = AIM_ERR_NOMEM;
        for (int32_t first = 0; first < m && rc == AIM_OK; ++first) {
            if (done[first]) continue;
            int32_t nS = 0, nI = 0;
            for (int32_t i = first; i < m; ++i) {
                if (orb_space[i] != orb_space[first]) continue;
                idx[nS++] = i;
                done[i] = 1;
            }
            int32_t nMix = 0;
            for (int32_t a = 0; a < nS; ++a) {
                const int32_t i = idx[a];
                int32_t gbest = 0;
                for (int32_t g = 1; g < h; ++g) if (w[(size_t)g * (size_t)m + (size_t)i] > w[(size_t)gbest * (size_t)m + (size_t)i]) gbest = g;
                gas_project(&ws, C, nao, i, gbest, z);
                double amp = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) amp = fmax(amp, fabs(z[mu] - C[(size_t)i * (size_t)nao + (size_t)mu]));
                irrep[i] = gbest;
                if (amp <= AIM_GAS_PURE_TOL) continue;
                /* nearly of one irrep (the noise of the seed): projected where it is; mixed (a member of a degenerate multiplet): rotated */
                if (w[(size_t)gbest * (size_t)m + (size_t)i] >= 1.0 - 1e-3) imp[nI++] = i;
                else mix[nMix++] = i;
            }
            if (nI > 0) {
                double *vec = (double *)malloc((size_t)nI * (size_t)nao * sizeof(double));
                double *res = (double *)malloc((size_t)nI * (size_t)nao * sizeof(double));
                int32_t *gam = (int32_t *)malloc((size_t)nI * sizeof(int32_t));
                if (!vec || !res || !gam) rc = AIM_ERR_NOMEM;
                for (int32_t a = 0; rc == AIM_OK && a < nI; ++a) {
                    memcpy(vec + (size_t)a * (size_t)nao, C + (size_t)imp[a] * (size_t)nao, (size_t)nao * sizeof(double));
                    gam[a] = irrep[imp[a]];
                }
                if (rc == AIM_OK) rc = gas_polish(gs, S, nI, vec, gam, res);
                for (int32_t a = 0; rc == AIM_OK && a < nI; ++a) memcpy(C + (size_t)imp[a] * (size_t)nao, res + (size_t)a * (size_t)nao, (size_t)nao * sizeof(double));
                free(vec); free(res); free(gam);
                n_adapted += nI;
            }
            if (nMix > 0 && rc == AIM_OK) {
                rc = gas_adapt_mixed(gs, S, m, w, &ws, mix, nMix, C, irrep);
                n_adapted += nMix;
            }
        }
        free(done);
    }
    double u_off = 0.0, u_diag = 0.0, orth = 0.0;
    if (rc == AIM_OK) rc = gas_residuals(gs, S, m, C, irrep, &ws, &u_off, &u_diag, &orth);
    if (rc == AIM_OK && (!(u_off <= AIM_GAS_ADAPT_TOL) || !(u_diag <= AIM_GAS_ADAPT_TOL) || !(orth <= AIM_GAS_ADAPT_TOL))) {
        snprintf(rep->note, sizeof(rep->note),
                 "the orbitals could not be adapted to %s: U has %.1e off the diagonal and %.1e off the signs, the overlap %.1e: they are not labelled",
                 rep->abelian, u_off, u_diag, orth);
        rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc != AIM_OK) {
        memcpy(C, C0, mn * sizeof(double));
        if (!rep->note[0]) {
            snprintf(rep->note, sizeof(rep->note),
                     "the orbitals could not be adapted to %s (a space is not closed under it, or its orbitals are dependent): they are not labelled",
                     rep->abelian);
        }
        gs->n_elem = 0; gs->n_gen = 0;
        memset(gs->act_A, 0, sizeof(gs->act_A));
        rep->order_abelian = 0; rep->n_irrep = 0; rep->abelian[0] = '\0';
        for (int32_t g = 0; g < 8; ++g) rep->irrep_name[g][0] = '\0';
        gas_ws_free(&ws);
        free(C0); free(w); free(irrep); free(idx); free(imp); free(mix); free(z);
        return rc == AIM_ERR_NOMEM ? rc : AIM_OK;
    }
    double change = 0.0;
    for (size_t i = 0; i < mn; ++i) change = fmax(change, fabs(C[i] - C0[i]));
    free(gs->irrep);
    gs->irrep = irrep;
    gs->m = m; gs->n_inact = n_inact; gs->n_act = n_act;
    gs->blocks = 1;
    rep->blocks = 1;
    rep->n_adapted = n_adapted;
    rep->adapt_change = change;
    rep->u_residual = fmax(u_off, u_diag);
    rep->orth_residual = orth;
    for (int32_t t = 0; t < n_act && t < AIM_GASSCF_MAX_ACT_ORBITALS; ++t) {
        rep->active_irrep[t] = irrep[n_inact + t];
        memmove(rep->active_label[t], rep->irrep_name[irrep[n_inact + t]], sizeof(rep->active_label[t]));
    }
    gas_ws_free(&ws);
    free(C0); free(w); free(idx); free(imp); free(mix); free(z);
    return AIM_OK;
}

/* the label of orbital p (the bits are the characters on the generators of A), -1 when the orbitals are not labelled; and the
 * number of irreps of A (0 when they are not labelled) */
AIM_INTERNAL int32_t aim_gas_sym_label(const aim_gas_sym *gs, int32_t p)
{
    if (!gs || !gs->blocks || !gs->irrep || p < 0 || p >= gs->m) return -1;
    return gs->irrep[p];
}

AIM_INTERNAL int32_t aim_gas_sym_n_irrep(const aim_gas_sym *gs)
{
    return (gs && gs->blocks) ? gs->n_elem : 0;
}

/* The active integrals that the labels say are zero, set to zero: (tu|vw) with the product of the four irreps not the totally
 * symmetric one. Returns the largest absolute value that was dropped (what an explicit evaluation gave for them), 0 when the
 * orbitals are not labelled. */
AIM_INTERNAL double aim_gas_sym_mask_eri(aim_gas_sym *gs, int32_t n_act, double *eri)
{
    if (!gs || !gs->blocks || !gs->irrep || !eri || n_act < 1) return 0.0;
    const size_t na = (size_t)n_act;
    const int32_t *lab = gs->irrep + gs->n_inact;
    double worst = 0.0;
    int64_t n_ok = 0;
    for (size_t t = 0; t < na; ++t) {
        for (size_t u = 0; u < na; ++u) {
            const int32_t lt = lab[t] ^ lab[u];
            for (size_t v = 0; v < na; ++v) {
                for (size_t w = 0; w < na; ++w) {
                    double *x = eri + (((t * na + u) * na + v) * na + w);
                    if ((lt ^ lab[v] ^ lab[w]) == 0) { ++n_ok; continue; }
                    if (fabs(*x) > worst) worst = fabs(*x);
                    *x = 0.0;
                }
            }
        }
    }
    gs->rep.eri_total = (int64_t)(na * na * na * na);
    gs->rep.eri_allowed = n_ok;
    if (worst > gs->rep.eri_forbidden_max) gs->rep.eri_forbidden_max = worst;
    return worst;
}

/* h_tu of orbitals of different irreps is zero: set to zero, the largest dropped value returned */
AIM_INTERNAL double aim_gas_sym_mask_h(aim_gas_sym *gs, int32_t n_act, double *h)
{
    if (!gs || !gs->blocks || !gs->irrep || !h || n_act < 1) return 0.0;
    const int32_t *lab = gs->irrep + gs->n_inact;
    double worst = 0.0;
    for (int32_t t = 0; t < n_act; ++t) {
        for (int32_t u = 0; u < n_act; ++u) {
            if (lab[t] == lab[u]) continue;
            double *x = h + (size_t)t * (size_t)n_act + (size_t)u;
            if (fabs(*x) > worst) worst = fabs(*x);
            *x = 0.0;
        }
    }
    if (worst > gs->rep.h_forbidden_max) gs->rep.h_forbidden_max = worst;
    return worst;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the pair densities of the active orbitals
 * ------------------------------------------------------------------------------------------------------------ */

/* The first reduced pair pass of the run against explicit integrals: the pair densities of up to four classes (irreps of the
 * product), built by the plain pass, against the reduced Coulomb matrices, and the integrals (tu|vw) of the explicit matrices
 * that the labels say are zero. */
static int32_t gas_pair_sample(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t n_act, const double *C_act, int32_t n_ap, const double *M_ap,
    const double *J_ap, const int32_t *cls, double *err_out, double *forb_out)
{
    const int32_t nao = gs->nao;
    const size_t nn = (size_t)nao * (size_t)nao, na = (size_t)n_act;
    int32_t pick[4], ns = 0;
    for (int32_t ap = 0; ap < n_ap && ns < 4; ++ap) {
        int seen = 0;
        for (int32_t q = 0; q < ns; ++q) seen |= (cls[pick[q]] == cls[ap]);
        if (!seen) pick[ns++] = ap;
    }
    double *D = (double *)malloc((size_t)ns * nn * sizeof(double));
    double *Jr = (double *)malloc((size_t)ns * nn * sizeof(double));
    double *tmp = (double *)malloc((size_t)nao * na * sizeof(double));
    double *B = (double *)malloc(na * na * sizeof(double));
    if (!D || !Jr || !tmp || !B) { free(D); free(Jr); free(tmp); free(B); return AIM_ERR_NOMEM; }
    for (int32_t q = 0; q < ns; ++q) memcpy(D + (size_t)q * nn, M_ap + (size_t)pick[q] * nn, nn * sizeof(double));
    int32_t rc = aim_ints_jk(ctx, ints, ns, D, 0.0, Jr, NULL, NULL);
    double err = 0.0, scale = 1.0, forb = 0.0;
    for (size_t i = 0; rc == AIM_OK && i < (size_t)ns * nn; ++i) scale = fmax(scale, fabs(Jr[i]));
    for (int32_t q = 0; rc == AIM_OK && q < ns; ++q) {
        const double *Jq = Jr + (size_t)q * nn, *Jx = J_ap + (size_t)pick[q] * nn;
        for (size_t i = 0; i < nn; ++i) err = fmax(err, fabs(Jq[i] - Jx[i]));
        rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jq, C_act, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, n_act, nao, 1.0, C_act, tmp, 0.0, B);
        for (int32_t t = 0; rc == AIM_OK && t < n_act; ++t) {
            for (int32_t u = 0; u < n_act; ++u) {
                if ((gs->irrep[gs->n_inact + t] ^ gs->irrep[gs->n_inact + u]) != cls[pick[q]]) forb = fmax(forb, fabs(B[(size_t)t * na + (size_t)u]));
            }
        }
    }
    free(D); free(Jr); free(tmp); free(B);
    *err_out = err / scale;
    *forb_out = forb;
    return rc;
}

/* The Coulomb matrices of the pair densities M_ap [n_ap * nao * nao] of the active orbitals C_act (rows), n_ap = n_act (n_act + 1) / 2
 * in the order v <= w. The density of the pair (v, w) transforms as the product of the irreps of v and w, and so does its Coulomb
 * matrix: with the labels the pass evaluates one quartet per orbit of A and projects each matrix onto its own irrep (the
 * representations are verified on the densities, and the first reduced pass is compared with explicit integrals); without them,
 * or when a check fails, it is the plain pass. */
AIM_INTERNAL int32_t aim_gas_sym_pair_j_tol(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t n_act, const double *C_act, int32_t n_ap, const double *M_ap,
    double density_tol, double *J_ap)
{
    if (!ints || !M_ap || !J_ap || n_ap < 1) return AIM_ERR_ARG;
    aim_gasscf_sym_report *rep = gs ? &gs->rep : NULL;
    if (rep) ++rep->pair_builds;
    int32_t rc = AIM_OK;
    int use = gs && gs->sy && gs->blocks && gs->pair_ok && gs->n_elem > 1 && gs->irrep && gs->n_act == n_act &&
              aim_ints_sym_n_perm(gs->sy, gs->act_A) > 1;
    int8_t *chi = NULL;
    int32_t *cls = NULL;
    if (use) {
        const int32_t n_ops = aim_ints_sym_n_ops(gs->sy);
        chi = (int8_t *)calloc((size_t)n_ap * (size_t)n_ops, 1u);
        cls = (int32_t *)malloc((size_t)n_ap * sizeof(int32_t));
        if (!chi || !cls) { free(chi); free(cls); return AIM_ERR_NOMEM; }
        int32_t ap = 0;
        for (int32_t v = 0; v < n_act; ++v) {
            for (int32_t w = v; w < n_act; ++w) {
                const int32_t gamma = gs->irrep[gs->n_inact + v] ^ gs->irrep[gs->n_inact + w];
                cls[ap] = gamma;
                for (int32_t e = 0; e < gs->n_elem; ++e) chi[(size_t)ap * (size_t)n_ops + (size_t)gs->elem_op[e]] = (int8_t)gas_chi(gamma, e);
                ++ap;
            }
        }
        double defect = 0.0;
        rc = aim_ints_sym_defect_chi(gs->sy, gs->act_A, chi, n_ap, M_ap, &defect);
        if (rc != AIM_OK) { free(chi); free(cls); return rc; }
        if (defect > density_tol) {
            use = 0;
            ++rep->pair_rejected;
            if (defect > rep->pair_defect_rejected) rep->pair_defect_rejected = defect;
        } else if (defect > rep->pair_defect) {
            rep->pair_defect = defect;
        }
    }
    if (use) {
        aim_ints_sym_counts c;
        rc = aim_ints_jk_sym_chi(ctx, ints, gs->sy, gs->act_A, chi, n_ap, M_ap, 0.0, J_ap, &c);
        if (rc == AIM_OK && !gs->pair_sampled) {
            double err = 0.0, forb = 0.0;
            rc = gas_pair_sample(gs, ctx, ints, n_act, C_act, n_ap, M_ap, J_ap, cls, &err, &forb);
            if (rc == AIM_OK) {
                gs->pair_sampled = 1;
                rep->pair_sampled = 1;
                rep->pair_check_error = err;
                rep->eri_forbidden_explicit = forb;
                if (err > 1e-8) {
                    gs->pair_ok = 0;
                    use = 0;
                    snprintf(rep->note, sizeof(rep->note),
                             "the reduced pair pass differs from explicit integrals by %.1e: the pair densities are built in C1", err);
                }
            }
        }
        if (rc == AIM_OK && use) {
            ++rep->pair_reduced;
            rep->pair_computed += c.n_computed;
            rep->pair_equivalent += c.n_equivalent;
            free(chi); free(cls);
            return AIM_OK;
        }
    }
    free(chi); free(cls);
    if (rc != AIM_OK) return rc;
    aim_ints_stats st;
    memset(&st, 0, sizeof(st));
    rc = aim_ints_jk(ctx, ints, n_ap, M_ap, 0.0, J_ap, NULL, &st);
    if (rc != AIM_OK) return rc;
    if (rep) {
        const int64_t n = st.n_quartets - st.n_screened;
        rep->pair_computed += n;
        rep->pair_equivalent += n;
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_gas_sym_pair_j(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t n_act, const double *C_act, int32_t n_ap, const double *M_ap,
    double *J_ap)
{
    return aim_gas_sym_pair_j_tol(gs, ctx, ints, n_act, C_act, n_ap, M_ap, AIM_GAS_SYM_DENSITY_TOL, J_ap);
}

/* the residuals of the orbitals against the labels at the end of the run: U of the elements of A diagonal, orthonormality */
AIM_INTERNAL void aim_gas_sym_final_check(aim_gas_sym *gs, const double *S, int32_t m, const double *C)
{
    if (!gs || !S || !C || !gs->blocks || !gs->irrep || m != gs->m) return;
    gas_ws ws;
    memset(&ws, 0, sizeof(ws));
    ws.h = gs->n_elem;
    double uo = 0.0, ud = 0.0, orth = 0.0;
    if (gas_residuals(gs, S, m, C, gs->irrep, &ws, &uo, &ud, &orth) == AIM_OK) {
        gs->rep.u_residual_final = fmax(uo, ud);
        gs->rep.orth_residual_final = orth;
    }
    gas_ws_free(&ws);
}

/* The projection of the rotations on the group of the spaces. U(g) = <phi_p| g phi_q> of every operation g under which the spaces are
 * closed is computed for the current orbitals. The checks are the ones that make the projection exact: U(g) has no element between
 * orbitals of different spaces, and the active density commutes with it (the state has the symmetry: a degenerate state, a component of
 * which the CI found, does not). When one fails there is nothing to project on in this macro-iteration. */
AIM_INTERNAL int32_t aim_gas_sym_proj_prepare(
    aim_gas_sym *gs, const double *S, int32_t m, int32_t n_inact, int32_t n_act, const int32_t *orb_space, const double *C,
    const double *gamma1_act, double *defect_out)
{
    if (defect_out) *defect_out = 0.0;
    if (!gs) return 0;
    gas_proj_release(gs);
    /* only a group larger than the Abelian subgroup of the labels is something that the labels do not already keep */
    if (!gs->sy || !gs->blocks || gs->n_keep <= gs->n_elem || !S || !C || !orb_space || !gamma1_act || m < 1 || !(gs->nao > 0)) return 0;
    const int32_t nao = gs->nao, n_ops = aim_ints_sym_n_ops(gs->sy);
    const size_t mm = (size_t)m * (size_t)m;
    const double tol = gs->state_tol > 0.0 ? gs->state_tol : 1e-8;
    double *SC = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    double *TC = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    gs->proj_t1 = (double *)malloc(mm * sizeof(double));
    gs->proj_t2 = (double *)malloc(mm * sizeof(double));
    int32_t rc = (SC && TC && gs->proj_t1 && gs->proj_t2) ? aim_dgemm(0, 0, m, nao, nao, 1.0, C, S, 0.0, SC) : AIM_ERR_NOMEM;
    double defect = 0.0;
    int32_t n = 0;
    const size_t na = (size_t)n_act;
    for (int32_t k = 1; k < n_ops && k < AIM_SYM_MAX_OPS && rc == AIM_OK; ++k) {
        if (!gs->keep_ops[k]) continue;
        double *U = (double *)malloc(mm * sizeof(double));
        if (!U) { rc = AIM_ERR_NOMEM; break; }
        rc = aim_ints_sym_ao_image(gs->sy, k, m, C, TC);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, nao, 1.0, SC, TC, 0.0, U);
        if (rc != AIM_OK) { free(U); break; }
        for (int32_t p = 0; p < m; ++p) {
            for (int32_t q = 0; q < m; ++q) {
                if (orb_space[p] != orb_space[q]) defect = fmax(defect, fabs(U[(size_t)p * (size_t)m + (size_t)q]));
            }
        }
        /* [U_act, gamma] = 0 */
        for (int32_t t = 0; t < n_act; ++t) {
            for (int32_t u = 0; u < n_act; ++u) {
                double c = 0.0;
                for (int32_t v = 0; v < n_act; ++v) {
                    c += U[(size_t)(n_inact + t) * (size_t)m + (size_t)(n_inact + v)] * gamma1_act[(size_t)v * na + (size_t)u] -
                         gamma1_act[(size_t)t * na + (size_t)v] * U[(size_t)(n_inact + v) * (size_t)m + (size_t)(n_inact + u)];
                }
                defect = fmax(defect, fabs(c));
            }
        }
        gs->proj_U[n++] = U;
    }
    free(SC); free(TC);
    if (defect_out) *defect_out = defect;
    if (rc != AIM_OK || !(defect <= tol) || n < 1) { gas_proj_release(gs); return -1; }
    gs->proj_m = m;
    gs->proj_n = n;
    return n + 1;
}

AIM_INTERNAL double aim_gas_sym_state_tol(const aim_gas_sym *gs)
{
    return (gs && gs->state_tol > 0.0) ? gs->state_tol : 1e-8;
}

AIM_INTERNAL int32_t aim_gas_sym_proj_apply(const aim_gas_sym *gs, double *K)
{
    if (!gs || !K || gs->proj_n < 1 || gs->proj_n > AIM_SYM_MAX_OPS || gs->proj_m < 1 ||
        !gs->proj_t1 || !gs->proj_t2) return AIM_ERR_ARG;
    const int32_t m = gs->proj_m;
    if ((size_t)m > SIZE_MAX / (size_t)m) return AIM_ERR_RANGE;
    const size_t mm = (size_t)m * (size_t)m;
    if (mm > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    for (int32_t k = 0; k < gs->proj_n; ++k) {
        if (!gs->proj_U[k]) return AIM_ERR_ARG;
    }
    double *acc = (double *)malloc(mm * sizeof(double));
    if (!acc) return AIM_ERR_NOMEM;
    memcpy(acc, K, mm * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t k = 0; k < gs->proj_n; ++k) {
        /* U K U^t */
        rc = aim_dgemm(0, 0, m, m, m, 1.0, gs->proj_U[k], K, 0.0, gs->proj_t1);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, m, 1.0, gs->proj_t1, gs->proj_U[k], 0.0, gs->proj_t2);
        if (rc != AIM_OK) break;
        for (size_t i = 0; i < mm; ++i) acc[i] += gs->proj_t2[i];
    }
    if (rc == AIM_OK) {
        const double inv = 1.0 / (double)(gs->proj_n + 1);
        for (size_t i = 0; i < mm; ++i) K[i] = acc[i] * inv;
    }
    free(acc);
    return rc;
}

/* What the point group did to the optimization, in words. With the group (--symmetry auto) and orbital spaces that it leaves closed
 * the orbitals carry irreps and the step keeps them (and the whole group, when it is larger than the Abelian subgroup of the labels):
 * the result is the optimum among the symmetric orbitals, which is a constrained optimum. The restriction ends when the CI of two
 * irreps ties (a degenerate state) or when the gradient that the irreps forbid is not zero; the words say for how long it held. */
AIM_INTERNAL void aim_gas_sym_constraint_text(aim_gasscf_sym_report *rep, int32_t iterations)
{
    if (!rep) return;
    char *out = rep->constraint;
    const size_t cap = sizeof(rep->constraint);
    rep->constrained = 0;
    if (rep->mode == AIM_SYM_MODE_OFF) {
        snprintf(out, cap, "unconstrained: --symmetry off, a C1 optimization");
    } else if (rep->mode == AIM_SYM_MODE_REPORT) {
        snprintf(out, cap, "unconstrained: --symmetry report, a C1 optimization (the group is reported, not used)");
    } else if (!rep->blocks) {
        if (rep->n_verified <= 1 || strcmp(rep->label, "C1") == 0) snprintf(out, cap, "unconstrained: the molecule has no symmetry, a C1 optimization");
        else snprintf(out, cap, "unconstrained: no operation of %s leaves the orbital spaces closed, so the orbitals are not restricted (a C1 optimization)",
                      rep->label);
    } else if (rep->rot_restricted <= 0) {
        snprintf(out, cap, "unconstrained: the orbitals of %s were labelled but no step was restricted to the irreps (%s)", rep->abelian,
                 rep->rot_dropped ? "the gradient that they forbid was not zero" : "the CI of two irreps tied");
    } else {
        rep->constrained = 1;
        char group[96];
        if (rep->n_closed >= rep->n_verified) snprintf(group, sizeof(group), "%s", rep->label);
        else snprintf(group, sizeof(group), "the %d operations of %s that leave the orbital spaces closed", (int)rep->n_closed, rep->label);
        if (rep->rot_full_ops > 1 && rep->rot_full_iters > 0) {
            snprintf(out, cap, "constrained to %s (full group projection of the orbital step on %d operations; orbitals and CI labelled by the irreps of %s)",
                     group, (int)rep->rot_full_ops, rep->abelian);
        } else if (strcmp(group, rep->abelian) == 0) {
            snprintf(out, cap, "constrained to %s (orbitals and CI labelled by its irreps)", group);
        } else {
            snprintf(out, cap, "constrained to %s (orbitals and CI labelled by the irreps of its Abelian subgroup %s)", group, rep->abelian);
        }
        if (iterations > 0 && rep->rot_restricted < iterations) {
            const size_t n = strlen(out);
            snprintf(out + n, cap - n, "; held for %d of %d macro-iterations, then a C1 step (%s)", (int)rep->rot_restricted, (int)iterations,
                     rep->rot_dropped ? "the gradient that the irreps forbid was not zero" : "the CI of two irreps tied");
        }
    }
}
