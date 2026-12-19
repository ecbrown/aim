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
    aim_gasscf_sym_report rep;
};

AIM_INTERNAL aim_gas_sym *aim_gas_sym_create(
    aim_ctx *ctx, const aim_wfn *rw, const aim_ints *ints, const double *S, const double *h_ao)
{
    if (!ctx || !rw) return NULL;
    aim_gas_sym *gs = (aim_gas_sym *)calloc(1u, sizeof(*gs));
    if (!gs) return NULL;
    gs->nao = rw->nao;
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

AIM_INTERNAL void aim_gas_sym_destroy(aim_gas_sym *gs)
{
    if (!gs) return;
    aim_ints_sym_destroy(gs->sy);
    free(gs);
}

AIM_INTERNAL const aim_gasscf_sym_report *aim_gas_sym_report_get(const aim_gas_sym *gs)
{
    return gs ? &gs->rep : NULL;
}

/* The Coulomb and exchange matrices of n_dm densities, at tau = 0 as the GASSCF has always built them. With the group
 * the pass evaluates one quartet per orbit of the operations under which every density is invariant (measured here, in
 * every call) and projects the matrices onto the invariant ones; the first reduced pass of each group is checked on
 * sampled blocks against explicit integrals and, if it differs, the run drops the group. */
AIM_INTERNAL int32_t aim_gas_sym_jk(
    aim_gas_sym *gs, aim_ctx *ctx, const aim_ints *ints, int32_t pass, int32_t n_dm, const double *D, double *J,
    double *K)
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
        const int32_t n_act = aim_ints_sym_select(gs->sy, n_dm, D, AIM_GAS_SYM_DENSITY_TOL, act, &defect);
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
